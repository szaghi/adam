!< ADAM, Maxwell equations system class definition, common data to all backends.
module adam_prism_common_object

! ADAM common library
use :: adam_common_library
use :: adam_ini_library, only : ini_check, ini_env_override, ini_get
! PRISM classes, libraries, parameters
use :: adam_prism_bc_object
use :: adam_prism_coil_object
use :: adam_prism_external_fields_object
use :: adam_prism_fWLayer_object
use :: adam_prism_grms_object
use :: adam_prism_ic_object
use :: adam_prism_io_object
use :: adam_prism_magnetic_field_at_center_domain_object
use :: adam_prism_numerics_object
use :: adam_prism_parameters
use :: adam_prism_physics_object
use :: adam_prism_pic_object
use :: adam_prism_plasma_frequencies_object
use :: adam_prism_pml_object
use :: adam_prism_particle_injection_object
use :: adam_prism_probes_object
use :: adam_prism_pml_stepper_object
use :: adam_stepper_object, only : stepper_stored_fields, LAYOUT_V_FIRST
use :: adam_elliptic_object, only : ELISHA_BC_DIRICHLET, ELISHA_BC_FREE_GHOSTS, ELISHA_BC_NEUMANN, ELISHA_BC_PERIODIC, &
                                   ELISHA_BC_ZERO_GHOSTS, ELISHA_PATH_SPECTRAL
use :: elisha, only : elisha_diagnostics_object
use :: gideon, only : gideon_fd_curl_c, gideon_fd_d1_c, gideon_fv_curl_c
use :: selah,               only : additive_splitting, stepper, OPERATOR_FIELD, SCHEME_LIE
use :: adam_prism_time_object
! third party modules
use :: finer, only : file_ini
use :: motion
use :: mpi
use :: penf
use :: stringifor

implicit none
private
public :: prism_common_object
public :: initialize_single_particle_output
public :: write_single_particle_output
public :: estimate_backend_memory_interface

real(R8P), parameter :: COIL_SATURATION_SIGMAS = 10._R8P !< Beyond this many sigma from its centre every coil erf is +-1 in
                                                         !< double precision (erf(x/(sqrt(2) sigma)) = +-1 for |x| > 8.4 sigma).

abstract interface
   subroutine estimate_backend_memory_interface(physics, file_parameters, rk_scheme, extra_fields, reserved_memory)
   !< Estimate the backend allocations that `compute_fields_number` does not count, before the grid exists (issue #112):
   !< `extra_fields`, the backend's correction to the block-sized fields (its own arrays, minus those of
   !< `compute_fields_number` it does not allocate: may be negative), joins `fields_number`; `reserved_memory` (GB per process),
   !< the allocations that are not block-sized (particle arrays, whole-domain buffers), is taken off the memory of the
   !< blocks budget, so the block slots no longer take the memory those allocations need. A procedure pointer the
   !< backend sets before `initialize`, not a type-bound override: the backend calls the parent `initialize` through its
   !< parent component, whose dynamic type is the parent, so an override would never be dispatched.
   import :: prism_physics_object, file_ini, I4P, R8P
   type(prism_physics_object), intent(in)    :: physics         !< Physics (initialized).
   type(file_ini),             intent(inout) :: file_parameters !< Simulation parameters ini file handler.
   character(*),               intent(in)    :: rk_scheme       !< Runge-Kutta scheme (parsed by `rk`).
   integer(I4P),               intent(out)   :: extra_fields    !< Correction to the block-sized fields per block.
   real(R8P),                  intent(out)   :: reserved_memory !< Memory of the allocations not block-sized (GB).
   endsubroutine estimate_backend_memory_interface
endinterface

type, extends(realm_object) :: prism_common_object
   !< Maxwell equations system class definition, common data to all backends.
   logical :: save_em_only = .false. !< `[IO] save_fields = em`: the XH5F output holds D and B only.
   logical :: amr_locked_ = .false. !< AMR regrid lock (issue #22 GA6): set .true. by backends whose device/topology
                                    !< state cannot follow a regrid after initialization (FNL sets it at the end of
                                    !< initialize_forest); `amr_update` error_stops when locked. CPU never sets it.
   integer(I4P) :: blocks_fields_number = 0_I4P !< Block-sized fields per block of the blocks budget (issue #112).
   real(R8P)    :: reserved_memory = 0._R8P     !< Memory reserved outside the blocks by the budget, GB (issue #112).
   integer(I4P) :: restarted_at = -1_I4P        !< Iteration the run restarted from (-1: not a restart), issue #129 R6.
   procedure(estimate_backend_memory_interface), pointer, nopass :: estimate_backend_memory=>null() !< Backend memory
                                    !< outside the block fields, estimated before the blocks budget (issue #112); set by
                                    !< the backend before initialize, none when null (CPU).
   ! physics data replica for easy handling
   integer(I4P), pointer :: nv_c=>null()  !< Number of conservative variables in q vector.
   integer(I4P), pointer :: nv_s=>null()  !< Number of source variables in q vector.
   integer(I4P), pointer :: nv_cl=>null() !< Number of divergence cleaning variables in q vector.
   ! fields data [1:nv,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:nb].
   real(R8P),    allocatable :: q(         :,:,:,:,:) !< Conservative cell centered variables.
   real(R8P),    allocatable :: dq(        :,:,:,:,:) !< Residuals right hand side.
   real(R8P),    allocatable :: q_pic(           :,:) !< PIC variables.
   real(R8P),    allocatable :: pic_fields(      :,:) !< Fields value at particle locations.
   real(R8P),    allocatable :: curl(      :,:,:,:,:) !< Curl fields.
   real(R8P),    allocatable :: divergence(:,:,:,:,:) !< Divergence fields.
   type(string), allocatable :: q_name(:)             !< Fields names [1:nv].
   type(string), allocatable :: dq_name(:)            !< Residuals names [1:nv].
   type(string), allocatable :: q_pic_name(:)         !< PIC Fields names.
   type(string), allocatable :: curl_name(:)          !< Curl fields names.
   type(string), allocatable :: div_name(:)           !< Divergence fields names.
   ! auxiliary data
   real(R8P), allocatable :: energy_D(:)                !< Energy of field D, time history.
   real(R8P), allocatable :: energy_B(:)                !< Energy of field B, time history.
   real(R8P), allocatable :: coil_power(:)              !< Power of coils, time history.
   real(R8P), allocatable :: Poynting_flux(:)           !< Total Poynting flux from boundary, time history.
   real(R8P)              :: rms_energy_error_D=0.0_R8P !< RMS energy error of D field.
   real(R8P)              :: rms_energy_error_B=0.0_R8P !< RMS energy error of B field.
   real(R8P)              :: max_divergence_D=0.0_R8P   !< Maximum of divergence of D field.
   real(R8P)              :: max_divergence_B=0.0_R8P   !< Maximum of divergence of B field.
   real(R8P)              :: max_divergence_J=0.0_R8P   !< Maximum of divergence of J field.
   real(R8P)              :: single_particle_output_last_time = 0.0_R8P !< Last time written to single-particle history.
   logical                :: single_particle_output_written   = .false. !< Single-particle history write sentinel.
   ! PRISM classes
   type(prism_bc_object)                 :: bc                 !< Boundary conditions.
   type(prism_coil_object)               :: coil               !< Coil source term.
   type(prism_external_fields_object)    :: external_fields    !< External fields.
   type(prism_fWLayer_object)            :: fWLayer            !< Far-field weighted layer.
   type(additive_splitting)              :: flows              !< The field step and the post-step flows (the fWLayer
      !< relaxation): lie, the field first, one flow of the whole dt (#134 D9, as FLUME's cooling).
   type(prism_grms_object)               :: grms               !< Grms diagnostic.
   type(prism_ic_object)                 :: ic                 !< Initial conditions.
   type(prism_io_object)                 :: io_prism           !< The [IO] options only PRISM reads.
   type(prism_magnetic_field_at_center_domain_object) :: magnetic_field_at_center_domain !< Domain-center B diagnostic.
   type(prism_numerics_object)           :: numerics           !< Numerics configuration.
   type(prism_particle_injection_object) :: particle_injection !< Particle injection.
   type(prism_physics_object)            :: physics            !< Physics configuration.
   type(prism_pic_object)                :: pic                !< PIC state.
   type(prism_plasma_frequencies_object) :: plasma_freq        !< Plasma frequencies and the PIC time-step limit.
   type(prism_pml_object)                :: pml                !< Perfectly matched layer.
   type(prism_probes_object)             :: probes             !< Field probes.
   type(stepper)                         :: pic_st             !< Particles: a SELAH companion (#134 D5).
   type(prism_pml_stepper_object)        :: pml_st             !< PML auxiliary fields: SELAH companions (#134 D5).
   type(prism_time_object)               :: time               !< Time integration state.
   contains
      ! AMR methods (issue #22 F0: promoted from prism_cpu_object — host-side, backend-agnostic)
      procedure, pass(self) :: amr_update                    !< Do AMR update (init-time only where amr_locked_).
      ! hooks of the library initialize_forest template shared by the backends (#80 P3)
      procedure, pass(self) :: amr_update_initial_forest     !< Template hook: one initial regrid (host).
      procedure, pass(self) :: initial_amr_iterations_forest !< Template hook: [initial_conditions] AMR passes.
      procedure, pass(self) :: rebalance_initial_forest      !< Template hook: the static rebalance (issue #123).
      procedure, pass(self) :: reset_time_forest             !< Template hook: time and step counter to zero.
      procedure, pass(self) :: rebalance                     !< Balance the static grid's blocks by count (issue #123).
      procedure, pass(self) :: mark_by_geometry              !< Mark blocks to be refined by a primitive geometric box.
      procedure, pass(self) :: mark_by_j_vec_total_variation !< Mark by j_vec total variation (backend override; common
                                                             !< default error_stops — the marker needs backend ghost/coil
                                                             !< machinery that only the CPU override provides today).
      ! public methods
      procedure, pass(self) :: allocate_common          !< Allocate common data.
      procedure, pass(self) :: compute_auxiliary_fields !< Compute auxiliary fields.
      procedure, pass(self) :: compute_fields_number    !< Compute the block-sized fields allocated per block.
      procedure, pass(self) :: initialize               !< Initialize the equation common data.
      procedure, pass(self) :: static_t0_applies          !< Whether the t0 field starts from the equilibrium of the layers.
      procedure, pass(self) :: initialize_block_face_data !< (Re)build the per-block face data on the current grid.
      procedure, pass(self) :: fold_deposited_ghosts !< Fold PIC deposits spilled into ghosts, locally and across ranks.
      procedure, pass(self) :: initialize_pic_time_zero !< Host-side PIC particle injection plus charge/current deposition at t=0.
      procedure, pass(self) :: register_pic_deposition_on_coils !< Keep the plasma current a PIC deposit put on coil cells.
      procedure, pass(self) :: report_plasma_on_coils !< Repeat at the end of the run the warning of plasma on coil cells.
      procedure, pass(self) :: weight_pic_fields_time_zero !< Host-side PIC field interpolation at t=0.
      procedure, pass(self) :: save_pic_self_force_diagnostic_time_zero !< Temporary PIC self-force diagnostic at t=0.
      ! IO methods
      procedure, pass(self) :: load_restart_files      !< Load restart files.
      procedure, pass(self) :: save_energy_error       !< Save energy error history.
      procedure, pass(self) :: save_energy_history     !< Save energy history.
      procedure, pass(self) :: save_coils_current_diagnostics !< Save instantaneous coil-current diagnostics.
      procedure, pass(self) :: save_divergence_history !< Save divergence history.
      procedure, pass(self) :: save_grms_history       !< Save Grms history.
      procedure, pass(self) :: save_magnetic_field_at_center_domain_history !< Save domain-center B history.
      procedure, pass(self) :: save_probes_history     !< Save the field probes history on its cadence.
      procedure, pass(self) :: sample_probes           !< Sample the fields at the probes (backend override).
      procedure, pass(self) :: sync_probes             !< Sync the probe stencils with the backend (backend override).
      procedure, pass(self) :: save_restart_files      !< Save restart files.
      procedure, pass(self) :: save_pic_snapshot       !< Save the light particle snapshot (.ppd).
      procedure, pass(self) :: save_slices             !< Save the slices on their cadence.
      procedure, pass(self) :: save_xh5f               !< Save simulation data in XH5F format.
      ! coils initialization methods
      procedure, pass(self) :: initialize_coils       !< Initialize coils.
      procedure, pass(self) :: build_external_coils   !< Static field of the split DC coils (outside Maxwell).
      procedure, pass(self) :: external_coil_power    !< Power of the split DC coils on the field, this rank.
      procedure, pass(self) :: add_external_coil_field !< Add the split DC coils field to a copy of q.
      procedure, pass(self) :: compute_coils_current_time_zero !< Host-side coil current initialization at t=0.
      procedure, pass(self) :: impose_pic_fields_time_zero !< Host-side elliptic initialization for PIC/current-driven fields.
      procedure, pass(self) :: has_current_density    !< True if the current density is non-zero on any rank.
      procedure, pass(self) :: set_rectangular_coil_x !< Subroutine to set a rectangular coil source with +-x normal
      procedure, pass(self) :: set_rectangular_coil_y !< Subroutine to set a rectangular coil source with +-y normal
      procedure, pass(self) :: set_rectangular_coil_z !< Subroutine to set a rectangular coil source with +-z normal
      procedure, pass(self) :: set_circular_coil_x    !< Subroutine to set a circular coil source with +-x normal
      procedure, pass(self) :: set_circular_coil_y    !< Subroutine to set a circular coil source with +-y normal
      procedure, pass(self) :: set_circular_coil_z    !< Subroutine to set a circular coil source with +-z normal
      procedure, pass(self) :: set_solenoid_x         !< Subroutine to set a solenoid source with +-x normal
      procedure, pass(self) :: set_solenoid_y         !< Subroutine to set a solenoid source with +-y normal
      procedure, pass(self) :: set_solenoid_z         !< Subroutine to set a solenoid source with +-z normal
      procedure, pass(self) :: set_helicon_coil       !< Subroutine to set a helicon coil source.
      procedure, pass(self) :: compute_rectangular_current_flux_sides !< Precompute rectangular side-current fluxes.
      procedure, pass(self) :: compute_helicon_current_flux_segments !< Precompute helicon segment-current fluxes.
      procedure, pass(self) :: coupling_descriptor_forest !< Report (scheme_time, rk_scheme, nv) for β admissibility.
endtype prism_common_object


contains
   ! AMR methods (issue #22 F0: promoted verbatim from prism_cpu_object; host-side only —
   ! marker registration + adam%amr_update on the host q. Backends with device state must
   ! resync topology after calling this (FNL: copy_cpu_gpu after the IC loop) and set
   ! amr_locked_ once initialization completes.)
   ! hooks of the library initialize_forest template shared by the backends (#80 P3)
   subroutine amr_update_initial_forest(self)
   !< One initial regrid on the host (the FNL override of amr_update follows it with the device PML twins).
   class(prism_common_object), intent(inout) :: self !< The equation.

   call self%amr_update
   endsubroutine amr_update_initial_forest

   function initial_amr_iterations_forest(self) result(n)
   !< The passes of initial conditions + regrid before the final initial conditions, `ic%amr_iterations`.
   class(prism_common_object), intent(in) :: self !< The equation.
   integer(I4P)                           :: n    !< Passes.

   n = self%ic%amr_iterations
   endfunction initial_amr_iterations_forest

   subroutine rebalance_initial_forest(self)
   !< PRISM regrids at initialization only: balance the blocks by count, sibling sets split (issue #123).
   class(prism_common_object), intent(inout) :: self !< The equation.

   if (self%amr%balance_static) call self%rebalance
   endsubroutine rebalance_initial_forest

   subroutine reset_time_forest(self)
   !< The time and the step counter of a run from scratch to zero (dt is kept: the conserving PIC t0 path set it).
   class(prism_common_object), intent(inout) :: self !< The equation.

   self%time%time = 0._R8P
   self%time%it = 0
   endsubroutine reset_time_forest

   subroutine amr_update(self)
   !< Do AMR update.
   class(prism_common_object), intent(inout) :: self                !< The equation.
   logical                                   :: is_grid_changed     !< Flag to check grid changes for each marker.
   logical                                   :: is_grid_changed_all !< Flag to check grid changes for each iter.
   logical                                   :: is_grid_changed_any !< Flag to check grid changes over all iters.
   integer(I4P)                              :: i, i_marker         !< Counter.
   type(amr_marker_object)                   :: amr_marker          !< Current amr marker.

   if (self%amr_locked_) then
      call mpih%error_stop(msg=': runtime AMR regrid is not supported on this backend — device/topology resync '// &
                               'past initialization is not implemented (issue #22 GA6); AMR is init-time only here')
   endif
   is_grid_changed_any = .false.
   amr: do i=1, self%amr%iters
      is_grid_changed_all = .false.
      do i_marker=1, self%amr%markers_number
         amr_marker = self%amr%markers(i_marker)
         select case(amr_marker%mode)
         case(AMR_GEO)
            select case(amr_marker%geo_type)
            case(AMR_GEO_PRIMITIVE_BOX)
               call self%mark_by_geometry(box_emin=amr_marker%box_emin, box_emax=amr_marker%box_emax, &
                                          target_level=amr_marker%target_level)
            case(AMR_GEO_STL)
               call mpih%error_stop(msg='prism_common_object%amr_update: AMR_GEO_STL not yet implemented')
            case default ! AMR_GEO_SOLID: legacy IB-driven path, not yet implemented as a marker (no-op).
            endselect
         case(AMR_GRAD)
         case(AMR_TV)
               call self%mark_by_j_vec_total_variation(tv_tol=amr_marker%tol, delta_type=amr_marker%delta_type, &
                                                       delta_fine=amr_marker%delta_fine, delta_coarse=amr_marker%delta_coarse)
         endselect
         call self%adam%amr_update(is_marked_by_field=.true., do_blocks_reorder=.false., is_grid_changed=is_grid_changed, q=self%q)
         is_grid_changed_all = is_grid_changed_all.or.is_grid_changed
      enddo
      is_grid_changed_any = is_grid_changed_any.or.is_grid_changed_all
      if (.not.is_grid_changed_all) then
          call mpih%print_message('AMR Grid stabilized after : '//trim(str(i))//' AMR iterations')
          exit amr
       elseif (i==self%amr%iters) then
          call mpih%print_message('AMR Grid is NOT stabilized after : '//trim(str(i))//' AMR iterations')
      endif
   enddo amr
   ! the layers, the PML and the PEC faces are indexed by local block: rebuild them on the new grid (issue #95, P5.1)
   if (is_grid_changed_any) call self%initialize_block_face_data
   ! the probe stencils are indexed by local block too: rebuild them if they were built on the old grid
   if (is_grid_changed_any.and.self%probes%is_built) then
      call self%probes%build_stencils(grid=self%adam%grid, field=self%adam%field, ni=self%ni, nj=self%nj, nk=self%nk, &
                                      blocks_number=self%blocks_number)
      call self%sync_probes
   endif
   endsubroutine amr_update

   subroutine rebalance(self)
   !< Balance the blocks over the ranks by count, complete sibling sets split (issue #123), after the initial AMR. PRISM regrids at
   !< initialization only (`amr_locked_`), so its grid is never derefined afterwards. The per-block data are rebuilt as
   !< `amr_update` rebuilds them after a grid change; the caller imposes the initial conditions (and the device copies) after it.
   class(prism_common_object), intent(inout) :: self !< The equation.

   call self%adam%rebalance(q=self%q)
   call self%initialize_block_face_data
   if (self%probes%is_built) then
      call self%probes%build_stencils(grid=self%adam%grid, field=self%adam%field, ni=self%ni, nj=self%nj, nk=self%nk, &
                                      blocks_number=self%blocks_number)
      call self%sync_probes
   endif
   endsubroutine rebalance

   subroutine mark_by_geometry(self, box_emin, box_emax, target_level, do_init)
   !< Mark blocks to be refined by a primitive axis-aligned box (deterministic, solution-independent).
   !<
   !< A block is flagged `TO_BE_REFINED` iff its centroid lies inside `[box_emin, box_emax]` AND its
   !< current refinement level is below `target_level`. This is the AMR_GEO + AMR_GEO_PRIMITIVE_BOX marker:
   !< it produces a deterministic 2:1 coarse-fine jump at known coordinates, decoupled from the IB/solid
   !< geometry, for the issue #13 intra-realm AMR seam test fixture (#13 §7.5, M0).
   class(prism_common_object), intent(inout)     :: self         !< The equation.
   real(R8P),               intent(in)           :: box_emin(3)  !< Box minimum corner.
   real(R8P),               intent(in)           :: box_emax(3)  !< Box maximum corner.
   integer(I4P),            intent(in)           :: target_level !< Refine blocks below this level.
   logical,                 intent(in), optional :: do_init      !< Re-initialize refinements queries.
   logical                                       :: do_init_     !< Re-initialize refinements queries, local var.
   real(R8P)                                     :: centroid(3)  !< Block centroid.
   integer(I4P)                                  :: b            !< Counter.

   ! A geometric refine-region marker is *additive*: it refines blocks inside the box and
   ! leaves every other block untouched (TO_NOT_TOUCH), so it does not fight other markers by
   ! forcing coarsening outside the region. Hence do_init seeds TO_NOT_TOUCH, not TO_BE_DEREFINED
   ! (the latter is the total-variation marker's aggressive-coarsening policy, not this one's).
   do_init_ = .true. ; if (present(do_init)) do_init_ = do_init
   if (do_init_) self%adam%field%refinements_needed = [(TO_NOT_TOUCH,b=1,self%blocks_number)]
   associate (emin=>self%adam%field%emin, emax=>self%adam%field%emax, code=>self%adam%field%code, &
              tree=>self%adam%tree, refinements_needed=>self%adam%field%refinements_needed)
      do b=1, self%blocks_number
         centroid = 0.5_R8P * (emin(:,b) + emax(:,b))
         if (all(centroid >= box_emin) .and. all(centroid <= box_emax) .and. &
             tree%level(code(b)) < target_level) then
            refinements_needed(b) = TO_BE_REFINED
         endif
      enddo
   endassociate
   endsubroutine mark_by_geometry

   subroutine mark_by_j_vec_total_variation(self, tv_tol, delta_type, delta_fine, delta_coarse, threshold, do_init)
   !< Mark blocks by j_vec total variation — common DEFAULT: unavailable. The real marker needs
   !< backend-specific ghost updates and coil initialization; prism_cpu_object overrides this with
   !< the working host implementation. Backends without an override stop loudly instead of
   !< marking from stale data (issue #22 F0).
   class(prism_common_object), intent(inout)     :: self         !< The equation.
   real(R8P),               intent(in)           :: tv_tol       !< Total variation tolerance value.
   character(*),            intent(in)           :: delta_type   !< Delta criterion type.
   real(R8P),               intent(in)           :: delta_fine   !< Maximum cell delta in fine grids.
   real(R8P),               intent(in)           :: delta_coarse !< Minimum cell delta in coarse grids.
   real(R8P),               intent(in), optional :: threshold    !< Threshold for sphere proximity.
   logical,                 intent(in), optional :: do_init      !< Re-initialize refinements queries.

   call mpih%error_stop(msg=': AMR_TV marker is not available on this backend (only the CPU backend '// &
                            'implements mark_by_j_vec_total_variation); use an AMR_GEO marker or run on CPU')
   endsubroutine mark_by_j_vec_total_variation

   ! public methods
   subroutine allocate_common(self)
   !< Allocate common data.
   class(prism_common_object), intent(inout) :: self !< The equation.

   associate(nv=>self%nv, ngc=>self%ngc, ni=>self%ni, nj=>self%nj, nk=>self%nk, nb=>self%nb, &
             particle_number=>self%pic%particle_capacity)
   call allocate_variable(var=self%q,                &
                          ulb=reshape([1,nv,         &
                                       1-ngc,ni+ngc, &
                                       1-ngc,nj+ngc, &
                                       1-ngc,nk+ngc, &
                                       1,nb],[2,5]), &
                          msg=mpih%myrankstr//'prism_common_object%allocate_common(q) ', verbose=.true.)
   self%q = 0._R8P
   call allocate_variable(var=self%dq,               &
                          ulb=reshape([1,nv,         &
                                       1-ngc,ni+ngc, &
                                       1-ngc,nj+ngc, &
                                       1-ngc,nk+ngc, &
                                       1,nb],[2,5]), &
                          msg=mpih%myrankstr//'prism_common_object%allocate_common(dq) ', verbose=.true.)
   self%dq = 0._R8P
   call allocate_variable(var=self%divergence,        &
                          ulb=reshape([1,self%nv,    &
                                       1-ngc,ni+ngc, &
                                       1-ngc,nj+ngc, &
                                       1-ngc,nk+ngc, &
                                       1,nb],[2,5]), &
                          msg=mpih%myrankstr//'prism_common_object%allocate_common(divergence) ', verbose=.true.)
   self%divergence = 0._R8P

   call allocate_variable(var=self%curl,             &
                          ulb=reshape([1,self%nv,    &
                                       1-ngc,ni+ngc, &
                                       1-ngc,nj+ngc, &
                                       1-ngc,nk+ngc, &
                                       1,nb],[2,5]), &
                          msg=mpih%myrankstr//'prism_common_object%allocate_common(curl) ', verbose=.true.)
   self%curl = 0._R8P

   allocate(self%q_name(   self%nv))
   allocate(self%dq_name(  self%nv))
   allocate(self%div_name( self%nv))
   allocate(self%curl_name(self%nv))

   if (is_pic_model(self%physics%physical_model)) then
      ! allocate(q_pic_name(:))
      call allocate_variable(var=self%q_pic,                          &
                             ulb=reshape([1,PIC_VARIABLES,            &
                                          1,particle_number],[2,2]),  &
                             msg=mpih%myrankstr//'prism_common_object%allocate_common(q_pic) ', verbose=.true.)
      self%q_pic = 0._R8P
      call allocate_variable(var=self%pic_fields,                     &
                             ulb=reshape([1,6,                        &
                                          1,particle_number],[2,2]),  &
                             msg=mpih%myrankstr//'prism_common_object%allocate_common(pic_fields) ', verbose=.true.)
      self%pic_fields = 0._R8P
   endif
   endassociate
   endsubroutine allocate_common

   subroutine compute_auxiliary_fields(self)
   !< Compute auxiliary fields.
   class(prism_common_object), intent(inout) :: self !< The equation.

   associate(hs=>self%fdv_half_stencil,var_jx=>self%physics%var_jx)
   if (self%io_prism%save_divergence_fields) then
      call self%compute_divergence(hs=hs,ivar=VAR_DX,q=self%q,divergence=self%divergence(1,:,:,:,:))
      call self%compute_divergence(hs=hs,ivar=VAR_BX,q=self%q,divergence=self%divergence(2,:,:,:,:))
      call self%compute_divergence(hs=hs,ivar=var_jx,q=self%q,divergence=self%divergence(3,:,:,:,:))
   endif
   if (self%io_prism%save_curl_fields) then
      call self%compute_curl(hs=hs,ivar=VAR_DX,q=self%q,curl=self%curl(1:3,:,:,:,:))
      call self%compute_curl(hs=hs,ivar=VAR_BX,q=self%q,curl=self%curl(4:6,:,:,:,:))
      call self%compute_curl(hs=hs,ivar=var_jx,q=self%q,curl=self%curl(7:9,:,:,:,:))
   endif
   endassociate
   endsubroutine compute_auxiliary_fields

   subroutine compute_fields_number(self, file_parameters, fields_number)
   !< Compute the block-sized fields PRISM allocates per block, the `fields_number` of the blocks budget.
   !<
   !< Both backends allocate the same nb-sized arrays, on the host (CPU) or on the device (FNL), so one count serves
   !< both: `q`, `dq`, `curl`, `divergence` (4 nv), the time integrator's registers (SELAH's, `stepper_stored_fields` nv:
   !< the stage states and residuals, the residual register included, #132), the coils
   !< current density (3 per coil; plus 3 for the field of the split DC coils), the two PIC charge-continuity
   !< accumulators (only with a charge-conservation history), and
   !< the flux arrays of the scheme in use:
   !< the cell fluxes `flxyz_c` (9 nv) for FV and WENO, the face fluxes (3 nv, counted as full block fields) for FV only,
   !< none for centered FD (issue #112). Backend-only arrays are added by the backend estimate of `initialize`; face-local PML
   !< storage is not block-sized and is not counted. The FNL estimate also takes `curl` and `divergence` off the count:
   !< there they are host arrays only, recomputed from `q` at the saves (issue #112 C).
   !< Requires `physics` and `numerics` initialized and `[runge_kutta]` parsed into `rk`; loads the coils number (it needs no
   !< grid or field).
   class(prism_common_object), intent(inout) :: self            !< The equation.
   type(file_ini),             intent(in)    :: file_parameters !< Simulation parameters ini file handler.
   integer(I4P),               intent(out)   :: fields_number   !< Block-sized fields allocated per block.
   integer(I4P)                              :: stages_number   !< Runge-Kutta stage fields.
   integer(I4P)                              :: flux_fields     !< Flux fields per variable of the space scheme.
   integer(I4P)                              :: save_cc         !< [PIC].(charge_conservation_save).
   integer(I4P)                              :: error           !< Error status.

   stages_number = stepper_stored_fields(scheme=self%ts%scheme)
   if (stages_number < 0_I4P) &
      call mpih%error_stop(msg=': unknown Runge-Kutta scheme "'//self%ts%scheme//'" in [runge_kutta].(scheme)')
   call self%coil%load_coils_number(file_parameters=file_parameters)
   select case(self%numerics%scheme_space)
   case(NUM_SCHEME_SPACE_FV_CENTERED) ; flux_fields = 9_I4P + 3_I4P
   case(NUM_SCHEME_SPACE_WENO)        ; flux_fields = 9_I4P
   case default                       ; flux_fields = 0_I4P
   endselect
   fields_number = self%physics%nv * (4_I4P + flux_fields + stages_number) + 3_I4P * self%coil%total_coils_number
   ! the static field of the split DC coils (b_external; the device holds it in place of their J_vec, see the FNL estimate)
   if (self%coil%external_coils_number > 0_I4P) fields_number = fields_number + 3_I4P
   if (is_pic_model(self%physics%physical_model)) then
      ! the two charge-continuity accumulators exist only with [PIC].(charge_conservation_save) > 0 (issue #111)
      call ini_get(file_parameters, 'PIC', 'charge_conservation_save', save_cc, default=0_I4P)
      call ini_check()
      if (save_cc > 0_I4P) fields_number = fields_number + 2_I4P
   endif
   endsubroutine compute_fields_number

   subroutine initialize(self, filename, memory_avail, nv, fields_number, verbose, L0)
   !< Initialize the equation common data.
   class(prism_common_object), intent(inout), target :: self           !< The equation.
   character(*),               intent(in)            :: filename       !< Input file name.
   real(R8P),                  intent(in), value     :: memory_avail   !< Memory available for single MPI process.
   integer(I4P),               intent(in), optional  :: nv             !< Number of field variables.
   integer(I4P),               intent(in), optional  :: fields_number  !< Block-sized fields per block (default: computed).
   logical,                    intent(in), optional  :: verbose        !< Trigger verbose output.
   real(R8P),                  intent(in), optional  :: L0             !< Adimensionalization parameter.
   logical                                           :: verbose_       !< Trigger verbose output, local variable.
   integer(I4P)                                      :: fields_number_ !< Block-sized fields per block, local variable.
   integer(I4P)                                      :: extra_fields   !< Correction to the block-sized fields per block.
   real(R8P)                                         :: reserved       !< Memory of the allocations not block-sized (GB).
   real(R8P)                                         :: memory_blocks  !< Memory left to the blocks budget (GB).
   real(R8P)                                         :: fraction       !< [amr].(memory_fraction) of the blocks budget.
   integer(I4P)                                      :: error          !< Error status.

   verbose_ = .false. ; if (present(verbose)) verbose_ = verbose
   if (verbose_) call mpih%print_message('prism_common_object%initialize start')
   call self%io%initialize(filename=trim(filename),verbose=verbose_)
   associate(file_parameters=>self%io%file_parameters)
   call load_save_fields
   call self%numerics%initialize(file_parameters=file_parameters)
   call self%physics%initialize(file_parameters=file_parameters,                              &
                                reconstruction_vars=self%numerics%reconstruction_vars,        &
                                div_corr_var=self%numerics%div_corr_var,                      &
                                constrained_transport_D=self%numerics%constrained_transport_D,&
                                constrained_transport_B=self%numerics%constrained_transport_B)
   self%nv_c   => self%physics%nv_c
   self%nv_s   => self%physics%nv_s
   self%nv_cl  => self%physics%nv_cl
   !self%nv_pic => self%physics%nv_pic
   ! NV_MAX sizes the CPU WENO flux stack arrays: a wider state would write past them (issue #57)
   if (self%physics%nv > NV_MAX) call mpih%error_stop(msg=': nv = '//trim(str(self%physics%nv))//' exceeds NV_MAX = '// &
                                                          trim(str(NV_MAX)))
   ! [runge_kutta] through the library parser, before ts%initialize: the stage count sizes the budget (#80 P3)
   call self%ts%load_from_file(file_parameters=file_parameters)
   if (present(fields_number)) then
      fields_number_ = fields_number
   else
      call self%compute_fields_number(file_parameters=file_parameters, fields_number=fields_number_)
   endif
   ! the memory the backend needs outside the block slots, taken off the budget before the slots fill it (issue #112)
   extra_fields = 0_I4P ; reserved = 0._R8P
   if (associated(self%estimate_backend_memory)) &
      call self%estimate_backend_memory(physics=self%physics, file_parameters=file_parameters, rk_scheme=self%ts%scheme, &
                                        extra_fields=extra_fields, reserved_memory=reserved)
   if (.not.present(fields_number)) fields_number_ = fields_number_ + extra_fields
   ! the library gives the blocks fraction*memory: passing memory - reserved/fraction leaves them fraction*memory -
   ! reserved, so the headroom stays (1 - fraction)*memory however large the reserve (issue #112); the fraction is the
   ! library's [amr].(memory_fraction) key, read here with the same default
   call ini_get(file_parameters, 'amr', 'memory_fraction', fraction, default=0.85_R8P)
   call ini_check()
   call ini_env_override('ADAM_MEMORY_FRACTION', fraction) ! the same override as the library's (#80 P5)
   if (.not.(fraction > 0._R8P .and. fraction <= 1._R8P)) &
      call mpih%error_stop(msg=': [amr].(memory_fraction) must be in (0, 1], got '//trim(str(fraction)))
   memory_blocks = memory_avail
   if (reserved > 0._R8P) then
      call mpih%print_message('prism_common_object%initialize memory reserved outside the blocks: '// &
                              trim(str(reserved))//' GB of '//trim(str(memory_avail))//' GB')
      if (fraction*memory_avail - reserved <= 0._R8P) &
         call mpih%error_stop(msg=': the allocations outside the blocks need '//trim(str(reserved))//' GB, more than '// &
                                  'the '//trim(str(fraction*memory_avail))//' GB of '//trim(str(memory_avail))// &
                                  ' GB the budget can give ([amr].(memory_fraction) '//trim(str(fraction))// &
                                  '): use more processes')
      memory_blocks = memory_avail - reserved/fraction
   endif
   self%blocks_fields_number = fields_number_
   self%reserved_memory = reserved
   if (verbose_) call mpih%print_message('prism_common_object%initialize fields_number: '//trim(str(fields_number_)))
   self%with_weno = self%numerics%scheme_space==NUM_SCHEME_SPACE_WENO ! [weno] only for the WENO space scheme (#80 P5)
   if (is_adim_model(self%physics%physical_model)) then
      call self%realm_object%initialize(filename=filename, memory_avail=memory_blocks, nv=self%physics%nv, &
                                       fields_number=fields_number_, verbose=verbose_, L0=self%physics%L0)
   else
      call self%realm_object%initialize(filename=filename, memory_avail=memory_blocks, nv=self%physics%nv, &
                                       fields_number=fields_number_, verbose=verbose_)
   endif
   if (self%ts%is_imex()) &
      call mpih%error_stop(msg=': PRISM has no IMEX time integrator for [runge_kutta].(scheme) "'// &
                               trim(self%ts%scheme)//'"')
   call self%io_prism%load_from_file(file_parameters=file_parameters)
   call self%bc%initialize(file_parameters=file_parameters)
   call self%adam%grid%set_bc_type(bc_type=self%bc%bc_type)
   ! the tree and the maps were built by realm_object%initialize before the BC types were known: rebuild them, or a
   ! periodic face of an unrefined grid keeps its boundary neighbors and no ghost exchange fills it
   call self%adam%tree%rebuild_neighborhood(grid=self%adam%grid)
   call self%adam%make_comm_local_maps_ghost_bc
   if (is_pic_model(self%physics%physical_model)) &
      call self%pic%initialize(field=self%adam%field, grid=self%adam%grid, file_parameters=file_parameters, &
                               physics=self%physics)
   if (is_pic_model(self%physics%physical_model)) &
      call self%particle_injection%initialize(file_parameters=file_parameters, pic=self%pic, physics=self%physics)
   if (is_adim_model(self%physics%physical_model)) then ! adimensional models integrate in units of T0
      call self%time%initialize(file_parameters=file_parameters, time_unit=self%physics%T0)
   else
      call self%time%initialize(file_parameters=file_parameters)
   endif
   if (is_pic_model(self%physics%physical_model)) then
      ! beta_I from SELAH (#134 D5): the Runge-Kutta forms only (a splitting has no stability polynomial)
      if (self%ts%is_butcher() .or. self%ts%is_two_register()) then
         call self%plasma_freq%initialize(pic=self%pic, physics=self%physics, numerics=self%numerics, &
                                          beta_i=self%ts%imag_axis_bound())
      else
         call self%plasma_freq%initialize(pic=self%pic, physics=self%physics, numerics=self%numerics, beta_i=0._R8P)
      endif
   endif
   call self%ic%initialize(file_parameters=file_parameters)
   call self%coil%initialize(field=self%adam%field, grid=self%adam%grid, physics=self%physics, file_parameters=file_parameters)
   call self%grms%initialize(file_parameters=file_parameters, output_basename=self%io%output_basename, verbose=verbose_)
   call self%magnetic_field_at_center_domain%initialize(file_parameters=file_parameters, &
                                                        output_basename=self%io%output_basename, verbose=verbose_)
   if (is_adim_model(self%physics%physical_model)) then
      call self%probes%initialize(file_parameters=file_parameters, output_basename=self%io%output_basename, &
                                  grid=self%adam%grid, L0=self%physics%L0)
   else
      call self%probes%initialize(file_parameters=file_parameters, output_basename=self%io%output_basename, &
                                  grid=self%adam%grid)
   endif
   ! the particles advance with the field stages as a SELAH companion of the field stepper (#134 D5): the particle array
   ! q_pic(PIC_VARIABLES, capacity) of the CPU backend here, the FNL backend's q_pic_gpu(capacity, PIC_VARIABLES) in its
   ! own initialization;
   ! the box of each step is the active particles (the PIC integrators refuse a form other than Butcher's)
   call self%pic_st%destroy
   if (is_pic_model(self%physics%physical_model) .and. self%selah_layout == LAYOUT_V_FIRST) then
      if (self%pic%scheme_time == NUM_SCHEME_TIME_PIC_RUNGE_KUTTA .and. self%ts%is_butcher()) then
         if (self%pic%particle_capacity < 1_I4P) &
            call mpih%error_stop(msg=': a PIC model with no particles (the particle problem gives none): use the EM model')
         call self%pic_st%initialize_companion(self%ts%st, lb=[1_I4P, 1_I4P], ub=[PIC_VARIABLES, self%pic%particle_capacity], &
                                               components=.true.)
      endif
   endif
   call check_ngc_number
   call self%allocate_common
   if (self%adam%tree%iu_ref_levels>0) then
      call self%adam%refine_uniform(refinement_levels=self%adam%tree%iu_ref_levels, do_mpi_redistribute=.true., &
                               do_blocks_reorder=.false., q=self%q)
   endif
   if (is_pic_model(self%physics%physical_model)) call self%pic%set_gaussian_support_cells(field=self%adam%field)
   call self%initialize_block_face_data
   call io_initialize
   endassociate
   call initialize_flows
   if (verbose_) call mpih%print_message('prism_common_object%initialize finish')
   contains
      subroutine initialize_flows
      !< The post-step flows follow the forest's field step (lie, the field first): SELAH owns the composition, the forest
      !< takes exactly one field step of the whole dt per step, which the composition must match (#134 D9, as FLUME's).
      integer(I4P) :: m, nfield !< Substep, field substeps.

      call self%flows%initialize(SCHEME_LIE, first=OPERATOR_FIELD)
      nfield = 0_I4P
      do m=1, self%flows%substeps()
         if (self%flows%substep_operator(m) == OPERATOR_FIELD) nfield = nfield + 1_I4P
      enddo
      if (nfield /= 1_I4P .or. self%flows%substep_operator(1) /= OPERATOR_FIELD .or. &
          self%flows%substep_fraction(1) /= 1._R8P) &
         call mpih%error_stop(msg=': the post-step flows need a composition with one field step of the whole dt, first')
      endsubroutine initialize_flows

      subroutine check_ngc_number
      !< Check if the number of ghost cells is consistent with the numerical schemes used, if not an error is echoed and
      !< the simulation is stop.

      if (self%numerics%scheme_space==NUM_SCHEME_SPACE_WENO) then
         if (self%weno%kernel_id > 5_I4P) &
            call mpih%error_stop(msg=': [weno].(scheme)="'//self%weno%scheme//'" is supported in FLUME only')
         if (self%weno%S > self%adam%grid%ngc) &
            call mpih%error_stop(msg=': ghost cells number (ngc) must be >= of weno stencil number (weno%S):'//&
                                      ' ngc='//trim(str(self%adam%grid%ngc))//' weno%S='//trim(str(self%weno%S)))
      endif
      if (self%fdv_half_stencil > self%adam%grid%ngc) &
         call mpih%error_stop(msg=': ghost cells number (ngc) must be >= of FDV half stencil number (fdv_hs):'//&
                                   ' ngc='//trim(str(self%adam%grid%ngc))//' fdv_hs='//trim(str(self%fdv_half_stencil)))
      endsubroutine check_ngc_number

      subroutine load_save_fields
      !< Load `[IO] save_fields`: `all` (default, every field as before) or `em` (D and B only, for production runs; the
      !< `save_residual/curl/divergence_fields` flags still add their arrays). Any other value is fatal.
      character(99) :: buff  !< Option value.
      integer(I4P)  :: c     !< Counter.
      integer(I4P)  :: error !< Error status.

      call ini_get(self%io%file_parameters, 'IO', 'save_fields', buff, default='all')
      call ini_check()
      do c=1, len(buff) ! blank the control characters (a CR of a Windows input)
         if (iachar(buff(c:c)) < 32) buff(c:c) = ' '
      enddo
      select case(trim(adjustl(buff)))
      case('all')
         self%save_em_only = .false.
      case('em')
         self%save_em_only = .true.
      case default
         call mpih%error_stop(msg=': unknown [IO].(save_fields) "'//trim(adjustl(buff))//'"; accepted: all, em')
      endselect
      endsubroutine load_save_fields

      subroutine io_initialize
      !< Initialize IO data.
      character(9),  allocatable :: q_name(:) !< Variables names buffer.
      logical                    :: add_rho   !< Flag to add rho for PIC.
      integer(I4P)               :: v         !< Counter.

      ! every slot follows the physics layout that sized q (issue #61): the CT flags alone do not mean phi/psi slots
      add_rho = is_pic_model(self%physics%physical_model)
      associate(add_phi=>self%physics%var_phi > 0_I4P, &
                add_psi=>self%physics%var_psi > 0_I4P)
                   q_name = ['Dx ','Dy ','Dz ','Bx ','By ','Bz ']
      if (add_phi) q_name = [q_name, 'phi']
      if (add_psi) q_name = [q_name, 'psi']
                   q_name = [q_name, 'Jx ','Jy ','Jz ']
      if (add_rho) q_name = [q_name, 'rho']
      if (size(q_name,dim=1) /= self%physics%nv) &
         call mpih%error_stop(msg=': '//trim(str(size(q_name,dim=1)))//' variable names for nv = '//trim(str(self%physics%nv)))
      do v=1, size(q_name,dim=1)
         self%q_name(v) = trim(q_name(v))
      enddo
      if (allocated(q_name)) deallocate(q_name)

                   q_name = ['res_Dx ','res_Dy ','res_Dz ','res_Bx ','res_By ','res_Bz ']
      if (add_phi) q_name = [q_name, 'res_phi']
      if (add_psi) q_name = [q_name, 'res_psi']
                   q_name = [q_name, 'res_Jx ','res_Jy ','res_Jz ']
      if (add_rho) q_name = [q_name, 'res_rho']
      do v=1, size(q_name,dim=1)
         self%dq_name(v) = trim(q_name(v))
      enddo
      if (allocated(q_name)) deallocate(q_name)

                   q_name = ['div_D ','div_B ','div_J ','totvar','div_05','div_06']
      if (add_phi) q_name = [q_name, 'div_07']
      if (add_psi) q_name = [q_name, 'div_08']
                   q_name = [q_name, 'div_09','div_10','div_11']
      if (add_rho) q_name = [q_name, 'div_12']
      do v=1, size(q_name,dim=1)
         self%div_name(v) = trim(q_name(v))
      enddo
      if (allocated(q_name)) deallocate(q_name)

                   q_name = ['curl_Dx','curl_Dy','curl_Dz','curl_Bx','curl_By','curl_Bz']
      if (add_phi) q_name = [q_name, 'curl_07']
      if (add_psi) q_name = [q_name, 'curl_08']
                   q_name = [q_name, 'curl_Jx','curl_Jy','curl_Jz']
      if (add_rho) q_name = [q_name, 'curl_12']
      do v=1, size(q_name,dim=1)
         self%curl_name(v) = trim(q_name(v))
      enddo
      endassociate
      endsubroutine io_initialize
   endsubroutine initialize

   subroutine initialize_block_face_data(self)
   !< (Re)build the per-block face data on the current grid: the PEC faces of the external fields, the fWLayer ranges and
   !< the PML support with its RK storage. All are indexed by local block, so they must follow every change of the block
   !< set: the uniform refinement in initialize, each init-time amr_update, a restart (issue #95, P5.1). Every initializer
   !< called here resets its object first; the PML auxiliary state restarts from zero, as at any initialization.
   class(prism_common_object), intent(inout) :: self !< The equation.
   integer(I4P)                              :: shapes(5,6) !< Shapes of the host face arrays.
   logical                                   :: active(6)   !< The face has a layer.

   associate(file_parameters=>self%io%file_parameters)
   call self%external_fields%initialize(file_parameters=file_parameters, field=self%adam%field, &
                                        grid=self%adam%grid, physics=self%physics)
   call self%fWLayer%initialize(field=self%adam%field, grid=self%adam%grid, &
                  tree=self%adam%tree, file_parameters=file_parameters, physics=self%physics)
   call self%pml%initialize(field=self%adam%field, grid=self%adam%grid, tree=self%adam%tree, &
                            file_parameters=file_parameters, physics=self%physics)
   call self%pml%set_ballistic(domain_emin=self%adam%grid%domain_emin, domain_emax=self%adam%grid%domain_emax, &
                               dxyz=self%adam%field%dxyz(:,1))
   ! the reflecting walls of the particles: a PML face reflects at a plane inside the domain (particle_outflow R6)
   if (is_pic_model(self%physics%physical_model)) &
      call self%pic%bc%set_walls(layer=self%pml%enabled .and. self%pml%layer, width=self%pml%width, &
                                 dxyz=self%adam%field%dxyz(:,1), shape_cells=0.5_R8P*real(self%pic%shape_order()+1, R8P))
   if (is_pic_model(self%physics%physical_model)) then
      if (self%pic%bc%barrier_coulomb) then
         if (is_adim_model(self%physics%physical_model)) &
            call mpih%error_stop(msg=': [PIC].(wall_barrier_model) coulomb needs a dimensional model')
         if (any(self%pic%bc%is_periodic)) &
            call mpih%error_stop(msg=': [PIC].(wall_barrier_model) coulomb: no potential at infinity with periodic faces')
      endif
      if (self%pic%bc%any_plane() .and. self%pic%gather_dual) &
         call mpih%error_stop(msg=': the reflection planes of the PML faces need an even esirkepov_Q<N> or totorica')
   endif
   if (self%pml%particle_ballistic .and. is_pic_model(self%physics%physical_model)) then
      if (trim(self%pic%current_weighting_model) /= CONSERVING_CURRENT_WEIGHTING_MODEL) &
         call mpih%error_stop(msg=': [PML].(particle_ballistic) needs the conserving current')
   endif
   ! the auxiliary fields as SELAH companions of the field stepper, on the host face arrays (the FNL backend rebuilds them
   ! on its device arrays, initialize_pml_fnl)
   call self%pml_st%destroy
   if (self%pml%enabled .and. trim(self%pml%pml_type) /= 'CLASSIC_DIRECT' .and. self%selah_layout == LAYOUT_V_FIRST) then
      shapes = 1_I4P ; active = .false.
      ! faces 1..6: x-, x+, y-, y+, z-, z+ (the PML_FACE_* of prism_pml_object, private there)
      call face(1_I4P, self%pml%q_pml_x_m) ; call face(2_I4P, self%pml%q_pml_x_p)
      call face(3_I4P, self%pml%q_pml_y_m) ; call face(4_I4P, self%pml%q_pml_y_p)
      call face(5_I4P, self%pml%q_pml_z_m) ; call face(6_I4P, self%pml%q_pml_z_p)
      call self%pml_st%initialize(ts=self%ts, shapes=shapes, active=active, exact_decay=self%pml%exact_decay)
   endif
   endassociate
   contains
      subroutine face(f, q)
      !< Shape and activity of face f.
      integer(I4P),           intent(in) :: f            !< Face.
      real(R8P), allocatable, intent(in) :: q(:,:,:,:,:) !< Host face array.

      active(f) = allocated(q)
      if (active(f)) shapes(:,f) = shape(q, kind=I4P)
      endsubroutine face
   endsubroutine initialize_block_face_data

   function static_t0_applies(self) result(applies)
   !< Whether the t0 field of the plasma charge is the static equilibrium of the CFS layers ([PIC] pml_static_t0, default on)
   !< instead of the plain t0 solve, which is not at rest in the layers (their auxiliary fields start from zero). The
   !< equilibrium needs alpha > 0 everywhere in CFS layers, and the solver a uniform grid, one realm, the FD centered
   !< operators and PEC or periodic faces: elsewhere the plain solve stays, and the log says why. Collective call.
   class(prism_common_object), intent(in) :: self    !< The equation.
   logical                                :: applies !< The static start replaces the t0 solve of D.
   character(len=:), allocatable          :: why     !< What rules it out.
   real(R8P)                              :: ds(6)   !< Smallest and minus largest cell sizes of all ranks.
   integer(I4P)                           :: b       !< Counter.

   applies = .false.
   if (.not.is_pic_model(self%physics%physical_model)) return
   if (.not.(self%pml%enabled .and. any(self%pml%layer))) return
   if (.not.(self%pic%bc%static_t0 .and. self%pic%electric_field_elliptic_initialization)) return
   ds = huge(1._R8P)
   do b=1, self%adam%field%blocks_number
      ds(1:3) = min(ds(1:3),  self%adam%field%dxyz(:,b))
      ds(4:6) = min(ds(4:6), -self%adam%field%dxyz(:,b))
   enddo
   call MPI_ALLREDUCE(MPI_IN_PLACE, ds, 6, MPI_REAL8, MPI_MIN, MPI_COMM_WORLD, mpih%error)
   why = ''
   if (trim(self%pml%pml_type) /= 'CFS') then
      why = 'the PML is not CFS'
   elseif (self%pml%alpha_min <= 0._R8P) then
      why = '[PML] alfa_min is zero'
   elseif (self%realms_number > 1_I4P) then
      why = 'more than one realm'
   elseif (any(-ds(4:6) - ds(1:3) > 1.e-9_R8P*ds(1:3))) then
      why = 'the grid is refined'
   elseif (self%numerics%scheme_space /= NUM_SCHEME_SPACE_FD_CENTERED) then
      why = 'the space scheme is not fd_centered'
   elseif (.not.all(self%bc%bc_type == BC_PEC .or. self%bc%bc_type == BC_PERIODIC)) then
      why = 'a face is neither PEC nor periodic'
   elseif (self%pic%elliptic_initialization_closure == ELLIPTIC_CLOSURE_ISOLATED) then
      why = 'elliptic_initialization_closure = isolated'
   endif
   applies = len(why) == 0
   if (mpih%myrank == 0_I4P .and. .not.applies) &
      call mpih%print_message('PIC: no static start of the PML layers ('//why//'), plain t0 solve')
   endfunction static_t0_applies

   subroutine initialize_pic_time_zero(self)
   !< Initialize PIC particles and deposit host-side charge/current sources at t=0.
   implicit none
   class(prism_common_object), intent(inout) :: self       !< The equation.
   real(R8P), allocatable                    :: q_all(:,:) !< Whole injected set, when the capacity is smaller.
   integer(I4P)                              :: n, nbeyond !< Particle counter, particles beyond an absorbing plane.

   if (.not. is_pic_model(self%physics%physical_model)) return

   if (self%pic%particle_capacity < self%pic%particle_number_global) then
      ! the arrays of a rank hold particle_capacity particles (issue #112): the whole set is injected into a temporary,
      ! the same sequence as with the global capacity, and the rank keeps its own ones
      allocate(q_all(size(self%q_pic, dim=1), self%pic%particle_number_global)) ; q_all = 0._R8P
      call self%pic%resize_neighbour_list(n=self%pic%particle_number_global)
      call inject_and_distribute(q=q_all)
      self%q_pic = 0._R8P
      self%q_pic(:,1:self%pic%particle_number) = q_all(:,1:self%pic%particle_number)
      deallocate(q_all)
      call self%pic%resize_neighbour_list(n=self%pic%particle_capacity)
   else
      call inject_and_distribute(q=self%q_pic)
   endif
   ! the wall fates of the particles already near a wall (barrier selector), before the first deposit
   call self%pic%bc%decide_fates(q_pic=self%q_pic, particle_number=self%pic%particle_number)
   ! [PIC] wall_absorb = plane: no particle on or beyond an absorbing plane (in the PML layer) at t0
   if (self%pic%bc%absorb_at_plane) then
      nbeyond = 0_I4P
      do n=1, self%pic%particle_number
         if (self%pic%bc%beyond_absorbing_plane(self%q_pic(:,n))) nbeyond = nbeyond + 1_I4P
      enddo
      call MPI_ALLREDUCE(MPI_IN_PLACE, nbeyond, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, mpih%error)
      if (nbeyond > 0_I4P) call mpih%error_stop(msg=': [PIC] wall_absorb = plane: '//trim(str(nbeyond,.true.))// &
                                                    ' particles on or beyond an absorbing plane (PML layer side) at t0')
   endif

   if (trim(self%pic%current_weighting_model) == CONSERVING_CURRENT_WEIGHTING_MODEL) then
      ! The CPU backend deposits the conserving current from a centered virtual trajectory.
      self%q(self%physics%var_Jx:self%physics%var_Jz,:,:,:,:) = 0._R8P
   else
      call self%pic%current_weighting(field=self%adam%field, grid=self%adam%grid, q=self%q, q_pic=self%q_pic, nv=self%nv)
      call self%fold_deposited_ghosts(q=self%q, v_first=self%physics%var_Jx, v_last=self%physics%var_Jz)
   endif
   call self%pic%particle_weighting(field=self%adam%field, grid=self%adam%grid, q=self%q, q_pic=self%q_pic, nv=self%nv)
   call self%fold_deposited_ghosts(q=self%q, v_first=self%nv, v_last=self%nv)
   ! plasma on coil cells is registered by compute_coils_current_time_zero, once initialize_coils has built J_vec
   contains
      subroutine inject_and_distribute(q)
      !< Inject the whole set (rank 0's sequence on every rank), scale it, write the injection tables and keep the
      !< particles owned by this rank in q(:,1:particle_number).
      real(R8P), intent(inout), contiguous :: q(1:,1:) !< Particles, the whole set on entry.
      integer(I4P)                         :: p        !< Counter.

      call self%particle_injection%set_particle_initial_injection(field=self%adam%field, grid=self%adam%grid, &
                                                                  pic=self%pic, q_pic=q)
      ! the random sequence may differ between processes (gfortran seeds each one differently): the set of rank 0 is the set
      if (mpih%procs_number > 1_I4P) &
         call MPI_BCAST(q, size(q), MPI_REAL8, 0, MPI_COMM_WORLD, mpih%error)
      ! the identifier: the index in the injected set (every rank holds the whole set here), unique over the ranks
      do p=1, self%pic%particle_number
         q(PIC_VAR_ID,p) = real(p, R8P)
      enddo
      if (is_adim_model(self%physics%physical_model)) then
         ! Positions are already in grid units; thermal velocities, charges and masses come from SI input.
         q(4:6,:) = q(4:6,:)/C0
         q(7,:) = q(7,:)/self%physics%Q0
         q(8,:) = q(8,:)/self%physics%M0
      endif
      if (mpih%myrank == 0_I4P) then
         ! the whole injected set (every rank holds it until the distribution below)
         call write_initial_injection_tab(filename='particle_injection.dat', q_pic=q, np=self%pic%particle_number)
         call write_initial_injection_tab(filename='neighbour_list.dat', q_pic=real(self%pic%neighbour_list, R8P), &
                                          np=self%pic%particle_number)
      endif
      call self%adam%field%check_reduce_ghost_maps(grid=self%adam%grid, maps=self%adam%maps)
      call self%pic%distribute_particles(field=self%adam%field, grid=self%adam%grid, q_pic=q)
      endsubroutine inject_and_distribute
   endsubroutine initialize_pic_time_zero

   subroutine fold_deposited_ghosts(self, q, v_first, v_last)
   !< Fold the PIC deposits that spilled into ghost cells back onto the cells they mirror, on this rank and across ranks,
   !< then refill the ghosts: the result equals a single-block deposit of the same particles. With one rank this is
   !< reduce_ghost_local alone. Collective.
   class(prism_common_object), intent(inout) :: self    !< The equation.
   real(R8P),                  intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Field variables.
   integer(I4P),               intent(in)    :: v_first !< First variable to fold.
   integer(I4P),               intent(in)    :: v_last  !< Last variable to fold.

   call self%adam%field%reduce_ghost_local(grid=self%adam%grid, maps=self%adam%maps, q=q, v_first=v_first, v_last=v_last)
   if (mpih%procs_number > 1_I4P) then
      call self%adam%field%reduce_ghost_mpi(grid=self%adam%grid, maps=self%adam%maps, q=q, v_first=v_first, v_last=v_last)
      call self%adam%field%update_ghost_local(grid=self%adam%grid, maps=self%adam%maps, q=q)
      call self%adam%field%update_ghost_mpi(grid=self%adam%grid, maps=self%adam%maps, q=q)
   endif
   endsubroutine fold_deposited_ghosts

   subroutine register_pic_deposition_on_coils(self, q, stage, check_current, check_charge, context)
   !< Right after a PIC deposit into q: plasma current or charge on the coil support is no longer an error. The current is
   !< kept (committed or stage slot) and summed with the coil current by every later coil stamp of that state; the first
   !< occurrence is warned and repeated at the end of the run (report_plasma_on_coils). Collective (with coils): the
   !< overlap is reduced over the ranks and, when found, the ghosts of q are refreshed before the support (ghost cells
   !< included) is kept, so a ghost copy of a support cell carries its plasma current too. Without overlap q is untouched.
   class(prism_common_object), intent(inout)        :: self          !< The equation.
   real(R8P),                  intent(inout)        :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Deposited field.
   logical,                    intent(in)           :: stage         !< q is a stage state (else the committed one).
   logical,                    intent(in), optional :: check_current !< The J rows hold a fresh deposit.
   logical,                    intent(in), optional :: check_charge  !< The charge row holds a fresh deposit.
   character(*),               intent(in), optional :: context       !< Call-site label.
   logical                                          :: do_current    !< Check current overlap.
   logical                                          :: do_charge     !< Check charge overlap.
   logical                                          :: overlap(2)    !< Plasma current, charge on the support.
   character(len=:), allocatable                    :: context_      !< Context label, local copy.
   integer(I4P)                                     :: ierr          !< MPI error.

   if (self%coil%total_coils_number <= 0_I4P) return
   do_current = .false. ; if (present(check_current)) do_current = check_current
   do_charge  = .false. ; if (present(check_charge )) do_charge  = check_charge
   if ((.not. do_current) .and. (.not. do_charge)) return
   context_ = 'PIC deposition' ; if (present(context)) context_ = trim(context)
   call self%coil%detect_plasma(q=q, var_jx=self%physics%var_Jx, var_jy=self%physics%var_Jy, var_jz=self%physics%var_Jz, &
                                check_current=do_current, check_charge=do_charge, blocks_number=self%blocks_number,       &
                                overlap_current=overlap(1), overlap_charge=overlap(2))
   call MPI_ALLREDUCE(MPI_IN_PLACE, overlap, 2, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, ierr)
   if (do_current) then
      if (overlap(1)) then
         call self%adam%field%update_ghost_local(grid=self%adam%grid, maps=self%adam%maps, q=q)
         call self%adam%field%update_ghost_mpi(grid=self%adam%grid, maps=self%adam%maps, q=q)
      endif
      call self%coil%capture_plasma(q=q, slot=merge(COIL_SLOT_STAGE, COIL_SLOT_COMMITTED, stage),                     &
                                    var_jx=self%physics%var_Jx, var_jy=self%physics%var_Jy, var_jz=self%physics%var_Jz, &
                                    active=overlap(1))
   endif
   if (any(overlap)) call self%coil%record_overlap(it=self%time%it, context=context_)
   endsubroutine register_pic_deposition_on_coils

   subroutine report_plasma_on_coils(self)
   !< End of the run: repeat the warning of plasma deposited on coil cells, with the first iteration (and its call site)
   !< and the last one over all the ranks. Collective.
   class(prism_common_object), intent(in) :: self       !< The equation.
   integer(I4P)                           :: first(2)   !< First iteration and rank owning it.
   integer(I4P)                           :: last       !< Last iteration.
   integer(I4P)                           :: ierr       !< MPI error.

   if (self%coil%total_coils_number <= 0_I4P) return
   first(1) = huge(1_I4P) ; if (self%coil%overlap_first_it >= 0_I4P) first(1) = self%coil%overlap_first_it
   first(2) = mpih%myrank
   last = self%coil%overlap_last_it
   call MPI_ALLREDUCE(MPI_IN_PLACE, first, 1, MPI_2INTEGER, MPI_MINLOC, MPI_COMM_WORLD, ierr)
   call MPI_ALLREDUCE(MPI_IN_PLACE, last, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, ierr)
   if (first(1) == huge(1_I4P)) return
   if (mpih%myrank == first(2)) &
      call mpih%print_message('warning: '//trim(self%coil%overlap_first_context)//' deposited plasma on coil cells at '// &
                              'iteration '//trim(str(first(1), .true.))//' (first; last at iteration '//               &
                              trim(str(last, .true.))//'): plasma and coil currents were summed there')
   endsubroutine report_plasma_on_coils

   subroutine weight_pic_fields_time_zero(self)
   !< Interpolate initialized fields at particle positions at t=0.
   class(prism_common_object), intent(inout) :: self !< The equation.
   real(R8P), allocatable :: q_view(:,:,:,:,:)

   if (.not. is_pic_model(self%physics%physical_model)) return
   if (self%external_fields%ef_type /= EF_TYPE_NONE .or. self%coil%external_coils_number > 0_I4P) then
      allocate(q_view, mold=self%q)
      q_view = self%q
      if (self%external_fields%ef_type /= EF_TYPE_NONE) &
         call self%external_fields%add_external_fields(field=self%adam%field, grid=self%adam%grid, &
                                                       time=0._R8P, dt=0._R8P, q=q_view)
      call self%add_external_coil_field(q=q_view)
      call self%pic%field_weighting(field=self%adam%field, grid=self%adam%grid, q=q_view, q_pic=self%q_pic, &
                                    pic_fields=self%pic_fields, nv=self%nv)
   else
      call self%pic%field_weighting(field=self%adam%field, grid=self%adam%grid, q=self%q, q_pic=self%q_pic, &
                                    pic_fields=self%pic_fields, nv=self%nv)
   endif
   if (self%pic%problem_type == SINGLE_PARTICLE_TYPE_PROBLEM) call self%save_pic_self_force_diagnostic_time_zero()
   endsubroutine weight_pic_fields_time_zero

   subroutine save_pic_self_force_diagnostic_time_zero(self)
   !< Temporary diagnostic for single-particle PIC self-force analysis.
   class(prism_common_object), intent(in) :: self
   character(len=*), parameter            :: filename = 'pic_self_force_diag_t0.dat'
   integer(I4P)                           :: iu, ios
   integer(I4P)                           :: b, i, j, k, n
   integer(I4P)                           :: rho_ivar
   integer(I4P)                           :: b_p, i_p, j_p, k_p
   integer(I4P)                           :: i_o, j_o, k_o
   integer(I4P)                           :: max_d_pair_i, max_d_pair_j, max_d_pair_k
   integer(I4P)                           :: max_d_pair_io, max_d_pair_jo, max_d_pair_ko
   integer(I4P)                           :: max_wd_pair_i, max_wd_pair_j, max_wd_pair_k
   integer(I4P)                           :: max_wd_pair_io, max_wd_pair_jo, max_wd_pair_ko
   integer(I4P)                           :: max_b_pair_i, max_b_pair_j, max_b_pair_k
   integer(I4P)                           :: max_b_pair_io, max_b_pair_jo, max_b_pair_ko
   integer(I4P)                           :: max_wb_pair_i, max_wb_pair_j, max_wb_pair_k
   integer(I4P)                           :: max_wb_pair_io, max_wb_pair_jo, max_wb_pair_ko
   integer(I4P)                           :: max_weight_pair_i, max_weight_pair_j, max_weight_pair_k
   integer(I4P)                           :: max_weight_pair_io, max_weight_pair_jo, max_weight_pair_ko
   integer(I4P)                           :: i_min, i_max, j_min, j_max, k_min, k_max
   integer(I4P)                           :: ni_sigma, nj_sigma, nk_sigma
   real(R8P)                              :: dx, dy, dz
   real(R8P)                              :: sigma_x, sigma_y, sigma_z
   real(R8P)                              :: rx, ry, rz, wx, wy, wz
   real(R8P)                              :: rx_o, ry_o, rz_o, wx_o, wy_o, wz_o
   real(R8P)                              :: weight, weight_o, weight_sum
   real(R8P)                              :: d_weighted(3), b_weighted(3)
   real(R8P)                              :: d_pair_sum(3), d_weighted_pair_sum(3)
   real(R8P)                              :: b_pair_sum(3), b_weighted_pair_sum(3)
   real(R8P)                              :: max_d_pair_sum, max_weighted_d_pair_sum
   real(R8P)                              :: max_b_pair_sum, max_weighted_b_pair_sum
   real(R8P)                              :: max_weight_pair_diff
   real(R8P)                              :: cutoff_limit, sx, sy, sz

   if (.not. is_pic_model(self%physics%physical_model)) return
   if (self%pic%problem_type /= SINGLE_PARTICLE_TYPE_PROBLEM) return
   if (self%pic%particle_number < 1_I4P) return

   open(newunit=iu, file=filename, status='replace', action='write', form='formatted', iostat=ios)
   if (ios /= 0_I4P) then
      write(*,'(a,i0)') 'save_pic_self_force_diagnostic_time_zero: errore open(), iostat=', ios
      error stop
   endif

   rho_ivar = int(size(self%q, dim=1), I4P)

   write(iu,'(a)') '# Temporary PIC self-force diagnostic at t=0'
   write(iu,'(a,3(1x,es24.16))') '# particle_position', self%q_pic(1,1), self%q_pic(2,1), self%q_pic(3,1)
   write(iu,'(a,3(1x,es24.16))') '# gathered_D', self%pic_fields(1,1), self%pic_fields(2,1), self%pic_fields(3,1)
   write(iu,'(a,3(1x,es24.16))') '# gathered_B', self%pic_fields(4,1), self%pic_fields(5,1), self%pic_fields(6,1)
   write(iu,'(a,1x,es24.16,1x,es24.16)') '# gaussian_sigma_cutoff', self%pic%sigma, self%pic%cutoff_sigma
   write(iu,'(a,1x,i0,1x,l1)') '# gaussian_support_cells_filter', &
                              self%pic%gaussian_support_cells, self%pic%filter_deposition
   write(iu,'(a)') '#'
   write(iu,'(a)') '# nonzero rho cells'
   write(iu,'(a)') '# b i j k x_cell y_cell z_cell rho D_x D_y D_z B_x B_y B_z'

   do b=1, self%blocks_number
      do k=lbound(self%q, dim=4), ubound(self%q, dim=4)
         do j=lbound(self%q, dim=3), ubound(self%q, dim=3)
            do i=lbound(self%q, dim=2), ubound(self%q, dim=2)
               if (self%q(rho_ivar,i,j,k,b) /= 0._R8P) then
                  write(iu,'(4(i0,1x),10(es24.16,1x))') b, i, j, k,                   &
                     self%adam%field%x_cell(i,b), self%adam%field%y_cell(j,b),        &
                     self%adam%field%z_cell(k,b), self%q(rho_ivar,i,j,k,b),           &
                     self%q(VAR_DX,i,j,k,b), self%q(VAR_DY,i,j,k,b), self%q(VAR_DZ,i,j,k,b), &
                     self%q(VAR_BX,i,j,k,b), self%q(VAR_BY,i,j,k,b), self%q(VAR_BZ,i,j,k,b)
               endif
            enddo
         enddo
      enddo
   enddo

   write(iu,'(a)') '#'
   write(iu,'(a)') '# gaussian field-gather support cells for particle 1'
   if (trim(self%pic%field_weighting_model) /= 'Gaussian') then
      write(iu,'(a)') '# field weighting is not Gaussian; support-cell diagnostic skipped'
      close(iu)
      return
   endif

   n = 1_I4P
   b_p = self%pic%neighbour_list(1,n)
   i_p = self%pic%neighbour_list(2,n)
   j_p = self%pic%neighbour_list(3,n)
   k_p = self%pic%neighbour_list(4,n)
   if (b_p <= 0_I4P) then
      write(iu,'(a)') '# particle has no owning block; support-cell diagnostic skipped'
      close(iu)
      return
   endif

   dx = self%adam%field%dxyz(1,b_p)
   dy = self%adam%field%dxyz(2,b_p)
   dz = self%adam%field%dxyz(3,b_p)
   sigma_x = self%pic%sigma
   sigma_y = self%pic%sigma
   sigma_z = self%pic%sigma
   cutoff_limit = self%pic%cutoff_sigma + 64._R8P*epsilon(self%pic%cutoff_sigma)*max(1._R8P, abs(self%pic%cutoff_sigma))
   sx = dx/sigma_x ; sy = dy/sigma_y ; sz = dz/sigma_z
   ni_sigma = self%pic%gaussian_support_cells
   nj_sigma = self%pic%gaussian_support_cells
   nk_sigma = self%pic%gaussian_support_cells
   if (self%pic%filter_deposition) then
      ni_sigma = ni_sigma + 1_I4P
      nj_sigma = nj_sigma + 1_I4P
      nk_sigma = nk_sigma + 1_I4P
   endif
   i_min = max(i_p-ni_sigma, lbound(self%q, dim=2))
   i_max = min(i_p+ni_sigma, ubound(self%q, dim=2))
   j_min = max(j_p-nj_sigma, lbound(self%q, dim=3))
   j_max = min(j_p+nj_sigma, ubound(self%q, dim=3))
   k_min = max(k_p-nk_sigma, lbound(self%q, dim=4))
   k_max = min(k_p+nk_sigma, ubound(self%q, dim=4))

   weight_sum = 0._R8P
   do k=k_min, k_max
      rz = (self%q_pic(3,n)-self%adam%field%z_cell(k,b_p))/sigma_z
      wz = effective_gaussian_weight(r=rz, shift=sz, cutoff_limit=cutoff_limit, &
                                      filter=self%pic%filter_deposition)
      if (wz <= 0._R8P) cycle
      do j=j_min, j_max
         ry = (self%q_pic(2,n)-self%adam%field%y_cell(j,b_p))/sigma_y
         wy = effective_gaussian_weight(r=ry, shift=sy, cutoff_limit=cutoff_limit, &
                                         filter=self%pic%filter_deposition)
         if (wy <= 0._R8P) cycle
         do i=i_min, i_max
            rx = (self%q_pic(1,n)-self%adam%field%x_cell(i,b_p))/sigma_x
            wx = effective_gaussian_weight(r=rx, shift=sx, cutoff_limit=cutoff_limit, &
                                            filter=self%pic%filter_deposition)
            if (wx <= 0._R8P) cycle
            weight_sum = weight_sum + wx*wy*wz
         enddo
      enddo
   enddo

   max_d_pair_sum = 0._R8P
   max_weighted_d_pair_sum = 0._R8P
   max_b_pair_sum = 0._R8P
   max_weighted_b_pair_sum = 0._R8P
   max_weight_pair_diff = 0._R8P
   max_d_pair_i = 0_I4P ; max_d_pair_j = 0_I4P ; max_d_pair_k = 0_I4P
   max_d_pair_io = 0_I4P ; max_d_pair_jo = 0_I4P ; max_d_pair_ko = 0_I4P
   max_wd_pair_i = 0_I4P ; max_wd_pair_j = 0_I4P ; max_wd_pair_k = 0_I4P
   max_wd_pair_io = 0_I4P ; max_wd_pair_jo = 0_I4P ; max_wd_pair_ko = 0_I4P
   max_b_pair_i = 0_I4P ; max_b_pair_j = 0_I4P ; max_b_pair_k = 0_I4P
   max_b_pair_io = 0_I4P ; max_b_pair_jo = 0_I4P ; max_b_pair_ko = 0_I4P
   max_wb_pair_i = 0_I4P ; max_wb_pair_j = 0_I4P ; max_wb_pair_k = 0_I4P
   max_wb_pair_io = 0_I4P ; max_wb_pair_jo = 0_I4P ; max_wb_pair_ko = 0_I4P
   max_weight_pair_i = 0_I4P ; max_weight_pair_j = 0_I4P ; max_weight_pair_k = 0_I4P
   max_weight_pair_io = 0_I4P ; max_weight_pair_jo = 0_I4P ; max_weight_pair_ko = 0_I4P
   if (weight_sum > tiny(1._R8P)) then
      do k=k_min, k_max
         rz = (self%q_pic(3,n)-self%adam%field%z_cell(k,b_p))/sigma_z
         wz = effective_gaussian_weight(r=rz, shift=sz, cutoff_limit=cutoff_limit, &
                                         filter=self%pic%filter_deposition)
         if (wz <= 0._R8P) cycle
         k_o = 2_I4P*k_p - k
         if (k_o < k_min .or. k_o > k_max) cycle
         rz_o = (self%q_pic(3,n)-self%adam%field%z_cell(k_o,b_p))/sigma_z
         wz_o = effective_gaussian_weight(r=rz_o, shift=sz, cutoff_limit=cutoff_limit, &
                                         filter=self%pic%filter_deposition)
         if (wz_o <= 0._R8P) cycle
         do j=j_min, j_max
            ry = (self%q_pic(2,n)-self%adam%field%y_cell(j,b_p))/sigma_y
            wy = effective_gaussian_weight(r=ry, shift=sy, cutoff_limit=cutoff_limit, &
                                            filter=self%pic%filter_deposition)
            if (wy <= 0._R8P) cycle
            j_o = 2_I4P*j_p - j
            if (j_o < j_min .or. j_o > j_max) cycle
            ry_o = (self%q_pic(2,n)-self%adam%field%y_cell(j_o,b_p))/sigma_y
            wy_o = effective_gaussian_weight(r=ry_o, shift=sy, cutoff_limit=cutoff_limit, &
                                            filter=self%pic%filter_deposition)
            if (wy_o <= 0._R8P) cycle
            do i=i_min, i_max
               rx = (self%q_pic(1,n)-self%adam%field%x_cell(i,b_p))/sigma_x
               wx = effective_gaussian_weight(r=rx, shift=sx, cutoff_limit=cutoff_limit, &
                                               filter=self%pic%filter_deposition)
               if (wx <= 0._R8P) cycle
               i_o = 2_I4P*i_p - i
               if (i_o < i_min .or. i_o > i_max) cycle
               rx_o = (self%q_pic(1,n)-self%adam%field%x_cell(i_o,b_p))/sigma_x
               wx_o = effective_gaussian_weight(r=rx_o, shift=sx, cutoff_limit=cutoff_limit, &
                                               filter=self%pic%filter_deposition)
               if (wx_o <= 0._R8P) cycle

               weight = wx*wy*wz/weight_sum
               weight_o = wx_o*wy_o*wz_o/weight_sum
               d_pair_sum = self%q(VAR_DX:VAR_DZ,i,j,k,b_p) + self%q(VAR_DX:VAR_DZ,i_o,j_o,k_o,b_p)
               d_weighted_pair_sum = weight*self%q(VAR_DX:VAR_DZ,i,j,k,b_p) + &
                                      weight_o*self%q(VAR_DX:VAR_DZ,i_o,j_o,k_o,b_p)
               b_pair_sum = self%q(VAR_BX:VAR_BZ,i,j,k,b_p) + self%q(VAR_BX:VAR_BZ,i_o,j_o,k_o,b_p)
               b_weighted_pair_sum = weight*self%q(VAR_BX:VAR_BZ,i,j,k,b_p) + &
                                      weight_o*self%q(VAR_BX:VAR_BZ,i_o,j_o,k_o,b_p)
               if (maxval(abs(d_pair_sum)) > max_d_pair_sum) then
                  max_d_pair_sum = maxval(abs(d_pair_sum))
                  max_d_pair_i = i ; max_d_pair_j = j ; max_d_pair_k = k
                  max_d_pair_io = i_o ; max_d_pair_jo = j_o ; max_d_pair_ko = k_o
               endif
               if (maxval(abs(d_weighted_pair_sum)) > max_weighted_d_pair_sum) then
                  max_weighted_d_pair_sum = maxval(abs(d_weighted_pair_sum))
                  max_wd_pair_i = i ; max_wd_pair_j = j ; max_wd_pair_k = k
                  max_wd_pair_io = i_o ; max_wd_pair_jo = j_o ; max_wd_pair_ko = k_o
               endif
               if (maxval(abs(b_pair_sum)) > max_b_pair_sum) then
                  max_b_pair_sum = maxval(abs(b_pair_sum))
                  max_b_pair_i = i ; max_b_pair_j = j ; max_b_pair_k = k
                  max_b_pair_io = i_o ; max_b_pair_jo = j_o ; max_b_pair_ko = k_o
               endif
               if (maxval(abs(b_weighted_pair_sum)) > max_weighted_b_pair_sum) then
                  max_weighted_b_pair_sum = maxval(abs(b_weighted_pair_sum))
                  max_wb_pair_i = i ; max_wb_pair_j = j ; max_wb_pair_k = k
                  max_wb_pair_io = i_o ; max_wb_pair_jo = j_o ; max_wb_pair_ko = k_o
               endif
               if (abs(weight-weight_o) > max_weight_pair_diff) then
                  max_weight_pair_diff = abs(weight-weight_o)
                  max_weight_pair_i = i ; max_weight_pair_j = j ; max_weight_pair_k = k
                  max_weight_pair_io = i_o ; max_weight_pair_jo = j_o ; max_weight_pair_ko = k_o
               endif
            enddo
         enddo
      enddo
   endif

   write(iu,'(a,4(1x,i0),1x,es24.16)') '# owner_bijk_weight_sum', b_p, i_p, j_p, k_p, weight_sum
   write(iu,'(a,6(1x,i0),1x,es24.16)') '# max_pairwise_abs_D_sum bijk opp_bijk value', &
      max_d_pair_i, max_d_pair_j, max_d_pair_k, max_d_pair_io, max_d_pair_jo, max_d_pair_ko, max_d_pair_sum
   write(iu,'(a,6(1x,i0),1x,es24.16)') '# max_pairwise_abs_weighted_D_sum bijk opp_bijk value', &
      max_wd_pair_i, max_wd_pair_j, max_wd_pair_k, max_wd_pair_io, max_wd_pair_jo, max_wd_pair_ko, max_weighted_d_pair_sum
   write(iu,'(a,6(1x,i0),1x,es24.16)') '# max_pairwise_abs_B_sum bijk opp_bijk value', &
      max_b_pair_i, max_b_pair_j, max_b_pair_k, max_b_pair_io, max_b_pair_jo, max_b_pair_ko, max_b_pair_sum
   write(iu,'(a,6(1x,i0),1x,es24.16)') '# max_pairwise_abs_weighted_B_sum bijk opp_bijk value', &
      max_wb_pair_i, max_wb_pair_j, max_wb_pair_k, max_wb_pair_io, max_wb_pair_jo, max_wb_pair_ko, max_weighted_b_pair_sum
   write(iu,'(a,6(1x,i0),1x,es24.16)') '# max_pairwise_abs_weight_diff bijk opp_bijk value', &
      max_weight_pair_i, max_weight_pair_j, max_weight_pair_k, max_weight_pair_io, max_weight_pair_jo, max_weight_pair_ko, &
      max_weight_pair_diff
   write(iu,'(a)') '# b i j k x_cell y_cell z_cell rx ry rz weight'
   write(iu,'(a)') '# columns_continued D_x D_y D_z B_x B_y B_z weight_Dx weight_Dy weight_Dz weight_Bx weight_By weight_Bz'

   if (weight_sum > tiny(1._R8P)) then
      do k=k_min, k_max
         rz = (self%q_pic(3,n)-self%adam%field%z_cell(k,b_p))/sigma_z
         wz = effective_gaussian_weight(r=rz, shift=sz, cutoff_limit=cutoff_limit, &
                                         filter=self%pic%filter_deposition)
         if (wz <= 0._R8P) cycle
         do j=j_min, j_max
            ry = (self%q_pic(2,n)-self%adam%field%y_cell(j,b_p))/sigma_y
            wy = effective_gaussian_weight(r=ry, shift=sy, cutoff_limit=cutoff_limit, &
                                            filter=self%pic%filter_deposition)
            if (wy <= 0._R8P) cycle
            do i=i_min, i_max
               rx = (self%q_pic(1,n)-self%adam%field%x_cell(i,b_p))/sigma_x
               wx = effective_gaussian_weight(r=rx, shift=sx, cutoff_limit=cutoff_limit, &
                                               filter=self%pic%filter_deposition)
               if (wx <= 0._R8P) cycle
               weight = wx*wy*wz/weight_sum
               d_weighted = weight * self%q(VAR_DX:VAR_DZ,i,j,k,b_p)
               b_weighted = weight * self%q(VAR_BX:VAR_BZ,i,j,k,b_p)
               write(iu,'(4(i0,1x),19(es24.16,1x))') b_p, i, j, k,              &
                  self%adam%field%x_cell(i,b_p), self%adam%field%y_cell(j,b_p), &
                  self%adam%field%z_cell(k,b_p), rx, ry, rz, weight,            &
                  self%q(VAR_DX,i,j,k,b_p), self%q(VAR_DY,i,j,k,b_p),           &
                  self%q(VAR_DZ,i,j,k,b_p), self%q(VAR_BX,i,j,k,b_p),           &
                  self%q(VAR_BY,i,j,k,b_p), self%q(VAR_BZ,i,j,k,b_p),           &
                  d_weighted(1), d_weighted(2), d_weighted(3),                  &
                  b_weighted(1), b_weighted(2), b_weighted(3)
            enddo
         enddo
      enddo
   endif

   close(iu)
   endsubroutine save_pic_self_force_diagnostic_time_zero

   subroutine initialize_single_particle_output(filename)
   !< Reset the single-particle output file before a fresh run from t = 0 (rank 0 writes it).
   implicit none
   character(len=*), intent(in) :: filename
   integer(I4P)                 :: iu, ios

   if (mpih%myrank /= 0_I4P) return
   open(newunit=iu, file=trim(filename), status='replace', action='write', form='formatted', iostat=ios)
   if (ios /= 0) then
      write(*,'(a,i0)') 'initialize_single_particle_output: errore open(), iostat=', ios
      error stop
   endif
   write(iu,'(a)') '% time x y z vx vy vz charge mass Fx_E Fy_E Fz_E Fx_vxB Fy_vxB Fz_vxB'
   flush(iu)
   close(iu)
   endsubroutine initialize_single_particle_output

   subroutine write_single_particle_output(filename, time, q_pic, pic_fields, particle_number, absorbed)
   !< Append the single-particle trajectory/state sample. The particle lives on one rank (the owner of its block): the
   !< sample is reduced over the ranks and rank 0 writes it. Collective.
   implicit none
   character(len=1), parameter  :: TAB = achar(9)
   character(len=*), intent(in) :: filename
   real(R8P),        intent(in) :: q_pic(1:,1:)
   real(R8P),        intent(in) :: pic_fields(1:,1:)
   real(R8P),        intent(in) :: time
   integer(I4P),     intent(in) :: particle_number !< Particles owned by this rank.
   integer(I4P), optional, intent(in) :: absorbed  !< Particles absorbed by the faces (absorbing PEC closure).
   integer(I4P)                 :: iu, ios, j
   real(R8P)                    :: force_E(3)
   real(R8P)                    :: force_vxB(3)
   real(R8P)                    :: sample(16), sample_all(16) !< q_pic(1:8,1), pic_fields(:,1), owner count, absorbed.

   sample = 0._R8P
   if (particle_number > 0_I4P) sample(1:15) = [q_pic(1:8,1), pic_fields(1:6,1), 1._R8P]
   ! the absorbed count is rank-local (the rank that removed the particle): summed over the ranks with the sample
   if (present(absorbed)) sample(16) = real(absorbed, R8P)
   call MPI_ALLREDUCE(sample, sample_all, 16, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   ! zero owners after the particle was absorbed by a face on any rank: no more samples
   if (nint(sample_all(15)) == 0 .and. nint(sample_all(16)) > 0) return
   if (nint(sample_all(15)) /= 1) call mpih%error_stop(msg=': single particle owned by '// &
                                                           trim(str(nint(sample_all(15)),.true.))//' ranks')
   if (mpih%myrank /= 0_I4P) return
   associate(qp=>sample_all(1:8), pf=>sample_all(9:14))
   force_E(1) = qp(7) * pf(1)
   force_E(2) = qp(7) * pf(2)
   force_E(3) = qp(7) * pf(3)
   force_vxB(1) = qp(7) * (qp(5) * pf(6) - qp(6) * pf(5))
   force_vxB(2) = qp(7) * (qp(6) * pf(4) - qp(4) * pf(6))
   force_vxB(3) = qp(7) * (qp(4) * pf(5) - qp(5) * pf(4))
   open(newunit=iu, file=trim(filename), status='unknown', action='write', &
        form='formatted', position='append', iostat=ios)
   if (ios /= 0) then
      write(*,'(a,i0)') 'write_current_tab: errore open(), iostat=', ios
      error stop
   endif
   write(iu,'(ES24.16,14(a,ES24.16))') time, (TAB, qp(j), j=1,8), & ! the 8 columns of the header
                                        (TAB, force_E(j), j=1,3), (TAB, force_vxB(j), j=1,3)
   flush(iu)
   close(iu)
   endassociate
   endsubroutine write_single_particle_output

   ! IO methods
   subroutine load_restart_files(self, t, time)
   !< Save restart files.
   class(prism_common_object), intent(inout) :: self !< The equation.
   integer(I4P),               intent(out)   :: t    !< Time iteration.
   real(R8P),                  intent(out)   :: time !< Time.

   call self%adam%load_restart_files(basename=self%io%restart_basename, t=t, time=time, q=self%q)
   call load_pic_restart_files(self=self)
   call self%adam%make_comm_local_maps_ghost_bc
   ! the restart replaces the blocks: rebuild the per-block face data on them (issue #95, P5.1)
   call self%initialize_block_face_data
   ! the PML auxiliary state on the rebuilt faces (issue #129, R3)
   call load_pml_restart_files(self=self)
   ! the particle-cell map of the restored positions on the restored blocks (issue #129, R1/R2): the step builds it, the
   ! restart did not, and the plasma frequencies of the first step read it (the FNL backend copies it to the device)
   if (is_pic_model(self%physics%physical_model)) &
      call self%pic%particle_cartesian_grid_index(field=self%adam%field, grid=self%adam%grid, q_pic=self%q_pic)
   endsubroutine load_restart_files

   subroutine load_pic_restart_files(self)
   !< Load PIC restart data stored outside the ADAM field restart.
   class(prism_common_object), intent(inout) :: self                  !< The equation.
   character(:), allocatable                 :: filename              !< PIC restart file name.
   integer(I4P)                              :: file_unit             !< Restart file unit.
   integer(I4P)                              :: particle_variables    !< Stored PIC state width.
   integer(I4P)                              :: particle_number       !< Stored particle count.
   integer(I4P)                              :: total_number          !< Stored particle count, all ranks.
   integer(I4P)                              :: history_slots         !< Stored leapfrog history depth (0: none).
   integer(I4P)                              :: ios                   !< I/O status.
   real(R8P)                                 :: maxima(3)             !< Particle plasma-frequency maxima (wce, wci, transit).
   logical                                   :: file_exist            !< File-existence flag.

   if (.not. is_pic_model(self%physics%physical_model)) return

   filename = trim(adjustl(self%io%restart_basename))//'-proc'//trim(strz(mpih%myrank,6))//'.pbd'
   inquire(file=filename, exist=file_exist)
   if (.not. file_exist) then
      call mpih%error_stop(msg=': PIC restart file "'//filename//'" does not exist')
   endif

   open(newunit=file_unit, file=filename, form='UNFORMATTED', access='STREAM')
   read(unit=file_unit) particle_variables, particle_number, history_slots

   if (particle_variables /= size(self%q_pic, dim=1)) then
      call mpih%error_stop(msg=': PIC restart variable count "'//trim(str(particle_variables))// &
                               '" differs from allocated q_pic width "'//trim(str(size(self%q_pic, dim=1)))//'"')
   endif
   ! the stored count is the one owned by this rank (the arrays keep the global capacity)
   if (particle_number < 0_I4P .or. particle_number > size(self%q_pic, dim=2)) then
      call mpih%error_stop(msg=': PIC restart particle count "'//trim(str(particle_number))// &
                               '" exceeds the particle arrays capacity "'//trim(str(size(self%q_pic, dim=2)))//'"')
   endif
   call MPI_ALLREDUCE(particle_number, total_number, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   ! absorbing PEC faces remove particles: the stored count may be lower than the injected one, never higher
   if (total_number /= self%pic%particle_number_global .and. &
       .not.(self%pic%bc%any_absorbing() .and. total_number < self%pic%particle_number_global)) then
      call mpih%error_stop(msg=': PIC restart particle count "'//trim(str(total_number))// &
                               '" differs from configured particle count "'//trim(str(self%pic%particle_number_global))//'"')
   endif
   self%pic%particle_number = particle_number

   read(unit=file_unit) self%q_pic

   ! the file keeps the history depth of the PIC leapfrog it once stored: removed from ADAM (szaghi/SELAH#4)
   if (history_slots > 0_I4P) &
      call mpih%error_stop(msg=': PIC restart "'//filename//'" holds a PIC leapfrog history: PIC leapfrog is not '// &
                               'available in ADAM (moved to SELAH, szaghi/SELAH#4)')

   ! the particle terms of the plasma frequencies of the last step, global (issue #129, R2/R7): with the cell term of the
   ! restored particle-cell map they limit the first step as in the uninterrupted run. A file written before them ends
   ! here: the first step is then limited by omega_p only, without the cyclotron and transit frequencies
   read(unit=file_unit, iostat=ios) maxima
   if (ios /= 0) then
      maxima = 0._R8P
      call mpih%print_message('warning: PIC restart "'//filename//'" has no plasma-frequency maxima (written before '// &
                              'issue #129): the first step after the restart is limited by omega_p only, without the '// &
                              'cyclotron and transit frequencies of the particles')
   endif
   call self%plasma_freq%set_particle_maxima(wce=maxima(1), wci=maxima(2), transit=maxima(3))

   close(file_unit)
   endsubroutine load_pic_restart_files

   subroutine save_divergence_history(self, is_to_open, is_to_close, div_D, div_B, div_J, &
                                      current_solver_residual)
   !< Save divergence history.
   implicit none
   class(prism_common_object), intent(inout)        :: self        !< The equation.
   logical,                    intent(in), optional :: is_to_open  !< Flag to open  file before first saving.
   logical,                    intent(in), optional :: is_to_close !< Flag to close file after last saving.
   real(R8P),                  intent(in)           :: div_D       !< Maximum of divergence of D field.
   real(R8P),                  intent(in)           :: div_B       !< Maximum of divergence of B
   real(R8P),                  intent(in)           :: div_J       !< Maximum of divergence of J field.
   real(R8P), optional, intent(in) :: current_solver_residual !< Maximum current linear-solve residual.
   character(len=:), allocatable                    :: div_D_name  !< Header label for the first divergence monitor.

   div_D_name = 'D_divergence'
   if (is_pic_model(self%physics%physical_model)) div_D_name = 'D_divergence_minus_rho'
   call self%io%save_divergence_history(it=self%time%it,time=self%time%time,blocks_number=self%blocks_number, &
                                        div_D=div_D,div_B=div_B,div_J=div_J,div_D_name=div_D_name,           &
                                        is_to_open=is_to_open,is_to_close=is_to_close, &
                                        current_solver_residual=current_solver_residual)
   ! Seam div(B) guard-rail (issue #29 — accept-truncation resolution). The 2:1 AMR seam
   ! injects an O(h^p) div(B) source, refinement-convergent but UNBOUNDED in t at fixed h;
   ! no local collocated-FD fix exists (E1/E2/E3/E/A all ruled out with evidence — see the
   ! PRISM seam-div(B) gotcha in CLAUDE.md). This monitor turns the otherwise-SILENT growth
   ! into a visible signal. Active only when: enabled (tol>0) AND a 2:1 AMR seam is present
   ! (amr_seam_quadrant allocated by the intra-realm AMR registration pass). Mitigation to
   ! extend runs: enable divergence_correction=hyperbolic + tune [physics].alpha (delays, not
   ! cures). Route 2 (CT/staggered B at the seam) is parked (activates only if a workload
   ! needs it beyond this monitor's tolerance).
   if (self%io_prism%seam_divB_tol > 0.0_R8P .and. allocated(self%adam%maps%amr_seam_quadrant)) then
      if (div_B > self%io_prism%seam_divB_tol) then
         if (self%io_prism%seam_divB_error) then
            call mpih%error_stop(msg=mpih%myrankstr//'prism: seam div(B) '//trim(str(div_B))//              &
                                     ' exceeds [IO].seam_divB_tol '//trim(str(self%io_prism%seam_divB_tol))//     &
                                     ' at it '//trim(str(self%time%it))//' — 2:1 AMR seam O(h^p) source '// &
                                     '(issue #29, no local FD fix; refine h, shorten the run, or enable '// &
                                     'hyperbolic+alpha cleaning to delay it).')
         else
            call mpih%print_message(mpih%myrankstr//'WARNING: seam div(B) '//trim(str(div_B))//             &
                                    ' exceeds [IO].seam_divB_tol '//trim(str(self%io_prism%seam_divB_tol))//      &
                                    ' at it '//trim(str(self%time%it))//' — 2:1 AMR seam O(h^p) source, '// &
                                    'unbounded in t at fixed h (issue #29). Refine h, shorten the run, or ' &
                                    //'enable hyperbolic+alpha cleaning to delay it.')
         endif
      endif
   endif
   !endassociate
   endsubroutine save_divergence_history

   subroutine save_grms_history(self, is_to_open, is_to_close)
   !< Save Grms history.
   class(prism_common_object), intent(inout)        :: self        !< The equation.
   logical,                    intent(in), optional :: is_to_open  !< Flag to open  file before first saving.
   logical,                    intent(in), optional :: is_to_close !< Flag to close file after last saving.

   if (self%grms%do_save_history .and. self%time%is_to_save(cadence=self%grms%history_save)) then
      call self%grms%save_history(it=self%time%it, time=self%time%time, blocks_number=self%blocks_number, &
                                  is_to_open=is_to_open, is_to_close=is_to_close)
   endif
   endsubroutine save_grms_history

   subroutine save_magnetic_field_at_center_domain_history(self, is_to_open, is_to_close)
   !< Save domain-center magnetic-field history.
   class(prism_common_object), intent(inout)        :: self        !< The equation.
   logical,                    intent(in), optional :: is_to_open  !< Flag to open  file before first saving.
   logical,                    intent(in), optional :: is_to_close !< Flag to close file after last saving.

   if (self%magnetic_field_at_center_domain%do_save_history .and. &
       self%time%is_to_save(cadence=self%magnetic_field_at_center_domain%history_save)) then
      call self%magnetic_field_at_center_domain%save_history(it=self%time%it, time=self%time%time, &
                                                             blocks_number=self%blocks_number, &
                                                             is_to_open=is_to_open, is_to_close=is_to_close)
   endif
   endsubroutine save_magnetic_field_at_center_domain_history

   subroutine save_probes_history(self, is_to_open)
   !< Save the field probes history on its cadence (`[probes] save_every` and the last step); collective.
   !<
   !< With `is_to_open` the stencils are built on the current grid, synced with the backend and the files opened.
   !< The probes sample `q` as stored: the external fields, if any, are not added.
   class(prism_common_object), intent(inout)        :: self        !< The equation.
   logical,                    intent(in), optional :: is_to_open  !< Flag to open the files before the first saving.

   if (self%probes%probes_number == 0_I4P) return
   if (present(is_to_open)) then
      if (is_to_open) then
         call self%probes%build_stencils(grid=self%adam%grid, field=self%adam%field, ni=self%ni, nj=self%nj, &
                                         nk=self%nk, blocks_number=self%blocks_number)
         call self%sync_probes
         call self%probes%open_files(q_name=self%q_name, restarted_at=self%restarted_at)
      endif
   endif
   if (.not.self%time%is_to_save(cadence=self%probes%save_every)) return
   call self%sample_probes
   call self%probes%save_history(it=self%time%it, time=self%time%time)
   endsubroutine save_probes_history

   subroutine sample_probes(self)
   !< Sample the fields at the probes: local sums of the host `q` (CPU); a device backend overrides it.
   class(prism_common_object), intent(inout) :: self !< The equation.

   call self%probes%sample_host(ngc=self%ngc, q=self%q)
   endsubroutine sample_probes

   subroutine sync_probes(self)
   !< Sync the probe stencils with the backend after they are built: nothing on the host; a device backend overrides it.
   class(prism_common_object), intent(inout) :: self !< The equation.
   endsubroutine sync_probes

   subroutine save_energy_error(self, is_to_open, is_to_close)
   !< Save energy error history.
   class(prism_common_object), intent(inout)        :: self        !< The equation.
   logical,                    intent(in), optional :: is_to_open  !< Flag to open  file before first saving.
   logical,                    intent(in), optional :: is_to_close !< Flag to close file after last saving.

   if (self%time%is_to_save(cadence=self%io%energy_error_save)) then
      call self%io%save_energy_error(it=self%time%it,time=self%time%time,blocks_number=self%blocks_number,                  &
                                     energy_D=self%energy_D,energy_B=self%energy_B,                                         &
                                     rms_energy_error_D=self%rms_energy_error_D,rms_energy_error_B=self%rms_energy_error_B, &
                                     is_to_open=is_to_open,is_to_close=is_to_close)
   endif
   endsubroutine save_energy_error

   subroutine save_energy_history(self, is_to_open, is_to_close)
   !< Save energy history.
   class(prism_common_object), intent(inout)        :: self        !< The equation.
   logical,                    intent(in), optional :: is_to_open  !< Flag to open  file before first saving.
   logical,                    intent(in), optional :: is_to_close !< Flag to close file after last saving.

   if (self%time%is_to_save(cadence=self%io%energy_history_save)) then
      call self%io%save_energy_history(it=self%time%it,time=self%time%time,blocks_number=self%blocks_number, &
                                       energy_D=self%energy_D,energy_B=self%energy_B,                        &
                                       coil_power=self%coil_power,Poynting_flux=self%Poynting_flux,          &
                                       is_to_open=is_to_open,is_to_close=is_to_close)
   endif
   endsubroutine save_energy_history

   subroutine save_coils_current_diagnostics(self)
   !< Save instantaneous coil-current diagnostics.
   class(prism_common_object), intent(inout) :: self          !< The equation.
   character(len=128)                        :: fname         !< Diagnostic file name.
   real(R8P)                                 :: current       !< Instantaneous current density coefficient.
   real(R8P)                                 :: phi_rad       !< Phase in radians.
   real(R8P)                                 :: omega         !< Angular frequency.
   real(R8P)                                 :: theta         !< Current phase.
   real(R8P)                                 :: f_abs         !< Absolute frequency.
   real(R8P)                                 :: s, g          !< Smooth-start variables.
   integer(I4P)                              :: n             !< Coil counter.
   integer(I4P)                              :: w_ac          !< AC/DC selector.
   real(R8P), parameter                      :: f_tol = 1.0e-30_R8P !< Frequency tolerance.

   if (self%coil%total_coils_number <= 0_I4P) return

   if (self%coil%td > 0.0_R8P) then
      s = self%time%time / self%coil%td
   else
      s = 1.0_R8P
   endif
   s = max(0.0_R8P, min(1.0_R8P, s))
   g = 10.0_R8P*s**3 - 15.0_R8P*s**4 + 6.0_R8P*s**5

   do n = 1_I4P, self%coil%total_coils_number
      phi_rad = self%coil%phase(n) * PI / 180.0_R8P
      omega = 2.0_R8P * PI * self%coil%f(n)
      f_abs = abs(self%coil%f(n))
      w_ac = nint((sign(1.0_R8P, f_abs - f_tol) + 1.0_R8P) * 0.5_R8P)
      theta = w_ac * omega * (self%time%time - self%coil%td) + phi_rad
      current = self%coil%coil_amplitude(n) * g * cos(theta)
      if (trim(self%coil%coil_type(n)) == COIL_TYPE_RECTANGULAR) then
         write(fname,'(A,SS,I0,A)') 'rectangular_current_coil_', n, '.dat'
         call write_rectangular_current_tab(self=self, filename=trim(fname), coil_id=n, &
                                            time=self%time%time, current_density=current)
      endif
      if (trim(self%coil%coil_type(n)) == COIL_TYPE_HELICON) then
         write(fname,'(A,SS,I0,A)') 'helicon_current_coil_', n, '.dat'
         call write_helicon_current_tab(self=self, filename=trim(fname), coil_id=n, &
                                        time=self%time%time, current_density=current)
      endif
   enddo
   endsubroutine save_coils_current_diagnostics

   subroutine save_restart_files(self)
   !< Save restart files.
   class(prism_common_object), intent(inout) :: self !< The equation.

   call mpih%barrier(tictoc=.true.)
   call mpih%print_message('save restart files t: '//trim(str(self%time%it,.true.))//', time: '//&
                                    trim(str(self%time%time,.true.)))
   call self%adam%save_restart_files(basename=self%io%restart_basename, t=self%time%it, time=self%time%time, q=self%q)
   call save_pic_restart_files(self=self)
   call save_pml_restart_files(self=self)
   call self%save_xh5f(output_basename=self%io%restart_basename)
   call mpih%barrier(tictoc=.true.)
   endsubroutine save_restart_files

   subroutine save_pml_restart_files(self)
   !< Save the PML auxiliary state (issue #129, R3): one file per rank, for each of the six faces the shape of its compact
   !< array (zeros if the face has no layer on this rank) and its values. The host arrays must be current (the FNL backend
   !< copies its device state back first).
   class(prism_common_object), intent(in) :: self      !< The equation.
   character(:), allocatable              :: filename  !< PML restart file name.
   integer(I4P)                           :: file_unit !< Restart file unit.

   if (.not.self%pml%enabled) return
   filename = trim(adjustl(self%io%restart_basename))//'-proc'//trim(strz(mpih%myrank,6))//'.pml'
   open(newunit=file_unit, file=filename, form='UNFORMATTED', access='STREAM', status='REPLACE')
   call write_face(self%pml%q_pml_x_m) ; call write_face(self%pml%q_pml_x_p)
   call write_face(self%pml%q_pml_y_m) ; call write_face(self%pml%q_pml_y_p)
   call write_face(self%pml%q_pml_z_m) ; call write_face(self%pml%q_pml_z_p)
   close(file_unit)
   contains
      subroutine write_face(q)
      !< Shape and values of a face array.
      real(R8P), allocatable, intent(in) :: q(:,:,:,:,:) !< Face array.

      if (allocated(q)) then
         write(unit=file_unit) shape(q, kind=I4P)
         write(unit=file_unit) q
      else
         write(unit=file_unit) [0_I4P, 0_I4P, 0_I4P, 0_I4P, 0_I4P]
      endif
      endsubroutine write_face
   endsubroutine save_pml_restart_files

   subroutine load_pml_restart_files(self)
   !< Load the PML auxiliary state into the face arrays just rebuilt on the restored blocks (issue #129, R3): the shapes
   !< must be those of the file (same ranks, same blocks). A restart written before has no file: the layer then restarts
   !< from zero, with a warning (the run departs from the uninterrupted one while a wave is in the layer).
   class(prism_common_object), intent(inout) :: self       !< The equation.
   character(:), allocatable                 :: filename   !< PML restart file name.
   integer(I4P)                              :: file_unit  !< Restart file unit.
   logical                                   :: file_exist !< File-existence flag.

   if (.not.self%pml%enabled) return
   filename = trim(adjustl(self%io%restart_basename))//'-proc'//trim(strz(mpih%myrank,6))//'.pml'
   inquire(file=filename, exist=file_exist)
   if (.not.file_exist) then
      call mpih%print_message('warning: PML restart file "'//filename//'" does not exist (written before issue #129): '// &
                              'the layer restarts from zero')
      return
   endif
   open(newunit=file_unit, file=filename, form='UNFORMATTED', access='STREAM', status='OLD')
   call read_face(self%pml%q_pml_x_m, 'x-') ; call read_face(self%pml%q_pml_x_p, 'x+')
   call read_face(self%pml%q_pml_y_m, 'y-') ; call read_face(self%pml%q_pml_y_p, 'y+')
   call read_face(self%pml%q_pml_z_m, 'z-') ; call read_face(self%pml%q_pml_z_p, 'z+')
   close(file_unit)
   contains
      subroutine read_face(q, name)
      !< Shape check and values of a face array.
      real(R8P), allocatable, intent(inout) :: q(:,:,:,:,:) !< Face array.
      character(*),           intent(in)    :: name         !< Face name (messages).
      integer(I4P)                          :: s(5)         !< Shape in the file.
      integer(I4P)                          :: sq(5)        !< Shape of the array.

      read(unit=file_unit) s
      sq = 0_I4P ; if (allocated(q)) sq = shape(q, kind=I4P)
      if (any(s /= sq)) call mpih%error_stop(msg=': PML restart "'//filename//'": the '//name//' face holds '// &
                                                 trim(str(s))//' values, the restored blocks '//trim(str(sq))// &
                                                 ' (restart with the same ranks and blocks)')
      if (allocated(q)) read(unit=file_unit) q
      endsubroutine read_face
   endsubroutine load_pml_restart_files

   subroutine save_pic_snapshot(self)
   !< Light particle snapshot of this rank, <output_basename>-particles-<it, 9 digits>-proc<rank, 6 digits>.ppd: the active
   !< particles of the rank (one every pic%snapshot_stride, by identifier), stream (little endian on the cluster):
   !<+ header: 'PPD1' (4 chars), version (int32, 1), rank (int32), n (int32, particles written), stride (int32),
   !<   it (int64), time (float64), adimensional (int32, 1 if the positions are in grid units and the velocities in C0);
   !<+ id(n) int64 (the index in the injected set), species(n) int8 (1 positive charge, 2 negative, 3 neutral),
   !<   position(3,n) float32 (x,y,z of each particle in turn), velocity(3,n) float32: 33 bytes per particle.
   !< The host q_pic must be current (the FNL backend copies it from the device first). Reader: scripts/read_ppd.py.
   class(prism_common_object), intent(in) :: self   !< The equation.
   character(:), allocatable              :: filename
   integer(I4P), allocatable              :: sel(:)
   integer(I8P), allocatable              :: id(:)
   integer(I1P), allocatable              :: species(:)
   real(R4P),    allocatable              :: pos(:,:), vel(:,:)
   integer(I4P)                           :: file_unit, n, p, k, stride, adim
   integer(I8P)                           :: pid

   if (.not. is_pic_model(self%physics%physical_model)) return
   stride = max(1_I4P, self%pic%snapshot_stride)
   allocate(sel(self%pic%particle_number))
   n = 0_I4P
   do p=1, self%pic%particle_number
      pid = nint(self%q_pic(PIC_VAR_ID,p), I8P)
      if (mod(pid - 1_I8P, int(stride, I8P)) == 0_I8P) then
         n = n + 1_I4P ; sel(n) = p
      endif
   enddo
   allocate(id(n), species(n), pos(3,n), vel(3,n))
   do k=1, n
      p = sel(k)
      id(k) = nint(self%q_pic(PIC_VAR_ID,p), I8P)
      species(k) = 3_I1P
      if (self%q_pic(7,p) > 0._R8P) species(k) = 1_I1P
      if (self%q_pic(7,p) < 0._R8P) species(k) = 2_I1P
      pos(:,k) = real(self%q_pic(1:3,p), R4P)
      vel(:,k) = real(self%q_pic(4:6,p), R4P)
   enddo
   adim = 0_I4P ; if (is_adim_model(self%physics%physical_model)) adim = 1_I4P
   filename = trim(adjustl(self%io%output_basename))//'-particles-'//trim(strz(self%time%it,9))// &
              '-proc'//trim(strz(mpih%myrank,6))//'.ppd'
   open(newunit=file_unit, file=filename, form='UNFORMATTED', access='STREAM', status='replace', action='write')
   write(unit=file_unit) 'PPD1', 1_I4P, int(mpih%myrank, I4P), n, stride, int(self%time%it, I8P), self%time%time, adim
   if (n > 0_I4P) write(unit=file_unit) id, species, pos, vel
   close(file_unit)
   endsubroutine save_pic_snapshot

   subroutine save_pic_restart_files(self)
   !< Save PIC restart data stored outside the ADAM field restart.
   class(prism_common_object), intent(in) :: self                  !< The equation.
   character(:), allocatable              :: filename              !< PIC restart file name.
   integer(I4P)                           :: file_unit             !< Restart file unit.
   integer(I4P), parameter                :: history_slots=0_I4P   !< Leapfrog history depth: none (the file format keeps it).

   if (.not. is_pic_model(self%physics%physical_model)) return

   filename = trim(adjustl(self%io%restart_basename))//'-proc'//trim(strz(mpih%myrank,6))//'.pbd'
   open(newunit=file_unit, file=filename, form='UNFORMATTED', access='STREAM')
   write(unit=file_unit) size(self%q_pic, dim=1), self%pic%particle_number, history_slots
   write(unit=file_unit) self%q_pic
   ! the particle terms of the plasma frequencies of the last step, global (issue #129, R2/R7)
   write(unit=file_unit) self%plasma_freq%wce, self%plasma_freq%wci, self%plasma_freq%transit
   close(file_unit)
   endsubroutine save_pic_restart_files

   subroutine save_xh5f(self, output_basename, with_ghost)
   !< Save simulation data in HDF5 format.
   class(prism_common_object), intent(inout)        :: self             !< The equation.
   character(*),               intent(in), optional :: output_basename  !< Output basename.
   logical,                    intent(in), optional :: with_ghost       !< Flag to save ghost cells.
   character(:), allocatable                        :: output_basename_ !< Output basename, local var.
   logical                                          :: with_ghost_      !< Flag to save ghost cells, local var.
   real(R8P), allocatable                           :: q_output(:,:,:,:,:) !< Output view with external fields.
   type(xh5f_file_object)                           :: xh5f             !< XH5F file handler.
   integer(I4P)                                     :: ngc              !< Ghost cells saved.
   integer(I4P)                                     :: ijk(2,3)         !< Blocks extents.
   integer(I8P)                                     :: nijk(3)          !< Blocks dimensions.
   character(:), allocatable                        :: bn               !< Block name.
   type(string), allocatable                        :: fields(:)        !< Names of the fields of every block, as saved.
   integer(I4P)                                     :: b, c, v          !< Counter.

   call mpih%barrier(tictoc=.true.)
   call mpih%print_message('save HDF5 files t: '//trim(str(self%time%it,.true.))//', time: '//&
                                trim(str(self%time%time,.true.)))

   output_basename_ = trim(self%io%output_basename)//'-'//trim(strz(self%time%it,9))
   with_ghost_      = .false. ; if (present(with_ghost      )) with_ghost_       = with_ghost

   if (present(output_basename)) output_basename_ = trim(output_basename)

   ngc = 0_I4P ; if (with_ghost_) ngc = self%adam%grid%ngc
   associate(ni=>self%adam%grid%ni, nj=>self%adam%grid%nj, nk=>self%adam%grid%nk)
   ijk(:,1) = [1-ngc,ni+ngc]
   ijk(:,2) = [1-ngc,nj+ngc]
   ijk(:,3) = [1-ngc,nk+ngc]
   nijk = [ijk(2,1)-ijk(1,1)+1, &
           ijk(2,2)-ijk(1,2)+1, &
           ijk(2,3)-ijk(1,3)+1]
   endassociate
   ! Restart data retain the evolved state. Regular HDF5 output shows the total field.
   if (.not.present(output_basename) .and. (self%external_fields%ef_type /= EF_TYPE_NONE .or. &
                                            self%coil%external_coils_number > 0_I4P)) then
      allocate(q_output, mold=self%q)
      q_output = self%q
      if (self%external_fields%ef_type /= EF_TYPE_NONE) &
         call self%external_fields%add_external_fields(field=self%adam%field, grid=self%adam%grid, &
                                                       time=self%time%time, dt=0._R8P, q=q_output)
      call self%add_external_coil_field(q=q_output) ! the split DC coils field
   endif
   ! the fields of every block, in the order of the block loop below: a file shared by all the ranks declares them first (#185)
   ! (append_names_xh5f, not fields = [fields, ...]: nvfortran 26.9 scrambles that assignment's old elements)
   if (self%save_em_only) then
      call self%append_names_xh5f(fields, self%q_name(1:6))
   else
      call self%append_names_xh5f(fields, self%q_name(1:size(self%q, dim=1)))
   endif
   if (self%coil%total_coils_number>0 .and. .not.self%save_em_only) then
      do c=1, self%coil%total_coils_number
         call self%append_names_xh5f(fields, self%coil%j_vec_name(1:size(self%coil%j_vec, dim=1),c))
      enddo
   endif
   if (self%io%save_residual_fields) call self%append_names_xh5f(fields, self%dq_name(1:size(self%dq, dim=1)))
   if (self%io_prism%save_curl_fields) call self%append_names_xh5f(fields, self%curl_name(1:size(self%curl, dim=1)))
   if (self%io_prism%save_divergence_fields) &
      call self%append_names_xh5f(fields, self%div_name(1:size(self%divergence, dim=1)))
   call self%open_file_xh5f(basename=trim(output_basename_), xh5f=xh5f, t=self%time%it, nijk=nijk, fields=fields, ngc_saved=ngc)
   do b=1, self%adam%field%blocks_number
      bn = self%block_name_xh5f(b)
      call self%open_block_xh5f(xh5f=xh5f, b=b, nijk=nijk, t=self%time%it, time=self%time%time, ngc_saved=ngc)

      if (self%save_em_only .and. allocated(q_output)) then
         call self%io%save_field(xh5f=xh5f, grid=self%adam%grid, block_name=bn, ijk=ijk, nijk=nijk, &
                                 q=q_output(1:6,:,:,:,b), q_name=self%q_name(1:6))
      elseif (self%save_em_only) then
         ! the state starts with Dx, Dy, Dz, Bx, By, Bz (io_initialize)
         call self%io%save_field(xh5f=xh5f, grid=self%adam%grid, block_name=bn, ijk=ijk, nijk=nijk, &
                                 q=self%q(1:6,:,:,:,b), q_name=self%q_name(1:6))
      elseif (allocated(q_output)) then
         call self%io%save_field(xh5f=xh5f, grid=self%adam%grid, block_name=bn, ijk=ijk, nijk=nijk, &
                                 q=q_output(:,:,:,:,b), q_name=self%q_name)
      else
         call self%io%save_field(xh5f=xh5f, grid=self%adam%grid, block_name=bn, ijk=ijk, nijk=nijk, &
                                 q=self%q(:,:,:,:,b), q_name=self%q_name)
      endif

      if (self%coil%total_coils_number>0 .and. .not.self%save_em_only) then
         do c=1, self%coil%total_coils_number
            call self%io%save_field(xh5f=xh5f, grid=self%adam%grid, block_name=bn, ijk=ijk, nijk=nijk, &
                                    q=self%coil%j_vec(:,:,:,:,b,c), q_name=self%coil%j_vec_name(:,c))
         enddo
      endif

      if (self%io%save_residual_fields) &
         call self%io%save_field(xh5f=xh5f, grid=self%adam%grid,block_name=bn,ijk=ijk,nijk=nijk,q=self%dq(:,:,:,:,b), &
                                 q_name=self%dq_name)
      if (self%io_prism%save_curl_fields) &
         call self%io%save_field(xh5f=xh5f, grid=self%adam%grid,block_name=bn,ijk=ijk,nijk=nijk,q=self%curl(:,:,:,:,b), &
                                 q_name=self%curl_name)
      if (self%io_prism%save_divergence_fields) &
         call self%io%save_field(xh5f=xh5f, grid=self%adam%grid,block_name=bn,ijk=ijk,nijk=nijk, &
                                 q=self%divergence(:,:,:,:,b), q_name=self%div_name)

      call self%close_block_xh5f(xh5f=xh5f)
   enddo
   call self%close_file_xh5f(xh5f=xh5f)

   call mpih%barrier(tictoc=.true.)
   endsubroutine save_xh5f

   subroutine save_slices(self)
   !< Save the slices (library `slices_object`, `[slices]` / `[slice_N]`) on their cadence, one file per field set:
   !< `<basename>-slice_NN-<it>.mat` holds `q` (the total field when external fields are applied, as the XH5F output),
   !< `<basename>-curl-slice_NN-<it>.mat` and `<basename>-div-slice_NN-<it>.mat` the curl and divergence fields when
   !< their XH5F output is enabled (`[IO] save_curl_fields`, `save_divergence_fields`).
   !< The caller has refreshed the ghost cells of the host `q` and computed the auxiliary fields. These are computed on
   !< the interior cells only, so their intra-realm ghost cells are refreshed here: the stencil of a point in the half
   !< cell next to a block face reads them. Their physical-boundary ghost cells are not set: a point in the half cell
   !< next to the domain boundary interpolates with them.
   class(prism_common_object), intent(inout) :: self                !< The equation.
   real(R8P), allocatable                    :: q_output(:,:,:,:,:) !< Total field, external fields added.

   if (.not.self%slices%is_to_save(it=self%time%it, it_max=self%time%it_max, time=self%time%time, &
                                   time_max=self%time%time_max)) return
   if (self%external_fields%ef_type /= EF_TYPE_NONE .or. self%coil%external_coils_number > 0_I4P) then
      allocate(q_output, source=self%q)
      if (self%external_fields%ef_type /= EF_TYPE_NONE) &
         call self%external_fields%add_external_fields(field=self%adam%field, grid=self%adam%grid, &
                                                       time=self%time%time, dt=0._R8P, q=q_output)
      call self%add_external_coil_field(q=q_output)
      call save_set(q=q_output, q_name=self%q_name, basename=self%io%output_basename)
   else
      call save_set(q=self%q, q_name=self%q_name, basename=self%io%output_basename)
   endif
   if (self%io_prism%save_curl_fields) then
      call self%adam%field%update_ghost_local(grid=self%adam%grid, maps=self%adam%maps, q=self%curl)
      call self%adam%field%update_ghost_mpi(grid=self%adam%grid, maps=self%adam%maps, q=self%curl)
      call save_set(q=self%curl, q_name=self%curl_name, basename=trim(self%io%output_basename)//'-curl')
   endif
   if (self%io_prism%save_divergence_fields) then
      call self%adam%field%update_ghost_local(grid=self%adam%grid, maps=self%adam%maps, q=self%divergence)
      call self%adam%field%update_ghost_mpi(grid=self%adam%grid, maps=self%adam%maps, q=self%divergence)
      call save_set(q=self%divergence, q_name=self%div_name, basename=trim(self%io%output_basename)//'-div')
   endif
   contains
      subroutine save_set(q, q_name, basename)
      !< Save the slices of one field set; `save_mat` takes the names as characters.
      real(R8P),    intent(in)      :: q(1:,           &
                                         1-self%ngc:,  &
                                         1-self%ngc:,  &
                                         1-self%ngc:,  &
                                         1:)           !< Field set.
      type(string), intent(in)      :: q_name(1:)      !< Field set names.
      character(*), intent(in)      :: basename        !< Output basename.
      character(len=:), allocatable :: name(:)         !< Field set names, characters.
      integer(I4P)                  :: name_len        !< Longest name length.
      integer(I4P)                  :: v               !< Counter.

      ! an explicit loop, not maxval of an implied-do array constructor of len(q_name(v)%chars()): nvfortran 25.11
      ! evaluates that constructor wrongly (1 instead of 6 in a minimal reproducer; a segfault in pgf90_str_copy_klen
      ! here), gfortran 14 correctly
      name_len = 1
      do v=1, size(q_name)
         name_len = max(name_len, len(q_name(v)%chars()))
      enddo
      allocate(character(len=name_len) :: name(size(q_name)))
      do v=1, size(q_name)
         name(v) = q_name(v)%chars()
      enddo
      call self%slices%save_mat(basename=basename, it=self%time%it, it_max=self%time%it_max, time=self%time%time, &
                                time_max=self%time%time_max, adam=self%adam, q=q, q_name=name)
      endsubroutine save_set
   endsubroutine save_slices

   ! coils initialization methods
   subroutine initialize_coils(self)
   !< Initialize coils.
   class(prism_common_object), intent(inout) :: self !< The equation.
   integer(I4P)                              :: n    !< Counter.

   do n=1, self%coil%total_coils_number
      selectcase(self%coil%coil_type(n))
      case(COIL_TYPE_RECTANGULAR)
         select case(self%coil%normal(n))
         case(NORMAL_P_X) ; call self%set_rectangular_coil_x(n=n, verse =  1._R8P)
         case(NORMAL_P_Y) ; call self%set_rectangular_coil_y(n=n, verse =  1._R8P)
         case(NORMAL_P_Z) ; call self%set_rectangular_coil_z(n=n, verse =  1._R8P)
         case(NORMAL_M_X) ; call self%set_rectangular_coil_x(n=n, verse = -1._R8P)
         case(NORMAL_M_Y) ; call self%set_rectangular_coil_y(n=n, verse = -1._R8P)
         case(NORMAL_M_Z) ; call self%set_rectangular_coil_z(n=n, verse = -1._R8P)
         endselect
      case(COIL_TYPE_CIRCULAR)
         select case(self%coil%normal(n))
         case(NORMAL_P_X) ; call self%set_circular_coil_x(n=n, verse =  1._R8P)
         case(NORMAL_P_Y) ; call self%set_circular_coil_y(n=n, verse =  1._R8P)
         case(NORMAL_P_Z) ; call self%set_circular_coil_z(n=n, verse =  1._R8P)
         case(NORMAL_M_X) ; call self%set_circular_coil_x(n=n, verse = -1._R8P)
         case(NORMAL_M_Y) ; call self%set_circular_coil_y(n=n, verse = -1._R8P)
         case(NORMAL_M_Z) ; call self%set_circular_coil_z(n=n, verse = -1._R8P)
         endselect
      case(COIL_TYPE_SOLENOID)
         select case(self%coil%normal(n))
         case(NORMAL_P_X) ; call self%set_solenoid_x(n=n, verse =  1._R8P)
         case(NORMAL_P_Y) ; call self%set_solenoid_y(n=n, verse =  1._R8P)
         case(NORMAL_P_Z) ; call self%set_solenoid_z(n=n, verse =  1._R8P)
         case(NORMAL_M_X) ; call self%set_solenoid_x(n=n, verse = -1._R8P)
         case(NORMAL_M_Y) ; call self%set_solenoid_y(n=n, verse = -1._R8P)
         case(NORMAL_M_Z) ; call self%set_solenoid_z(n=n, verse = -1._R8P)
         endselect
      case(COIL_TYPE_HELICON)
         call self%set_helicon_coil(n=n)
      endselect
   enddo
   ! J_vec recomputed: the coil support and the plasma current kept on it are stale
   call self%coil%invalidate_support
   endsubroutine initialize_coils

   subroutine build_external_coils(self)
   !< Take the split DC coils out of Maxwell's equations: their current (J_vec times the DC current) is gathered into
   !< coil%j_external and removed from J_vec (so the stamps, the coil support and the device copy see only the coils in
   !< Maxwell), and their static magnetic field is solved once, B = curl A with D(G) A = -mu J, the t0 magnetic solve
   !< of PRISM with its face kinds (the free-space potential in the ghosts of an open face). The evolved state holds the
   !< perturbation: the field of the split coils is added where the total field is read (the particle gather, the
   !< output, the diagnostics). Called after initialize_coils, at a restart too (the field is not stored). Needs a
   !< static uniform grid and, under PIC, the coherent matched gather (the only one that reads it). Every rank calls it.
   class(prism_common_object), intent(inout) :: self      !< The equation.
   real(R8P)                                 :: current   !< DC current of a coil (amplitude times cos(phase)).
   real(R8P)                                 :: b_max     !< max|b_external|.
   integer(I4P)                              :: i, j, k, b, n, c !< Counters.

   if (self%coil%external_coils_number == 0_I4P) return
   if (self%amr%markers_number > 0_I4P) &
      call mpih%error_stop(msg=': [coils_input].(split) = .true. puts the DC coils outside Maxwell as a static field '// &
                               'solved on a static uniform grid: with AMR markers set [coils_input].(split) = .false.')
   if (is_pic_model(self%physics%physical_model)) then
      if (.not.(self%pic%matched_gather() .and. &
                trim(self%pic%current_weighting_model) == CONSERVING_CURRENT_WEIGHTING_MODEL)) &
         call mpih%error_stop(msg=': [coils_input].(split) = .true. adds the DC coils field in the coherent matched '// &
                                  'gather (conserving current with totorica or esirkepov_Q<N>): with the gather '//     &
                                  trim(self%pic%field_weighting_model)//' set [coils_input].(split) = .false.')
   endif
   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, ngc=>self%ngc, nb=>self%nb, blocks_number=>self%blocks_number)
   if (allocated(self%coil%j_external)) deallocate(self%coil%j_external)
   if (allocated(self%coil%b_external)) deallocate(self%coil%b_external)
   allocate(self%coil%j_external(1:3,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:nb)) ; self%coil%j_external = 0._R8P
   allocate(self%coil%b_external(1:3,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:nb)) ; self%coil%b_external = 0._R8P
   do n=1, self%coil%total_coils_number
      if (.not.self%coil%external(n)) cycle
      ! the DC current of the stamp: coil_amplitude * cos(phase)
      current = self%coil%coil_amplitude(n) * cos(self%coil%phase(n) * PI / 180._R8P)
      self%coil%j_external = self%coil%j_external + current * self%coil%J_vec(:,:,:,:,:,n)
      self%coil%J_vec(:,:,:,:,:,n) = 0._R8P
      self%coil%coil_amplitude(n) = 0._R8P
   enddo
   call self%coil%invalidate_support

   ! the interior cells of the external current, for its power
   c = 0_I4P
   do b=1, blocks_number
      do k=1, nk
         do j=1, nj
            do i=1, ni
               if (any(self%coil%j_external(:,i,j,k,b) /= 0._R8P)) c = c + 1_I4P
            enddo
         enddo
      enddo
   enddo
   if (allocated(self%coil%external_support)) deallocate(self%coil%external_support)
   if (allocated(self%coil%external_j)) deallocate(self%coil%external_j)
   allocate(self%coil%external_support(4,c), self%coil%external_j(3,c))
   c = 0_I4P
   do b=1, blocks_number
      do k=1, nk
         do j=1, nj
            do i=1, ni
               if (any(self%coil%j_external(:,i,j,k,b) /= 0._R8P)) then
                  c = c + 1_I4P
                  self%coil%external_support(:,c) = [b, i, j, k]
                  self%coil%external_j(:,c) = self%coil%j_external(:,i,j,k,b)
               endif
            enddo
         enddo
      enddo
   enddo

   call self%impose_pic_fields_time_zero(ivar=VAR_BX, source=self%coil%j_external, field_out=self%coil%b_external)
   deallocate(self%coil%j_external) ! its support and values are kept for the power
   b_max = global_max(maxval(abs(self%coil%b_external)))
   self%coil%b_external_center = external_center_field()
   call mpih%print_message('split DC coils: '//trim(str(self%coil%external_coils_number, .true.))//               &
                           ' coils outside Maxwell, max|B| '//trim(str(b_max))//', B at the domain centre '//         &
                           trim(str(self%coil%b_external_center(1)))//' '//trim(str(self%coil%b_external_center(2)))// &
                           ' '//trim(str(self%coil%b_external_center(3))))
   endassociate
   contains
      function external_center_field() result(bc)
      !< b_external at the domain centre, sampled as the centre-field history samples B (both backends): the weighted
      !< (trilinear hat) average of the cells around the centre, else the nearest cell. Every rank calls it.
      real(R8P)    :: bc(3)                  !< The field.
      real(R8P)    :: center(3), w(4), r2(2) !< Centre, weighted sums, nearest distance and its rank.
      real(R8P)    :: r2_global(2)           !< Nearest distance over the ranks.
      real(R8P)    :: x, y, z, d2, weight    !< Cell centre, distance, weight.
      integer(I4P) :: owner                  !< Rank of the nearest cell.

      center = 0.5_R8P * (self%adam%grid%domain_emin + self%adam%grid%domain_emax)
      w = 0._R8P ; r2 = [huge(1._R8P), real(mpih%myrank, R8P)] ; bc = 0._R8P
      do b=1, self%blocks_number
         do k=1, self%nk
            z = self%adam%field%z_cell(k,b)
            do j=1, self%nj
               y = self%adam%field%y_cell(j,b)
               do i=1, self%ni
                  x = self%adam%field%x_cell(i,b)
                  d2 = (x - center(1))**2 + (y - center(2))**2 + (z - center(3))**2
                  if (d2 < r2(1)) then
                     r2(1) = d2
                     bc = self%coil%b_external(:,i,j,k,b)
                  endif
                  weight = max(0._R8P, 1._R8P - abs(x - center(1)) / self%adam%field%dxyz(1,b)) * &
                           max(0._R8P, 1._R8P - abs(y - center(2)) / self%adam%field%dxyz(2,b)) * &
                           max(0._R8P, 1._R8P - abs(z - center(3)) / self%adam%field%dxyz(3,b))
                  if (weight > 0._R8P) w = w + weight * [self%coil%b_external(:,i,j,k,b), 1._R8P]
               enddo
            enddo
         enddo
      enddo
      call MPI_ALLREDUCE(MPI_IN_PLACE, w, 4, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
      if (w(4) > 100._R8P * epsilon(1._R8P)) then
         bc = w(1:3) / w(4)
      else
         call MPI_ALLREDUCE(r2, r2_global, 1, MPI_2DOUBLE_PRECISION, MPI_MINLOC, MPI_COMM_WORLD, mpih%error)
         owner = nint(r2_global(2), I4P)
         call MPI_BCAST(bc, 3, MPI_REAL8, owner, MPI_COMM_WORLD, mpih%error)
      endif
      endfunction external_center_field
   endsubroutine build_external_coils

   function external_coil_power(self) result(power)
   !< Power of the split DC coils on the field, -sum E . J_external dV over the interior cells of this rank (the
   !< convention of the coil power of the history: the field energy changes by it). Host state, CPU backend.
   class(prism_common_object), intent(in) :: self  !< The equation.
   real(R8P)                              :: power !< Power, this rank (adim units under an adim model).
   integer(I4P)                           :: c, b, i, j, k !< Counters.

   power = 0._R8P
   if (self%coil%external_coils_number == 0_I4P) return
   do c=1, size(self%coil%external_support, dim=2)
      b = self%coil%external_support(1,c) ; i = self%coil%external_support(2,c)
      j = self%coil%external_support(3,c) ; k = self%coil%external_support(4,c)
      power = power - (self%q(VAR_DX  ,i,j,k,b)*self%coil%external_j(1,c) + &
                       self%q(VAR_DX+1,i,j,k,b)*self%coil%external_j(2,c) + &
                       self%q(VAR_DX+2,i,j,k,b)*self%coil%external_j(3,c))/EPS0* &
                      (self%adam%field%dxyz(1,b)*self%adam%field%dxyz(2,b)*self%adam%field%dxyz(3,b))
   enddo
   endfunction external_coil_power

   subroutine add_external_coil_field(self, q)
   !< Add the static field of the split DC coils to the B rows of a copy of the state, ghost cells included (the total
   !< field of the output and of the host gather; the backends fill the ghosts of b_external at initialization).
   class(prism_common_object), intent(in)    :: self !< The equation.
   real(R8P),                  intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Copy of the state.
   integer(I4P)                              :: b, i, j, k !< Counters.

   if (self%coil%external_coils_number == 0_I4P) return
   do b=1, self%blocks_number
      do k=1-self%ngc, self%nk+self%ngc
         do j=1-self%ngc, self%nj+self%ngc
            do i=1-self%ngc, self%ni+self%ngc
               q(VAR_BX:VAR_BZ,i,j,k,b) = q(VAR_BX:VAR_BZ,i,j,k,b) + self%coil%b_external(:,i,j,k,b)
            enddo
         enddo
      enddo
   enddo
   endsubroutine add_external_coil_field

   subroutine compute_coils_current_time_zero(self)
   !< Compute coils current sources on the host at time t=0.
   class(prism_common_object), intent(inout) :: self            !< The equation.
   real(R8P)                                :: current_density !< Current density.
   real(R8P)                                :: s, g            !< Smooth-start variables.
   real(R8P)                                :: phi_rad         !< Phase in radians.
   real(R8P)                                :: omega           !< Angular frequency.
   real(R8P)                                :: theta           !< Current phase.
   real(R8P)                                :: f_abs           !< Absolute frequency.
   integer(I4P)                             :: w_ac            !< AC/DC selector.
   integer(I4P)                             :: coil_id         !< Coil index.
   integer(I4P)                             :: i, j, k, b, n   !< Counters.
   real(R8P), parameter                     :: f_tol = 1.e-30_R8P !< Frequency tolerance for AC/DC switch.

   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, blocks_number=>self%blocks_number,                     &
             td=>self%coil%td,                                                                                &
             A=>self%coil%coil_amplitude, f=>self%coil%f, phase=>self%coil%phase, J_vec=>self%coil%J_vec,  &
             var_Jx=>self%physics%var_Jx, var_Jy=>self%physics%var_Jy, var_Jz=>self%physics%var_Jz)
      if (self%coil%total_coils_number >= 1_I4P) then
         ! PIC: the J rows hold the t0 deposit alone (initialize_pic_time_zero zeroes them first): keep the plasma part of
         ! the support, summed with the coil current below and by the later stamps of q
         if (is_pic_model(self%physics%physical_model)) &
            call self%register_pic_deposition_on_coils(q=self%q, stage=.false., check_current=.true., check_charge=.true., &
                                                       context='set_initial_conditions(t0 deposition)')
         do b=1, blocks_number
            do k=1-self%ngc, nk+self%ngc
               do j=1-self%ngc, nj+self%ngc
                  do i=1-self%ngc, ni+self%ngc
                     if (any(J_vec(:,i,j,k,b,:) /= 0._R8P)) then
                        self%q(var_Jx,i,j,k,b) = 0._R8P
                        self%q(var_Jy,i,j,k,b) = 0._R8P
                        self%q(var_Jz,i,j,k,b) = 0._R8P
                     endif
                  enddo
               enddo
            enddo
         enddo
         call self%coil%restore_plasma(q=self%q, slot=COIL_SLOT_COMMITTED, var_jx=var_Jx, var_jy=var_Jy, var_jz=var_Jz)

         if (td > 0._R8P) then
            s = 0._R8P
         else
            s = 1._R8P
         endif
         s = max(0._R8P, min(1._R8P, s))
         g = 10._R8P*s**3 - 15._R8P*s**4 + 6._R8P*s**5

         do n=1, self%coil%total_coils_number
            coil_id = n
            phi_rad = phase(coil_id) * PI / 180._R8P
            omega   = 2._R8P * PI * f(coil_id)
            f_abs = abs(f(coil_id))
            w_ac  = nint((sign(1._R8P, f_abs - f_tol) + 1._R8P) * 0.5_R8P)
            theta = phi_rad - w_ac * omega * td
            current_density = A(coil_id) * g * cos(theta)

            do b=1, blocks_number
               do k=1-self%ngc, nk+self%ngc
                  do j=1-self%ngc, nj+self%ngc
                     do i=1-self%ngc, ni+self%ngc
                        self%q(var_Jx,i,j,k,b) = self%q(var_Jx,i,j,k,b) + current_density * J_vec(1,i,j,k,b,n)
                        self%q(var_Jy,i,j,k,b) = self%q(var_Jy,i,j,k,b) + current_density * J_vec(2,i,j,k,b,n)
                        self%q(var_Jz,i,j,k,b) = self%q(var_Jz,i,j,k,b) + current_density * J_vec(3,i,j,k,b,n)
                     enddo
                  enddo
               enddo
            enddo
         enddo
      endif
   endassociate
   endsubroutine compute_coils_current_time_zero

   function has_current_density(self) result(has)
   !< Return true if the current density (host `q`) is non-zero on any rank; every rank must call it.
   !< It decides whether the elliptic magnetic-field initialization runs. A rank-local test let the ranks holding current
   !< enter that solve while the others skipped it, and the solve's ghost exchange then waited forever (issue #84).
   class(prism_common_object), intent(in) :: self !< The equation.
   logical                                :: has  !< Check result.

   has = global_max(maxval(abs(self%q(self%physics%var_Jx:self%physics%var_Jz,:,:,:,:)))) > 0._R8P
   endfunction has_current_density

   subroutine impose_pic_fields_time_zero(self, ivar, source, field_out)
   !< Compute initial condition for the fields in presence of plasma or current sources.
   !<
   !< The electric field (PIC): D(G) phi = -rho/eps, then D <- D - eps G phi. The magnetic field: D(G) A_d = -mu J_d per
   !< component, then B <- B + curl A. D(G) is PRISM's own operator, the order-p centred derivative composed with itself
   !< (`fdv_order`), so the corrected field satisfies div D = rho to round-off with PRISM's divergence (issue #84, E3a).
   !< The solves run by ELISHA's FFT solver (E3b); an exact/open face holds the free-space potential of the source in its
   !< ghosts, summed over the whole domain (E3c). A refined grid is refused: the wide operator across 2:1 faces is not
   !< defined yet (E7).
   !<
   !< The correction is written in the interior cells only: the caller refreshes the ghosts of the corrected field (exchange
   !< and boundary conditions, `refresh_time_zero_ghosts` of each backend), as every stage does before reading them. The
   !< former extension of the gradient/curl into the first ngc/2 ghost layers read the potential ngc/2 + hs layers deep,
   !< which tied ngc to 2 hs (issue #112, the ghost cells of FD6) for values every stage overwrites.
   class(prism_common_object), intent(inout) :: self            !< The equation.
   integer(I4P),               intent(in)    :: ivar            !< Variable (start) index in q.
   real(R8P), intent(in),    optional        :: source(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:)
                                                                !< Current of the magnetic solve in place of q's J rows
                                                                !< (the split DC coils); with field_out only, ivar = VAR_BX.
   real(R8P), intent(inout), optional        :: field_out(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:)
                                                                !< Its magnetic field, interior cells (overwritten); q is
                                                                !< not touched.
   real(R8P), allocatable                    :: phi(:,:,:,:,:)  !< Potential computed.
   real(R8P), allocatable                    :: f(:,:,:,:,:)    !< Source term.
   integer(I4P)                              :: elliptic_bc_type(6) !< Elliptic BC type for each face.
   integer(I4P)                              :: ind             !< Rho index.
   integer(I4P)                              :: i, j, k, b, v   !< Counters.
   real(R8P)                                 :: eps_scale, mu_scale

   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, ngc=>self%ngc, blocks_number=>self%blocks_number, &
             nb=>self%nb, buffer=>self%divergence, hs=>self%fdv_half_stencil)
      call self%bc%build_elliptic_bc_types(ivar=ivar, ell_bc_type=elliptic_bc_type)
      ! a face covered by a PML stands for open space in every t0 solve, the plasma's and the external sources' alike:
      ! the free-space potential of the source in its ghosts (ELISHA_BC_FREE_GHOSTS, by FFT since szaghi/ELISHA#8), not
      ! the field the wall behind the layer would shape
      if (self%pml%enabled) where (self%pml%layer) elliptic_bc_type = ELL_BC_EXACT_OPEN
      call refuse_refined_grid
      eps_scale = EPS0
      mu_scale = MU0
      if (is_adim_model(self%physics%physical_model)) then
         eps_scale = 1._R8P
         mu_scale = 1._R8P
      endif
      if (present(source)) then
         ! the static field of a given current (the split DC coils), whatever the model: B = curl A, D(G) A = -mu J
         if (.not.present(field_out) .or. ivar /= VAR_BX) &
            call mpih%error_stop(msg=': impose_pic_fields_time_zero: a source needs field_out and ivar = VAR_BX')
         allocate(phi(1:3,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:nb))
         allocate(f(1:3,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:nb))
         phi = 0._R8P
         f = -mu_scale*source
         call remove_singular_mean(f=f, mu=mu_scale)
         call solve_time_zero(nv_solve=3_I4P, f=f, phi=phi, label='split DC coils magnetic field')
         field_out = 0._R8P
         if (blocks_number > 0) then
            call self%compute_curl(hs=hs, ivar=1_I4P, q=phi, curl=buffer(5:7,:,:,:,:))
            do b=1, blocks_number
               do k=1, nk
                  do j=1, nj
                     do i=1, ni
                        do v=1, 3
                           field_out(v,i,j,k,b) = buffer(4+v,i,j,k,b)
                        enddo
                     enddo
                  enddo
               enddo
            enddo
         endif
      elseif (is_pic_model(self%physics%physical_model)) then
         if (ivar == VAR_DX) then
            allocate(phi(1:1,        &
                         1-ngc:ni+ngc, &
                         1-ngc:nj+ngc, &
                         1-ngc:nk+ngc, &
                         1:nb))
            allocate(f(1:1,          &
                       1-ngc:ni+ngc, &
                       1-ngc:nj+ngc, &
                       1-ngc:nk+ngc, &
                       1:nb))
            phi(:,:,:,:,:)  = 0._R8P
            f(:,:,:,:,:)    = 0._R8P
            ind = size(self%q(:,1,1,1,1))
            f(1,:,:,:,:) = -self%q(ind,:,:,:,:)/eps_scale
            call check_charge_null_modes(f=f)
            call solve_time_zero(nv_solve=1_I4P, f=f, phi=phi, label='electric displacement field')
            if (blocks_number > 0) then
               call self%compute_gradient(hs=hs, ivar=1_I4P, q=phi, gradient=buffer(5:7,:,:,:,:))
               do b=1, blocks_number
                  do k=1, nk
                     do j=1, nj
                        do i=1, ni
                           do v=1, 3
                              self%q(ivar+v-1,i,j,k,b) = self%q(ivar+v-1,i,j,k,b) - buffer(4+v,i,j,k,b)*eps_scale
                           enddo
                        enddo
                     enddo
                  enddo
               enddo
            endif
            if (self%pic%elliptic_initialization_closure == ELLIPTIC_CLOSURE_ISOLATED) &
               call impose_isolated_mean(increment_scale=-eps_scale)
         elseif (ivar == VAR_BX) then
            allocate(phi(1:3,        &
                         1-ngc:ni+ngc, &
                         1-ngc:nj+ngc, &
                         1-ngc:nk+ngc, &
                         1:nb))
            allocate(f(1:3,          &
                       1-ngc:ni+ngc, &
                       1-ngc:nj+ngc, &
                       1-ngc:nk+ngc, &
                       1:nb))
            phi(:,:,:,:,:)  = 0._R8P
            f(:,:,:,:,:)    = 0._R8P
            f(:,:,:,:,:) = -mu_scale*self%q(self%physics%var_Jx:self%physics%var_Jz,:,:,:,:)
            call remove_singular_mean(f=f, mu=mu_scale)
            call solve_time_zero(nv_solve=3_I4P, f=f, phi=phi, label='magnetic field')
            if (blocks_number > 0) then
               call self%compute_curl(hs=hs, ivar=1_I4P, q=phi, curl=buffer(5:7,:,:,:,:))
               do b=1, blocks_number
                  do k=1, nk
                     do j=1, nj
                        do i=1, ni
                           do v=1, 3
                              self%q(ivar+v-1,i,j,k,b) = self%q(ivar+v-1,i,j,k,b) + buffer(4+v,i,j,k,b)
                           enddo
                        enddo
                     enddo
                  enddo
               enddo
            endif
            if (self%pic%elliptic_initialization_closure == ELLIPTIC_CLOSURE_ISOLATED) &
               call impose_isolated_mean(increment_scale=1._R8P)
         endif
      elseif (self%physics%physical_model == EM_PHYSICAL_MODEL) then
         if (ivar == VAR_DX) then
            call mpih%print_message('There is no particle and so at t0 no electric field has to be initialized...there is a bug!')
         elseif (ivar == VAR_BX) then
            allocate(phi(1:3,        &
                         1-ngc:ni+ngc, &
                         1-ngc:nj+ngc, &
                         1-ngc:nk+ngc, &
                         1:nb))
            allocate(f(1:3,          &
                       1-ngc:ni+ngc, &
                       1-ngc:nj+ngc, &
                       1-ngc:nk+ngc, &
                       1:nb))
            phi(:,:,:,:,:)  = 0._R8P
            f(:,:,:,:,:)    = 0._R8P
            f(:,:,:,:,:) = -MU0*self%q(self%physics%var_Jx:self%physics%var_Jz,:,:,:,:)
            call remove_singular_mean(f=f, mu=MU0)
            call solve_time_zero(nv_solve=3_I4P, f=f, phi=phi, label='magnetic field')
            if (blocks_number > 0) then
               call self%compute_curl(hs=hs, ivar=1_I4P, q=phi, curl=buffer(5:7,:,:,:,:))
               do b=1, blocks_number
                  do k=1, nk
                     do j=1, nj
                        do i=1, ni
                           do v=1, 3
                              self%q(ivar+v-1,i,j,k,b) = self%q(ivar+v-1,i,j,k,b) + buffer(4+v,i,j,k,b)
                           enddo
                        enddo
                     enddo
                  enddo
               enddo
            endif
         endif
      elseif (self%physics%physical_model == ADIM_EM_PHYSICAL_MODEL) then
         if (ivar == VAR_DX) then
            call mpih%print_message('There is no particle and so at t0 no electric field has to be initialized...there is a bug!')
         elseif (ivar == VAR_BX) then
            allocate(phi(1:3,        &
                         1-ngc:ni+ngc, &
                         1-ngc:nj+ngc, &
                         1-ngc:nk+ngc, &
                         1:nb))
            allocate(f(1:3,          &
                       1-ngc:ni+ngc, &
                       1-ngc:nj+ngc, &
                       1-ngc:nk+ngc, &
                       1:nb))
            phi(:,:,:,:,:)  = 0._R8P
            f(:,:,:,:,:)    = 0._R8P
            f(:,:,:,:,:) = -self%q(self%physics%var_Jx:self%physics%var_Jz,:,:,:,:)
            call remove_singular_mean(f=f, mu=1._R8P)
            call solve_time_zero(nv_solve=3_I4P, f=f, phi=phi, label='magnetic field')
            if (blocks_number > 0) then
               call self%compute_curl(hs=hs, ivar=1_I4P, q=phi, curl=buffer(5:7,:,:,:,:))
               do b=1, blocks_number
                  do k=1, nk
                     do j=1, nj
                        do i=1, ni
                           do v=1, 3
                              self%q(ivar+v-1,i,j,k,b) = self%q(ivar+v-1,i,j,k,b) + buffer(4+v,i,j,k,b)
                           enddo
                        enddo
                     enddo
                  enddo
               enddo
            endif
         endif
      endif
      ! buffer(5:7) is the divergence-fields array used as scratch: clear it, or the gradient/curl of the t0 potential
      ! stays in the div_05/06/09 output of every checkpoint (and a restart, which skips the t0 solves, writes zeros
      ! there: issue #129 R5)
      buffer(5:7,:,:,:,:) = 0._R8P
   endassociate
   contains
      subroutine refuse_refined_grid
      !< Stop on a grid whose blocks are at more than one level: the t0 solves need a uniform grid (issue #84, E7).
      !< Every rank calls it.
      integer(I4P) :: lev(2) !< Lowest and (negated) highest block level over the ranks.
      integer(I4P) :: b      !< Counter.

      lev = [huge(1_I4P), huge(1_I4P)]
      do b=1, self%blocks_number
         lev = min(lev, [self%adam%field%coordinates(4,b), -self%adam%field%coordinates(4,b)])
      enddo
      call MPI_ALLREDUCE(MPI_IN_PLACE, lev, 2, MPI_INTEGER, MPI_MIN, MPI_COMM_WORLD, mpih%error)
      if (lev(1) /= -lev(2)) call mpih%error_stop(msg=': the t0 elliptic solve on q('//trim(str(ivar))//') needs a '// &
         'uniform grid (the blocks are at more than one level); on AMR it is not available yet (issue #84, E7)')
      endsubroutine refuse_refined_grid

      subroutine solve_time_zero(nv_solve, f, phi, label)
      !< Solve D(G) phi_c = f_c for every component c by ELISHA. Every rank calls it, with or without blocks: the solves
      !< gather to rank 0.
      !<
      !< The face kinds, the legacy ghost rules (`apply_bc_elliptic_from_faces`): periodic stays periodic; PRISM's
      !< Dirichlet writes zero into every ghost layer (`ELISHA_BC_ZERO_GHOSTS`); PEC reflects about the face, odd for the
      !< potential and for a vector-potential component tangential to the face (`ELISHA_BC_DIRICHLET`), even for the
      !< component normal to it (`ELISHA_BC_NEUMANN`); exact/open holds the free-space potential of the source,
      !< -sum f dV / (4 pi r), in every ghost layer (`ELISHA_BC_FREE_GHOSTS`), summed over the whole domain (the legacy
      !< sum ran over the rank's own blocks, so the result depended on the rank count). A null axis takes the periodic
      !< kind: D(G) reads nothing along it. ELISHA drops the null modes of a singular problem itself (the mean and the
      !< checkerboard of the wide operator).
      integer(I4P), intent(in)    :: nv_solve !< Components.
      real(R8P),    intent(in)    :: f(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:)   !< Forcing.
      real(R8P),    intent(inout) :: phi(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Solution, ghosts filled.
      character(*), intent(in)    :: label    !< Field name, for the messages.
      real(R8P), allocatable      :: work(:,:,:,:) !< One component of the solution.
      integer(I4P)                :: kinds(2,3)    !< ELISHA face kinds [lo/hi, axis].
      type(elisha_diagnostics_object) :: d         !< The solver's diagnostics.
      integer(I4P)                :: c, face       !< Counters.

      allocate(work(1-self%ngc:self%ni+self%ngc,1-self%ngc:self%nj+self%ngc,1-self%ngc:self%nk+self%ngc,1:self%nb))
      do c=1, nv_solve
         do face=1, 6
            select case(elliptic_bc_type(face))
            case(ELL_BC_PERIODIC)
               kinds(2-mod(face,2),(face+1)/2) = ELISHA_BC_PERIODIC
            case(ELL_BC_DIRICHLET)
               kinds(2-mod(face,2),(face+1)/2) = ELISHA_BC_ZERO_GHOSTS
            case(ELL_BC_PEC)
               if (ivar == VAR_BX .and. c == (face+1)/2) then
                  kinds(2-mod(face,2),(face+1)/2) = ELISHA_BC_NEUMANN
               else
                  kinds(2-mod(face,2),(face+1)/2) = ELISHA_BC_DIRICHLET
               endif
            case(ELL_BC_EXACT_OPEN)
               kinds(2-mod(face,2),(face+1)/2) = ELISHA_BC_FREE_GHOSTS
            case default
               call mpih%error_stop(msg=': no ELISHA face kind for elliptic BC '//trim(str(elliptic_bc_type(face))))
            endselect
         enddo
         where (spread(self%adam%grid%null_xyz, 1, 2)) kinds = ELISHA_BC_PERIODIC
         call self%elliptic%setup(grid=self%adam%grid, field=self%adam%field, isolated=.false., path=ELISHA_PATH_SPECTRAL, &
                                  bc=kinds, dg_order=self%fdv_order)
         work = 0._R8P
         call self%elliptic%solve(field=self%adam%field, q=f, iv=c, factor=1._R8P, phi=work)
         phi(c,:,:,:,:) = work
         if (mpih%myrank == 0_I4P) then
            d = self%elliptic%diagnostics()
            if (d%pcg) then
               call mpih%print_message('elliptic t0 solve, '//label//' component '//trim(str(c,.true.))//': '// &
                                       trim(str(d%iterations,.true.))//' CG iterations, residual '//trim(str(d%residual)))
            else
               call mpih%print_message('elliptic t0 solve, '//label//' component '//trim(str(c,.true.))//': direct FFT')
            endif
         endif
      enddo
      call self%elliptic%release ! the plans and the global arrays are not needed after t0
      endsubroutine solve_time_zero

      subroutine remove_singular_mean(f, mu)
      !< Remove the volume mean of the forcing of each vector-potential component that has no Dirichlet face.
      !< A PEC face normal to d makes A_d even (Neumann) there, a PEC face normal to another axis makes it odd (Dirichlet):
      !< with only periodic and PEC-normal-to-d faces the problem for A_d is singular, solvable only for a zero-mean forcing.
      !< The uniform current along d has no magnetostatic field (it is displacement current, eps0 dE_d/dt = -<J_d>), so
      !< dropping it leaves B unchanged; the current itself stays in q. The volume mean is the exact compatibility condition
      !< on a uniform grid; with AMR the composite operator is not symmetric and it is an approximation. Every rank calls it.
      real(R8P), intent(inout) :: f(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Forcing, -mu J.
      real(R8P), intent(in)    :: mu                                            !< Magnetic permeability scale.
      character(len=1), parameter :: AXIS(3) = ['x', 'y', 'z']                 !< Axis names.
      logical                  :: singular(3)                                   !< Components without Dirichlet face.
      real(R8P)                :: sums(7)                                       !< Volume, sum of f dV, sum of f^2 dV.
      real(R8P)                :: dv                                            !< Cell volume.
      real(R8P)                :: f_mean, f_rms                                 !< Mean and rms of the forcing.
      character(len=:), allocatable :: units                                    !< Current density units.
      integer(I4P)             :: d, face, b                                    !< Counters.

      singular = all(elliptic_bc_type == ELL_BC_PERIODIC .or. elliptic_bc_type == ELL_BC_PEC)
      do face=1, 6
         if (elliptic_bc_type(face) == ELL_BC_PEC) then
            do d=1, 3
               if ((face + 1) / 2 /= d) singular(d) = .false.
            enddo
         endif
      enddo
      if (.not.any(singular)) return
      sums = 0._R8P
      do b=1, self%blocks_number
         dv = product(self%adam%field%dxyz(1:3,b))
         sums(1) = sums(1) + dv * self%ni * self%nj * self%nk
         do d=1, 3
            sums(1+d) = sums(1+d) + dv * sum(f(d,1:self%ni,1:self%nj,1:self%nk,b))
            sums(4+d) = sums(4+d) + dv * sum(f(d,1:self%ni,1:self%nj,1:self%nk,b)**2)
         enddo
      enddo
      call MPI_ALLREDUCE(MPI_IN_PLACE, sums, 7, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
      units = ' A/m^2'
      if (is_adim_model(self%physics%physical_model)) units = ' (non-dimensional)'
      do d=1, 3
         if (.not.singular(d)) cycle
         f_mean = sums(1+d) / sums(1)
         f_rms = sqrt(sums(4+d) / sums(1))
         f(d,1:self%ni,1:self%nj,1:self%nk,1:self%blocks_number) = &
            f(d,1:self%ni,1:self%nj,1:self%nk,1:self%blocks_number) - f_mean
         call mpih%print_message('B elliptic t0: component '//AXIS(d)//' has no Dirichlet face, removed <J_'//AXIS(d)// &
                                 '> = '//trim(str(-f_mean / mu))//units//' (|<J_'//AXIS(d)//'>|/rms(J_'//AXIS(d)//  &
                                 ') = '//trim(str(abs(f_mean) / max(f_rms, tiny(1._R8P))))//')')
      enddo
      endsubroutine remove_singular_mean

      subroutine impose_isolated_mean(increment_scale)
      !< `[PIC] elliptic_initialization_closure = isolated`: set the transverse mean (k_perp = 0) of the field the solve
      !< added to that of the same sources in open space along the non-periodic axis n.
      !<
      !< With the other axes periodic (or null) and PEC faces normal to n, the mean mode of the PEC cavity is 1-D, and
      !< the solve fixes its two free invariants to zero (grounded): the potential difference between the walls,
      !< <D_n> = 0, and the trapped flux, <B_t> = 0. In open space the 1-D field is the half difference of the source
      !< integrated from either side, D_n(x) = (int_-inf^x rho - int_x^+inf rho)/2, whose mean over the domain is
      !< <D_n> = -sum rho (x_n - x_mid) dV / V (x_mid the domain centre, V its volume), with a net charge too. From
      !< n x dB/dx_n = mu J, likewise <B_t> = mu n x M with M = sum J (x_n - x_mid) dV / V. The mean of the increment is
      !< set to it by a uniform shift of D_n (B_t): the IC field in q keeps its own mean. A uniform field has no
      !< divergence nor curl and is even about a PEC face for D_n and B_t, the reflection PRISM's PEC ghosts make, so the
      !< boundary cells stay as consistent as with the grounded closure. Only the mean mode is open: the modes
      !< k_perp /= 0 keep the images in the walls, off open space by about e^(-k_perp d) at a distance d. The grid is
      !< uniform (refined grids are refused above). Every rank calls it.
      real(R8P), intent(in)       :: increment_scale !< Increment added to q per unit of buffer(5:7): -eps for D, 1 for B.
      character(len=1), parameter :: AXIS(3) = ['x', 'y', 'z'] !< Axis names.
      character(len=1)            :: field_name      !< D or B.
      integer(I4P)                :: n               !< Non-periodic axis.
      integer(I4P)                :: d, e, b, i, j, k !< Counters.
      real(R8P)                   :: sums(7)         !< Volume, sum source (x_n - x_mid) dV, sum increment dV.
      real(R8P)                   :: inc_max         !< max|increment| over the interior cells.
      real(R8P)                   :: x_mid           !< Domain centre along n.
      real(R8P)                   :: dv              !< Cell volume.
      real(R8P)                   :: w               !< (x_n - x_mid) dV.
      real(R8P)                   :: moment(3)       !< sum source (x_n - x_mid) dV / V.
      real(R8P)                   :: mean_open(3)    !< Mean of the open-space field.
      real(R8P)                   :: shift(3)        !< Uniform shift of the increment.
      logical                     :: corrected(3)    !< Components set: D_n, or the two B_t.

      field_name = merge('D', 'B', ivar == VAR_DX)
      n = 0_I4P
      do d=1, 3
         if (self%adam%grid%null_xyz(d)) cycle
         if (all(elliptic_bc_type(2*d-1:2*d) == ELL_BC_PERIODIC)) cycle
         if (n /= 0_I4P .or. any(elliptic_bc_type(2*d-1:2*d) /= ELL_BC_PEC)) then
            n = -1_I4P
            exit
         endif
         n = d
      enddo
      if (n <= 0_I4P) call mpih%error_stop(msg=': [PIC].(elliptic_initialization_closure) = '//ELLIPTIC_CLOSURE_ISOLATED// &
         ' needs one non-periodic axis with PEC faces, the others periodic or null, for the mean fields of the PEC '//     &
         'cavity to be 1-D (the '//field_name//' solve has the elliptic BC types '//trim(str(elliptic_bc_type))//')')
      x_mid = 0.5_R8P * (self%adam%grid%domain_emin(n) + self%adam%grid%domain_emax(n))
      sums = 0._R8P
      inc_max = 0._R8P
      do b=1, self%blocks_number
         dv = product(self%adam%field%dxyz(1:3,b))
         do k=1, self%nk
            do j=1, self%nj
               do i=1, self%ni
                  select case(n)
                  case(1)
                     w = (self%adam%field%x_cell(i,b) - x_mid) * dv
                  case(2)
                     w = (self%adam%field%y_cell(j,b) - x_mid) * dv
                  case default
                     w = (self%adam%field%z_cell(k,b) - x_mid) * dv
                  endselect
                  sums(1) = sums(1) + dv
                  if (ivar == VAR_DX) then
                     sums(2) = sums(2) + self%q(ind,i,j,k,b) * w
                  else
                     sums(2:4) = sums(2:4) + self%q(self%physics%var_Jx:self%physics%var_Jz,i,j,k,b) * w
                  endif
                  sums(5:7) = sums(5:7) + increment_scale * self%divergence(5:7,i,j,k,b) * dv
                  inc_max = max(inc_max, maxval(abs(increment_scale * self%divergence(5:7,i,j,k,b))))
               enddo
            enddo
         enddo
      enddo
      call MPI_ALLREDUCE(MPI_IN_PLACE, sums, 7, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
      call MPI_ALLREDUCE(MPI_IN_PLACE, inc_max, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)
      mean_open = 0._R8P
      corrected = .false.
      if (ivar == VAR_DX) then
         moment = [sums(2) / sums(1), 0._R8P, 0._R8P]
         mean_open(n) = -moment(1)
         corrected(n) = .true.
      else
         moment = sums(2:4) / sums(1)
         d = mod(n, 3_I4P) + 1_I4P ! (n, d, e) cyclic: n x M = M_d e_e - M_e e_d
         e = mod(d, 3_I4P) + 1_I4P
         mean_open(d) = -mu_scale * moment(e)
         mean_open(e) =  mu_scale * moment(d)
         corrected = .true.
         corrected(n) = .false.
      endif
      shift = 0._R8P
      where (corrected) shift = mean_open - sums(5:7) / sums(1)
      do b=1, self%blocks_number
         do k=1, self%nk
            do j=1, self%nj
               do i=1, self%ni
                  self%q(ivar:ivar+2,i,j,k,b) = self%q(ivar:ivar+2,i,j,k,b) + shift
               enddo
            enddo
         enddo
      enddo
      if (mpih%myrank == 0_I4P) then
         do d=1, 3
            if (.not.corrected(d)) cycle
            call mpih%print_message(field_name//' elliptic t0, isolated closure along '//AXIS(n)//': <'//field_name// &
               '_'//AXIS(d)//'> of the solve '//trim(str(sums(4+d) / sums(1)))//' -> '//trim(str(mean_open(d)))//  &
               ', shift '//trim(str(shift(d)))//' (|shift|/max|increment| = '//                                     &
               trim(str(abs(shift(d)) / max(inc_max, tiny(1._R8P))))//')')
         enddo
      endif
      endsubroutine impose_isolated_mean

      subroutine check_charge_null_modes(f)
      !< Measure the part of the charge forcing in the null space of D(G) for phi, which the solve cannot reach (ELISHA
      !< drops it): the modes chi = (-1)^(a1 i + a2 j + a3 k), a_d among the parities axis d admits: periodic 0 (the mean)
      !< and 1 (the checkerboard, global cell count even), PEC 1 (phi odd about the face), a null axis 0. A Dirichlet or
      !< exact/open face makes D(G) nonsingular: nothing to check. sum_m |<f,chi_m>|/N bounds the div D - rho left after
      !< the correction; it is reported relative to max|f|. Above NULL_MODES_TOL the mean (a net charge without a
      !< Dirichlet face) is warned; the checkerboard is warned with an unfiltered deposit, while a matched current deposits
      !< rho = P rho^P with P(pi) = 0 along every axis, so a checkerboard there is a deposit error and stops the run.
      !< Every rank calls it.
      real(R8P), intent(in)   :: f(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Forcing, -rho/eps.
      real(R8P), parameter    :: NULL_MODES_TOL = 1e-12_R8P                     !< Tolerance relative to max|f|.
      logical                 :: parity(0:1,3)   !< Parities admitted by each axis.
      logical                 :: matched         !< Matched current: rho filtered by P.
      integer(I4P)            :: n(3)            !< Block cells per axis.
      integer(I4P)            :: nglob(3)        !< Global cells per axis.
      integer(I4P)            :: g0(3)           !< Global index of the cell before the first of a block.
      integer(I4P)            :: a(3,0:7)        !< Mode parities.
      integer(I4P)            :: level           !< Block level (the grid is uniform).
      integer(I4P)            :: d, m, b, i, j, k !< Counters.
      real(R8P)               :: sums(0:7)       !< Projections <f,chi_m>.
      real(R8P)               :: f_max           !< max|f|.
      real(R8P)               :: mean, checker   !< Dropped parts, relative to max|f|.

      parity = .false.
      do d=1, 3
         if (self%adam%grid%null_xyz(d)) then
            parity(0,d) = .true.
         elseif (all(elliptic_bc_type(2*d-1:2*d) == ELL_BC_PERIODIC)) then
            parity(0,d) = .true.
            parity(1,d) = .true. ! the even global count is checked below
         elseif (all(elliptic_bc_type(2*d-1:2*d) == ELL_BC_PEC)) then
            parity(1,d) = .true.
         else
            return ! a Dirichlet or exact/open face: D(G) is nonsingular
         endif
      enddo
      n = [self%ni, self%nj, self%nk]
      level = 0_I4P
      do b=1, self%blocks_number
         level = max(level, self%adam%field%coordinates(4,b))
      enddo
      call MPI_ALLREDUCE(MPI_IN_PLACE, level, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, mpih%error)
      nglob = n * nint((self%adam%grid%domain_emax - self%adam%grid%domain_emin) / self%adam%grid%block_dxyz(:,level))
      do d=1, 3
         if (.not.self%adam%grid%null_xyz(d) .and. mod(nglob(d), 2_I4P) /= 0_I4P) parity(1,d) = .false.
      enddo
      do m=0, 7
         a(:,m) = [mod(m,2), mod(m/2,2), mod(m/4,2)]
      enddo
      sums = 0._R8P
      f_max = 0._R8P
      do b=1, self%blocks_number
         g0 = self%adam%field%coordinates(1:3,b) * n
         do k=1, self%nk
            do j=1, self%nj
               do i=1, self%ni
                  do m=0, 7
                     if (mod(a(1,m)*(g0(1)+i) + a(2,m)*(g0(2)+j) + a(3,m)*(g0(3)+k), 2) == 0) then
                        sums(m) = sums(m) + f(1,i,j,k,b)
                     else
                        sums(m) = sums(m) - f(1,i,j,k,b)
                     endif
                  enddo
                  f_max = max(f_max, abs(f(1,i,j,k,b)))
               enddo
            enddo
         enddo
      enddo
      call MPI_ALLREDUCE(MPI_IN_PLACE, sums, 8, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
      call MPI_ALLREDUCE(MPI_IN_PLACE, f_max, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)
      if (f_max <= 0._R8P) return
      mean = 0._R8P
      checker = 0._R8P
      do m=0, 7
         if (.not.(parity(a(1,m),1) .and. parity(a(2,m),2) .and. parity(a(3,m),3))) cycle
         if (m == 0) then
            mean = abs(sums(m)) / real(product(nglob), R8P) / f_max
         else
            checker = checker + abs(sums(m)) / real(product(nglob), R8P) / f_max
         endif
      enddo
      matched = trim(self%pic%current_weighting_model) == CONSERVING_CURRENT_WEIGHTING_MODEL .and. &
                self%pic%matched_current()
      if (mpih%myrank == 0_I4P) call mpih%print_message('D elliptic t0: rho in the null space of D(G), relative to '// &
         'max|rho|: mean '//trim(str(mean))//', checkerboard '//trim(str(checker)))
      if (checker > NULL_MODES_TOL) then
         if (matched) call mpih%error_stop(msg=': D elliptic t0: the checkerboard of rho is '//trim(str(checker))// &
            ' of max|rho| with the matched current '//self%pic%conserving_solver_name()//', whose filter P removes it'// &
            ' (P(pi) = 0): the filtered deposit is wrong')
         if (mpih%myrank == 0_I4P) call mpih%print_message('WARNING: D elliptic t0: the checkerboard of rho ('// &
            trim(str(checker))//' of max|rho|) is out of reach of D(G) and dropped: div D - rho keeps it after t0 '// &
            '(an unfiltered deposit; a matched current, totorica or esirkepov_Q<N>, removes it)')
      endif
      if (mean > NULL_MODES_TOL .and. mpih%myrank == 0_I4P) call mpih%print_message('WARNING: D elliptic t0: '// &
         'the net charge ('//trim(str(mean))//' of max|rho| as mean density) has no solution without a Dirichlet face '// &
         'and is dropped: div D - rho keeps it after t0')
      endsubroutine check_charge_null_modes
   endsubroutine impose_pic_fields_time_zero

   function global_max(local) result(global)
   !< Return the maximum of `local` over all MPI ranks; every rank must call it.
   !< The elliptic convergence tests used it (issue #84): a rank-local test let ranks leave the elliptic iterations at
   !< different counts, and the inter-block ghost exchange of the next sweep then waited forever on the ranks that left.
   real(R8P), intent(in) :: local  !< This rank's value.
   real(R8P)             :: global !< Maximum over all ranks.
   integer(I4P)          :: ierr   !< MPI error flag.

   call MPI_ALLREDUCE(local, global, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, ierr)
   endfunction global_max

   subroutine print_source_progress(label, progress_done, progress_total, last_percent)
   character(*), intent(in)    :: label
   integer(I4P), intent(in)    :: progress_done
   integer(I4P), intent(in)    :: progress_total
   integer(I4P), intent(inout) :: last_percent
   integer(I4P), parameter     :: progress_step = 10_I4P
   integer(I4P)                :: percent

   if (progress_total <= 0_I4P) return
   percent = int(100._R8P * real(progress_done, R8P) / real(progress_total, R8P), I4P)
   percent = max(0_I4P, min(100_I4P, percent))
   if (progress_done >= progress_total) percent = 100_I4P

   if (percent == 0_I4P .or. percent == 100_I4P .or. percent >= last_percent + progress_step) then
      call mpih%print_message(trim(label)//': '//trim(str(percent))//'%')
      last_percent = percent
   endif
   endsubroutine print_source_progress

   subroutine set_helicon_coil(self, n)
   !< Set helicon coil.
   class(prism_common_object), intent(inout) :: self                                    !< Cpu object.
   integer(I4P),               intent(in)    :: n                                       !< Coil number.
   real(R8P), allocatable                    :: A(:,:,:,:,:)                            !< Total coil vector potential field.
   real(R8P), allocatable                    :: J_vec_buffer(:,:,:,:,:)                 !< Buffer variable for self%coil%J_vec.
   real(R8P)                                 :: r_p1, theta_p1, csi_p1 !< Cylindrical coordinates of the first coil point.
   real(R8P)                                 :: r_p2, theta_p2, csi_p2 !< Cylindrical coordinates of the second coil point.
   real(R8P)                                 :: theta_p1_prime, theta_p2_prime          !< Coordinata azimuthale da atan2
   real(R8P)                                 :: theta_c
   real(R8P)                                 :: dtheta_seg                              !<Delta teta tra due punti della spira
   real(R8P), allocatable                    :: s_map(:), csi_map(:) !< Coordinate dei punti nella spira nel piano cilindrico
      !< srotolato s=R*theta; csi = axial
   real(R8P)                                 :: area_signed, eta
   real(R8P)                                 :: x_p1, y_p1, z_p1
   real(R8P)                                 :: x_p2, y_p2, z_p2
   integer(I4P)                              :: b,i,j,k,p                               !< Counters.
   real(R8P), allocatable                    :: Ae(:,:,:,:)  !< Potential of one block, extended along the
                                                             !< face normals for the ghost-face curls.
   real(R8P)                                 :: lo(3), hi(3) !< Reach box of a block.
   integer(I4P)                              :: progress_done, progress_total, progress_percent
   character(len=:), allocatable             :: progress_label

   ! Associate grid, field, and coil data.
   associate(blocks_number=>self%adam%field%blocks_number, ni=>self%adam%grid%ni, nj=>self%adam%grid%nj,      &
             nk=>self%adam%grid%nk, ngc=>self%adam%grid%ngc, x_c=>self%coil%x_center(n),                      &
             y_c=>self%coil%y_center(n), z_c=>self%coil%z_center(n), normal=>self%coil%normal(n),             &
             Radius=>self%coil%r_coil(n), N_points=>self%coil%N_points(n),                                    &
             nb=>self%adam%field%nb, x_cell=>self%adam%field%x_cell, y_cell=>self%adam%field%y_cell,          &
             z_cell=>self%adam%field%z_cell, sigma=>self%coil%sigma(n), J_vec=>self%coil%J_vec,               &
             dxyz=>self%adam%field%dxyz, hs=>self%fdv_half_stencil)
   
   allocate(A(1:3,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:nb))
   A(:,:,:,:,:) = 0.0_R8P
   allocate(s_map(1:N_points))
   allocate(csi_map(1:N_points))

   allocate(J_vec_buffer(1:3,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:nb))
   J_vec_buffer(:,:,:,:,:) = 0.0_R8P

   do p=1, N_points-1 !Porto tutto in coordinate locali e coordinate cilindriche, per poi mappare tutto nel piano srotolato (s,csi)
      x_p1 = self%coil%x_points(n,p)
      y_p1 = self%coil%y_points(n,p)
      z_p1 = self%coil%z_points(n,p)
      x_p2 = self%coil%x_points(n,p+1)
      y_p2 = self%coil%y_points(n,p+1)
      z_p2 = self%coil%z_points(n,p+1)

      call cartesian_to_cylindrical(x=x_p1, y=y_p1, z=z_p1, x_c=x_c, y_c=y_c, &
                           z_c=z_c, normal=normal, r=r_p1, theta=theta_p1_prime, axial=csi_p1)
      call cartesian_to_cylindrical(x=x_p2, y=y_p2, z=z_p2, x_c=x_c, y_c=y_c, &
                           z_c=z_c, normal=normal, r=r_p2, theta=theta_p2_prime, axial=csi_p2)

      !Diagnostic
      dtheta_seg = wrap_to_pi(theta_p2_prime-theta_p1_prime)
      if (abs(r_p1-Radius)>1.0E-6_R8P .or. abs(r_p2-Radius)>1.0E-6_R8P) then
         print '(A)', mpih%myrankstr//'helicon cylinder-surface diagnostic'
         print '(A)', mpih%myrankstr//'  coil: '//trim(str(n,.true.))//', segment: '//trim(str(p,.true.))
         print '(A)', mpih%myrankstr//'  normal: '//trim(normal)
         print '(A)', mpih%myrankstr//'  center: '//trim(str(x_c))//', '//trim(str(y_c))//', '//trim(str(z_c))
         print '(A)', mpih%myrankstr//'  expected radius: '//trim(str(Radius))
         print '(A)', mpih%myrankstr//'  p1: '//trim(str(x_p1))//', '//trim(str(y_p1))//', '//trim(str(z_p1))
         print '(A)', mpih%myrankstr//'  p1 radius: '//trim(str(r_p1))//', diff: '//trim(str(abs(r_p1-Radius)))
         print '(A)', mpih%myrankstr//'  p2: '//trim(str(x_p2))//', '//trim(str(y_p2))//', '//trim(str(z_p2))
         print '(A)', mpih%myrankstr//'  p2 radius: '//trim(str(r_p2))//', diff: '//trim(str(abs(r_p2-Radius)))
         call mpih%error_stop(msg=mpih%myrankstr & 
               //'prism_common_object%set_helicon_coil: error, coil points are not on cylinder surface')
      elseif (abs(dtheta_seg) < 1.0E-6_R8P .and. abs(csi_p1-csi_p2) < 1.0E-6_R8P) then
         call mpih%error_stop(msg=mpih%myrankstr &
               //'prism_common_object%set_helicon_coil: error, coil points are coincident')
      elseif (abs(dtheta_seg) > PI*179.0_R8P/180.0_R8P) then
         call mpih%error_stop(msg=mpih%myrankstr//&
         'prism_common_object%set_helicon_coil: error, & 
            coil points are too far in the azimuthal direction, add an intermediate point!')
      endif

      if (p == 1) then
         theta_p1 = theta_p1_prime
         dtheta_seg = wrap_to_pi(theta_p2_prime-theta_p1_prime)
         theta_p2 = theta_p1 + dtheta_seg
      else
         dtheta_seg = wrap_to_pi(theta_p1_prime - s_map(p-1)/Radius)
         theta_p1 = s_map(p-1)/Radius + dtheta_seg
         dtheta_seg = wrap_to_pi(theta_p2_prime-theta_p1)
         theta_p2 = theta_p1 + dtheta_seg
      endif
      s_map(p)     = Radius*theta_p1
      s_map(p+1)   = Radius*theta_p2
      csi_map(p)   = csi_p1
      csi_map(p+1) = csi_p2
   enddo

   !Definisco il verso della corrente con area firmata
   area_signed = compute_signed_area(N_points=N_points, x_points=s_map, y_points=csi_map)
   eta = sign(1.0_R8P, area_signed)
   theta_c = 0.5_R8P * (minval(s_map/Radius) + maxval(s_map/Radius))

   progress_done = 0_I4P
   progress_total = blocks_number + 1_I4P
   progress_percent = -10_I4P
   progress_label = 'source coil '//trim(str(n,.true.))//' helicon'
   call print_source_progress(label=progress_label, progress_done=progress_done, &
                              progress_total=progress_total, last_percent=progress_percent)

   ! Per block: the potential on the cells and on the extensions the ghost-face curls read, the curls of the face ghosts
   ! (compute_curl covers the interior only). Blocks out of the reach of the coil keep A = 0 and J = 0: the radial window
   ! is saturated there, or chi is exactly 0.
   allocate(Ae(1:3,1-ngc-hs:ni+ngc+hs,1-ngc-hs:nj+ngc+hs,1-ngc-hs:nk+ngc+hs))
   do b=1, blocks_number
      call coil_block_box(ngc=ngc, ni=ni, nj=nj, nk=nk, x_cell=x_cell(:,b), y_cell=y_cell(:,b), z_cell=z_cell(:,b), &
                          dxyz=dxyz(:,b), reach=2_I4P*hs, lo=lo, hi=hi)
      if (helicon_block_active(lo=lo, hi=hi, x_c=x_c, y_c=y_c, z_c=z_c, normal=normal, Radius=Radius, sigma=sigma, &
                               csi_min=minval(csi_map), csi_max=maxval(csi_map))) then
         call helicon_coil_block_A(hs=hs, ngc=ngc, ni=ni, nj=nj, nk=nk, x_cell=x_cell(:,b), y_cell=y_cell(:,b),      &
                                   z_cell=z_cell(:,b), dxyz=dxyz(:,b), x_c=x_c, y_c=y_c, z_c=z_c, normal=normal,     &
                                   Radius=Radius, N_points=N_points, s_map=s_map, csi_map=csi_map, eta=eta,          &
                                   theta_c=theta_c, sigma=sigma, Ae=Ae)
         A(:,:,:,:,b) = Ae(:,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc)
         call coil_face_ghost_curl(fdv_scheme=self%fdv_scheme, hs=hs, ngc=ngc, ni=ni, nj=nj, nk=nk, dxyz=dxyz(:,b), &
                                   Ae=Ae, Jb=J_vec_buffer(:,:,:,:,b))
      endif
      progress_done = progress_done + 1_I4P
      call print_source_progress(label=progress_label, progress_done=progress_done, &
                                 progress_total=progress_total, last_percent=progress_percent)
   enddo
   call self%compute_curl(hs=hs, ivar=1_I4P, q=A, curl=J_vec_buffer)
   progress_done = progress_done + 1_I4P
   call print_source_progress(label=progress_label, progress_done=progress_done, &
                              progress_total=progress_total, last_percent=progress_percent)

   do b=1, blocks_number
      do k=1-ngc, nk+ngc
         do j=1-ngc, nj+ngc
            do i=1-ngc, ni+ngc
               if (maxval(abs(J_vec_buffer(:,i,j,k,b))) < 1.0e-12_R8P) then
                  J_vec_buffer(:,i,j,k,b) = 0.0_R8P
               endif
            enddo
         enddo
      enddo
   enddo

   J_vec(1:3,:,:,:,:,n) = J_vec_buffer
   endassociate

   call compute_Helicon_coil_amplitude(I_target = self%coil%A(n), radius = self%coil%r_coil(n), &
                                       sigma = self%coil%sigma(n), n=n,                         &
                                       amplitude = self%coil%coil_amplitude(n))
   call self%compute_helicon_current_flux_segments(coil_id=n)
   endsubroutine set_helicon_coil

   subroutine compute_Helicon_coil_amplitude(I_target, radius, sigma, n, amplitude)
   !< Compute amplitude correction for helicon coil
   real(R8P),    intent(in)  :: I_target
   real(R8P),    intent(in)  :: radius
   real(R8P),    intent(in)  :: sigma
   integer(I4P), intent(in)  :: n
   real(R8P),    intent(out) :: amplitude
   real(R8P), parameter      :: wire_support_sigma = 8.0_R8P
   real(R8P)                 :: rb, ra
   real(R8P)                 :: r1, r2
   real(R8P)                 :: flux
   real(R8P)                 :: P1, P2, P3, P4

   rb = radius + wire_support_sigma*sigma
   ra = max(0.0_R8P, radius - wire_support_sigma*sigma)
   r1 = radius - sigma
   r2 = radius + sigma

   P1 = erf_primitive_function(s=rb, mu=r1, sigma=sigma)
   P2 = erf_primitive_function(s=ra, mu=r1, sigma=sigma)
   P3 = erf_primitive_function(s=rb, mu=r2, sigma=sigma)
   P4 = erf_primitive_function(s=ra, mu=r2, sigma=sigma)
   flux = (0.5_R8P*(P1-P2-P3+P4))
   amplitude = I_target/flux

   print '(A)', mpih%myrankstr//'Current before correction: '//trim(str(flux*I_target))
   print '(A)', mpih%myrankstr//trim(str(I_target))//' Amplitude A('//trim(str(n))//') before correction'
   print '(A)', mpih%myrankstr//'Helicon amplitude radial support: ['//trim(str(ra))//', '//trim(str(rb))//']'
   print '(A)', mpih%myrankstr//'Amplitude scaling factor: '//trim(str(1/flux))
   print '(A)', mpih%myrankstr//trim(str(amplitude))//' Amplitude A('//trim(str(n))//') after correction'
   print '(A)', mpih%myrankstr//'Final coil current '//trim(str(n))//': '//trim(str(amplitude*flux))
   endsubroutine compute_Helicon_coil_amplitude

   function helicon_radial_primitive(r, Radius, sigma) result(G)
   !< Primitive of the radial helicon window.
   !<
   !< G'(r) = W_r(r)
   !<
   !< W_r(r) = 0.5 * [E(r; R - sigma) - E(r; R + sigma)].
   real(R8P), intent(in) :: r
   real(R8P), intent(in) :: Radius
   real(R8P), intent(in) :: sigma
   real(R8P)             :: G

   G = 0.5_R8P * (erf_primitive_function(s=r, mu=Radius-sigma, sigma=sigma) &
                - erf_primitive_function(s=r, mu=Radius+sigma, sigma=sigma))
   endfunction helicon_radial_primitive

   function helicon_coil_chi_at_point(cell_coord, x_c, y_c, z_c, normal, Radius, &
                                   N_points, s_map, csi_map, theta_c, sigma) result(chi)
   !< Helicon/saddle coil inside indicator chi at one point: 1/2 (1 + erf(d/sigma)) of the signed distance d to the
   !< polyline in the unrolled (s, csi) plane, exactly 0 or 1 beyond 8 sigma. The potential is A = eta chi grad(G).
   real(R8P),         intent(in) :: cell_coord(3)                             !< Coordinate cartesiane del punto di valutazione.
   real(R8P),         intent(in) :: x_c                                       !< Coordinata x centro cilindro.
   real(R8P),         intent(in) :: y_c                                       !< Coordinata x centro cilindro.
   real(R8P),         intent(in) :: z_c                                       !< Coordinata z centro cilindro.
   character(len=2 ), intent(in) :: normal                                    !< Asse cilindro.
   real(R8P),         intent(in) :: Radius                                    !< Raggio cilindro.
   integer(I4P),      intent(in) :: N_points                                  !< Numero di punti della spline.
   real(R8P),         intent(in) :: s_map(1:N_points) !< s coordinates of the spline points for the helicon coil case.
   real(R8P),         intent(in) :: csi_map(1:N_points) !< csi coordinates of the spline points for the helicon coil case.
   real(R8P),         intent(in) :: theta_c                 
   real(R8P),         intent(in) :: sigma                                     !< Smearing.
   real(R8P)                     :: r_p, theta_p, theta_p_prime               !< Coordinate del punto in coordinate cilindriche
   real(R8P)                     :: s_p, csi_p !< Coordinate del secondo punto nel s.d.r. sull'asse del cilindro
   real(R8P)                     :: lambda, v_hat(2), p_near(2)               !<
   real(R8P)                     :: d_p, d_p_0, w_n
   real(R8P)                     :: chi
   real(R8P), parameter          :: chi_cut_sigma = 8.0_R8P
   integer(I4P)                  :: p                            !< Counters.
!
   call cartesian_to_cylindrical(x=cell_coord(1), y=cell_coord(2), z=cell_coord(3),                 &
                                            x_c=x_c, y_c=y_c, z_c=z_c,                              &
                                            normal=normal, r=r_p, theta=theta_p_prime, axial=csi_p)
   theta_p = theta_c + wrap_to_pi(theta_p_prime - theta_c)
   s_p = Radius * theta_p
   d_p = huge(1.0_R8P)
   do p=1, N_points-1 !Calcolo distanza minima nel piano
      v_hat  = [s_map(p+1)-s_map(p), csi_map(p+1)-csi_map(p)]
      lambda = dot_product([s_p-s_map(p), csi_p-csi_map(p)], v_hat)/dot_product(v_hat,v_hat)
      lambda = min(1.0_R8P, max(0.0_R8P, lambda))
      p_near = [s_map(p), csi_map(p)] + lambda*v_hat
      d_p_0  = sqrt((s_p - p_near(1))**2 + (csi_p - p_near(2))**2)
      if (d_p_0 < d_p) then
         d_p = d_p_0
      endif
   enddo
   !Calcolo segno distanza firmata
   w_n = compute_windings_number(N_points=N_points, x_points=s_map, y_points=csi_map, coord=[s_p, csi_p])
   if (w_n == 0.0_R8P) then !Il punto è fuori la superficie racchiusa dalla spezzata
      d_p = -d_p
   endif
   !definisco funzioni per il calcolo del campo ausiliario
   if (d_p >= chi_cut_sigma*sigma) then
      chi = 1.0_R8P
   elseif (d_p <= -chi_cut_sigma*sigma) then
      chi = 0.0_R8P
   else
      chi = 0.5_R8P * (1.0_R8P + erf_function(s=d_p, mu=0.0_R8P, sigma=sigma))
   endif
   endfunction helicon_coil_chi_at_point

   pure subroutine cartesian_to_cylindrical(x, y, z, x_c, y_c, z_c, normal, r, theta, axial)
   !< Convert cartesian coordinates to cylindrical coordinates with respect to the coil center and normal direction.
   real(R8P),         intent(in)  :: x, y, z          !< Cartesian coordinates.
   real(R8P),         intent(in)  :: x_c, y_c, z_c    !< Coil center coordinates.
   character(len=2 ), intent(in)  :: normal           !< Normal direction.
   real(R8P),         intent(out) :: r, theta, axial  !< Cylindrical coordinates.

   ! Compute the cylindrical coordinates based on the normal direction.
   select case (normal)
   case (NORMAL_P_X, NORMAL_M_X)
      r = sqrt((y - y_c)**2 + (z - z_c)**2)
      theta = atan2(z - z_c, y - y_c)
      if (theta < 0.0_R8P) theta = theta + 2.0_R8P*PI
      axial = x - x_c
   case (NORMAL_P_Y, NORMAL_M_Y)
      r = sqrt((x - x_c)**2 + (z - z_c)**2)
      theta = atan2(x - x_c, z - z_c)
      if (theta < 0.0_R8P) theta = theta + 2.0_R8P*PI
      axial = y - y_c
   case (NORMAL_P_Z, NORMAL_M_Z)
      r = sqrt((x - x_c)**2 + (y - y_c)**2)
      theta = atan2(y - y_c, x - x_c)
      if (theta < 0.0_R8P) theta = theta + 2.0_R8P*PI
      axial = z - z_c
   endselect
   endsubroutine cartesian_to_cylindrical

   pure subroutine cylindrical_to_cartesian(r, theta, axial, x_c, y_c, z_c, normal, x, y, z)
   !< Convert cylindrical coordinates to cartesian coordinates with respect to the coil center and normal direction.
   real(R8P),         intent(in)  :: r, theta, axial
   real(R8P),         intent(in)  :: x_c, y_c, z_c
   character(len=2 ), intent(in)  :: normal
   real(R8P),         intent(out) :: x, y, z

   select case (normal)

   case (NORMAL_P_X, NORMAL_M_X)
      x = x_c + axial
      y = y_c + r*cos(theta)
      z = z_c + r*sin(theta)

   case (NORMAL_P_Y, NORMAL_M_Y)
      x = x_c + r*sin(theta)
      y = y_c + axial
      z = z_c + r*cos(theta)

   case (NORMAL_P_Z, NORMAL_M_Z)
      x = x_c + r*cos(theta)
      y = y_c + r*sin(theta)
      z = z_c + axial

   endselect
   endsubroutine cylindrical_to_cartesian

   pure subroutine cylindrical_vector_to_cartesian(A_r, A_theta, A_axial, theta, normal, A_x, A_y, A_z)
   !< Convert cylindrical vector A components to cartesian vector components.
   real(R8P),         intent(in)  :: A_r, A_theta, A_axial
   real(R8P),         intent(in)  :: theta
   character(len=2 ), intent(in)  :: normal
   real(R8P),         intent(out) :: A_x, A_y, A_z

   select case (normal)
   case (NORMAL_P_X, NORMAL_M_X)
   ! axis = x
   ! e_r     =  cos(theta) e_y + sin(theta) e_z
   ! e_theta = -sin(theta) e_y + cos(theta) e_z
   A_x = A_axial
   A_y = A_r*cos(theta) - A_theta*sin(theta)
   A_z = A_r*sin(theta) + A_theta*cos(theta)
   case (NORMAL_P_Y, NORMAL_M_Y)
   ! axis = y
   ! e_r     =  cos(theta) e_z + sin(theta) e_x
   ! e_theta = -sin(theta) e_z + cos(theta) e_x
   A_x = A_r*sin(theta) + A_theta*cos(theta)
   A_y = A_axial
   A_z = A_r*cos(theta) - A_theta*sin(theta)
   case (NORMAL_P_Z, NORMAL_M_Z)
   ! axis = z
   ! e_r     =  cos(theta) e_x + sin(theta) e_y
   ! e_theta = -sin(theta) e_x + cos(theta) e_y
   A_x = A_r*cos(theta) - A_theta*sin(theta)
   A_y = A_r*sin(theta) + A_theta*cos(theta)
   A_z = A_axial
   endselect
   endsubroutine cylindrical_vector_to_cartesian

   pure elemental function wrap_to_pi(alpha) result(alpha_w)
   !< Wrap angle to [-pi, pi).
   real(R8P), intent(in) :: alpha
   real(R8P)             :: alpha_w
   real(R8P), parameter  :: twopi = 2.0_R8P*PI

   alpha_w = modulo(alpha + PI, twopi) - PI
   endfunction wrap_to_pi

   function compute_signed_area(N_points, x_points, y_points) result(signed_area)
   !< Compute signed area of a a 2D polygon
   integer(I4P), intent(in) :: N_points
   real(R8P),    intent(in) :: x_points(N_points)
   real(R8P),    intent(in) :: y_points(N_points)
   real(R8P)                :: signed_area
   integer(I4P)             :: p 
   
   signed_area = 0.0_R8P
   do p = 1,N_points-1
      signed_area = signed_area + 0.5*(x_points(p)*y_points(p+1)-x_points(p+1)*y_points(p))
   enddo
   endfunction compute_signed_area

   function compute_windings_number(N_points, x_points, y_points, coord) result(w_n)
   !Compute number of windings of a closed 2D curve around a point using horizontal ray casting
   integer(I4P), intent(in) :: N_points
   real(R8P),    intent(in) :: x_points(N_points)
   real(R8P),    intent(in) :: y_points(N_points)
   real(R8P),    intent(in) :: coord(2)
   real(R8P)                :: w_n
   real(R8P)                :: is_left
   integer(I4P)             :: p

   w_n = 0.0_R8P
   do p = 1,N_points-1
      is_left = (x_points(p+1)-x_points(p))*(coord(2)-y_points(p)) - (coord(1)-x_points(p))*(y_points(p+1)-y_points(p))
      if (y_points(p) <= coord(2)) then
         if (y_points(p+1) > coord(2)) then
            if (is_left > 0.0_R8P) w_n = w_n + 1.0_R8P
         endif
      else
         if (y_points(p+1) <= coord(2)) then
            if (is_left < 0.0_R8P) w_n = w_n - 1.0_R8P
         endif
      endif
   enddo
   endfunction compute_windings_number

   subroutine write_rectangular_current_tab(self, filename, coil_id, current_density, time)
   !< Append numerical per-side rectangular current measured from the analytic J_vec support.
   implicit none
   class(prism_common_object), intent(inout) :: self            !< The equation.
   character(len=*),          intent(in)    :: filename        !< Output file name.
   integer(I4P),              intent(in)    :: coil_id         !< Coil index.
   real(R8P),                 intent(in)    :: current_density !< Current density coefficient.
   real(R8P),                 intent(in)    :: time            !< Current time.
   character(len=1), parameter              :: TAB = achar(9)  !< Tab separator.
   logical                                  :: exists          !< File-exists flag.
   integer(I4P)                             :: iu, ios, p      !< File unit, status, counter.

   if (mpih%myrank == 0_I4P) then
      inquire(file=trim(filename), exist=exists)
      open(newunit=iu, file=trim(filename), status='unknown', action='write', &
           form='formatted', position='append', iostat=ios)
      if (ios /= 0_I4P) then
         write(*,'(A,I0)') 'write_rectangular_current_tab: open() failed, iostat=', ios
         error stop
      endif
      if (.not. exists) then
         write(iu,'(A)', advance='no') 'time'
         do p = 1_I4P, 4_I4P
            write(iu,'(A,A,I0)', advance='no') TAB, 'side_', p
         enddo
         write(iu,*)
      endif
      write(iu,'(ES24.16)', advance='no') time
      do p = 1_I4P, 4_I4P
         write(iu,'(A,ES24.16)', advance='no') TAB, current_density * self%coil%rectangular_current_flux(p, coil_id)
      enddo
      write(iu,*)
      flush(iu)
      close(iu)
   endif
   endsubroutine write_rectangular_current_tab

   subroutine write_helicon_current_tab(self, filename, coil_id, current_density, time)
   !< Append numerical per-segment helicon current measured from the analytic J_vec support.
   implicit none
   class(prism_common_object), intent(inout) :: self            !< The equation.
   character(len=*),          intent(in)    :: filename        !< Output file name.
   integer(I4P),              intent(in)    :: coil_id         !< Coil index.
   real(R8P),                 intent(in)    :: current_density !< Current density coefficient.
   real(R8P),                 intent(in)    :: time            !< Current time.
   character(len=1), parameter              :: TAB = achar(9)  !< Tab separator.
   integer(I4P)                             :: segments_number !< Number of helicon segments.
   logical                                  :: exists          !< File-exists flag.
   integer(I4P)                             :: iu, ios, p      !< File unit, status, counter.

   segments_number = self%coil%N_points(coil_id) - 1_I4P
   if (segments_number <= 0_I4P) return

   if (mpih%myrank == 0_I4P) then
      inquire(file=trim(filename), exist=exists)
      open(newunit=iu, file=trim(filename), status='unknown', action='write', &
           form='formatted', position='append', iostat=ios)
      if (ios /= 0_I4P) then
         write(*,'(A,I0)') 'write_helicon_current_tab: open() failed, iostat=', ios
         error stop
      endif
      if (.not. exists) then
         write(iu,'(A)', advance='no') 'time'
         do p = 1_I4P, segments_number
            write(iu,'(A,A,I0)', advance='no') TAB, 'segment_', p
         enddo
         write(iu,*)
      endif
      write(iu,'(ES24.16)', advance='no') time
      do p = 1_I4P, segments_number
         write(iu,'(A,ES24.16)', advance='no') TAB, current_density * self%coil%helicon_current_flux(p, coil_id)
      enddo
      write(iu,*)
      flush(iu)
      close(iu)
   endif
   endsubroutine write_helicon_current_tab

   subroutine compute_rectangular_current_flux_sides(self, coil_id, i_dir_n, i_dir_a, i_dir_b, a1, a2, b1, b2, verse)
   !< Numerically measure the current crossing each local side-normal section of a rectangular coil.
   class(prism_common_object), intent(inout) :: self       !< The equation.
   integer(I4P),              intent(in)    :: coil_id    !< Coil index.
   integer(I4P),              intent(in)    :: i_dir_n    !< Coil-normal direction.
   integer(I4P),              intent(in)    :: i_dir_a    !< First in-plane direction.
   integer(I4P),              intent(in)    :: i_dir_b    !< Second in-plane direction.
   real(R8P),                 intent(in)    :: a1, a2     !< Bounds along the local a direction.
   real(R8P),                 intent(in)    :: b1, b2     !< Bounds along the local b direction.
   real(R8P),                 intent(in)    :: verse      !< Coil orientation sign.
   real(R8P), parameter                     :: cut_sigma = 8.0_R8P !< Transverse cutoff in sigma units.
   real(R8P)                                :: coord(3)   !< Cell-center coordinate.
   real(R8P)                                :: x_side(4)  !< Side coordinate on its normal in-plane direction.
   real(R8P)                                :: x_mid(4)   !< Side midpoint on its tangential direction.
   real(R8P)                                :: xi         !< Tangential distance from the side midpoint.
   real(R8P)                                :: normal_dist !< In-plane normal distance from the side.
   real(R8P)                                :: normal_center !< Coil center coordinate along the normal direction.
   real(R8P)                                :: h, weight  !< Slice width and Gaussian delta.
   real(R8P)                                :: t_hat(3,4) !< Side tangents.
   real(R8P)                                :: cell_volume !< Cell volume.
   integer(I4P)                             :: b, i, j, k, p !< Counters.

   associate(ni=>self%adam%grid%ni, nj=>self%adam%grid%nj, nk=>self%adam%grid%nk, &
             blocks_number=>self%adam%field%blocks_number,                       &
             x_c=>self%coil%x_center(coil_id), y_c=>self%coil%y_center(coil_id), &
             z_c=>self%coil%z_center(coil_id), sigma=>self%coil%sigma(coil_id),  &
             x_cell=>self%adam%field%x_cell, y_cell=>self%adam%field%y_cell,     &
             z_cell=>self%adam%field%z_cell, dxyz=>self%adam%field%dxyz,         &
             j_vec=>self%coil%J_vec)

   self%coil%rectangular_current_flux(:, coil_id) = 0.0_R8P

   t_hat = 0.0_R8P
   t_hat(i_dir_a,1) =  verse
   t_hat(i_dir_b,2) =  verse
   t_hat(i_dir_a,3) = -verse
   t_hat(i_dir_b,4) = -verse

   x_side = [b1, a2, b2, a1]
   x_mid  = [0.5_R8P*(a1+a2), 0.5_R8P*(b1+b2), 0.5_R8P*(a1+a2), 0.5_R8P*(b1+b2)]
   select case (i_dir_n)
   case (1_I4P)
      normal_center = x_c
   case (2_I4P)
      normal_center = y_c
   case default
      normal_center = z_c
   endselect

   do p = 1_I4P, 4_I4P
      do b = 1_I4P, blocks_number
         h = minval(dxyz(:,b))
         cell_volume = product(dxyz(:,b))
         do k = 1_I4P, nk
            do j = 1_I4P, nj
               do i = 1_I4P, ni
                  coord = [x_cell(i,b), y_cell(j,b), z_cell(k,b)]
                  select case (p)
                  case (1_I4P, 3_I4P)
                     xi = coord(i_dir_a) - x_mid(p)
                     normal_dist = abs(coord(i_dir_b) - x_side(p))
                  case default
                     xi = coord(i_dir_b) - x_mid(p)
                     normal_dist = abs(coord(i_dir_a) - x_side(p))
                  endselect
                  if (abs(xi) <= 4.0_R8P*h .and. normal_dist <= cut_sigma*sigma .and. &
                      abs(coord(i_dir_n) - normal_center) <= cut_sigma*sigma) then
                     weight = exp(-(xi/h)**2) / (sqrt(PI) * h)
                     self%coil%rectangular_current_flux(p, coil_id) = self%coil%rectangular_current_flux(p, coil_id) + &
                                                                      dot_product(j_vec(:,i,j,k,b,coil_id), t_hat(:,p)) * &
                                                                      weight * cell_volume
                  endif
               enddo
            enddo
         enddo
      enddo
   enddo

   call MPI_ALLREDUCE(MPI_IN_PLACE, self%coil%rectangular_current_flux(1:4_I4P, coil_id), &
                      4_I4P, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   endassociate
   endsubroutine compute_rectangular_current_flux_sides

   subroutine compute_helicon_current_flux_segments(self, coil_id)
   !< Numerically measure the current crossing each local segment-normal section.
   class(prism_common_object), intent(inout) :: self               !< The equation.
   integer(I4P),              intent(in)    :: coil_id            !< Coil index.
   real(R8P), allocatable                   :: s_map(:)          !< Unwrapped azimuthal coil points.
   real(R8P), allocatable                   :: csi_map(:)        !< Unwrapped axial coil points.
   real(R8P)                                :: r_p1, r_p2         !< Endpoint cylindrical radii.
   real(R8P)                                :: theta_p1, theta_p2 !< Endpoint unwrapped angles.
   real(R8P)                                :: theta_p1_prime     !< Endpoint wrapped angle.
   real(R8P)                                :: theta_p2_prime     !< Endpoint wrapped angle.
   real(R8P)                                :: csi_p1, csi_p2     !< Endpoint axial coordinates.
   real(R8P)                                :: dtheta_seg         !< Segment angle increment.
   real(R8P)                                :: x_p1, y_p1, z_p1   !< First endpoint.
   real(R8P)                                :: x_p2, y_p2, z_p2   !< Second endpoint.
   real(R8P)                                :: coord(3)           !< Cell-center coordinate.
   real(R8P)                                :: r_cell             !< Cell cylindrical radius.
   real(R8P)                                :: theta_cell_prime   !< Cell wrapped angle.
   real(R8P)                                :: theta_cell         !< Cell locally unwrapped angle.
   real(R8P)                                :: axial_cell         !< Cell axial coordinate.
   real(R8P)                                :: s_cell             !< Cell unwrapped azimuthal coordinate.
   real(R8P)                                :: ds, da, length     !< Segment tangent data in unrolled plane.
   real(R8P)                                :: s_mid, a_mid       !< Segment midpoint in unrolled plane.
   real(R8P)                                :: theta_mid          !< Segment midpoint angle.
   real(R8P)                                :: xi, normal_dist    !< Local segment coordinates.
   real(R8P)                                :: h, weight          !< Slice width and Gaussian delta.
   real(R8P)                                :: t_hat(3)           !< Segment tangent unit vector.
   real(R8P)                                :: cell_volume        !< Cell volume.
   integer(I4P)                             :: b, i, j, k, p      !< Counters.

   associate(ni=>self%adam%grid%ni, nj=>self%adam%grid%nj, nk=>self%adam%grid%nk, ngc=>self%adam%grid%ngc, &
             blocks_number=>self%adam%field%blocks_number, x_c=>self%coil%x_center(coil_id),              &
             y_c=>self%coil%y_center(coil_id), z_c=>self%coil%z_center(coil_id),                          &
             radius=>self%coil%r_coil(coil_id), normal=>self%coil%normal(coil_id),                        &
             sigma=>self%coil%sigma(coil_id), n_points=>self%coil%N_points(coil_id),                      &
             x_cell=>self%adam%field%x_cell, y_cell=>self%adam%field%y_cell,                              &
             z_cell=>self%adam%field%z_cell, dxyz=>self%adam%field%dxyz, j_vec=>self%coil%J_vec)

   self%coil%helicon_current_flux(:, coil_id) = 0.0_R8P
   allocate(s_map(1:n_points))
   allocate(csi_map(1:n_points))

   do p = 1_I4P, n_points - 1_I4P
      x_p1 = self%coil%x_points(coil_id,p)
      y_p1 = self%coil%y_points(coil_id,p)
      z_p1 = self%coil%z_points(coil_id,p)
      x_p2 = self%coil%x_points(coil_id,p+1_I4P)
      y_p2 = self%coil%y_points(coil_id,p+1_I4P)
      z_p2 = self%coil%z_points(coil_id,p+1_I4P)

      call cartesian_to_cylindrical(x=x_p1, y=y_p1, z=z_p1, x_c=x_c, y_c=y_c, z_c=z_c, &
                                    normal=normal, r=r_p1, theta=theta_p1_prime, axial=csi_p1)
      call cartesian_to_cylindrical(x=x_p2, y=y_p2, z=z_p2, x_c=x_c, y_c=y_c, z_c=z_c, &
                                    normal=normal, r=r_p2, theta=theta_p2_prime, axial=csi_p2)

      if (p == 1_I4P) then
         theta_p1 = theta_p1_prime
         dtheta_seg = wrap_to_pi(theta_p2_prime - theta_p1_prime)
         theta_p2 = theta_p1 + dtheta_seg
      else
         dtheta_seg = wrap_to_pi(theta_p1_prime - s_map(p-1_I4P) / radius)
         theta_p1 = s_map(p-1_I4P) / radius + dtheta_seg
         dtheta_seg = wrap_to_pi(theta_p2_prime - theta_p1)
         theta_p2 = theta_p1 + dtheta_seg
      endif
      s_map(p) = radius * theta_p1
      s_map(p+1_I4P) = radius * theta_p2
      csi_map(p) = csi_p1
      csi_map(p+1_I4P) = csi_p2
   enddo

   do p = 1_I4P, n_points - 1_I4P
      ds = s_map(p+1_I4P) - s_map(p)
      da = csi_map(p+1_I4P) - csi_map(p)
      length = sqrt(ds**2 + da**2)
      if (length <= tiny(1.0_R8P)) cycle
      s_mid = 0.5_R8P * (s_map(p) + s_map(p+1_I4P))
      a_mid = 0.5_R8P * (csi_map(p) + csi_map(p+1_I4P))
      theta_mid = s_mid / radius
      call helicon_segment_tangent(normal=normal, theta=theta_mid, ds=ds, da=da, length=length, t_hat=t_hat)

      do b = 1_I4P, blocks_number
         h = minval(dxyz(:,b))
         cell_volume = product(dxyz(:,b))
         do k = 1_I4P, nk
            do j = 1_I4P, nj
               do i = 1_I4P, ni
                  coord = [x_cell(i,b), y_cell(j,b), z_cell(k,b)]
                  call cartesian_to_cylindrical(x=coord(1), y=coord(2), z=coord(3), x_c=x_c, y_c=y_c, z_c=z_c, &
                                                normal=normal, r=r_cell, theta=theta_cell_prime, axial=axial_cell)
                  theta_cell = theta_mid + wrap_to_pi(theta_cell_prime - theta_mid)
                  s_cell = radius * theta_cell
                  xi = ((s_cell - s_mid) * ds + (axial_cell - a_mid) * da) / length
                  normal_dist = abs((s_cell - s_mid) * da - (axial_cell - a_mid) * ds) / length
                  if (abs(xi) <= 4.0_R8P*h .and. normal_dist <= 8.0_R8P*sigma .and. &
                      abs(r_cell - radius) <= 8.0_R8P*sigma) then
                     weight = exp(-(xi/h)**2) / (sqrt(PI) * h)
                     self%coil%helicon_current_flux(p, coil_id) = self%coil%helicon_current_flux(p, coil_id) + &
                                                                  dot_product(j_vec(:,i,j,k,b,coil_id), t_hat) * &
                                                                  weight * cell_volume
                  endif
               enddo
            enddo
         enddo
      enddo
   enddo

   if (n_points > 1_I4P) then
      call MPI_ALLREDUCE(MPI_IN_PLACE, self%coil%helicon_current_flux(1:n_points-1_I4P, coil_id), &
                         n_points-1_I4P, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   endif
   endassociate
   endsubroutine compute_helicon_current_flux_segments

   pure subroutine helicon_segment_tangent(normal, theta, ds, da, length, t_hat)
   !< Build the local 3D unit tangent of a helicon segment from its unrolled-cylinder tangent.
   character(len=2), intent(in)  :: normal    !< Coil normal.
   real(R8P),        intent(in)  :: theta     !< Segment midpoint angle.
   real(R8P),        intent(in)  :: ds, da    !< Unrolled segment increments.
   real(R8P),        intent(in)  :: length    !< Segment length.
   real(R8P),        intent(out) :: t_hat(3)  !< Cartesian tangent.
   real(R8P)                     :: e_theta(3), e_axis(3)

   select case (normal)
   case (NORMAL_P_X, NORMAL_M_X)
      e_theta = [0.0_R8P, -sin(theta), cos(theta)]
      e_axis  = [1.0_R8P, 0.0_R8P, 0.0_R8P]
   case (NORMAL_P_Y, NORMAL_M_Y)
      e_theta = [cos(theta), 0.0_R8P, -sin(theta)]
      e_axis  = [0.0_R8P, 1.0_R8P, 0.0_R8P]
   case (NORMAL_P_Z, NORMAL_M_Z)
      e_theta = [-sin(theta), cos(theta), 0.0_R8P]
      e_axis  = [0.0_R8P, 0.0_R8P, 1.0_R8P]
   case default
      e_theta = 0.0_R8P
      e_axis  = 0.0_R8P
   endselect
   t_hat = (ds * e_theta + da * e_axis) / length
   endsubroutine helicon_segment_tangent

   subroutine set_rectangular_coil_x(self, n, verse)
   !< Set rectangular coil with normal direction parallel to x.
   class(prism_common_object), intent(inout) :: self                    !< Cpu object.
   integer(I4P),               intent(in)    :: n                       !< Coil number.
   real(R8P),                  intent(in)    :: verse                   !< Coil normal direction, +1=+x, -1=-x.
   real(R8P), allocatable                    :: A(:,:,:,:,:)            !< Total coil vector potential field.
   real(R8P), allocatable                    :: J_vec_buffer(:,:,:,:,:) !< Buffer variable for self%coil%J_vec.
   real(R8P)                                 :: A_1                     !< Vector potential contribution from side 1.
   real(R8P)                                 :: A_2                     !< Vector potential contribution from side 2.
   real(R8P)                                 :: A_3                     !< Vector potential contribution from side 3.
   real(R8P)                                 :: A_4                     !< Vector potential contribution from side 4.
   real(R8P)                                 :: cell_coord(3)           !< Cell-center coordinate vector.
   real(R8P)                                 :: y_1                     !< Lower y-boundary of the rectangular coil.
   real(R8P)                                 :: y_2                     !< Upper y-boundary of the rectangular coil.
   real(R8P)                                 :: z_1                     !< Lower z-boundary of the rectangular coil.
   real(R8P)                                 :: z_2                     !< Upper z-boundary of the rectangular coil.
   real(R8P)                                 :: F_n                     !< Normal error-function profile.
   real(R8P)                                 :: W_t                     !< Tangential window function.
   real(R8P)                                 :: W_x                     !< Coil thickness window function along x.
   integer(I4P)                              :: i_dir_n, i_dir_a, i_dir_b
                                                                          !< Normal and tangential directions indices for ghost cell
                                                                          !< reconstruction.
   integer(I4P)                              :: b,i,j,k                 !< Counters.
   real(R8P), allocatable                    :: Ae(:,:,:,:)             !< Potential of one block, extended along the
                                                                        !< face normals for the ghost-face curls.
   logical, allocatable                      :: active(:)               !< Blocks the coil may give a source.
   real(R8P)                                 :: lo(3), hi(3)            !< Reach box of a block.
   integer(I4P)                              :: progress_done           !< Completed source-term progress units.
   integer(I4P)                              :: progress_total          !< Total source-term progress units.
   integer(I4P)                              :: progress_percent        !< Last printed source-term progress percent.
   character(len=:), allocatable             :: progress_label          !< Source-term progress label.

   ! Schema locale nel piano della spira (y,z):
   !
   !          z
   !          ^
   !          |
   !   z2  3 <-------- 2
   !       |            |
   !       |            |
   !       |            |
   !   z1  4 --------> 1
   !          y1       y2  ---> y
   !
   ! Scelta locale:
   !   a = y
   !   b = z
   !   a x b = y x z = x
   !
   ! Lati, per normale +x:
   !   1: z = z_1, tangente lungo +y
   !   2: y = y_2, tangente lungo +z
   !   3: z = z_2, tangente lungo -y
   !   4: y = y_1, tangente lungo -z

   ! Associate grid, field, and coil data.
   associate(blocks_number=>self%adam%field%blocks_number, ni=>self%adam%grid%ni, nj=>self%adam%grid%nj,&
             nk=>self%adam%grid%nk, ngc=>self%adam%grid%ngc, x_c=>self%coil%x_center(n),                &
             lx=>self%coil%lx(n), ly=>self%coil%ly(n),                                                  &
             y_c=>self%coil%y_center(n), z_c=>self%coil%z_center(n), normal=>self%coil%normal(n),       &
             nb=>self%adam%field%nb, x_cell=>self%adam%field%x_cell, y_cell=>self%adam%field%y_cell,    &
             z_cell=>self%adam%field%z_cell, sigma=>self%coil%sigma(n), J_vec=>self%coil%J_vec,         &
             dxyz=>self%adam%field%dxyz, hs=>self%fdv_half_stencil)

   ! Set rectangular coil boundaries with normal direction parallel to x
   ! and center located at (x_c, y_c, z_c).
   y_1 = -lx/2.0_R8P + y_c
   y_2 = +lx/2.0_R8P + y_c
   z_1 = -ly/2.0_R8P + z_c
   z_2 = +ly/2.0_R8P + z_c

   allocate(A(1:3,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:nb))
   A(:,:,:,:,:) = 0.0_R8P


   allocate(J_vec_buffer(1:3,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:nb))
   J_vec_buffer(:,:,:,:,:) = 0.0_R8P

   progress_done = 0_I4P
   progress_total = 2_I4P*blocks_number + 1_I4P
   progress_percent = -10_I4P
   progress_label = 'source coil '//trim(str(n,.true.))//' rectangular-x'
   call print_source_progress(label=progress_label, progress_done=progress_done, &
                              progress_total=progress_total, last_percent=progress_percent)

   ! Local directions: normal, first and second tangential.
   i_dir_n = 1_I4P
   i_dir_a = 2_I4P
   i_dir_b = 3_I4P

   ! Blocks out of the reach of the coil keep A = 0 and J = 0: there every erf is saturated, so the potential is
   ! 0 or constant across the stencils and its curl is exactly the 0 it would compute.
   allocate(active(1:blocks_number))
   do b=1, blocks_number
      call coil_block_box(ngc=ngc, ni=ni, nj=nj, nk=nk, x_cell=x_cell(:,b), y_cell=y_cell(:,b), z_cell=z_cell(:,b), &
                          dxyz=dxyz(:,b), reach=hs, lo=lo, hi=hi)
      active(b) = rectangular_block_active(lo=lo, hi=hi, xc=[x_c, y_c, z_c], idir_n=i_dir_n, idir_a=i_dir_a, &
                                           idir_b=i_dir_b, a1=y_1, a2=y_2, b1=z_1, b2=z_2, sigma=sigma)
   enddo

   do b=1, blocks_number
      if (.not.active(b)) then
         progress_done = progress_done + 1_I4P
         call print_source_progress(label=progress_label, progress_done=progress_done, &
                                    progress_total=progress_total, last_percent=progress_percent)
         cycle
      endif
      do k=1-ngc, nk+ngc
         do j=1-ngc, nj+ngc
            do i=1-ngc, ni+ngc
               cell_coord = [x_cell(i,b), y_cell(j,b), z_cell(k,b)]

               ! Finestra nella direzione normale, uguale per tutti i lati.
               W_x = tangential_window(s=cell_coord(1), smin=x_c-sigma, smax=x_c+sigma, sigma=sigma)

               ! Side 1: z = z_1, tangential direction along +y.
               F_n = erf_function(s=cell_coord(3), mu=z_1, sigma=sigma)
               W_t = tangential_window(s=cell_coord(2), smin=y_1, smax=y_2, sigma=sigma)
               A_1 = F_n*W_t*W_x

               ! Side 2: y = y_2, tangential direction along +z.
               F_n = erf_function(s=cell_coord(2), mu=y_2, sigma=sigma)
               W_t = tangential_window(s=cell_coord(3), smin=z_1, smax=z_2, sigma=sigma)
               A_2 = -F_n*W_t*W_x

               ! Side 3: z = z_2, tangential direction along -y.
               F_n = erf_function(s=cell_coord(3), mu=z_2, sigma=sigma)
               W_t = tangential_window(s=cell_coord(2), smin=y_1, smax=y_2, sigma=sigma)
               A_3 = -F_n*W_t*W_x

               ! Side 4: y = y_1, tangential direction along -z.
               F_n = erf_function(s=cell_coord(2), mu=y_1, sigma=sigma)
               W_t = tangential_window(s=cell_coord(3), smin=z_1, smax=z_2, sigma=sigma)
               A_4 = F_n*W_t*W_x

               ! Sum vector potential contributions.
               A(1,i,j,k,b) = A_1 + A_2 + A_3 + A_4
            enddo
         enddo
      enddo
      progress_done = progress_done + 1_I4P
      call print_source_progress(label=progress_label, progress_done=progress_done, &
                                 progress_total=progress_total, last_percent=progress_percent)
   enddo

   call self%compute_curl(hs=hs, ivar=1_I4P, q=A, curl=J_vec_buffer)
   progress_done = progress_done + 1_I4P
   call print_source_progress(label=progress_label, progress_done=progress_done, &
                              progress_total=progress_total, last_percent=progress_percent)

   ! Ghost faces (compute_curl covers the interior only): each block extended hs cells beyond its ghosts along the
   ! face normals, then the centred curl of every face ghost cell read from it.
   allocate(Ae(1:3,1-ngc-hs:ni+ngc+hs,1-ngc-hs:nj+ngc+hs,1-ngc-hs:nk+ngc+hs))
   do b=1, blocks_number
      if (active(b)) then
         call rectangular_coil_block_extension(hs=hs, ngc=ngc, ni=ni, nj=nj, nk=nk, x_cell=x_cell(:,b),           &
                                               y_cell=y_cell(:,b), z_cell=z_cell(:,b), dxyz=dxyz(:,b),         &
                                               A=A(:,:,:,:,b), xc=[x_c, y_c, z_c], idir_n=i_dir_n,             &
                                               idir_a=i_dir_a, idir_b=i_dir_b, a1=y_1, a2=y_2, b1=z_1, b2=z_2, &
                                               sigma=sigma, Ae=Ae)
         call coil_face_ghost_curl(fdv_scheme=self%fdv_scheme, hs=hs, ngc=ngc, ni=ni, nj=nj, nk=nk, dxyz=dxyz(:,b), &
                                   Ae=Ae, Jb=J_vec_buffer(:,:,:,:,b))
      endif
      progress_done = progress_done + 1_I4P
      call print_source_progress(label=progress_label, progress_done=progress_done, &
                                 progress_total=progress_total, last_percent=progress_percent)
   enddo

   J_vec_buffer = J_vec_buffer * verse

   do b=1, blocks_number
      do k=1-ngc, nk+ngc
         do j=1-ngc, nj+ngc
            do i=1-ngc, ni+ngc
               if (maxval(abs(J_vec_buffer(:,i,j,k,b))) < 1.0e-12_R8P) then
                  J_vec_buffer(:,i,j,k,b) = 0.0_R8P
               endif
            enddo
         enddo
      enddo
   enddo

   !J_vec(1:3,:,:,:,:,n) = J_vec(1:3,:,:,:,:,n) + J_vec_buffer
   J_vec(1:3,:,:,:,:,n) = J_vec_buffer

   if (n == 1_I4P) then
      call compute_coil_current_density_flux_analytic_x(x_c=x_c, y_c=y_c, z_c=z_c, y_1=y_1, y_2=y_2, z_1=z_1,             &
                                                        z_2=z_2, A=self%coil%A(n), amplitude=self%coil%coil_amplitude(n), &
                                                        sigma=sigma, n=n, adjust_amplitude=.true.)
   else
      self%coil%coil_amplitude(n) = self%coil%coil_amplitude(1)
      call compute_coil_current_density_flux_analytic_x(x_c=x_c, y_c=y_c, z_c=z_c, y_1=y_1, y_2=y_2, z_1=z_1,             &
                                                        z_2=z_2, A=self%coil%A(n), amplitude=self%coil%coil_amplitude(n), &
                                                        sigma=sigma, n=n, adjust_amplitude=.false.)
   endif

   call self%compute_rectangular_current_flux_sides(coil_id=n, i_dir_n=i_dir_n, i_dir_a=i_dir_a, i_dir_b=i_dir_b, &
                                                    a1=y_1, a2=y_2, b1=z_1, b2=z_2, verse=verse)

   endassociate

   contains
      subroutine compute_coil_current_density_flux_analytic_x(x_c, y_c, z_c, y_1, y_2, z_1, z_2, sigma, &
                                                              A, amplitude, n, adjust_amplitude)
      !< Analytic amplitude correction for a rectangular coil normal to x.
      !< The current is evaluated as the flux of Jy through the lower side z = z_1.
      real(R8P),    intent(in)    :: x_c              !< Coil center x-coordinate.
      real(R8P),    intent(in)    :: y_c              !< Coil center y-coordinate.
      real(R8P),    intent(in)    :: z_c              !< Coil center z-coordinate.
      real(R8P),    intent(in)    :: y_1              !< Lower y-boundary of the rectangular coil.
      real(R8P),    intent(in)    :: y_2              !< Upper y-boundary of the rectangular coil.
      real(R8P),    intent(in)    :: z_1              !< Lower z-boundary of the rectangular coil.
      real(R8P),    intent(in)    :: z_2              !< Upper z-boundary of the rectangular coil.
      real(R8P),    intent(in)    :: sigma            !< Coil Gaussian smoothing width.
      real(R8P),    intent(in)    :: A                !< Coil amplitude, target.
      real(R8P),    intent(inout) :: amplitude        !< Corrected amplitude.
      integer(I4P), intent(in)    :: n                !< Coil number.
      logical,      intent(in)    :: adjust_amplitude !< If true, correct the coil amplitude.
      real(R8P), parameter        :: alpha = 3.5_R8P  !< Half-width of the integration interval in sigma units.
      real(R8P)                   :: x_l              !< Lower x-boundary of the coil thickness window.
      real(R8P)                   :: x_u              !< Upper x-boundary of the coil thickness window.
      real(R8P)                   :: x_s              !< x-coordinate of the flux-section center.
      real(R8P)                   :: y_s              !< y-coordinate of the flux-section plane.
      real(R8P)                   :: z_s              !< z-coordinate of the flux-section center.
      real(R8P)                   :: x_min            !< Lower x-integration boundary.
      real(R8P)                   :: x_max            !< Upper x-integration boundary.
      real(R8P)                   :: z_min            !< Lower z-integration boundary.
      real(R8P)                   :: z_max            !< Upper z-integration boundary.
      real(R8P)                   :: e_yd_ys          !< E_yd evaluated at y_s.
      real(R8P)                   :: e_yt_ys          !< E_yt evaluated at y_s.
      real(R8P)                   :: w_y_ys           !< W_y evaluated at y_s.
      real(R8P)                   :: dw_z             !< Difference W_z(z_max)-W_z(z_min).
      real(R8P)                   :: de_zb            !< Difference E_zb(z_max)-E_zb(z_min).
      real(R8P)                   :: de_zf            !< Difference E_zf(z_max)-E_zf(z_min).
      real(R8P)                   :: i_x              !< Integral of W_x over the x-integration interval.
      real(R8P)                   :: i_y_1            !< Flux contribution associated with A_1.
      real(R8P)                   :: i_y_2            !< Flux contribution associated with A_2.
      real(R8P)                   :: i_y_3            !< Flux contribution associated with A_3.
      real(R8P)                   :: i_y_4            !< Flux contribution associated with A_4.
      real(R8P)                   :: flux_unit        !< Analytic current flux for unit amplitude.
      real(R8P)                   :: flux             !< Analytic current flux before amplitude correction.
      real(R8P)                   :: correction       !< Amplitude correction factor.
      real(R8P)                   :: target_current   !< Target input current.

      target_current = A

      ! Set x-window boundaries:
      ! W_x = 1/2 * [E_x_l - E_x_u].
      x_l = x_c - sigma
      x_u = x_c + sigma

      ! Set flux section for the lower side, where the current is directed along +y.
      x_s = x_c
      y_s = y_c
      z_s = z_1

      x_min = x_s - alpha * sigma
      x_max = x_s + alpha * sigma
      z_min = z_s - alpha * sigma
      z_max = z_s + alpha * sigma

      ! Integral of W_x over x:
      !
      ! I_x = 1/2 * [ P_xl(xmax) - P_xl(xmin)
      !              -P_xu(xmax) + P_xu(xmin) ]
      i_x = 0.5_R8P * (                                          &
            erf_primitive_function(s=x_max, mu=x_l, sigma=sigma) &
          - erf_primitive_function(s=x_min, mu=x_l, sigma=sigma) &
          - erf_primitive_function(s=x_max, mu=x_u, sigma=sigma) &
          + erf_primitive_function(s=x_min, mu=x_u, sigma=sigma))

      ! Evaluate y-dependent functions at the flux-section plane.
      e_yd_ys = erf_function(s=y_s, mu=y_1, sigma=sigma)
      e_yt_ys = erf_function(s=y_s, mu=y_2, sigma=sigma)

      w_y_ys = tangential_window(s     = y_s, &
                                 smin  = y_1, &
                                 smax  = y_2, &
                                 sigma = sigma)

      ! Compute Delta W_z = W_z(z_max) - W_z(z_min).
      dw_z = tangential_window(s     = z_max, &
                               smin  = z_1,   &
                               smax  = z_2,   &
                               sigma = sigma) &
           - tangential_window(s     = z_min, &
                               smin  = z_1,   &
                               smax  = z_2,   &
                               sigma = sigma)

      ! Compute Delta E_zb = E_zb(z_max) - E_zb(z_min).
      de_zb = erf_function(s=z_max, mu=z_1, sigma=sigma) &
            - erf_function(s=z_min, mu=z_1, sigma=sigma)

      ! Compute Delta E_zf = E_zf(z_max) - E_zf(z_min).
      de_zf = erf_function(s=z_max, mu=z_2, sigma=sigma) &
            - erf_function(s=z_min, mu=z_2, sigma=sigma)

      ! Contributions to Iy from the four vector-potential components:
      !
      ! A_1 =  E_z1(z) W_y(y) W_x(x)
      ! A_2 = -E_y2(y) W_z(z) W_x(x)
      ! A_3 = -E_z2(z) W_y(y) W_x(x)
      ! A_4 =  E_y1(y) W_z(z) W_x(x)
      !
      ! Since A = A_x e_x:
      !
      ! J_y = dA_x/dz
      !
      ! The flux is evaluated through a section normal to y.
      i_y_1 =  w_y_ys  * i_x * de_zb
      i_y_2 = -e_yt_ys * i_x * dw_z
      i_y_3 = -w_y_ys  * i_x * de_zf
      i_y_4 =  e_yd_ys * i_x * dw_z

      flux_unit = abs(i_y_1 + i_y_2 + i_y_3 + i_y_4)
      flux      = target_current * flux_unit

      if (adjust_amplitude) then

         correction = 1.0_R8P / flux_unit

         print '(A)', mpih%myrankstr//'Current before correction: '//trim(str(flux))
         print '(A)', mpih%myrankstr//trim(str(A))//' Amplitude A('//trim(str(n))//') before correction'
         print '(A)', mpih%myrankstr//'Amplitude scaling factor: '//trim(str(correction))

         amplitude = target_current * correction

         print '(A)', mpih%myrankstr//trim(str(amplitude))//' Amplitude A('//trim(str(n))//') after correction'
         print '(A)', mpih%myrankstr//'Final coil current '//trim(str(n))//': '//trim(str(amplitude*flux_unit))

      else

         print '(A)', mpih%myrankstr//'Amplitude A('//trim(str(n))//') not corrected: '//trim(str(amplitude))
         print '(A)', mpih%myrankstr//'Final coil current '//trim(str(n))//': '//trim(str(amplitude*flux_unit))

      endif

      endsubroutine compute_coil_current_density_flux_analytic_x
   endsubroutine set_rectangular_coil_x

   subroutine set_rectangular_coil_y(self, n, verse)
   !< Set rectangular coil with normal direction parallel to y.
   class(prism_common_object), intent(inout) :: self                    !< Cpu object.
   integer(I4P),               intent(in)    :: n                       !< Coil number.
   real(R8P),                  intent(in)    :: verse                   !< Coil normal direction, +1=+y, -1=-y.
   real(R8P), allocatable                    :: A(:,:,:,:,:)            !< Total coil vector potential field.
   real(R8P), allocatable                    :: J_vec_buffer(:,:,:,:,:) !< Buffer variable for self%coil%J_vec.
   real(R8P)                                 :: A_1                     !< Vector potential contribution from side 1.
   real(R8P)                                 :: A_2                     !< Vector potential contribution from side 2.
   real(R8P)                                 :: A_3                     !< Vector potential contribution from side 3.
   real(R8P)                                 :: A_4                     !< Vector potential contribution from side 4.
   real(R8P)                                 :: cell_coord(3)           !< Cell-center coordinate vector.
   real(R8P)                                 :: x_1                     !< Lower x-boundary of the rectangular coil.
   real(R8P)                                 :: x_2                     !< Upper x-boundary of the rectangular coil.
   real(R8P)                                 :: z_1                     !< Lower z-boundary of the rectangular coil.
   real(R8P)                                 :: z_2                     !< Upper z-boundary of the rectangular coil.
   real(R8P)                                 :: F_n                     !< Normal error-function profile.
   real(R8P)                                 :: W_t                     !< Tangential window function.
   real(R8P)                                 :: W_y                     !< Coil thickness window function along y.
   integer(I4P)                              :: i_dir_n,i_dir_a,i_dir_b !< Normal and tangential directions indices.
   integer(I4P)                              :: b,i,j,k                 !< Counters.
   real(R8P), allocatable                    :: Ae(:,:,:,:)             !< Potential of one block, extended along the
                                                                        !< face normals for the ghost-face curls.
   logical, allocatable                      :: active(:)               !< Blocks the coil may give a source.
   real(R8P)                                 :: lo(3), hi(3)            !< Reach box of a block.
   integer(I4P)                              :: progress_done           !< Completed source-term progress units.
   integer(I4P)                              :: progress_total          !< Total source-term progress units.
   integer(I4P)                              :: progress_percent        !< Last printed source-term progress percent.
   character(len=:), allocatable             :: progress_label          !< Source-term progress label.

   ! Schema locale nel piano della spira (z,x):
   !
   !          x
   !          ^
   !          |
   !   x2  3 <-------- 2
   !       |            |
   !       |            |
   !       |            |
   !   x1  1 --------> 4
   !          z1       z2  ---> z
   !
   ! Scelta locale:
   !   a = z
   !   b = x
   !   a x b = z x x = y
   !
   ! Lati, per normale +y:
   !   1: x = x_1, tangente lungo +z
   !   2: z = z_2, tangente lungo +x
   !   3: x = x_2, tangente lungo -z
   !   4: z = z_1, tangente lungo -x

   ! Associate grid, field, and coil data.
   associate(blocks_number=>self%adam%field%blocks_number, ni=>self%adam%grid%ni, nj=>self%adam%grid%nj,&
             nk=>self%adam%grid%nk, ngc=>self%adam%grid%ngc, x_c=>self%coil%x_center(n),                &
             lx=>self%coil%lx(n), ly=>self%coil%ly(n),                                                  &
             y_c=>self%coil%y_center(n), z_c=>self%coil%z_center(n), normal=>self%coil%normal(n),       &
             nb=>self%adam%field%nb, x_cell=>self%adam%field%x_cell, y_cell=>self%adam%field%y_cell,    &
             z_cell=>self%adam%field%z_cell, sigma=>self%coil%sigma(n), J_vec=>self%coil%J_vec,         &
             dxyz=>self%adam%field%dxyz, hs=>self%fdv_half_stencil)

   ! Set rectangular coil boundaries with normal direction parallel to y
   ! and center located at (x_c, y_c, z_c).
   !
   ! Since the local in-plane coordinates are:
   !   a = z
   !   b = x
   !
   ! the first side is x = x_1 and the second side is z = z_2.
   x_1 = -lx/2.0_R8P + x_c
   x_2 = +lx/2.0_R8P + x_c
   z_1 = -ly/2.0_R8P + z_c
   z_2 = +ly/2.0_R8P + z_c

   allocate(A(1:3,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:nb))
   A(:,:,:,:,:) = 0.0_R8P


   allocate(J_vec_buffer(1:3,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:nb))
   J_vec_buffer(:,:,:,:,:) = 0.0_R8P

   progress_done = 0_I4P
   progress_total = 2_I4P*blocks_number + 1_I4P
   progress_percent = -10_I4P
   progress_label = 'source coil '//trim(str(n,.true.))//' rectangular-y'
   call print_source_progress(label=progress_label, progress_done=progress_done, &
                              progress_total=progress_total, last_percent=progress_percent)

   ! Local directions: normal, first and second tangential.
   i_dir_n = 2_I4P
   i_dir_a = 3_I4P
   i_dir_b = 1_I4P

   ! Blocks out of the reach of the coil keep A = 0 and J = 0: there every erf is saturated, so the potential is
   ! 0 or constant across the stencils and its curl is exactly the 0 it would compute.
   allocate(active(1:blocks_number))
   do b=1, blocks_number
      call coil_block_box(ngc=ngc, ni=ni, nj=nj, nk=nk, x_cell=x_cell(:,b), y_cell=y_cell(:,b), z_cell=z_cell(:,b), &
                          dxyz=dxyz(:,b), reach=hs, lo=lo, hi=hi)
      active(b) = rectangular_block_active(lo=lo, hi=hi, xc=[x_c, y_c, z_c], idir_n=i_dir_n, idir_a=i_dir_a, &
                                           idir_b=i_dir_b, a1=z_1, a2=z_2, b1=x_1, b2=x_2, sigma=sigma)
   enddo

   do b=1, blocks_number
      if (.not.active(b)) then
         progress_done = progress_done + 1_I4P
         call print_source_progress(label=progress_label, progress_done=progress_done, &
                                    progress_total=progress_total, last_percent=progress_percent)
         cycle
      endif
      do k=1-ngc, nk+ngc
         do j=1-ngc, nj+ngc
            do i=1-ngc, ni+ngc
               cell_coord = [x_cell(i,b), y_cell(j,b), z_cell(k,b)]

               ! Finestra nella direzione normale, uguale per tutti i lati.
               W_y = tangential_window(s=cell_coord(2), smin=y_c-sigma, smax=y_c+sigma, sigma=sigma)

               ! Side 1: x = x_1, tangential direction along +z.
               F_n = erf_function(s=cell_coord(1), mu=x_1, sigma=sigma)
               W_t = tangential_window(s=cell_coord(3), smin=z_1, smax=z_2, sigma=sigma)
               A_1 = F_n*W_t*W_y

               ! Side 2: z = z_2, tangential direction along +x.
               F_n = erf_function(s=cell_coord(3), mu=z_2, sigma=sigma)
               W_t = tangential_window(s=cell_coord(1), smin=x_1, smax=x_2, sigma=sigma)
               A_2 = -F_n*W_t*W_y

               ! Side 3: x = x_2, tangential direction along -z.
               F_n = erf_function(s=cell_coord(1), mu=x_2, sigma=sigma)
               W_t = tangential_window(s=cell_coord(3), smin=z_1, smax=z_2, sigma=sigma)
               A_3 = -F_n*W_t*W_y

               ! Side 4: z = z_1, tangential direction along -x.
               F_n = erf_function(s=cell_coord(3), mu=z_1, sigma=sigma)
               W_t = tangential_window(s=cell_coord(1), smin=x_1, smax=x_2, sigma=sigma)
               A_4 = F_n*W_t*W_y

               ! Sum vector potential contributions.
               A(2,i,j,k,b) = A_1 + A_2 + A_3 + A_4
            enddo
         enddo
      enddo
      progress_done = progress_done + 1_I4P
      call print_source_progress(label=progress_label, progress_done=progress_done, &
                                 progress_total=progress_total, last_percent=progress_percent)
   enddo

   call self%compute_curl(hs=hs, ivar=1_I4P, q=A, curl=J_vec_buffer)
   progress_done = progress_done + 1_I4P
   call print_source_progress(label=progress_label, progress_done=progress_done, &
                              progress_total=progress_total, last_percent=progress_percent)

   ! Ghost faces (compute_curl covers the interior only): each block extended hs cells beyond its ghosts along the
   ! face normals, then the centred curl of every face ghost cell read from it.
   allocate(Ae(1:3,1-ngc-hs:ni+ngc+hs,1-ngc-hs:nj+ngc+hs,1-ngc-hs:nk+ngc+hs))
   do b=1, blocks_number
      if (active(b)) then
         call rectangular_coil_block_extension(hs=hs, ngc=ngc, ni=ni, nj=nj, nk=nk, x_cell=x_cell(:,b),           &
                                               y_cell=y_cell(:,b), z_cell=z_cell(:,b), dxyz=dxyz(:,b),         &
                                               A=A(:,:,:,:,b), xc=[x_c, y_c, z_c], idir_n=i_dir_n,             &
                                               idir_a=i_dir_a, idir_b=i_dir_b, a1=z_1, a2=z_2, b1=x_1, b2=x_2, &
                                               sigma=sigma, Ae=Ae)
         call coil_face_ghost_curl(fdv_scheme=self%fdv_scheme, hs=hs, ngc=ngc, ni=ni, nj=nj, nk=nk, dxyz=dxyz(:,b), &
                                   Ae=Ae, Jb=J_vec_buffer(:,:,:,:,b))
      endif
      progress_done = progress_done + 1_I4P
      call print_source_progress(label=progress_label, progress_done=progress_done, &
                                 progress_total=progress_total, last_percent=progress_percent)
   enddo

   J_vec_buffer = J_vec_buffer * verse

   do b=1, blocks_number
      do k=1-ngc, nk+ngc
         do j=1-ngc, nj+ngc
            do i=1-ngc, ni+ngc
               if (maxval(abs(J_vec_buffer(:,i,j,k,b))) < 1.0e-12_R8P) then
                  J_vec_buffer(:,i,j,k,b) = 0.0_R8P
               endif
            enddo
         enddo
      enddo
   enddo

   !J_vec(1:3,:,:,:,:,n) = J_vec(1:3,:,:,:,:,n) + J_vec_buffer
   J_vec(1:3,:,:,:,:,n) = J_vec_buffer

   if (n == 1_I4P) then
      call compute_coil_current_density_flux_analytic_y(x_c=x_c, y_c=y_c, z_c=z_c, x_1=x_1, x_2=x_2, z_1=z_1,             &
                                                        z_2=z_2, A=self%coil%A(n), amplitude=self%coil%coil_amplitude(n), &
                                                        sigma=sigma, n=n, adjust_amplitude=.true.)
   else
      self%coil%coil_amplitude(n) = self%coil%coil_amplitude(1)
      call compute_coil_current_density_flux_analytic_y(x_c=x_c, y_c=y_c, z_c=z_c, x_1=x_1, x_2=x_2, z_1=z_1,             &
                                                        z_2=z_2, A=self%coil%A(n), amplitude=self%coil%coil_amplitude(n), &
                                                        sigma=sigma, n=n, adjust_amplitude=.false.)
   endif

   call self%compute_rectangular_current_flux_sides(coil_id=n, i_dir_n=i_dir_n, i_dir_a=i_dir_a, i_dir_b=i_dir_b, &
                                                    a1=z_1, a2=z_2, b1=x_1, b2=x_2, verse=verse)

   endassociate

   contains
      subroutine compute_coil_current_density_flux_analytic_y(x_c, y_c, z_c, x_1, x_2, z_1, z_2, sigma, &
                                                              A, amplitude, n, adjust_amplitude)
      !< Analytic amplitude correction for a rectangular coil normal to y.
      !< The current is evaluated as the flux of Jz through a section cutting the side x = x_1.
      real(R8P),    intent(in)    :: x_c              !< Coil center x-coordinate.
      real(R8P),    intent(in)    :: y_c              !< Coil center y-coordinate.
      real(R8P),    intent(in)    :: z_c              !< Coil center z-coordinate.
      real(R8P),    intent(in)    :: x_1              !< Lower x-boundary of the rectangular coil.
      real(R8P),    intent(in)    :: x_2              !< Upper x-boundary of the rectangular coil.
      real(R8P),    intent(in)    :: z_1              !< Lower z-boundary of the rectangular coil.
      real(R8P),    intent(in)    :: z_2              !< Upper z-boundary of the rectangular coil.
      real(R8P),    intent(in)    :: sigma            !< Coil Gaussian smoothing width.
      real(R8P),    intent(in)    :: A                !< Coil amplitude, target.
      real(R8P),    intent(inout) :: amplitude        !< Corrected amplitude.
      integer(I4P), intent(in)    :: n                !< Coil number.
      logical,      intent(in)    :: adjust_amplitude !< If true, correct the coil amplitude.
      real(R8P), parameter        :: alpha = 3.5_R8P  !< Half-width of the integration interval in sigma units.
      real(R8P)                   :: y_l              !< Lower y-boundary of the coil thickness window.
      real(R8P)                   :: y_u              !< Upper y-boundary of the coil thickness window.
      real(R8P)                   :: x_s              !< x-coordinate of the flux-section center.
      real(R8P)                   :: y_s              !< y-coordinate of the flux-section center.
      real(R8P)                   :: z_s              !< z-coordinate of the flux-section plane.
      real(R8P)                   :: x_min            !< Lower x-integration boundary.
      real(R8P)                   :: x_max            !< Upper x-integration boundary.
      real(R8P)                   :: y_min            !< Lower y-integration boundary.
      real(R8P)                   :: y_max            !< Upper y-integration boundary.
      real(R8P)                   :: e_z1_zs          !< E_z1 evaluated at z_s.
      real(R8P)                   :: e_z2_zs          !< E_z2 evaluated at z_s.
      real(R8P)                   :: w_z_zs           !< W_z evaluated at z_s.
      real(R8P)                   :: dw_x             !< Difference W_x(x_max)-W_x(x_min).
      real(R8P)                   :: de_x1            !< Difference E_x1(x_max)-E_x1(x_min).
      real(R8P)                   :: de_x2            !< Difference E_x2(x_max)-E_x2(x_min).
      real(R8P)                   :: i_y              !< Integral of W_y over the y-integration interval.
      real(R8P)                   :: i_z_1            !< Flux contribution associated with A_1.
      real(R8P)                   :: i_z_2            !< Flux contribution associated with A_2.
      real(R8P)                   :: i_z_3            !< Flux contribution associated with A_3.
      real(R8P)                   :: i_z_4            !< Flux contribution associated with A_4.
      real(R8P)                   :: flux_unit        !< Analytic current flux for unit amplitude.
      real(R8P)                   :: flux             !< Analytic current flux before amplitude correction.
      real(R8P)                   :: correction       !< Amplitude correction factor.
      real(R8P)                   :: target_current   !< Target input current.

      target_current = A

      ! Set y-window boundaries:
      !
      ! W_y = 1/2 * [E_y_l - E_y_u].
      y_l = y_c - sigma
      y_u = y_c + sigma

      ! Set flux section for side 1, where the current is directed along +z.
      !
      ! Side 1:
      !   x = x_1
      !   J_z > 0 for verse = +1
      !
      ! The section is normal to z and centered at (x_1, y_c, z_c).
      x_s = x_1
      y_s = y_c
      z_s = z_c

      x_min = x_s - alpha * sigma
      x_max = x_s + alpha * sigma
      y_min = y_s - alpha * sigma
      y_max = y_s + alpha * sigma

      ! Integral of W_y over y:
      !
      ! I_y = 1/2 * [ P_yl(ymax) - P_yl(ymin)
      !              -P_yu(ymax) + P_yu(ymin) ]
      i_y = 0.5_R8P * (                                          &
            erf_primitive_function(s=y_max, mu=y_l, sigma=sigma) &
          - erf_primitive_function(s=y_min, mu=y_l, sigma=sigma) &
          - erf_primitive_function(s=y_max, mu=y_u, sigma=sigma) &
          + erf_primitive_function(s=y_min, mu=y_u, sigma=sigma))

      ! Evaluate z-dependent functions at the flux-section plane.
      e_z1_zs = erf_function(s=z_s, mu=z_1, sigma=sigma)
      e_z2_zs = erf_function(s=z_s, mu=z_2, sigma=sigma)

      w_z_zs = tangential_window(s     = z_s, &
                                 smin  = z_1, &
                                 smax  = z_2, &
                                 sigma = sigma)

      ! Compute Delta W_x = W_x(x_max) - W_x(x_min).
      dw_x = tangential_window(s     = x_max, &
                               smin  = x_1,   &
                               smax  = x_2,   &
                               sigma = sigma) &
           - tangential_window(s     = x_min, &
                               smin  = x_1,   &
                               smax  = x_2,   &
                               sigma = sigma)

      ! Compute Delta E_x1 = E_x1(x_max) - E_x1(x_min).
      de_x1 = erf_function(s=x_max, mu=x_1, sigma=sigma) &
            - erf_function(s=x_min, mu=x_1, sigma=sigma)

      ! Compute Delta E_x2 = E_x2(x_max) - E_x2(x_min).
      de_x2 = erf_function(s=x_max, mu=x_2, sigma=sigma) &
            - erf_function(s=x_min, mu=x_2, sigma=sigma)

      ! Contributions to Iz from the four vector-potential components:
      !
      ! A_1 =  E_x1(x) W_z(z) W_y(y)
      ! A_2 = -E_z2(z) W_x(x) W_y(y)
      ! A_3 = -E_x2(x) W_z(z) W_y(y)
      ! A_4 =  E_z1(z) W_x(x) W_y(y)
      !
      ! Since A = A_y e_y:
      !
      ! J_z = dA_y/dx
      !
      ! The flux is evaluated through a section normal to z.
      i_z_1 =  w_z_zs  * i_y * de_x1
      i_z_2 = -e_z2_zs * i_y * dw_x
      i_z_3 = -w_z_zs  * i_y * de_x2
      i_z_4 =  e_z1_zs * i_y * dw_x

      flux_unit = abs(i_z_1 + i_z_2 + i_z_3 + i_z_4)
      flux      = target_current * flux_unit

      if (adjust_amplitude) then

         correction = 1.0_R8P / flux_unit

         print '(A)', mpih%myrankstr//'Current before correction: '//trim(str(flux))
         print '(A)', mpih%myrankstr//trim(str(A))//' Amplitude A('//trim(str(n))//') before correction'
         print '(A)', mpih%myrankstr//'Amplitude scaling factor: '//trim(str(correction))

         amplitude = target_current * correction

         print '(A)', mpih%myrankstr//trim(str(amplitude))//' Amplitude A('//trim(str(n))//') after correction'
         print '(A)', mpih%myrankstr//'Final coil current '//trim(str(n))//': '//trim(str(amplitude*flux_unit))

      else

         print '(A)', mpih%myrankstr//'Amplitude A('//trim(str(n))//') not corrected: '//trim(str(amplitude))
         print '(A)', mpih%myrankstr//'Final coil current '//trim(str(n))//': '//trim(str(amplitude*flux_unit))

      endif

      endsubroutine compute_coil_current_density_flux_analytic_y
   endsubroutine set_rectangular_coil_y

   subroutine set_rectangular_coil_z(self, n, verse)
   !< Set rectangular coil with normal direction parallel to z.
   class(prism_common_object), intent(inout) :: self                    !< Cpu object.
   integer(I4P),               intent(in)    :: n                       !< Coil number.
   real(R8P),                  intent(in)    :: verse                   !< Coil normal direction, +1=+z, -1=-z.
   real(R8P), allocatable                    :: A(:,:,:,:,:)            !< Total coil vector potential field.
   real(R8P), allocatable                    :: J_vec_buffer(:,:,:,:,:) !< Buffer variable for self%coil%J_vec.
   real(R8P)                                 :: A_1                     !< Vector potential contribution from side 1.
   real(R8P)                                 :: A_2                     !< Vector potential contribution from side 2.
   real(R8P)                                 :: A_3                     !< Vector potential contribution from side 3.
   real(R8P)                                 :: A_4                     !< Vector potential contribution from side 4.
   real(R8P)                                 :: cell_coord(3)           !< Cell-center coordinate vector.
   real(R8P)                                 :: x_1                     !< Lower x-boundary of the rectangular coil.
   real(R8P)                                 :: x_2                     !< Upper x-boundary of the rectangular coil.
   real(R8P)                                 :: y_1                     !< Lower y-boundary of the rectangular coil.
   real(R8P)                                 :: y_2                     !< Upper y-boundary of the rectangular coil.
   real(R8P)                                 :: F_n                     !< Normal error-function profile.
   real(R8P)                                 :: W_t                     !< Tangential window function.
   real(R8P)                                 :: W_z                     !< Coil thickness window function along z.
   integer(I4P)                              :: i_dir_n,i_dir_a,i_dir_b !< Normal and tangential directions indices.
   integer(I4P)                              :: b,i,j,k                 !< Counters.
   real(R8P), allocatable                    :: Ae(:,:,:,:)             !< Potential of one block, extended along the
                                                                        !< face normals for the ghost-face curls.
   logical, allocatable                      :: active(:)               !< Blocks the coil may give a source.
   real(R8P)                                 :: lo(3), hi(3)            !< Reach box of a block.
   integer(I4P)                              :: progress_done           !< Completed source-term progress units.
   integer(I4P)                              :: progress_total          !< Total source-term progress units.
   integer(I4P)                              :: progress_percent        !< Last printed source-term progress percent.
   character(len=:), allocatable             :: progress_label          !< Source-term progress label.

   ! Schema locale nel piano della spira (x,y):
   !
   !          y
   !          ^
   !          |
   !   y2  3 <-------- 2
   !       |            |
   !       |            |
   !       |            |
   !   y1  4 --------> 1
   !          x1       x2  ---> x
   !
   ! Scelta locale:
   !   a = x
   !   b = y
   !   a x b = x x y = z
   !
   ! Lati, per normale +z:
   !   1: y = y_1, tangente lungo +x
   !   2: x = x_2, tangente lungo +y
   !   3: y = y_2, tangente lungo -x
   !   4: x = x_1, tangente lungo -y

   ! Associate grid, field, and coil data.
   associate(blocks_number=>self%adam%field%blocks_number, ni=>self%adam%grid%ni, nj=>self%adam%grid%nj,&
            nk=>self%adam%grid%nk, ngc=>self%adam%grid%ngc, x_c=>self%coil%x_center(n),                 &
            lx=>self%coil%lx(n), ly=>self%coil%ly(n),                                                   &
            y_c=>self%coil%y_center(n), z_c=>self%coil%z_center(n), normal=>self%coil%normal(n),        &
            nb=>self%adam%field%nb, x_cell=>self%adam%field%x_cell, y_cell=>self%adam%field%y_cell,     &
            z_cell=>self%adam%field%z_cell, sigma=>self%coil%sigma(n), J_vec=>self%coil%J_vec,          &
            dxyz=>self%adam%field%dxyz, hs=>self%fdv_half_stencil)

   ! Set rectangular coil boundaries with normal direction parallel to z
   ! and center located at (x_c, y_c, z_c).
   x_1 = -lx/2.0_R8P + x_c
   x_2 = +lx/2.0_R8P + x_c
   y_1 = -ly/2.0_R8P + y_c
   y_2 = +ly/2.0_R8P + y_c

   allocate(A(1:3,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:nb))
   A(:,:,:,:,:) = 0.0_R8P


   allocate(J_vec_buffer(1:3,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:nb))
   J_vec_buffer(:,:,:,:,:) = 0.0_R8P

   progress_done = 0_I4P
   progress_total = 2_I4P*blocks_number + 1_I4P
   progress_percent = -10_I4P
   progress_label = 'source coil '//trim(str(n,.true.))//' rectangular-z'
   call print_source_progress(label=progress_label, progress_done=progress_done, &
                              progress_total=progress_total, last_percent=progress_percent)

   ! Local directions: normal, first and second tangential.
   i_dir_n = 3_I4P
   i_dir_a = 1_I4P
   i_dir_b = 2_I4P

   ! Blocks out of the reach of the coil keep A = 0 and J = 0: there every erf is saturated, so the potential is
   ! 0 or constant across the stencils and its curl is exactly the 0 it would compute.
   allocate(active(1:blocks_number))
   do b=1, blocks_number
      call coil_block_box(ngc=ngc, ni=ni, nj=nj, nk=nk, x_cell=x_cell(:,b), y_cell=y_cell(:,b), z_cell=z_cell(:,b), &
                          dxyz=dxyz(:,b), reach=hs, lo=lo, hi=hi)
      active(b) = rectangular_block_active(lo=lo, hi=hi, xc=[x_c, y_c, z_c], idir_n=i_dir_n, idir_a=i_dir_a, &
                                           idir_b=i_dir_b, a1=x_1, a2=x_2, b1=y_1, b2=y_2, sigma=sigma)
   enddo

   do b=1, blocks_number
      if (.not.active(b)) then
         progress_done = progress_done + 1_I4P
         call print_source_progress(label=progress_label, progress_done=progress_done, &
                                    progress_total=progress_total, last_percent=progress_percent)
         cycle
      endif
      do k=1-ngc, nk+ngc
         do j=1-ngc, nj+ngc
            do i=1-ngc, ni+ngc
               cell_coord = [x_cell(i,b), y_cell(j,b), z_cell(k,b)]

               ! Finestra nella direzione normale, uguale per tutti i lati.
               W_z = tangential_window(s=cell_coord(3), smin=z_c-sigma, smax=z_c+sigma, sigma=sigma)

               ! Side 1: y = y_1, tangential direction along +x.
               F_n = erf_function(s=cell_coord(2), mu=y_1, sigma=sigma)
               W_t = tangential_window(s=cell_coord(1), smin=x_1, smax=x_2, sigma=sigma)
               A_1 = F_n*W_t*W_z

               ! Side 2: x = x_2, tangential direction along +y.
               F_n = erf_function(s=cell_coord(1), mu=x_2, sigma=sigma)
               W_t = tangential_window(s=cell_coord(2), smin=y_1, smax=y_2, sigma=sigma)
               A_2 = -F_n*W_t*W_z

               ! Side 3: y = y_2, tangential direction along -x.
               F_n = erf_function(s=cell_coord(2), mu=y_2, sigma=sigma)
               W_t = tangential_window(s=cell_coord(1), smin=x_1, smax=x_2, sigma=sigma)
               A_3 = -F_n*W_t*W_z

               ! Side 4: x = x_1, tangential direction along -y.
               F_n = erf_function(s=cell_coord(1), mu=x_1, sigma=sigma)
               W_t = tangential_window(s=cell_coord(2), smin=y_1, smax=y_2, sigma=sigma)
               A_4 = F_n*W_t*W_z

               ! Sum vector potential contributions.
               A(3,i,j,k,b) = A_1 + A_2 + A_3 + A_4
            enddo
         enddo
      enddo
      progress_done = progress_done + 1_I4P
      call print_source_progress(label=progress_label, progress_done=progress_done, &
                                 progress_total=progress_total, last_percent=progress_percent)
   enddo

   call self%compute_curl(hs=hs, ivar=1_I4P, q=A, curl=J_vec_buffer)
   progress_done = progress_done + 1_I4P
   call print_source_progress(label=progress_label, progress_done=progress_done, &
                              progress_total=progress_total, last_percent=progress_percent)

   ! Ghost faces (compute_curl covers the interior only): each block extended hs cells beyond its ghosts along the
   ! face normals, then the centred curl of every face ghost cell read from it.
   allocate(Ae(1:3,1-ngc-hs:ni+ngc+hs,1-ngc-hs:nj+ngc+hs,1-ngc-hs:nk+ngc+hs))
   do b=1, blocks_number
      if (active(b)) then
         call rectangular_coil_block_extension(hs=hs, ngc=ngc, ni=ni, nj=nj, nk=nk, x_cell=x_cell(:,b),           &
                                               y_cell=y_cell(:,b), z_cell=z_cell(:,b), dxyz=dxyz(:,b),         &
                                               A=A(:,:,:,:,b), xc=[x_c, y_c, z_c], idir_n=i_dir_n,             &
                                               idir_a=i_dir_a, idir_b=i_dir_b, a1=x_1, a2=x_2, b1=y_1, b2=y_2, &
                                               sigma=sigma, Ae=Ae)
         call coil_face_ghost_curl(fdv_scheme=self%fdv_scheme, hs=hs, ngc=ngc, ni=ni, nj=nj, nk=nk, dxyz=dxyz(:,b), &
                                   Ae=Ae, Jb=J_vec_buffer(:,:,:,:,b))
      endif
      progress_done = progress_done + 1_I4P
      call print_source_progress(label=progress_label, progress_done=progress_done, &
                                 progress_total=progress_total, last_percent=progress_percent)
   enddo

   J_vec_buffer = J_vec_buffer * verse

   do b=1, blocks_number
      do k=1-ngc, nk+ngc
         do j=1-ngc, nj+ngc
            do i=1-ngc, ni+ngc
               if (maxval(abs(J_vec_buffer(:,i,j,k,b))) < 1.0e-12_R8P) then
                  J_vec_buffer(:,i,j,k,b) = 0.0_R8P
               endif
            enddo
         enddo
      enddo
   enddo

   !J_vec(1:3,:,:,:,:,n) = J_vec(1:3,:,:,:,:,n) + J_vec_buffer
   J_vec(1:3,:,:,:,:,n) = J_vec_buffer

   if (n == 1_I4P) then
      call compute_coil_current_density_flux_analytic_z(x_c=x_c, y_c=y_c, z_c=z_c, x_1=x_1, x_2=x_2, y_1=y_1,             &
                                                        y_2=y_2, A=self%coil%A(n), amplitude=self%coil%coil_amplitude(n), &
                                                        sigma=sigma, n=n, adjust_amplitude=.true.)
   else
      self%coil%coil_amplitude(n) = self%coil%coil_amplitude(1)
      call compute_coil_current_density_flux_analytic_z(x_c=x_c, y_c=y_c, z_c=z_c, x_1=x_1, x_2=x_2, y_1=y_1,             &
                                                        y_2=y_2, A=self%coil%A(n), amplitude=self%coil%coil_amplitude(n), &
                                                        sigma=sigma, n=n, adjust_amplitude=.false.)
   endif

   call self%compute_rectangular_current_flux_sides(coil_id=n, i_dir_n=i_dir_n, i_dir_a=i_dir_a, i_dir_b=i_dir_b, &
                                                    a1=x_1, a2=x_2, b1=y_1, b2=y_2, verse=verse)

   endassociate

   contains
      subroutine compute_coil_current_density_flux_analytic_z(x_c, y_c, z_c, x_1, x_2, y_1, y_2, sigma, &
                                                              A, amplitude, n, adjust_amplitude)
      !< Analytic amplitude correction for a rectangular coil normal to z.
      !< The current is evaluated as the flux of Jx through a section cutting the side y = y_1.
      real(R8P),    intent(in)    :: x_c              !< Coil center x-coordinate.
      real(R8P),    intent(in)    :: y_c              !< Coil center y-coordinate.
      real(R8P),    intent(in)    :: z_c              !< Coil center z-coordinate.
      real(R8P),    intent(in)    :: x_1              !< Lower x-boundary of the rectangular coil.
      real(R8P),    intent(in)    :: x_2              !< Upper x-boundary of the rectangular coil.
      real(R8P),    intent(in)    :: y_1              !< Lower y-boundary of the rectangular coil.
      real(R8P),    intent(in)    :: y_2              !< Upper y-boundary of the rectangular coil.
      real(R8P),    intent(in)    :: sigma            !< Coil Gaussian smoothing width.
      real(R8P),    intent(in)    :: A                !< Coil amplitude, target.
      real(R8P),    intent(inout) :: amplitude        !< Corrected amplitude.
      integer(I4P), intent(in)    :: n                !< Coil number.
      logical,      intent(in)    :: adjust_amplitude !< If true, correct the coil amplitude.
      real(R8P), parameter        :: alpha = 3.5_R8P  !< Half-width of the integration interval in sigma units.
      real(R8P)                   :: z_l              !< Lower z-boundary of the coil thickness window.
      real(R8P)                   :: z_u              !< Upper z-boundary of the coil thickness window.
      real(R8P)                   :: x_s              !< x-coordinate of the flux-section plane.
      real(R8P)                   :: y_s              !< y-coordinate of the flux-section center.
      real(R8P)                   :: z_s              !< z-coordinate of the flux-section center.
      real(R8P)                   :: y_min            !< Lower y-integration boundary.
      real(R8P)                   :: y_max            !< Upper y-integration boundary.
      real(R8P)                   :: z_min            !< Lower z-integration boundary.
      real(R8P)                   :: z_max            !< Upper z-integration boundary.
      real(R8P)                   :: e_x1_xs          !< E_x1 evaluated at x_s.
      real(R8P)                   :: e_x2_xs          !< E_x2 evaluated at x_s.
      real(R8P)                   :: w_x_xs           !< W_x evaluated at x_s.
      real(R8P)                   :: dw_y             !< Difference W_y(y_max)-W_y(y_min).
      real(R8P)                   :: de_y1            !< Difference E_y1(y_max)-E_y1(y_min).
      real(R8P)                   :: de_y2            !< Difference E_y2(y_max)-E_y2(y_min).
      real(R8P)                   :: i_z              !< Integral of W_z over the z-integration interval.
      real(R8P)                   :: i_x_1            !< Flux contribution associated with A_1.
      real(R8P)                   :: i_x_2            !< Flux contribution associated with A_2.
      real(R8P)                   :: i_x_3            !< Flux contribution associated with A_3.
      real(R8P)                   :: i_x_4            !< Flux contribution associated with A_4.
      real(R8P)                   :: flux_unit        !< Analytic current flux for unit amplitude.
      real(R8P)                   :: flux             !< Analytic current flux before amplitude correction.
      real(R8P)                   :: correction       !< Amplitude correction factor.
      real(R8P)                   :: target_current   !< Target input current.

      target_current = A

      ! Set z-window boundaries:
      !
      ! W_z = 1/2 * [E_z_l - E_z_u].
      z_l = z_c - sigma
      z_u = z_c + sigma

      ! Set flux section for side 1, where the current is directed along +x.
      !
      ! Side 1:
      !   y = y_1
      !   J_x > 0 for verse = +1
      !
      ! The section is normal to x and centered at (x_c, y_1, z_c).
      x_s = x_c
      y_s = y_1
      z_s = z_c

      y_min = y_s - alpha * sigma
      y_max = y_s + alpha * sigma
      z_min = z_s - alpha * sigma
      z_max = z_s + alpha * sigma

      ! Integral of W_z over z:
      !
      ! I_z = 1/2 * [ P_zl(zmax) - P_zl(zmin)
      !              -P_zu(zmax) + P_zu(zmin) ]
      i_z = 0.5_R8P * (                                          &
            erf_primitive_function(s=z_max, mu=z_l, sigma=sigma) &
          - erf_primitive_function(s=z_min, mu=z_l, sigma=sigma) &
          - erf_primitive_function(s=z_max, mu=z_u, sigma=sigma) &
          + erf_primitive_function(s=z_min, mu=z_u, sigma=sigma))

      ! Evaluate x-dependent functions at the flux-section plane.
      e_x1_xs = erf_function(s=x_s, mu=x_1, sigma=sigma)
      e_x2_xs = erf_function(s=x_s, mu=x_2, sigma=sigma)

      w_x_xs = tangential_window(s     = x_s, &
                                 smin  = x_1, &
                                 smax  = x_2, &
                                 sigma = sigma)

      ! Compute Delta W_y = W_y(y_max) - W_y(y_min).
      dw_y = tangential_window(s     = y_max,  &
                               smin  = y_1,    &
                               smax  = y_2,    &
                               sigma = sigma)  &
           - tangential_window(s     = y_min,  &
                               smin  = y_1,    &
                               smax  = y_2,    &
                               sigma = sigma)

      ! Compute Delta E_y1 = E_y1(y_max) - E_y1(y_min).
      de_y1 = erf_function(s=y_max, mu=y_1, sigma=sigma) &
            - erf_function(s=y_min, mu=y_1, sigma=sigma)

      ! Compute Delta E_y2 = E_y2(y_max) - E_y2(y_min).
      de_y2 = erf_function(s=y_max, mu=y_2, sigma=sigma) &
            - erf_function(s=y_min, mu=y_2, sigma=sigma)

      ! Contributions to Ix from the four vector-potential components:
      !
      ! A_1 =  E_y1(y) W_x(x) W_z(z)
      ! A_2 = -E_x2(x) W_y(y) W_z(z)
      ! A_3 = -E_y2(y) W_x(x) W_z(z)
      ! A_4 =  E_x1(x) W_y(y) W_z(z)
      !
      ! Since A = A_z e_z:
      !
      ! J_x = dA_z/dy
      !
      ! The flux is evaluated through a section normal to x.
      i_x_1 =  w_x_xs  * i_z * de_y1
      i_x_2 = -e_x2_xs * i_z * dw_y
      i_x_3 = -w_x_xs  * i_z * de_y2
      i_x_4 =  e_x1_xs * i_z * dw_y

      flux_unit = abs(i_x_1 + i_x_2 + i_x_3 + i_x_4)
      flux      = target_current * flux_unit

      if (adjust_amplitude) then

         correction = 1.0_R8P / flux_unit

         print '(A)', mpih%myrankstr//'Current before correction: '//trim(str(flux))
         print '(A)', mpih%myrankstr//trim(str(A))//' Amplitude A('//trim(str(n))//') before correction'
         print '(A)', mpih%myrankstr//'Amplitude scaling factor: '//trim(str(correction))

         amplitude = target_current * correction

         print '(A)', mpih%myrankstr//trim(str(amplitude))//' Amplitude A('//trim(str(n))//') after correction'
         print '(A)', mpih%myrankstr//'Final coil current '//trim(str(n))//': '//trim(str(amplitude*flux_unit))

      else

         print '(A)', mpih%myrankstr//'Amplitude A('//trim(str(n))//') not corrected: '//trim(str(amplitude))
         print '(A)', mpih%myrankstr//'Final coil current '//trim(str(n))//': '//trim(str(amplitude*flux_unit))

      endif

      endsubroutine compute_coil_current_density_flux_analytic_z
   endsubroutine set_rectangular_coil_z

   function rectangular_coil_A_at_point(xp, xc, idir_n, idir_a, idir_b, a1, a2, b1, b2, sigma) result(Ap)
   real(R8P),    intent(in) :: xp(3)  !< Punto di valutazione.
   real(R8P),    intent(in) :: xc(3)  !< Centro spira.
   integer(I4P), intent(in) :: idir_n !< Componente normale: 1=x, 2=y, 3=z.
   integer(I4P), intent(in) :: idir_a !< Prima coordinata locale nel piano spira.
   integer(I4P), intent(in) :: idir_b !< Seconda coordinata locale nel piano spira.
   real(R8P),    intent(in) :: a1, a2 !< Estremi lato locale a.
   real(R8P),    intent(in) :: b1, b2 !< Estremi lato locale b.
   real(R8P),    intent(in) :: sigma  !< Smearing unico della spira.
   real(R8P)                :: Ap(3)

   real(R8P) :: x_a, x_b, x_n
   real(R8P) :: A_1, A_2, A_3, A_4
   real(R8P) :: F_l, W_t, W_n

   Ap(:) = 0.0_R8P

   ! Schema locale nel piano della spira (a,b):
   !
   !          b
   !          ^
   !          |
   !   b2  3 <-------- 2
   !       |            |
   !       |            |
   !       |            |
   !   b1  4 --------> 1
   !          a1       a2  ---> a
   !
   ! Lati:
   !   1: b = b1, tangente lungo +a
   !   2: a = a2, tangente lungo +b
   !   3: b = b2, tangente lungo -a
   !   4: a = a1, tangente lungo -b

   x_a = xp(idir_a)
   x_b = xp(idir_b)
   x_n = xp(idir_n)

   W_n = tangential_window(s=x_n, smin=xc(idir_n)-sigma, &
                           smax=xc(idir_n)+sigma,        &
                           sigma=sigma)

   F_l = erf_function(s=x_b, mu=b1, sigma=sigma)
   W_t = tangential_window(s=x_a, smin=a1, smax=a2, sigma=sigma)
   A_1 = F_l*W_t*W_n

   F_l = erf_function(s=x_a, mu=a2, sigma=sigma)
   W_t = tangential_window(s=x_b, smin=b1, smax=b2, sigma=sigma)
   A_2 = -F_l*W_t*W_n

   F_l = erf_function(s=x_b, mu=b2, sigma=sigma)
   W_t = tangential_window(s=x_a, smin=a1, smax=a2, sigma=sigma)
   A_3 = -F_l*W_t*W_n

   F_l = erf_function(s=x_a, mu=a1, sigma=sigma)
   W_t = tangential_window(s=x_b, smin=b1, smax=b2, sigma=sigma)
   A_4 = F_l*W_t*W_n

   Ap(idir_n) = (A_1 + A_2 + A_3 + A_4)
   endfunction rectangular_coil_A_at_point

   subroutine set_circular_coil_x(self, n, verse)
   !< Set circular coil with normal direction parallel to x.
   class(prism_common_object), intent(inout) :: self                    !< Cpu object.
   integer(I4P),               intent(in)    :: n                       !< Coil number.
   real(R8P),                  intent(in)    :: verse                   !< Coil normal direction, +1=+x, -1=-x.
   real(R8P), allocatable                    :: A(:,:,:,:,:)            !< Total coil vector potential field.
   real(R8P), allocatable                    :: J_vec_buffer(:,:,:,:,:) !< Buffer variable for self%coil%J_vec.
   real(R8P)                                 :: A_c                     !< Circular vector potential contribution.
   real(R8P)                                 :: cell_coord(3)           !< Cell-center coordinate vector.
   real(R8P)                                 :: r                       !< Radial distance in the y-z plane.
   real(R8P)                                 :: F_r                     !< Radial error-function profile.
   real(R8P)                                 :: W_x                     !< Coil thickness window function along x.
   integer(I4P)                              :: b,i,j,k                 !< Counters.
   integer(I4P)                              :: progress_done           !< Completed source-term progress units.
   integer(I4P)                              :: progress_total          !< Total source-term progress units.
   integer(I4P)                              :: progress_percent        !< Last printed source-term progress percent.
   character(len=:), allocatable             :: progress_label          !< Source-term progress label.
   real(R8P), allocatable                    :: Ae(:,:,:,:)             !< Potential of one block, extended along the
                                                                        !< face normals for the ghost-face curls.
   logical, allocatable                      :: active(:)               !< Blocks the coil may give a source.
   real(R8P)                                 :: lo(3), hi(3)            !< Reach box of a block.
   real(R8P)                                 :: h                       !< Axial half-extent of the coil window.

   ! Associate grid, field, and coil data.
   associate(blocks_number=>self%adam%field%blocks_number, ni=>self%adam%grid%ni, nj=>self%adam%grid%nj,&
            nk=>self%adam%grid%nk, ngc=>self%adam%grid%ngc, x_c=>self%coil%x_center(n),                 &
            y_c=>self%coil%y_center(n), z_c=>self%coil%z_center(n), r_c=>self%coil%r_coil(n),           &
            normal=>self%coil%normal(n), nb=>self%adam%field%nb, x_cell=>self%adam%field%x_cell,        &
            y_cell=>self%adam%field%y_cell, z_cell=>self%adam%field%z_cell, sigma=>self%coil%sigma(n),  &
            J_vec=>self%coil%J_vec, hs=>self%fdv_half_stencil, dxyz=>self%adam%field%dxyz)

   allocate(A(1:3,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:nb))
   A(:,:,:,:,:) = 0.0_R8P

   allocate(J_vec_buffer(1:3,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:nb))
   J_vec_buffer(:,:,:,:,:) = 0.0_R8P

   progress_done = 0_I4P
   progress_total = blocks_number + 1_I4P
   progress_percent = -10_I4P
   progress_label = 'source coil '//trim(str(n,.true.))//' circular-x'
   call print_source_progress(label=progress_label, progress_done=progress_done, &
                              progress_total=progress_total, last_percent=progress_percent)

   ! Blocks out of the reach of the coil keep A = 0 and J = 0: there every erf is saturated, so the potential depends on
   ! the axial coordinate only (or is 0) across the stencils and its curl is exactly the 0 it would compute.
   h = sigma
   allocate(active(1:blocks_number))
   do b=1, blocks_number
      call coil_block_box(ngc=ngc, ni=ni, nj=nj, nk=nk, x_cell=x_cell(:,b), y_cell=y_cell(:,b), z_cell=z_cell(:,b), &
                          dxyz=dxyz(:,b), reach=hs, lo=lo, hi=hi)
      active(b) = helicon_block_active(lo=lo, hi=hi, x_c=x_c, y_c=y_c, z_c=z_c, normal=self%coil%normal(n), &
                                       Radius=r_c, sigma=sigma, csi_min=-h, csi_max=h)
   enddo

   do b=1, blocks_number
      if (.not.active(b)) then
         progress_done = progress_done + 1_I4P
         call print_source_progress(label=progress_label, progress_done=progress_done, &
                                    progress_total=progress_total, last_percent=progress_percent)
         cycle
      endif
      do k=1-ngc, nk+ngc
         do j=1-ngc, nj+ngc
            do i=1-ngc, ni+ngc
               cell_coord = [x_cell(i,b), y_cell(j,b), z_cell(k,b)]

               ! Circular coil in the y-z plane.
               r = sqrt((cell_coord(2)-y_c)**2 + (cell_coord(3)-z_c)**2)

               ! Radial profile. The minus sign gives positive circulation for verse = +1.
               F_r = -erf_function(s=r, mu=r_c, sigma=sigma)

               ! Thickness window along the coil normal direction.
               W_x = tangential_window(s=cell_coord(1), smin=x_c-sigma, smax=x_c+sigma, sigma=sigma)

               A_c = F_r*W_x

               ! Store vector potential component normal to the circular coil plane.
               A(1,i,j,k,b) = A_c
            enddo
         enddo
      enddo
      progress_done = progress_done + 1_I4P
      call print_source_progress(label=progress_label, progress_done=progress_done, &
                                 progress_total=progress_total, last_percent=progress_percent)
   enddo

   call self%compute_curl(hs=hs, ivar=1_I4P, q=A, curl=J_vec_buffer)

   ! Ghost faces (compute_curl covers the interior only): each block extended hs cells beyond its ghosts along the
   ! face normals, then the centred curl of every face ghost cell read from it (J_vec is stamped over the ghosted extent).
   allocate(Ae(1:3,1-ngc-hs:ni+ngc+hs,1-ngc-hs:nj+ngc+hs,1-ngc-hs:nk+ngc+hs))
   do b=1, blocks_number
      if (.not.active(b)) cycle
      call axial_coil_block_extension(hs=hs, ngc=ngc, ni=ni, nj=nj, nk=nk, x_cell=x_cell(:,b), y_cell=y_cell(:,b), &
                                      z_cell=z_cell(:,b), dxyz=dxyz(:,b), A=A(:,:,:,:,b), xc=[x_c, y_c, z_c],     &
                                      ax=1_I4P, r_c=r_c, h=h, sigma=sigma, Ae=Ae)
      call coil_face_ghost_curl(fdv_scheme=self%fdv_scheme, hs=hs, ngc=ngc, ni=ni, nj=nj, nk=nk, dxyz=dxyz(:,b), &
                                Ae=Ae, Jb=J_vec_buffer(:,:,:,:,b))
   enddo
   progress_done = progress_done + 1_I4P
   call print_source_progress(label=progress_label, progress_done=progress_done, &
                              progress_total=progress_total, last_percent=progress_percent)

   J_vec_buffer = J_vec_buffer * verse

   do b=1, blocks_number
      do k=1-ngc, nk+ngc
         do j=1-ngc, nj+ngc
            do i=1-ngc, ni+ngc
               if (maxval(abs(J_vec_buffer(:,i,j,k,b))) < 1e-12_R8P) then
                  J_vec_buffer(:,i,j,k,b) = 0.0_R8P
               endif
            enddo
         enddo
      enddo
   enddo

   J_vec(1:3,:,:,:,:,n) = J_vec(1:3,:,:,:,:,n) + J_vec_buffer

   ! The stamp (compute_coils_current_time_zero, compute_coils_current) reads coil_amplitude: the corrected amplitude of
   ! this coil's own current goes there, as for the other coil kinds; A(n) keeps the input current.
   self%coil%coil_amplitude(n) = self%coil%A(n)
   call compute_coil_current_density_flux_analytic_circular_x(x_c=x_c, y_c=y_c, z_c=z_c, r_c=r_c, &
                                                              A=self%coil%coil_amplitude(n), sigma=sigma, n=n, &
                                                              adjust_amplitude=.true.)

   endassociate

   contains
      subroutine compute_coil_current_density_flux_analytic_circular_x(x_c, y_c, z_c, r_c, sigma, A, n, adjust_amplitude)
      !< Analytic amplitude correction for a circular coil normal to x.
      !< The current is evaluated as the flux of Jy through the lower point z = z_c - r_c.
      real(R8P),    intent(in)    :: x_c              !< Coil center x-coordinate.
      real(R8P),    intent(in)    :: y_c              !< Coil center y-coordinate.
      real(R8P),    intent(in)    :: z_c              !< Coil center z-coordinate.
      real(R8P),    intent(in)    :: r_c              !< Circular coil radius.
      real(R8P),    intent(in)    :: sigma            !< Coil Gaussian smoothing width.
      real(R8P),    intent(inout) :: A                !< Coil amplitude, corrected in place.
      integer(I4P), intent(in)    :: n                !< Coil number.
      logical,      intent(in)    :: adjust_amplitude !< If true, correct the coil amplitude.
      real(R8P), parameter        :: alpha = 3.5_R8P  !< Half-width of the integration interval in sigma units.
      real(R8P)                   :: x_l              !< Lower x-boundary of the coil thickness window.
      real(R8P)                   :: x_u              !< Upper x-boundary of the coil thickness window.
      real(R8P)                   :: x_s              !< x-coordinate of the flux-section center.
      real(R8P)                   :: z_s              !< z-coordinate of the lower flux-section center.
      real(R8P)                   :: x_1              !< Lower x-integration boundary.
      real(R8P)                   :: x_2              !< Upper x-integration boundary.
      real(R8P)                   :: r_1              !< Lower radial integration boundary.
      real(R8P)                   :: r_2              !< Upper radial integration boundary.
      real(R8P)                   :: de_r             !< Difference E_R(r_2)-E_R(r_1).
      real(R8P)                   :: i_x              !< Integral of W_x over the x-integration interval.
      real(R8P)                   :: i_y_c            !< Flux contribution associated with the circular current profile.
      real(R8P)                   :: flux_unit        !< Analytic current flux for unit amplitude.
      real(R8P)                   :: flux             !< Analytic current flux before amplitude correction.
      real(R8P)                   :: correction       !< Amplitude correction factor.
      real(R8P)                   :: target_current   !< Target input current.

      target_current = A

      if (r_c <= alpha*sigma) then
         error stop 'compute_coil_current_density_flux_analytic_circular_x: r_c must be larger than alpha*sigma'
      endif

      ! Set x-window boundaries:
      ! W_x = 1/2 * [E_x_l - E_x_u].
      x_l = x_c - sigma
      x_u = x_c + sigma

      ! Set flux section for the lower point of the circular coil.
      x_s = x_c
      z_s = z_c - r_c

      x_1 = x_s - alpha * sigma
      x_2 = x_s + alpha * sigma

      r_1 = r_c - alpha * sigma
      r_2 = r_c + alpha * sigma

      ! Integral of W_x over x.
      i_x = 0.5_R8P * (                                        &
            erf_primitive_function(s=x_2, mu=x_l, sigma=sigma) &
          - erf_primitive_function(s=x_1, mu=x_l, sigma=sigma) &
          - erf_primitive_function(s=x_2, mu=x_u, sigma=sigma) &
          + erf_primitive_function(s=x_1, mu=x_u, sigma=sigma))

      ! Radial Gaussian flux contribution.
      de_r = erf_function(s=r_2, mu=r_c, sigma=sigma) &
           - erf_function(s=r_1, mu=r_c, sigma=sigma)

      i_y_c = i_x * de_r

      flux_unit = abs(i_y_c)
      flux      = target_current * flux_unit

      if (adjust_amplitude) then

         correction = 1.0_R8P / flux_unit

         print '(A)', mpih%myrankstr//'Current before correction: '//trim(str(flux))
         print '(A)', mpih%myrankstr//trim(str(A))//' Amplitude A('//trim(str(n))//') before correction'
         print '(A)', mpih%myrankstr//'Amplitude scaling factor: '//trim(str(correction))

         A = target_current * correction

         print '(A)', mpih%myrankstr//trim(str(A))//' Amplitude A('//trim(str(n))//') after correction'
         print '(A)', mpih%myrankstr//'Final coil current '//trim(str(n))//': '//trim(str(A*flux_unit))

      else

         print '(A)', mpih%myrankstr//'Amplitude A('//trim(str(n))//') not corrected: '//trim(str(A))
         print '(A)', mpih%myrankstr//'Final coil current '//trim(str(n))//': '//trim(str(flux))

      endif

      endsubroutine compute_coil_current_density_flux_analytic_circular_x

   endsubroutine set_circular_coil_x

   subroutine set_circular_coil_y(self, n, verse)
   !< Set circular coil with normal direction parallel to y.
   class(prism_common_object), intent(inout) :: self                    !< Cpu object.
   integer(I4P),               intent(in)    :: n                       !< Coil number.
   real(R8P),                  intent(in)    :: verse                   !< Coil normal direction, +1=+y, -1=-y.
   real(R8P), allocatable                    :: A(:,:,:,:,:)            !< Total coil vector potential field.
   real(R8P), allocatable                    :: J_vec_buffer(:,:,:,:,:) !< Buffer variable for self%coil%J_vec.
   real(R8P)                                 :: A_c                     !< Circular vector potential contribution.
   real(R8P)                                 :: cell_coord(3)           !< Cell-center coordinate vector.
   real(R8P)                                 :: r                       !< Radial distance in the x-z plane.
   real(R8P)                                 :: F_r                     !< Radial error-function profile.
   real(R8P)                                 :: W_y                     !< Coil thickness window function along y.
   integer(I4P)                              :: b,i,j,k                 !< Counters.
   integer(I4P)                              :: progress_done           !< Completed source-term progress units.
   integer(I4P)                              :: progress_total          !< Total source-term progress units.
   integer(I4P)                              :: progress_percent        !< Last printed source-term progress percent.
   character(len=:), allocatable             :: progress_label          !< Source-term progress label.
   real(R8P), allocatable                    :: Ae(:,:,:,:)             !< Potential of one block, extended along the
                                                                        !< face normals for the ghost-face curls.
   logical, allocatable                      :: active(:)               !< Blocks the coil may give a source.
   real(R8P)                                 :: lo(3), hi(3)            !< Reach box of a block.
   real(R8P)                                 :: h                       !< Axial half-extent of the coil window.

   ! Associate grid, field, and coil data.
   associate(blocks_number=>self%adam%field%blocks_number, ni=>self%adam%grid%ni, nj=>self%adam%grid%nj,&
            nk=>self%adam%grid%nk, ngc=>self%adam%grid%ngc, x_c=>self%coil%x_center(n),                 &
            y_c=>self%coil%y_center(n), z_c=>self%coil%z_center(n), r_c=>self%coil%r_coil(n),           &
            normal=>self%coil%normal(n), nb=>self%adam%field%nb, x_cell=>self%adam%field%x_cell,        &
            y_cell=>self%adam%field%y_cell, z_cell=>self%adam%field%z_cell, sigma=>self%coil%sigma(n),  &
            J_vec=>self%coil%J_vec, hs=>self%fdv_half_stencil, dxyz=>self%adam%field%dxyz)

   allocate(A(1:3,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:nb))
   A(:,:,:,:,:) = 0.0_R8P

   allocate(J_vec_buffer(1:3,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:nb))
   J_vec_buffer(:,:,:,:,:) = 0.0_R8P

   progress_done = 0_I4P
   progress_total = blocks_number + 1_I4P
   progress_percent = -10_I4P
   progress_label = 'source coil '//trim(str(n,.true.))//' circular-y'
   call print_source_progress(label=progress_label, progress_done=progress_done, &
                              progress_total=progress_total, last_percent=progress_percent)

   ! Blocks out of the reach of the coil keep A = 0 and J = 0: there every erf is saturated, so the potential depends on
   ! the axial coordinate only (or is 0) across the stencils and its curl is exactly the 0 it would compute.
   h = sigma
   allocate(active(1:blocks_number))
   do b=1, blocks_number
      call coil_block_box(ngc=ngc, ni=ni, nj=nj, nk=nk, x_cell=x_cell(:,b), y_cell=y_cell(:,b), z_cell=z_cell(:,b), &
                          dxyz=dxyz(:,b), reach=hs, lo=lo, hi=hi)
      active(b) = helicon_block_active(lo=lo, hi=hi, x_c=x_c, y_c=y_c, z_c=z_c, normal=self%coil%normal(n), &
                                       Radius=r_c, sigma=sigma, csi_min=-h, csi_max=h)
   enddo

   do b=1, blocks_number
      if (.not.active(b)) then
         progress_done = progress_done + 1_I4P
         call print_source_progress(label=progress_label, progress_done=progress_done, &
                                    progress_total=progress_total, last_percent=progress_percent)
         cycle
      endif
      do k=1-ngc, nk+ngc
         do j=1-ngc, nj+ngc
            do i=1-ngc, ni+ngc
               cell_coord = [x_cell(i,b), y_cell(j,b), z_cell(k,b)]

               ! Circular coil in the x-z plane.
               r = sqrt((cell_coord(1)-x_c)**2 + (cell_coord(3)-z_c)**2)

               ! Radial profile. The minus sign gives positive circulation for verse = +1.
               F_r = -erf_function(s=r, mu=r_c, sigma=sigma)

               ! Thickness window along the coil normal direction.
               W_y = tangential_window(s=cell_coord(2), smin=y_c-sigma, smax=y_c+sigma, sigma=sigma)

               A_c = F_r*W_y

               ! Store vector potential component normal to the circular coil plane.
               A(2,i,j,k,b) = A_c
            enddo
         enddo
      enddo
      progress_done = progress_done + 1_I4P
      call print_source_progress(label=progress_label, progress_done=progress_done, &
                                 progress_total=progress_total, last_percent=progress_percent)
   enddo

   call self%compute_curl(hs=hs, ivar=1_I4P, q=A, curl=J_vec_buffer)

   ! Ghost faces (compute_curl covers the interior only): each block extended hs cells beyond its ghosts along the
   ! face normals, then the centred curl of every face ghost cell read from it (J_vec is stamped over the ghosted extent).
   allocate(Ae(1:3,1-ngc-hs:ni+ngc+hs,1-ngc-hs:nj+ngc+hs,1-ngc-hs:nk+ngc+hs))
   do b=1, blocks_number
      if (.not.active(b)) cycle
      call axial_coil_block_extension(hs=hs, ngc=ngc, ni=ni, nj=nj, nk=nk, x_cell=x_cell(:,b), y_cell=y_cell(:,b), &
                                      z_cell=z_cell(:,b), dxyz=dxyz(:,b), A=A(:,:,:,:,b), xc=[x_c, y_c, z_c],     &
                                      ax=2_I4P, r_c=r_c, h=h, sigma=sigma, Ae=Ae)
      call coil_face_ghost_curl(fdv_scheme=self%fdv_scheme, hs=hs, ngc=ngc, ni=ni, nj=nj, nk=nk, dxyz=dxyz(:,b), &
                                Ae=Ae, Jb=J_vec_buffer(:,:,:,:,b))
   enddo
   progress_done = progress_done + 1_I4P
   call print_source_progress(label=progress_label, progress_done=progress_done, &
                              progress_total=progress_total, last_percent=progress_percent)

   J_vec_buffer = J_vec_buffer * verse

   do b=1, blocks_number
      do k=1-ngc, nk+ngc
         do j=1-ngc, nj+ngc
            do i=1-ngc, ni+ngc
               if (maxval(abs(J_vec_buffer(:,i,j,k,b))) < 1e-12_R8P) then
                  J_vec_buffer(:,i,j,k,b) = 0.0_R8P
               endif
            enddo
         enddo
      enddo
   enddo

   J_vec(1:3,:,:,:,:,n) = J_vec(1:3,:,:,:,:,n) + J_vec_buffer

   ! The stamp (compute_coils_current_time_zero, compute_coils_current) reads coil_amplitude: the corrected amplitude of
   ! this coil's own current goes there, as for the other coil kinds; A(n) keeps the input current.
   self%coil%coil_amplitude(n) = self%coil%A(n)
   call compute_coil_current_density_flux_analytic_circular_y(x_c=x_c, y_c=y_c, z_c=z_c, r_c=r_c, &
                                                              A=self%coil%coil_amplitude(n), sigma=sigma, n=n, &
                                                              adjust_amplitude=.true.)

   endassociate

   contains
      subroutine compute_coil_current_density_flux_analytic_circular_y(x_c, y_c, z_c, r_c, sigma, A, n, adjust_amplitude)
      !< Analytic amplitude correction for a circular coil normal to y.
      !< The current is evaluated as the flux of Jz through the left point x = x_c - r_c.
      real(R8P),    intent(in)    :: x_c              !< Coil center x-coordinate.
      real(R8P),    intent(in)    :: y_c              !< Coil center y-coordinate.
      real(R8P),    intent(in)    :: z_c              !< Coil center z-coordinate.
      real(R8P),    intent(in)    :: r_c              !< Circular coil radius.
      real(R8P),    intent(in)    :: sigma            !< Coil Gaussian smoothing width.
      real(R8P),    intent(inout) :: A                !< Coil amplitude, corrected in place.
      integer(I4P), intent(in)    :: n                !< Coil number.
      logical,      intent(in)    :: adjust_amplitude !< If true, correct the coil amplitude.
      real(R8P), parameter        :: alpha = 3.5_R8P  !< Half-width of the integration interval in sigma units.
      real(R8P)                   :: y_l              !< Lower y-boundary of the coil thickness window.
      real(R8P)                   :: y_u              !< Upper y-boundary of the coil thickness window.
      real(R8P)                   :: x_s              !< x-coordinate of the left flux-section center.
      real(R8P)                   :: y_s              !< y-coordinate of the flux-section center.
      real(R8P)                   :: y_1              !< Lower y-integration boundary.
      real(R8P)                   :: y_2              !< Upper y-integration boundary.
      real(R8P)                   :: r_1              !< Lower radial integration boundary.
      real(R8P)                   :: r_2              !< Upper radial integration boundary.
      real(R8P)                   :: de_r             !< Difference E_R(r_2)-E_R(r_1).
      real(R8P)                   :: i_y              !< Integral of W_y over the y-integration interval.
      real(R8P)                   :: i_z_c            !< Flux contribution associated with the circular current profile.
      real(R8P)                   :: flux_unit        !< Analytic current flux for unit amplitude.
      real(R8P)                   :: flux             !< Analytic current flux before amplitude correction.
      real(R8P)                   :: correction       !< Amplitude correction factor.
      real(R8P)                   :: target_current   !< Target input current.

      target_current = A

      if (r_c <= alpha*sigma) then
         error stop 'compute_coil_current_density_flux_analytic_circular_y: r_c must be larger than alpha*sigma'
      endif

      ! Set y-window boundaries:
      ! W_y = 1/2 * [E_y_l - E_y_u].
      y_l = y_c - sigma
      y_u = y_c + sigma

      ! Set flux section for the left point of the circular coil.
      x_s = x_c - r_c
      y_s = y_c

      y_1 = y_s - alpha * sigma
      y_2 = y_s + alpha * sigma

      r_1 = r_c - alpha * sigma
      r_2 = r_c + alpha * sigma

      ! Integral of W_y over y.
      i_y = 0.5_R8P * (                                        &
            erf_primitive_function(s=y_2, mu=y_l, sigma=sigma) &
          - erf_primitive_function(s=y_1, mu=y_l, sigma=sigma) &
          - erf_primitive_function(s=y_2, mu=y_u, sigma=sigma) &
          + erf_primitive_function(s=y_1, mu=y_u, sigma=sigma))

      ! Radial Gaussian flux contribution.
      de_r = erf_function(s=r_2, mu=r_c, sigma=sigma) &
           - erf_function(s=r_1, mu=r_c, sigma=sigma)

      i_z_c = i_y * de_r

      flux_unit = abs(i_z_c)
      flux      = target_current * flux_unit

      if (adjust_amplitude) then

         correction = 1.0_R8P / flux_unit

         print '(A)', mpih%myrankstr//'Current before correction: '//trim(str(flux))
         print '(A)', mpih%myrankstr//trim(str(A))//' Amplitude A('//trim(str(n))//') before correction'
         print '(A)', mpih%myrankstr//'Amplitude scaling factor: '//trim(str(correction))

         A = target_current * correction

         print '(A)', mpih%myrankstr//trim(str(A))//' Amplitude A('//trim(str(n))//') after correction'
         print '(A)', mpih%myrankstr//'Final coil current '//trim(str(n))//': '//trim(str(A*flux_unit))

      else

         print '(A)', mpih%myrankstr//'Amplitude A('//trim(str(n))//') not corrected: '//trim(str(A))
         print '(A)', mpih%myrankstr//'Final coil current '//trim(str(n))//': '//trim(str(flux))

      endif

      endsubroutine compute_coil_current_density_flux_analytic_circular_y

   endsubroutine set_circular_coil_y

   subroutine set_circular_coil_z(self, n, verse)
   !< Set circular coil with normal direction parallel to z.
   class(prism_common_object), intent(inout) :: self                    !< Cpu object.
   integer(I4P),               intent(in)    :: n                       !< Coil number.
   real(R8P),                  intent(in)    :: verse                   !< Coil normal direction, +1=+z, -1=-z.
   real(R8P), allocatable                    :: A(:,:,:,:,:)            !< Total coil vector potential field.
   real(R8P), allocatable                    :: J_vec_buffer(:,:,:,:,:) !< Buffer variable for self%coil%J_vec.
   real(R8P)                                 :: A_c                     !< Circular vector potential contribution.
   real(R8P)                                 :: cell_coord(3)           !< Cell-center coordinate vector.
   real(R8P)                                 :: r                       !< Radial distance in the x-y plane.
   real(R8P)                                 :: F_r                     !< Radial error-function profile.
   real(R8P)                                 :: W_z                     !< Coil thickness window function along z.
   integer(I4P)                              :: b,i,j,k                 !< Counters.
   integer(I4P)                              :: progress_done           !< Completed source-term progress units.
   integer(I4P)                              :: progress_total          !< Total source-term progress units.
   integer(I4P)                              :: progress_percent        !< Last printed source-term progress percent.
   character(len=:), allocatable             :: progress_label          !< Source-term progress label.
   real(R8P), allocatable                    :: Ae(:,:,:,:)             !< Potential of one block, extended along the
                                                                        !< face normals for the ghost-face curls.
   logical, allocatable                      :: active(:)               !< Blocks the coil may give a source.
   real(R8P)                                 :: lo(3), hi(3)            !< Reach box of a block.
   real(R8P)                                 :: h                       !< Axial half-extent of the coil window.

   ! Associate grid, field, and coil data.
   associate(blocks_number=>self%adam%field%blocks_number, ni=>self%adam%grid%ni, nj=>self%adam%grid%nj,&
            nk=>self%adam%grid%nk, ngc=>self%adam%grid%ngc, x_c=>self%coil%x_center(n),                 &
            y_c=>self%coil%y_center(n), z_c=>self%coil%z_center(n), r_c=>self%coil%r_coil(n),           &
            normal=>self%coil%normal(n), nb=>self%adam%field%nb, x_cell=>self%adam%field%x_cell,        &
            y_cell=>self%adam%field%y_cell, z_cell=>self%adam%field%z_cell, sigma=>self%coil%sigma(n),  &
            J_vec=>self%coil%J_vec, hs=>self%fdv_half_stencil, dxyz=>self%adam%field%dxyz)

   allocate(A(1:3,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:nb))
   A(:,:,:,:,:) = 0.0_R8P

   allocate(J_vec_buffer(1:3,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:nb))
   J_vec_buffer(:,:,:,:,:) = 0.0_R8P

   progress_done = 0_I4P
   progress_total = blocks_number + 1_I4P
   progress_percent = -10_I4P
   progress_label = 'source coil '//trim(str(n,.true.))//' circular-z'
   call print_source_progress(label=progress_label, progress_done=progress_done, &
                              progress_total=progress_total, last_percent=progress_percent)

   ! Blocks out of the reach of the coil keep A = 0 and J = 0: there every erf is saturated, so the potential depends on
   ! the axial coordinate only (or is 0) across the stencils and its curl is exactly the 0 it would compute.
   h = sigma
   allocate(active(1:blocks_number))
   do b=1, blocks_number
      call coil_block_box(ngc=ngc, ni=ni, nj=nj, nk=nk, x_cell=x_cell(:,b), y_cell=y_cell(:,b), z_cell=z_cell(:,b), &
                          dxyz=dxyz(:,b), reach=hs, lo=lo, hi=hi)
      active(b) = helicon_block_active(lo=lo, hi=hi, x_c=x_c, y_c=y_c, z_c=z_c, normal=self%coil%normal(n), &
                                       Radius=r_c, sigma=sigma, csi_min=-h, csi_max=h)
   enddo

   do b=1, blocks_number
      if (.not.active(b)) then
         progress_done = progress_done + 1_I4P
         call print_source_progress(label=progress_label, progress_done=progress_done, &
                                    progress_total=progress_total, last_percent=progress_percent)
         cycle
      endif
      do k=1-ngc, nk+ngc
         do j=1-ngc, nj+ngc
            do i=1-ngc, ni+ngc
               cell_coord = [x_cell(i,b), y_cell(j,b), z_cell(k,b)]

               ! Circular coil in the x-y plane.
               r = sqrt((cell_coord(1)-x_c)**2 + (cell_coord(2)-y_c)**2)

               ! Radial profile. The minus sign gives positive circulation for verse = +1.
               F_r = -erf_function(s=r, mu=r_c, sigma=sigma)

               ! Thickness window along the coil normal direction.
               W_z = tangential_window(s=cell_coord(3), smin=z_c-sigma, smax=z_c+sigma, sigma=sigma)

               A_c = F_r*W_z

               ! Store vector potential component normal to the circular coil plane.
               A(3,i,j,k,b) = A_c
            enddo
         enddo
      enddo
      progress_done = progress_done + 1_I4P
      call print_source_progress(label=progress_label, progress_done=progress_done, &
                                 progress_total=progress_total, last_percent=progress_percent)
   enddo

   call self%compute_curl(hs=hs, ivar=1_I4P, q=A, curl=J_vec_buffer)

   ! Ghost faces (compute_curl covers the interior only): each block extended hs cells beyond its ghosts along the
   ! face normals, then the centred curl of every face ghost cell read from it (J_vec is stamped over the ghosted extent).
   allocate(Ae(1:3,1-ngc-hs:ni+ngc+hs,1-ngc-hs:nj+ngc+hs,1-ngc-hs:nk+ngc+hs))
   do b=1, blocks_number
      if (.not.active(b)) cycle
      call axial_coil_block_extension(hs=hs, ngc=ngc, ni=ni, nj=nj, nk=nk, x_cell=x_cell(:,b), y_cell=y_cell(:,b), &
                                      z_cell=z_cell(:,b), dxyz=dxyz(:,b), A=A(:,:,:,:,b), xc=[x_c, y_c, z_c],     &
                                      ax=3_I4P, r_c=r_c, h=h, sigma=sigma, Ae=Ae)
      call coil_face_ghost_curl(fdv_scheme=self%fdv_scheme, hs=hs, ngc=ngc, ni=ni, nj=nj, nk=nk, dxyz=dxyz(:,b), &
                                Ae=Ae, Jb=J_vec_buffer(:,:,:,:,b))
   enddo
   progress_done = progress_done + 1_I4P
   call print_source_progress(label=progress_label, progress_done=progress_done, &
                              progress_total=progress_total, last_percent=progress_percent)

   J_vec_buffer = J_vec_buffer * verse

   do b=1, blocks_number
      do k=1-ngc, nk+ngc
         do j=1-ngc, nj+ngc
            do i=1-ngc, ni+ngc
               if (maxval(abs(J_vec_buffer(:,i,j,k,b))) < 1e-12_R8P) then
                  J_vec_buffer(:,i,j,k,b) = 0.0_R8P
               endif
            enddo
         enddo
      enddo
   enddo

   J_vec(1:3,:,:,:,:,n) = J_vec(1:3,:,:,:,:,n) + J_vec_buffer

   ! The stamp (compute_coils_current_time_zero, compute_coils_current) reads coil_amplitude: the corrected amplitude of
   ! this coil's own current goes there, as for the other coil kinds; A(n) keeps the input current.
   self%coil%coil_amplitude(n) = self%coil%A(n)
   call compute_coil_current_density_flux_analytic_circular_z(x_c=x_c, y_c=y_c, z_c=z_c, r_c=r_c, &
                                                              A=self%coil%coil_amplitude(n), sigma=sigma, n=n, &
                                                              adjust_amplitude=.true.)

   endassociate

   contains
      subroutine compute_coil_current_density_flux_analytic_circular_z(x_c, y_c, z_c, r_c, sigma, A, n, adjust_amplitude)
      !< Analytic amplitude correction for a circular coil normal to z.
      !< The current is evaluated as the flux of Jy through the left point x = x_c - r_c.
      real(R8P),    intent(in)    :: x_c              !< Coil center x-coordinate.
      real(R8P),    intent(in)    :: y_c              !< Coil center y-coordinate.
      real(R8P),    intent(in)    :: z_c              !< Coil center z-coordinate.
      real(R8P),    intent(in)    :: r_c              !< Circular coil radius.
      real(R8P),    intent(in)    :: sigma            !< Coil Gaussian smoothing width.
      real(R8P),    intent(inout) :: A                !< Coil amplitude, corrected in place.
      integer(I4P), intent(in)    :: n                !< Coil number.
      logical,      intent(in)    :: adjust_amplitude !< If true, correct the coil amplitude.
      real(R8P), parameter        :: alpha = 3.5_R8P  !< Half-width of the integration interval in sigma units.
      real(R8P)                   :: z_l              !< Lower z-boundary of the coil thickness window.
      real(R8P)                   :: z_u              !< Upper z-boundary of the coil thickness window.
      real(R8P)                   :: x_s              !< x-coordinate of the left flux-section center.
      real(R8P)                   :: z_s              !< z-coordinate of the flux-section center.
      real(R8P)                   :: z_1              !< Lower z-integration boundary.
      real(R8P)                   :: z_2              !< Upper z-integration boundary.
      real(R8P)                   :: r_1              !< Lower radial integration boundary.
      real(R8P)                   :: r_2              !< Upper radial integration boundary.
      real(R8P)                   :: de_r             !< Difference E_R(r_2)-E_R(r_1).
      real(R8P)                   :: i_z              !< Integral of W_z over the z-integration interval.
      real(R8P)                   :: i_y_c            !< Flux contribution associated with the circular current profile.
      real(R8P)                   :: flux_unit        !< Analytic current flux for unit amplitude.
      real(R8P)                   :: flux             !< Analytic current flux before amplitude correction.
      real(R8P)                   :: correction       !< Amplitude correction factor.
      real(R8P)                   :: target_current   !< Target input current.

      target_current = A

      if (r_c <= alpha*sigma) then
         error stop 'compute_coil_current_density_flux_analytic_circular_z: r_c must be larger than alpha*sigma'
      endif

      ! Set z-window boundaries:
      ! W_z = 1/2 * [E_z_l - E_z_u].
      z_l = z_c - sigma
      z_u = z_c + sigma

      ! Set flux section for the left point of the circular coil.
      x_s = x_c - r_c
      z_s = z_c

      z_1 = z_s - alpha * sigma
      z_2 = z_s + alpha * sigma

      r_1 = r_c - alpha * sigma
      r_2 = r_c + alpha * sigma

      ! Integral of W_z over z.
      i_z = 0.5_R8P * (                                        &
            erf_primitive_function(s=z_2, mu=z_l, sigma=sigma) &
          - erf_primitive_function(s=z_1, mu=z_l, sigma=sigma) &
          - erf_primitive_function(s=z_2, mu=z_u, sigma=sigma) &
          + erf_primitive_function(s=z_1, mu=z_u, sigma=sigma))

      ! Radial Gaussian flux contribution.
      de_r = erf_function(s=r_2, mu=r_c, sigma=sigma) &
           - erf_function(s=r_1, mu=r_c, sigma=sigma)

      ! At x = x_c-r_c, the positive-normal circulation has Jy < 0.
      i_y_c = -i_z * de_r

      flux_unit = abs(i_y_c)
      flux      = target_current * flux_unit

      if (adjust_amplitude) then

         correction = 1.0_R8P / flux_unit

         print '(A)', mpih%myrankstr//'Current before correction: '//trim(str(flux))
         print '(A)', mpih%myrankstr//trim(str(A))//' Amplitude A('//trim(str(n))//') before correction'
         print '(A)', mpih%myrankstr//'Amplitude scaling factor: '//trim(str(correction))

         A = target_current * correction

         print '(A)', mpih%myrankstr//trim(str(A))//' Amplitude A('//trim(str(n))//') after correction'
         print '(A)', mpih%myrankstr//'Final coil current '//trim(str(n))//': '//trim(str(A*flux_unit))

      else

         print '(A)', mpih%myrankstr//'Amplitude A('//trim(str(n))//') not corrected: '//trim(str(A))
         print '(A)', mpih%myrankstr//'Final coil current '//trim(str(n))//': '//trim(str(flux))

      endif

      endsubroutine compute_coil_current_density_flux_analytic_circular_z

   endsubroutine set_circular_coil_z

   subroutine set_solenoid_x(self, n, verse)
   !< Set solenoid with axis direction parallel to x.
   class(prism_common_object), intent(inout) :: self                    !< Cpu object.
   integer(I4P),               intent(in)    :: n                       !< Coil number.
   real(R8P),                  intent(in)    :: verse                   !< Solenoid axis direction, +1=+x, -1=-x.
   real(R8P), allocatable                    :: A(:,:,:,:,:)            !< Total solenoid vector potential field.
   real(R8P), allocatable                    :: J_vec_buffer(:,:,:,:,:) !< Buffer variable for self%coil%J_vec.
   real(R8P)                                 :: cell_coord(3)           !< Cell-center coordinate vector.
   real(R8P)                                 :: rho                     !< Radial distance in the y-z plane.
   real(R8P)                                 :: F_n                     !< Radial error-function profile.
   real(R8P)                                 :: W_x                     !< Axial window function along x.
   integer(I4P)                              :: b,i,j,k                 !< Counters.
   integer(I4P)                              :: progress_done           !< Completed source-term progress units.
   integer(I4P)                              :: progress_total          !< Total source-term progress units.
   integer(I4P)                              :: progress_percent        !< Last printed source-term progress percent.
   character(len=:), allocatable             :: progress_label          !< Source-term progress label.
   real(R8P), allocatable                    :: Ae(:,:,:,:)             !< Potential of one block, extended along the
                                                                        !< face normals for the ghost-face curls.
   logical, allocatable                      :: active(:)               !< Blocks the coil may give a source.
   real(R8P)                                 :: lo(3), hi(3)            !< Reach box of a block.
   real(R8P)                                 :: h                       !< Axial half-extent of the coil window.

   ! Associate grid, field, and coil data.
   associate(blocks_number=>self%adam%field%blocks_number, ni=>self%adam%grid%ni, nj=>self%adam%grid%nj,&
            nk=>self%adam%grid%nk, ngc=>self%adam%grid%ngc, x_c=>self%coil%x_center(n),                 &
            y_c=>self%coil%y_center(n), z_c=>self%coil%z_center(n), r_coil=>self%coil%r_coil(n),        &
            l_sol=>self%coil%l_solenoid(n), windings=>self%coil%windings(n),                            &
            nb=>self%adam%field%nb, x_cell=>self%adam%field%x_cell, y_cell=>self%adam%field%y_cell,     &
            z_cell=>self%adam%field%z_cell, sigma=>self%coil%sigma(n), J_vec=>self%coil%J_vec,          &
            hs=>self%fdv_half_stencil, dxyz=>self%adam%field%dxyz)

   allocate(A(1:3,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:nb))
   A(:,:,:,:,:) = 0.0_R8P

   allocate(J_vec_buffer(1:3,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:nb))
   J_vec_buffer(:,:,:,:,:) = 0.0_R8P

   progress_done = 0_I4P
   progress_total = blocks_number + 1_I4P
   progress_percent = -10_I4P
   progress_label = 'source coil '//trim(str(n,.true.))//' solenoid-x'
   call print_source_progress(label=progress_label, progress_done=progress_done, &
                              progress_total=progress_total, last_percent=progress_percent)

   ! Blocks out of the reach of the coil keep A = 0 and J = 0: there every erf is saturated, so the potential depends on
   ! the axial coordinate only (or is 0) across the stencils and its curl is exactly the 0 it would compute.
   h = 0.5_R8P*l_sol
   allocate(active(1:blocks_number))
   do b=1, blocks_number
      call coil_block_box(ngc=ngc, ni=ni, nj=nj, nk=nk, x_cell=x_cell(:,b), y_cell=y_cell(:,b), z_cell=z_cell(:,b), &
                          dxyz=dxyz(:,b), reach=hs, lo=lo, hi=hi)
      active(b) = helicon_block_active(lo=lo, hi=hi, x_c=x_c, y_c=y_c, z_c=z_c, normal=self%coil%normal(n), &
                                       Radius=r_coil, sigma=sigma, csi_min=-h, csi_max=h)
   enddo

   do b=1, blocks_number
      if (.not.active(b)) then
         progress_done = progress_done + 1_I4P
         call print_source_progress(label=progress_label, progress_done=progress_done, &
                                    progress_total=progress_total, last_percent=progress_percent)
         cycle
      endif
      do k=1-ngc, nk+ngc
         do j=1-ngc, nj+ngc
            do i=1-ngc, ni+ngc
               cell_coord = [x_cell(i,b), y_cell(j,b), z_cell(k,b)]

               rho = sqrt((cell_coord(2)-y_c)**2 + (cell_coord(3)-z_c)**2)

               F_n = erf_function(s=rho, mu=r_coil, sigma=sigma)

               W_x = tangential_window(s     = cell_coord(1),     &
                                       smin  = x_c-0.5_R8P*l_sol, &
                                       smax  = x_c+0.5_R8P*l_sol, &
                                       sigma = sigma)

               A(1,i,j,k,b) = -F_n*W_x
            enddo
         enddo
      enddo
      progress_done = progress_done + 1_I4P
      call print_source_progress(label=progress_label, progress_done=progress_done, &
                                 progress_total=progress_total, last_percent=progress_percent)
   enddo

   call self%compute_curl(hs=hs, ivar=1_I4P, q=A, curl=J_vec_buffer)

   ! Ghost faces (compute_curl covers the interior only): each block extended hs cells beyond its ghosts along the
   ! face normals, then the centred curl of every face ghost cell read from it (J_vec is stamped over the ghosted extent).
   allocate(Ae(1:3,1-ngc-hs:ni+ngc+hs,1-ngc-hs:nj+ngc+hs,1-ngc-hs:nk+ngc+hs))
   do b=1, blocks_number
      if (.not.active(b)) cycle
      call axial_coil_block_extension(hs=hs, ngc=ngc, ni=ni, nj=nj, nk=nk, x_cell=x_cell(:,b), y_cell=y_cell(:,b), &
                                      z_cell=z_cell(:,b), dxyz=dxyz(:,b), A=A(:,:,:,:,b), xc=[x_c, y_c, z_c],     &
                                      ax=1_I4P, r_c=r_coil, h=h, sigma=sigma, Ae=Ae)
      call coil_face_ghost_curl(fdv_scheme=self%fdv_scheme, hs=hs, ngc=ngc, ni=ni, nj=nj, nk=nk, dxyz=dxyz(:,b), &
                                Ae=Ae, Jb=J_vec_buffer(:,:,:,:,b))
   enddo
   progress_done = progress_done + 1_I4P
   call print_source_progress(label=progress_label, progress_done=progress_done, &
                              progress_total=progress_total, last_percent=progress_percent)

   J_vec_buffer = J_vec_buffer * verse

   do b=1, blocks_number
      do k=1-ngc, nk+ngc
         do j=1-ngc, nj+ngc
            do i=1-ngc, ni+ngc
               if (maxval(abs(J_vec_buffer(:,i,j,k,b))) < 1e-12_R8P) then
                  J_vec_buffer(:,i,j,k,b) = 0.0_R8P
               endif
            enddo
         enddo
      enddo
   enddo

   J_vec(1:3,:,:,:,:,n) = J_vec(1:3,:,:,:,:,n) + J_vec_buffer

   !if (n == 1_I4P) then
      call compute_solenoid_current_density_flux_analytic_x(x_c=x_c, y_c=y_c, z_c=z_c, r_coil=r_coil, &
                                                            l_sol=l_sol, windings=windings,           &
                                                            A=self%coil%A(n), sigma=sigma, n=n,       &
                                                            amplitude=self%coil%coil_amplitude(n),    &
                                                            adjust_amplitude=.true.)
   !else
   !   self%coil%A(n) = self%coil%A(1)
   !   call compute_solenoid_current_density_flux_analytic_x(x_c=x_c, y_c=y_c, z_c=z_c, r_coil=r_coil, &
   !                                                         l_sol=l_sol, windings=windings,           &
   !                                                         A=self%coil%A(n), sigma=sigma, n=n,       &
   !                                                         amplitude=self%coil%coil_amplitude(n),    &
   !                                                         adjust_amplitude=.false.)
   !endif

   endassociate

   contains
      subroutine compute_solenoid_current_density_flux_analytic_x(x_c, y_c, z_c, r_coil, l_sol, windings, &
                                                                  sigma, A, amplitude, n, adjust_amplitude)
      !< Analytic amplitude correction for a solenoid with axis parallel to x.
      !< The current is evaluated as the flux of Jz through the lower radial section y = y_c-r_coil.
      real(R8P),    intent(in)    :: x_c              !< Solenoid center x-coordinate.
      real(R8P),    intent(in)    :: y_c              !< Solenoid center y-coordinate.
      real(R8P),    intent(in)    :: z_c              !< Solenoid center z-coordinate.
      real(R8P),    intent(in)    :: r_coil           !< Solenoid radius.
      real(R8P),    intent(in)    :: l_sol            !< Solenoid length.
      real(R8P),    intent(in)    :: windings         !< Number of solenoid windings.
      real(R8P),    intent(in)    :: sigma            !< Solenoid Gaussian smoothing width.
      real(R8P),    intent(in)    :: A                !< Solenoid input amplitude
      real(R8P),    intent(inout) :: amplitude        !< Solenoid amplitude, corrected in place
      integer(I4P), intent(in)    :: n                !< Coil number.
      logical,      intent(in)    :: adjust_amplitude !< If true, correct the solenoid amplitude.
      real(R8P),    parameter     :: alpha = 3.5_R8P  !< Half-width of the radial integration interval in sigma units.
      real(R8P)                   :: x_l              !< Lower x-boundary of the solenoid axial window.
      real(R8P)                   :: x_u              !< Upper x-boundary of the solenoid axial window.
      real(R8P)                   :: x_1              !< Lower x-integration boundary.
      real(R8P)                   :: x_2              !< Upper x-integration boundary.
      real(R8P)                   :: rho_1            !< Lower radial integration boundary.
      real(R8P)                   :: rho_2            !< Upper radial integration boundary.
      real(R8P)                   :: i_x              !< Integral of W_x over the x-integration interval.
      real(R8P)                   :: de_rho           !< Difference E_R(rho_2)-E_R(rho_1).
      real(R8P)                   :: i_z              !< Analytic flux contribution of Jz.
      real(R8P)                   :: flux_unit        !< Analytic current flux for unit amplitude.
      real(R8P)                   :: flux             !< Analytic current flux before amplitude correction.
      real(R8P)                   :: correction       !< Amplitude correction factor.
      real(R8P)                   :: target_current   !< Target total current, equal to input A*windings.

      x_l = x_c - 0.5_R8P*l_sol
      x_u = x_c + 0.5_R8P*l_sol

      x_1   = x_l - alpha*sigma
      x_2   = x_u + alpha*sigma
      rho_1 = r_coil - alpha*sigma
      rho_2 = r_coil + alpha*sigma

      i_x = 0.5_R8P * (                                        &
            erf_primitive_function(s=x_2, mu=x_l, sigma=sigma) &
          - erf_primitive_function(s=x_1, mu=x_l, sigma=sigma) &
          - erf_primitive_function(s=x_2, mu=x_u, sigma=sigma) &
          + erf_primitive_function(s=x_1, mu=x_u, sigma=sigma))

      de_rho = erf_function(s=rho_2, mu=r_coil, sigma=sigma) &
             - erf_function(s=rho_1, mu=r_coil, sigma=sigma)

      ! For A_x = -E_R(rho) W_x(x), at y = y_c-r_coil, Jz is negative.
      i_z = -i_x*de_rho

      flux_unit = abs(i_z)

      if (flux_unit <= tiny(1.0_R8P)) then
         error stop 'compute_solenoid_current_density_flux_analytic_x: null analytic unit flux'
      endif

      if (adjust_amplitude) then

         target_current = A * windings
         flux           = target_current * flux_unit
         correction     = 1.0_R8P / flux_unit

         print '(A)', mpih%myrankstr//'Current before correction: '//trim(str(flux))
         print '(A)', mpih%myrankstr//trim(str(target_current))//' Target current A('//trim(str(n))//')*N before correction'
         print '(A)', mpih%myrankstr//'Amplitude scaling factor: '//trim(str(correction))

         amplitude = target_current * correction

         print '(A)', mpih%myrankstr//trim(str(amplitude))//' Amplitude A('//trim(str(n))//') after correction'
         print '(A)', mpih%myrankstr//'Final solenoid current '//trim(str(n))//': '//trim(str(A*flux_unit))

      else

         flux = amplitude * flux_unit

         print '(A)', mpih%myrankstr//'Amplitude A('//trim(str(n))//') not corrected: '//trim(str(A))
         print '(A)', mpih%myrankstr//'Final solenoid current '//trim(str(n))//': '//trim(str(flux))

      endif

      endsubroutine compute_solenoid_current_density_flux_analytic_x
   endsubroutine set_solenoid_x

   subroutine set_solenoid_y(self, n, verse)
   !< Set solenoid with axis direction parallel to y.
   class(prism_common_object), intent(inout) :: self                    !< Cpu object.
   integer(I4P),               intent(in)    :: n                       !< Coil number.
   real(R8P),                  intent(in)    :: verse                   !< Solenoid axis direction, +1=+y, -1=-y.
   real(R8P), allocatable                    :: A(:,:,:,:,:)            !< Total solenoid vector potential field.
   real(R8P), allocatable                    :: J_vec_buffer(:,:,:,:,:) !< Buffer variable for self%coil%J_vec.
   real(R8P)                                 :: cell_coord(3)           !< Cell-center coordinate vector.
   real(R8P)                                 :: rho                     !< Radial distance in the x-z plane.
   real(R8P)                                 :: F_n                     !< Radial error-function profile.
   real(R8P)                                 :: W_y                     !< Axial window function along y.
   integer(I4P)                              :: b,i,j,k                 !< Counters.
   integer(I4P)                              :: progress_done           !< Completed source-term progress units.
   integer(I4P)                              :: progress_total          !< Total source-term progress units.
   integer(I4P)                              :: progress_percent        !< Last printed source-term progress percent.
   character(len=:), allocatable             :: progress_label          !< Source-term progress label.
   real(R8P), allocatable                    :: Ae(:,:,:,:)             !< Potential of one block, extended along the
                                                                        !< face normals for the ghost-face curls.
   logical, allocatable                      :: active(:)               !< Blocks the coil may give a source.
   real(R8P)                                 :: lo(3), hi(3)            !< Reach box of a block.
   real(R8P)                                 :: h                       !< Axial half-extent of the coil window.

   ! Associate grid, field, and coil data.
   associate(blocks_number=>self%adam%field%blocks_number, ni=>self%adam%grid%ni, nj=>self%adam%grid%nj,&
            nk=>self%adam%grid%nk, ngc=>self%adam%grid%ngc, x_c=>self%coil%x_center(n),                 &
            y_c=>self%coil%y_center(n), z_c=>self%coil%z_center(n), r_coil=>self%coil%r_coil(n),        &
            l_sol=>self%coil%l_solenoid(n), windings=>self%coil%windings(n),                            &
            nb=>self%adam%field%nb, x_cell=>self%adam%field%x_cell, y_cell=>self%adam%field%y_cell,     &
            z_cell=>self%adam%field%z_cell, sigma=>self%coil%sigma(n), J_vec=>self%coil%J_vec,          &
            hs=>self%fdv_half_stencil, dxyz=>self%adam%field%dxyz)

   allocate(A(1:3,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:nb))
   A(:,:,:,:,:) = 0.0_R8P

   allocate(J_vec_buffer(1:3,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:nb))
   J_vec_buffer(:,:,:,:,:) = 0.0_R8P

   progress_done = 0_I4P
   progress_total = blocks_number + 1_I4P
   progress_percent = -10_I4P
   progress_label = 'source coil '//trim(str(n,.true.))//' solenoid-y'
   call print_source_progress(label=progress_label, progress_done=progress_done, &
                              progress_total=progress_total, last_percent=progress_percent)

   ! Blocks out of the reach of the coil keep A = 0 and J = 0: there every erf is saturated, so the potential depends on
   ! the axial coordinate only (or is 0) across the stencils and its curl is exactly the 0 it would compute.
   h = 0.5_R8P*l_sol
   allocate(active(1:blocks_number))
   do b=1, blocks_number
      call coil_block_box(ngc=ngc, ni=ni, nj=nj, nk=nk, x_cell=x_cell(:,b), y_cell=y_cell(:,b), z_cell=z_cell(:,b), &
                          dxyz=dxyz(:,b), reach=hs, lo=lo, hi=hi)
      active(b) = helicon_block_active(lo=lo, hi=hi, x_c=x_c, y_c=y_c, z_c=z_c, normal=self%coil%normal(n), &
                                       Radius=r_coil, sigma=sigma, csi_min=-h, csi_max=h)
   enddo

   do b=1, blocks_number
      if (.not.active(b)) then
         progress_done = progress_done + 1_I4P
         call print_source_progress(label=progress_label, progress_done=progress_done, &
                                    progress_total=progress_total, last_percent=progress_percent)
         cycle
      endif
      do k=1-ngc, nk+ngc
         do j=1-ngc, nj+ngc
            do i=1-ngc, ni+ngc
               cell_coord = [x_cell(i,b), y_cell(j,b), z_cell(k,b)]

               rho = sqrt((cell_coord(1)-x_c)**2 + (cell_coord(3)-z_c)**2)

               F_n = erf_function(s=rho, mu=r_coil, sigma=sigma)

               W_y = tangential_window(s     = cell_coord(2),     &
                                        smin  = y_c-0.5_R8P*l_sol, &
                                        smax  = y_c+0.5_R8P*l_sol, &
                                        sigma = sigma)

               A(2,i,j,k,b) = -F_n*W_y
            enddo
         enddo
      enddo
      progress_done = progress_done + 1_I4P
      call print_source_progress(label=progress_label, progress_done=progress_done, &
                                 progress_total=progress_total, last_percent=progress_percent)
   enddo

   call self%compute_curl(hs=hs, ivar=1_I4P, q=A, curl=J_vec_buffer)

   ! Ghost faces (compute_curl covers the interior only): each block extended hs cells beyond its ghosts along the
   ! face normals, then the centred curl of every face ghost cell read from it (J_vec is stamped over the ghosted extent).
   allocate(Ae(1:3,1-ngc-hs:ni+ngc+hs,1-ngc-hs:nj+ngc+hs,1-ngc-hs:nk+ngc+hs))
   do b=1, blocks_number
      if (.not.active(b)) cycle
      call axial_coil_block_extension(hs=hs, ngc=ngc, ni=ni, nj=nj, nk=nk, x_cell=x_cell(:,b), y_cell=y_cell(:,b), &
                                      z_cell=z_cell(:,b), dxyz=dxyz(:,b), A=A(:,:,:,:,b), xc=[x_c, y_c, z_c],     &
                                      ax=2_I4P, r_c=r_coil, h=h, sigma=sigma, Ae=Ae)
      call coil_face_ghost_curl(fdv_scheme=self%fdv_scheme, hs=hs, ngc=ngc, ni=ni, nj=nj, nk=nk, dxyz=dxyz(:,b), &
                                Ae=Ae, Jb=J_vec_buffer(:,:,:,:,b))
   enddo
   progress_done = progress_done + 1_I4P
   call print_source_progress(label=progress_label, progress_done=progress_done, &
                              progress_total=progress_total, last_percent=progress_percent)

   J_vec_buffer = J_vec_buffer * verse

   do b=1, blocks_number
      do k=1-ngc, nk+ngc
         do j=1-ngc, nj+ngc
            do i=1-ngc, ni+ngc
               if (maxval(abs(J_vec_buffer(:,i,j,k,b))) < 1e-12_R8P) then
                  J_vec_buffer(:,i,j,k,b) = 0.0_R8P
               endif
            enddo
         enddo
      enddo
   enddo

   J_vec(1:3,:,:,:,:,n) = J_vec(1:3,:,:,:,:,n) + J_vec_buffer

   !if (n == 1_I4P) then
      call compute_solenoid_current_density_flux_analytic_y(x_c=x_c, y_c=y_c, z_c=z_c, r_coil=r_coil, &
                                                            l_sol=l_sol, windings=windings,           &
                                                            A=self%coil%A(n), sigma=sigma, n=n,       &
                                                            amplitude=self%coil%coil_amplitude(n),    &
                                                            adjust_amplitude=.true.)
   !else
   !   self%coil%coil_amplitude(n) = self%coil%coil_amplitude(1)
   !   call compute_solenoid_current_density_flux_analytic_y(x_c=x_c, y_c=y_c, z_c=z_c, r_coil=r_coil, &
   !                                                         l_sol=l_sol, windings=windings,           &
   !                                                         A=self%coil%A(n), sigma=sigma, n=n,       &
   !                                                         amplitude=self%coil%coil_amplitude(n),    &
   !                                                         adjust_amplitude=.false.)
   !endif

   endassociate

   contains

      subroutine compute_solenoid_current_density_flux_analytic_y(x_c, y_c, z_c, r_coil, l_sol, windings, &
                                                                  sigma, A, amplitude, n, adjust_amplitude)
      !< Analytic amplitude correction for a solenoid with axis parallel to y.
      !< The current is evaluated as the flux of Jz through the section x = x_c-r_coil.
      real(R8P),    intent(in)    :: x_c              !< Solenoid center x-coordinate.
      real(R8P),    intent(in)    :: y_c              !< Solenoid center y-coordinate.
      real(R8P),    intent(in)    :: z_c              !< Solenoid center z-coordinate.
      real(R8P),    intent(in)    :: r_coil           !< Solenoid radius.
      real(R8P),    intent(in)    :: l_sol            !< Solenoid length.
      real(R8P),    intent(in)    :: windings         !< Number of solenoid windings.
      real(R8P),    intent(in)    :: sigma            !< Solenoid Gaussian smoothing width.
      real(R8P),    intent(in)    :: A                !< Solenoid input amplitude.
      real(R8P),    intent(inout) :: amplitude        !< Solenoid amplitude, corrected in place.
      integer(I4P), intent(in)    :: n                !< Coil number.
      logical,      intent(in)    :: adjust_amplitude !< If true, correct the solenoid amplitude.
      real(R8P),    parameter     :: alpha = 3.5_R8P  !< Half-width of the radial integration interval in sigma units.
      real(R8P)                   :: y_l              !< Lower y-boundary of the solenoid axial window.
      real(R8P)                   :: y_u              !< Upper y-boundary of the solenoid axial window.
      real(R8P)                   :: y_1              !< Lower y-integration boundary.
      real(R8P)                   :: y_2              !< Upper y-integration boundary.
      real(R8P)                   :: rho_1            !< Lower radial integration boundary.
      real(R8P)                   :: rho_2            !< Upper radial integration boundary.
      real(R8P)                   :: i_y              !< Integral of W_y over the y-integration interval.
      real(R8P)                   :: de_rho           !< Difference E_R(rho_2)-E_R(rho_1).
      real(R8P)                   :: i_z              !< Analytic flux contribution of Jz.
      real(R8P)                   :: flux_unit        !< Analytic current flux for unit amplitude.
      real(R8P)                   :: flux             !< Analytic current flux before amplitude correction.
      real(R8P)                   :: correction       !< Amplitude correction factor.
      real(R8P)                   :: target_current   !< Target total current, equal to input A*windings.

      y_l = y_c - 0.5_R8P*l_sol
      y_u = y_c + 0.5_R8P*l_sol

      y_1   = y_l - alpha*sigma
      y_2   = y_u + alpha*sigma
      rho_1 = r_coil - alpha*sigma
      rho_2 = r_coil + alpha*sigma

      i_y = 0.5_R8P * (                                        &
            erf_primitive_function(s=y_2, mu=y_l, sigma=sigma) &
          - erf_primitive_function(s=y_1, mu=y_l, sigma=sigma) &
          - erf_primitive_function(s=y_2, mu=y_u, sigma=sigma) &
          + erf_primitive_function(s=y_1, mu=y_u, sigma=sigma))

      de_rho = erf_function(s=rho_2, mu=r_coil, sigma=sigma) &
             - erf_function(s=rho_1, mu=r_coil, sigma=sigma)

      ! For A_y = -E_R(rho) W_y(y), at x = x_c-r_coil, Jz is positive.
      i_z = i_y*de_rho

      flux_unit = abs(i_z)

      if (flux_unit <= tiny(1.0_R8P)) then
         error stop 'compute_solenoid_current_density_flux_analytic_y: null analytic unit flux'
      endif

      if (adjust_amplitude) then

         target_current = A * windings
         flux           = target_current * flux_unit
         correction     = 1.0_R8P / flux_unit

         print '(A)', mpih%myrankstr//'Current before correction: '//trim(str(flux))
         print '(A)', mpih%myrankstr//trim(str(target_current))//' Target current A('//trim(str(n))//')*N before correction'
         print '(A)', mpih%myrankstr//'Amplitude scaling factor: '//trim(str(correction))

         amplitude = target_current * correction

         print '(A)', mpih%myrankstr//trim(str(amplitude))//' Amplitude A('//trim(str(n))//') after correction'
         print '(A)', mpih%myrankstr//'Final solenoid current '//trim(str(n))//': '//trim(str(amplitude*flux_unit))

      else

         flux = amplitude * flux_unit

         print '(A)', mpih%myrankstr//'Amplitude A('//trim(str(n))//') not corrected: '//trim(str(amplitude))
         print '(A)', mpih%myrankstr//'Final solenoid current '//trim(str(n))//': '//trim(str(flux))

      endif

      endsubroutine compute_solenoid_current_density_flux_analytic_y

   endsubroutine set_solenoid_y

   subroutine set_solenoid_z(self, n, verse)
   !< Set solenoid with axis direction parallel to z.
   class(prism_common_object), intent(inout) :: self                    !< Cpu object.
   integer(I4P),               intent(in)    :: n                       !< Coil number.
   real(R8P),                  intent(in)    :: verse                   !< Solenoid axis direction, +1=+z, -1=-z.
   real(R8P), allocatable                    :: A(:,:,:,:,:)            !< Total solenoid vector potential field.
   real(R8P), allocatable                    :: J_vec_buffer(:,:,:,:,:) !< Buffer variable for self%coil%J_vec.
   real(R8P)                                 :: cell_coord(3)           !< Cell-center coordinate vector.
   real(R8P)                                 :: rho                     !< Radial distance in the x-y plane.
   real(R8P)                                 :: F_n                     !< Radial error-function profile.
   real(R8P)                                 :: W_z                     !< Axial window function along z.
   integer(I4P)                              :: b,i,j,k                 !< Counters.
   integer(I4P)                              :: progress_done           !< Completed source-term progress units.
   integer(I4P)                              :: progress_total          !< Total source-term progress units.
   integer(I4P)                              :: progress_percent        !< Last printed source-term progress percent.
   character(len=:), allocatable             :: progress_label          !< Source-term progress label.
   real(R8P), allocatable                    :: Ae(:,:,:,:)             !< Potential of one block, extended along the
                                                                        !< face normals for the ghost-face curls.
   logical, allocatable                      :: active(:)               !< Blocks the coil may give a source.
   real(R8P)                                 :: lo(3), hi(3)            !< Reach box of a block.
   real(R8P)                                 :: h                       !< Axial half-extent of the coil window.

   ! Associate grid, field, and coil data.
   associate(blocks_number=>self%adam%field%blocks_number, ni=>self%adam%grid%ni, nj=>self%adam%grid%nj,&
            nk=>self%adam%grid%nk, ngc=>self%adam%grid%ngc, x_c=>self%coil%x_center(n),                 &
            y_c=>self%coil%y_center(n), z_c=>self%coil%z_center(n), r_coil=>self%coil%r_coil(n),        &
            l_sol=>self%coil%l_solenoid(n), windings=>self%coil%windings(n),                            &
            nb=>self%adam%field%nb, x_cell=>self%adam%field%x_cell, y_cell=>self%adam%field%y_cell,     &
            z_cell=>self%adam%field%z_cell, sigma=>self%coil%sigma(n), J_vec=>self%coil%J_vec,          &
            hs=>self%fdv_half_stencil, dxyz=>self%adam%field%dxyz)

   allocate(A(1:3,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:nb))
   A(:,:,:,:,:) = 0.0_R8P

   allocate(J_vec_buffer(1:3,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:nb))
   J_vec_buffer(:,:,:,:,:) = 0.0_R8P

   progress_done = 0_I4P
   progress_total = blocks_number + 1_I4P
   progress_percent = -10_I4P
   progress_label = 'source coil '//trim(str(n,.true.))//' solenoid-z'
   call print_source_progress(label=progress_label, progress_done=progress_done, &
                              progress_total=progress_total, last_percent=progress_percent)

   ! Blocks out of the reach of the coil keep A = 0 and J = 0: there every erf is saturated, so the potential depends on
   ! the axial coordinate only (or is 0) across the stencils and its curl is exactly the 0 it would compute.
   h = 0.5_R8P*l_sol
   allocate(active(1:blocks_number))
   do b=1, blocks_number
      call coil_block_box(ngc=ngc, ni=ni, nj=nj, nk=nk, x_cell=x_cell(:,b), y_cell=y_cell(:,b), z_cell=z_cell(:,b), &
                          dxyz=dxyz(:,b), reach=hs, lo=lo, hi=hi)
      active(b) = helicon_block_active(lo=lo, hi=hi, x_c=x_c, y_c=y_c, z_c=z_c, normal=self%coil%normal(n), &
                                       Radius=r_coil, sigma=sigma, csi_min=-h, csi_max=h)
   enddo

   do b=1, blocks_number
      if (.not.active(b)) then
         progress_done = progress_done + 1_I4P
         call print_source_progress(label=progress_label, progress_done=progress_done, &
                                    progress_total=progress_total, last_percent=progress_percent)
         cycle
      endif
      do k=1-ngc, nk+ngc
         do j=1-ngc, nj+ngc
            do i=1-ngc, ni+ngc
               cell_coord = [x_cell(i,b), y_cell(j,b), z_cell(k,b)]

               rho = sqrt((cell_coord(1)-x_c)**2 + (cell_coord(2)-y_c)**2)

               F_n = erf_function(s=rho, mu=r_coil, sigma=sigma)

               W_z = tangential_window(s     = cell_coord(3),     &
                                        smin  = z_c-0.5_R8P*l_sol, &
                                        smax  = z_c+0.5_R8P*l_sol, &
                                        sigma = sigma)

               A(3,i,j,k,b) = -F_n*W_z
            enddo
         enddo
      enddo
      progress_done = progress_done + 1_I4P
      call print_source_progress(label=progress_label, progress_done=progress_done, &
                                 progress_total=progress_total, last_percent=progress_percent)
   enddo

   call self%compute_curl(hs=hs, ivar=1_I4P, q=A, curl=J_vec_buffer)

   ! Ghost faces (compute_curl covers the interior only): each block extended hs cells beyond its ghosts along the
   ! face normals, then the centred curl of every face ghost cell read from it (J_vec is stamped over the ghosted extent).
   allocate(Ae(1:3,1-ngc-hs:ni+ngc+hs,1-ngc-hs:nj+ngc+hs,1-ngc-hs:nk+ngc+hs))
   do b=1, blocks_number
      if (.not.active(b)) cycle
      call axial_coil_block_extension(hs=hs, ngc=ngc, ni=ni, nj=nj, nk=nk, x_cell=x_cell(:,b), y_cell=y_cell(:,b), &
                                      z_cell=z_cell(:,b), dxyz=dxyz(:,b), A=A(:,:,:,:,b), xc=[x_c, y_c, z_c],     &
                                      ax=3_I4P, r_c=r_coil, h=h, sigma=sigma, Ae=Ae)
      call coil_face_ghost_curl(fdv_scheme=self%fdv_scheme, hs=hs, ngc=ngc, ni=ni, nj=nj, nk=nk, dxyz=dxyz(:,b), &
                                Ae=Ae, Jb=J_vec_buffer(:,:,:,:,b))
   enddo
   progress_done = progress_done + 1_I4P
   call print_source_progress(label=progress_label, progress_done=progress_done, &
                              progress_total=progress_total, last_percent=progress_percent)

   J_vec_buffer = J_vec_buffer * verse

   do b=1, blocks_number
      do k=1-ngc, nk+ngc
         do j=1-ngc, nj+ngc
            do i=1-ngc, ni+ngc
               if (maxval(abs(J_vec_buffer(:,i,j,k,b))) < 1e-12_R8P) then
                  J_vec_buffer(:,i,j,k,b) = 0.0_R8P
               endif
            enddo
         enddo
      enddo
   enddo

   J_vec(1:3,:,:,:,:,n) = J_vec(1:3,:,:,:,:,n) + J_vec_buffer

   !if (n == 1_I4P) then
      call compute_solenoid_current_density_flux_analytic_z(x_c=x_c, y_c=y_c, z_c=z_c, r_coil=r_coil, &
                                                            l_sol=l_sol, windings=windings,           &
                                                            A=self%coil%A(n), sigma=sigma, n=n,       &
                                                            amplitude=self%coil%coil_amplitude(n),    &
                                                            adjust_amplitude=.true.)
   !else
   !   self%coil%A(n) = self%coil%A(1)
   !   call compute_solenoid_current_density_flux_analytic_z(x_c=x_c, y_c=y_c, z_c=z_c, r_coil=r_coil, &
   !                                                         l_sol=l_sol, windings=windings,           &
   !                                                         A=self%coil%A(n), sigma=sigma, n=n,       &
   !                                                         amplitude=self%coil%coil_amplitude(n),    &
   !                                                         adjust_amplitude=.false.)
   !endif

   endassociate

   contains

      subroutine compute_solenoid_current_density_flux_analytic_z(x_c, y_c, z_c, r_coil, l_sol, windings, &
                                                                  sigma, A, amplitude, n, adjust_amplitude)
      !< Analytic amplitude correction for a solenoid with axis parallel to z.
      !< The current is evaluated as the flux of Jy through the section x = x_c-r_coil.
      real(R8P),    intent(in)    :: x_c              !< Solenoid center x-coordinate.
      real(R8P),    intent(in)    :: y_c              !< Solenoid center y-coordinate.
      real(R8P),    intent(in)    :: z_c              !< Solenoid center z-coordinate.
      real(R8P),    intent(in)    :: r_coil           !< Solenoid radius.
      real(R8P),    intent(in)    :: l_sol            !< Solenoid length.
      real(R8P),    intent(in)    :: windings         !< Number of solenoid windings.
      real(R8P),    intent(in)    :: sigma            !< Solenoid Gaussian smoothing width.
      real(R8P),    intent(in)    :: A                !< Solenoid input amplitude.
      real(R8P),    intent(inout) :: amplitude        !< Solenoid amplitude, corrected in place.
      integer(I4P), intent(in)    :: n                !< Coil number.
      logical,      intent(in)    :: adjust_amplitude !< If true, correct the solenoid amplitude.
      real(R8P),    parameter     :: alpha = 3.5_R8P  !< Half-width of the radial integration interval in sigma units.
      real(R8P)                   :: z_l              !< Lower z-boundary of the solenoid axial window.
      real(R8P)                   :: z_u              !< Upper z-boundary of the solenoid axial window.
      real(R8P)                   :: z_1              !< Lower z-integration boundary.
      real(R8P)                   :: z_2              !< Upper z-integration boundary.
      real(R8P)                   :: rho_1            !< Lower radial integration boundary.
      real(R8P)                   :: rho_2            !< Upper radial integration boundary.
      real(R8P)                   :: i_z              !< Integral of W_z over the z-integration interval.
      real(R8P)                   :: de_rho           !< Difference E_R(rho_2)-E_R(rho_1).
      real(R8P)                   :: i_y              !< Analytic flux contribution of Jy.
      real(R8P)                   :: flux_unit        !< Analytic current flux for unit amplitude.
      real(R8P)                   :: flux             !< Analytic current flux before amplitude correction.
      real(R8P)                   :: correction       !< Amplitude correction factor.
      real(R8P)                   :: target_current   !< Target total current, equal to input A*windings.

      z_l = z_c - 0.5_R8P*l_sol
      z_u = z_c + 0.5_R8P*l_sol

      z_1   = z_l - alpha*sigma
      z_2   = z_u + alpha*sigma
      rho_1 = r_coil - alpha*sigma
      rho_2 = r_coil + alpha*sigma

      i_z = 0.5_R8P * (                                        &
            erf_primitive_function(s=z_2, mu=z_l, sigma=sigma) &
          - erf_primitive_function(s=z_1, mu=z_l, sigma=sigma) &
          - erf_primitive_function(s=z_2, mu=z_u, sigma=sigma) &
          + erf_primitive_function(s=z_1, mu=z_u, sigma=sigma))

      de_rho = erf_function(s=rho_2, mu=r_coil, sigma=sigma) &
             - erf_function(s=rho_1, mu=r_coil, sigma=sigma)

      ! For A_z = -E_R(rho) W_z(z), at x = x_c-r_coil, Jy is negative.
      i_y = -i_z*de_rho

      flux_unit = abs(i_y)

      if (flux_unit <= tiny(1.0_R8P)) then
         error stop 'compute_solenoid_current_density_flux_analytic_z: null analytic unit flux'
      endif

      if (adjust_amplitude) then

         target_current = A * windings
         flux           = target_current * flux_unit
         correction     = 1.0_R8P / flux_unit

         print '(A)', mpih%myrankstr//'Current before correction: '//trim(str(flux))
         print '(A)', mpih%myrankstr//trim(str(target_current))//' Target current A('//trim(str(n))//')*N before correction'
         print '(A)', mpih%myrankstr//'Amplitude scaling factor: '//trim(str(correction))

         amplitude = target_current * correction

         print '(A)', mpih%myrankstr//trim(str(amplitude))//' Amplitude A('//trim(str(n))//') after correction'
         print '(A)', mpih%myrankstr//'Final solenoid current '//trim(str(n))//': '//trim(str(amplitude*flux_unit))

      else

         flux = amplitude * flux_unit

         print '(A)', mpih%myrankstr//'Amplitude A('//trim(str(n))//') not corrected: '//trim(str(amplitude))
         print '(A)', mpih%myrankstr//'Final solenoid current '//trim(str(n))//': '//trim(str(flux))

      endif

      endsubroutine compute_solenoid_current_density_flux_analytic_z


   endsubroutine set_solenoid_z

   subroutine coupling_descriptor_forest(self, scheme_time, rk_scheme, nv)
   !< Report this realm's coupling descriptor for β admissibility.
   !<
   !< Returns `(numerics%scheme_time, rk%scheme, physics%nv)`. β admits a
   !< seam between two realms iff all three values agree. Spatial operator
   !< (`numerics%scheme_space`) is intentionally NOT in the descriptor — β
   !< exists precisely to support different spatial operators per realm.
   !<
   !< Provided on `prism_common_object` so both `prism_cpu_object` and
   !< `prism_fnl_object` inherit a single implementation.
   class(prism_common_object), intent(in)  :: self        !< The realm.
   character(:), allocatable,  intent(out) :: scheme_time !< Time-integration family tag ("runge_kutta", "leapfrog", ...).
   character(:), allocatable,  intent(out) :: rk_scheme   !< Within-family scheme tag ("runge-kutta-ssp-54", ...).
   integer(I4P),               intent(out) :: nv          !< Number of conserved variables on this realm.

   scheme_time = self%numerics%scheme_time
   rk_scheme   = self%ts%scheme
   nv          = self%physics%nv
   endsubroutine coupling_descriptor_forest

   function erf_function(s, mu, sigma) result(res)
   real(R8P), intent(in) :: s, mu, sigma
   real(R8P)             :: res

   res = erf((s - mu)/(sigma*sqrt(2.0_R8P)))
   endfunction erf_function

   function tangential_window(s, smin, smax, sigma) result(res)
   real(R8P), intent(in) :: s, smin, smax, sigma
   real(R8P)             :: res

   res = 0.5_R8P * (erf_function(s, smin, sigma) - erf_function(s, smax, sigma))
   endfunction tangential_window

   function erf_primitive_function(s, mu, sigma) result(res)
   !< Primitive of erf((s-mu)/(sqrt(2)*sigma)).
   real(R8P), intent(in) :: s
   real(R8P), intent(in) :: mu
   real(R8P), intent(in) :: sigma
   real(R8P)             :: res

   res = (s - mu) * erf_function(s=s, mu=mu, sigma=sigma) &
       + sigma * sqrt(2.0_R8P / acos(-1.0_R8P))           &
       * exp(-((s - mu)**2) / (2.0_R8P * sigma**2))

   endfunction erf_primitive_function

   ! coil sources: the block potential extended along the face normals, the ghost-face curls, the reach of a coil
   pure function coil_ext_coord(ngc, xc, n, ds, i) result(x)
   !< Cell-centre coordinate of index i along one direction, continued by whole cells beyond the ghost cells.
   integer(I4P), intent(in) :: ngc        !< Ghost cells.
   real(R8P),    intent(in) :: xc(1-ngc:) !< Cell centres [1-ngc:n+ngc].
   integer(I4P), intent(in) :: n          !< Interior cells.
   real(R8P),    intent(in) :: ds         !< Space step.
   integer(I4P), intent(in) :: i          !< Index.
   real(R8P)                :: x          !< Coordinate.

   if (i < 1_I4P-ngc) then
      x = xc(1-ngc) + real(i-(1-ngc), R8P)*ds
   elseif (i > n+ngc) then
      x = xc(n+ngc) + real(i-(n+ngc), R8P)*ds
   else
      x = xc(i)
   endif
   endfunction coil_ext_coord

   pure subroutine coil_block_box(ngc, ni, nj, nk, x_cell, y_cell, z_cell, dxyz, reach, lo, hi)
   !< Box of the cell centres whose coil potential reaches the source of a block: the block with its ghost cells, widened
   !< by `reach` cells (the curl stencil, plus the radial gradient for a helicon).
   integer(I4P), intent(in)  :: ngc            !< Ghost cells.
   integer(I4P), intent(in)  :: ni, nj, nk     !< Interior cells.
   real(R8P),    intent(in)  :: x_cell(1-ngc:) !< Cell centres along x.
   real(R8P),    intent(in)  :: y_cell(1-ngc:) !< Cell centres along y.
   real(R8P),    intent(in)  :: z_cell(1-ngc:) !< Cell centres along z.
   real(R8P),    intent(in)  :: dxyz(3)        !< Space steps.
   integer(I4P), intent(in)  :: reach          !< Cells beyond the ghosts.
   real(R8P),    intent(out) :: lo(3)          !< Lower corner.
   real(R8P),    intent(out) :: hi(3)          !< Upper corner.

   lo = [x_cell(1-ngc),  y_cell(1-ngc),  z_cell(1-ngc)]  - real(reach, R8P)*dxyz
   hi = [x_cell(ni+ngc), y_cell(nj+ngc), z_cell(nk+ngc)] + real(reach, R8P)*dxyz
   endsubroutine coil_block_box

   pure function rectangular_block_active(lo, hi, xc, idir_n, idir_a, idir_b, a1, a2, b1, b2, sigma) result(active)
   !< True when a rectangular coil may give a source in the box. Farther than COIL_SATURATION_SIGMAS sigma from the layer
   !< |x_n - x_c| <= sigma, or from the sides in the plane, every erf of the potential is +-1 in double precision: the
   !< potential is 0 there, or the same constant across the stencils (inside the sides), and its curl is exactly 0.
   real(R8P),    intent(in) :: lo(3), hi(3)           !< Box corners.
   real(R8P),    intent(in) :: xc(3)                  !< Coil centre.
   integer(I4P), intent(in) :: idir_n, idir_a, idir_b !< Normal and tangential directions.
   real(R8P),    intent(in) :: a1, a2, b1, b2         !< Sides along the tangential directions.
   real(R8P),    intent(in) :: sigma                  !< Smearing.
   logical                  :: active                 !< Possible source.
   real(R8P)                :: d                      !< Saturation distance.
   logical                  :: outside, inside        !< Box beyond the sides, outward or inward.

   d = COIL_SATURATION_SIGMAS*sigma
   active = hi(idir_n) >= xc(idir_n) - sigma - d .and. lo(idir_n) <= xc(idir_n) + sigma + d
   if (.not.active) return
   outside = hi(idir_a) < a1 - d .or. lo(idir_a) > a2 + d .or. hi(idir_b) < b1 - d .or. lo(idir_b) > b2 + d
   inside  = lo(idir_a) > a1 + d .and. hi(idir_a) < a2 - d .and. lo(idir_b) > b1 + d .and. hi(idir_b) < b2 - d
   active = .not.(outside .or. inside)
   endfunction rectangular_block_active

   pure function helicon_block_active(lo, hi, x_c, y_c, z_c, normal, Radius, sigma, csi_min, csi_max) result(active)
   !< True when a helicon coil may give a source in the box. The radial window lives in the shell R -+ sigma: farther than
   !< COIL_SATURATION_SIGMAS sigma from it its erfs are saturated and G is constant (gradient at round-off). Beyond the axial
   !< extent of the polyline by more than 8 sigma, chi is exactly 0.
   real(R8P),         intent(in) :: lo(3), hi(3)     !< Box corners.
   real(R8P),         intent(in) :: x_c, y_c, z_c    !< Coil axis point.
   character(len=2 ), intent(in) :: normal           !< Coil axis.
   real(R8P),         intent(in) :: Radius           !< Coil radius.
   real(R8P),         intent(in) :: sigma            !< Smearing.
   real(R8P),         intent(in) :: csi_min, csi_max !< Axial extent of the polyline, from the axis point.
   logical                       :: active           !< Possible source.
   real(R8P)                     :: c(3)             !< Axis point.
   real(R8P)                     :: d                !< Saturation distance.
   real(R8P)                     :: rmin2, rmax2     !< Squared radial extent of the box.
   integer(I4P)                  :: ax, p(2), m      !< Axis, plane directions, counter.

   select case (normal)
   case (NORMAL_P_X, NORMAL_M_X) ; ax = 1_I4P ; p = [2_I4P, 3_I4P]
   case (NORMAL_P_Y, NORMAL_M_Y) ; ax = 2_I4P ; p = [3_I4P, 1_I4P]
   case default                  ; ax = 3_I4P ; p = [1_I4P, 2_I4P]
   endselect
   c = [x_c, y_c, z_c]
   d = COIL_SATURATION_SIGMAS*sigma
   rmin2 = 0._R8P ; rmax2 = 0._R8P
   do m=1, 2
      rmin2 = rmin2 + max(lo(p(m)) - c(p(m)), 0._R8P, c(p(m)) - hi(p(m)))**2
      rmax2 = rmax2 + max((c(p(m)) - lo(p(m)))**2, (hi(p(m)) - c(p(m)))**2)
   enddo
   active = sqrt(rmax2) >= Radius - sigma - d .and. sqrt(rmin2) <= Radius + sigma + d .and. &
            hi(ax) - c(ax) >= csi_min - d .and. lo(ax) - c(ax) <= csi_max + d
   endfunction helicon_block_active

   subroutine coil_face_ghost_curl(fdv_scheme, hs, ngc, ni, nj, nk, dxyz, Ae, Jb)
   !< Centred curl of a coil potential on the face ghost cells of one block (compute_curl covers the interior; edge and
   !< corner ghosts are left as they are), read from the block potential extended along the face normals.
   character(*), intent(in)    :: fdv_scheme                         !< FD or FV.
   integer(I4P), intent(in)    :: hs                                 !< Half stencil.
   integer(I4P), intent(in)    :: ngc                                !< Ghost cells.
   integer(I4P), intent(in)    :: ni, nj, nk                         !< Interior cells.
   real(R8P),    intent(in)    :: dxyz(3)                            !< Space steps.
   real(R8P),    intent(in)    :: Ae(1:,1-ngc-hs:,1-ngc-hs:,1-ngc-hs:) !< Extended potential.
   real(R8P),    intent(inout) :: Jb(1:,1-ngc:,1-ngc:,1-ngc:)         !< Source of the block.
   integer(I4P)                :: f, d, i, j, k                      !< Counters.
   integer(I4P)                :: n(3), l(3), u(3)                   !< Cells, face slab bounds.
   logical                     :: fd                                 !< Finite differences.

   select case (fdv_scheme)
   case ('FD') ; fd = .true.
   case ('FV') ; fd = .false.
   case default
      call mpih%error_stop(msg='coil_face_ghost_curl: unknown FDV scheme "'//trim(fdv_scheme)//'"')
   endselect
   n = [ni, nj, nk]
   do f=1, 6 ! -x, +x, -y, +y, -z, +z
      d = (f + 1_I4P)/2_I4P
      l = 1_I4P ; u = n
      if (mod(f, 2_I4P) == 1_I4P) then
         l(d) = 1_I4P - ngc ; u(d) = 0_I4P
      else
         l(d) = n(d) + 1_I4P ; u(d) = n(d) + ngc
      endif
      do k=l(3), u(3)
         do j=l(2), u(2)
            do i=l(1), u(1)
               if (fd) then
                  call gideon_fd_curl_c(order=2*hs, vy_x=Ae(2,i-hs:i+hs,j,k), vz_x=Ae(3,i-hs:i+hs,j,k),        &
                                        vx_y=Ae(1,i,j-hs:j+hs,k), vz_y=Ae(3,i,j-hs:j+hs,k),                &
                                        vx_z=Ae(1,i,j,k-hs:k+hs), vy_z=Ae(2,i,j,k-hs:k+hs), dxyz=dxyz, &
                                        c=Jb(1:3,i,j,k))
               else
                  call gideon_fv_curl_c(order=2*hs, vy_x=Ae(2,i-hs:i+hs,j,k), vz_x=Ae(3,i-hs:i+hs,j,k),        &
                                        vx_y=Ae(1,i,j-hs:j+hs,k), vz_y=Ae(3,i,j-hs:j+hs,k),                &
                                        vx_z=Ae(1,i,j,k-hs:k+hs), vy_z=Ae(2,i,j,k-hs:k+hs), dxyz=dxyz, &
                                        c=Jb(1:3,i,j,k))
               endif
            enddo
         enddo
      enddo
   enddo
   endsubroutine coil_face_ghost_curl

   subroutine rectangular_coil_block_extension(hs, ngc, ni, nj, nk, x_cell, y_cell, z_cell, dxyz, A, xc, idir_n, idir_a, &
                                               idir_b, a1, a2, b1, b2, sigma, Ae)
   !< Rectangular coil potential of one block extended hs cells beyond its ghosts along each axis, the points the curls of
   !< the face ghosts read: the block values copied, the extension evaluated.
   integer(I4P), intent(in)  :: hs                                   !< Half stencil.
   integer(I4P), intent(in)  :: ngc                                  !< Ghost cells.
   integer(I4P), intent(in)  :: ni, nj, nk                           !< Interior cells.
   real(R8P),    intent(in)  :: x_cell(1-ngc:)                       !< Cell centres along x.
   real(R8P),    intent(in)  :: y_cell(1-ngc:)                       !< Cell centres along y.
   real(R8P),    intent(in)  :: z_cell(1-ngc:)                       !< Cell centres along z.
   real(R8P),    intent(in)  :: dxyz(3)                              !< Space steps.
   real(R8P),    intent(in)  :: A(1:,1-ngc:,1-ngc:,1-ngc:)            !< Potential of the block.
   real(R8P),    intent(in)  :: xc(3)                                !< Coil centre.
   integer(I4P), intent(in)  :: idir_n, idir_a, idir_b               !< Normal and tangential directions.
   real(R8P),    intent(in)  :: a1, a2, b1, b2                       !< Sides along the tangential directions.
   real(R8P),    intent(in)  :: sigma                                !< Smearing.
   real(R8P),    intent(out) :: Ae(1:,1-ngc-hs:,1-ngc-hs:,1-ngc-hs:)   !< Extended potential.
   integer(I4P)              :: i, j, k, ng                          !< Counters, extended ghosts.

   ng = ngc + hs
   Ae = 0._R8P
   Ae(:,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc) = A
   do k=1-ng, nk+ng
      do j=1-ng, nj+ng
         do i=1-ng, ni+ng
            if (count([i < 1-ngc .or. i > ni+ngc, j < 1-ngc .or. j > nj+ngc, k < 1-ngc .or. k > nk+ngc]) /= 1) cycle
            Ae(:,i,j,k) = rectangular_coil_A_at_point(xp=[coil_ext_coord(ngc=ngc, xc=x_cell, n=ni, ds=dxyz(1), i=i), &
                                                          coil_ext_coord(ngc=ngc, xc=y_cell, n=nj, ds=dxyz(2), i=j), &
                                                          coil_ext_coord(ngc=ngc, xc=z_cell, n=nk, ds=dxyz(3), i=k)], &
                                                      xc=xc, idir_n=idir_n, idir_a=idir_a, idir_b=idir_b,               &
                                                      a1=a1, a2=a2, b1=b1, b2=b2, sigma=sigma)
         enddo
      enddo
   enddo
   endsubroutine rectangular_coil_block_extension

   subroutine axial_coil_block_extension(hs, ngc, ni, nj, nk, x_cell, y_cell, z_cell, dxyz, A, xc, ax, r_c, h, sigma, Ae)
   !< Circular coil (h = sigma) or solenoid (h = half length) potential of one block extended hs cells beyond its ghosts
   !< along each axis, the points the curls of the face ghosts read: the block values copied, the extension evaluated.
   integer(I4P), intent(in)  :: hs                                   !< Half stencil.
   integer(I4P), intent(in)  :: ngc                                  !< Ghost cells.
   integer(I4P), intent(in)  :: ni, nj, nk                           !< Interior cells.
   real(R8P),    intent(in)  :: x_cell(1-ngc:)                       !< Cell centres along x.
   real(R8P),    intent(in)  :: y_cell(1-ngc:)                       !< Cell centres along y.
   real(R8P),    intent(in)  :: z_cell(1-ngc:)                       !< Cell centres along z.
   real(R8P),    intent(in)  :: dxyz(3)                              !< Space steps.
   real(R8P),    intent(in)  :: A(1:,1-ngc:,1-ngc:,1-ngc:)            !< Potential of the block.
   real(R8P),    intent(in)  :: xc(3)                                !< Coil centre.
   integer(I4P), intent(in)  :: ax                                   !< Coil axis: 1=x, 2=y, 3=z.
   real(R8P),    intent(in)  :: r_c                                  !< Coil radius.
   real(R8P),    intent(in)  :: h                                    !< Axial half-extent of the window.
   real(R8P),    intent(in)  :: sigma                                !< Smearing.
   real(R8P),    intent(out) :: Ae(1:,1-ngc-hs:,1-ngc-hs:,1-ngc-hs:)   !< Extended potential.
   integer(I4P)              :: i, j, k, ng                          !< Counters, extended ghosts.

   ng = ngc + hs
   Ae = 0._R8P
   Ae(:,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc) = A
   do k=1-ng, nk+ng
      do j=1-ng, nj+ng
         do i=1-ng, ni+ng
            if (count([i < 1-ngc .or. i > ni+ngc, j < 1-ngc .or. j > nj+ngc, k < 1-ngc .or. k > nk+ngc]) /= 1) cycle
            Ae(:,i,j,k) = axial_coil_A_at_point(xp=[coil_ext_coord(ngc=ngc, xc=x_cell, n=ni, ds=dxyz(1), i=i), &
                                                    coil_ext_coord(ngc=ngc, xc=y_cell, n=nj, ds=dxyz(2), i=j), &
                                                    coil_ext_coord(ngc=ngc, xc=z_cell, n=nk, ds=dxyz(3), i=k)], &
                                                xc=xc, ax=ax, r_c=r_c, h=h, sigma=sigma)
         enddo
      enddo
   enddo
   endsubroutine axial_coil_block_extension

   function axial_coil_A_at_point(xp, xc, ax, r_c, h, sigma) result(Ap)
   !< Potential of a circular coil (h = sigma) or of a solenoid (h = half length) at one point, with the arithmetic of
   !< set_circular_coil_* and set_solenoid_*: only the axial component, A_ax = -erf(r; r_c) W(x_ax; x_c -+ h), r the
   !< distance from the axis.
   real(R8P),    intent(in) :: xp(3)  !< Point.
   real(R8P),    intent(in) :: xc(3)  !< Coil centre.
   integer(I4P), intent(in) :: ax     !< Coil axis: 1=x, 2=y, 3=z.
   real(R8P),    intent(in) :: r_c    !< Coil radius.
   real(R8P),    intent(in) :: h      !< Axial half-extent of the window.
   real(R8P),    intent(in) :: sigma  !< Smearing.
   real(R8P)                :: Ap(3)  !< Potential.
   real(R8P)                :: r      !< Distance from the axis.

   select case (ax)
   case (1_I4P) ; r = sqrt((xp(2)-xc(2))**2 + (xp(3)-xc(3))**2)
   case (2_I4P) ; r = sqrt((xp(1)-xc(1))**2 + (xp(3)-xc(3))**2)
   case default ; r = sqrt((xp(1)-xc(1))**2 + (xp(2)-xc(2))**2)
   endselect
   Ap = 0._R8P
   Ap(ax) = -erf_function(s=r, mu=r_c, sigma=sigma)*tangential_window(s=xp(ax), smin=xc(ax)-h, smax=xc(ax)+h, sigma=sigma)
   endfunction axial_coil_A_at_point

   subroutine helicon_coil_block_A(hs, ngc, ni, nj, nk, x_cell, y_cell, z_cell, dxyz, x_c, y_c, z_c, normal, Radius, &
                                   N_points, s_map, csi_map, eta, theta_c, sigma, Ae)
   !< Helicon coil potential A = eta chi grad(G) of one block, on its cells and hs cells beyond its ghosts along each axis
   !< (the points the curls of the face ghosts read). G, the primitive of the radial window, is evaluated once per cell
   !< centre on the block widened by ngc + 2 hs cells, and its gradient is the centred difference of those values.
   integer(I4P),      intent(in)  :: hs                                 !< Half stencil.
   integer(I4P),      intent(in)  :: ngc                                !< Ghost cells.
   integer(I4P),      intent(in)  :: ni, nj, nk                         !< Interior cells.
   real(R8P),         intent(in)  :: x_cell(1-ngc:)                     !< Cell centres along x.
   real(R8P),         intent(in)  :: y_cell(1-ngc:)                     !< Cell centres along y.
   real(R8P),         intent(in)  :: z_cell(1-ngc:)                     !< Cell centres along z.
   real(R8P),         intent(in)  :: dxyz(3)                            !< Space steps.
   real(R8P),         intent(in)  :: x_c, y_c, z_c                      !< Coil axis point.
   character(len=2 ), intent(in)  :: normal                             !< Coil axis.
   real(R8P),         intent(in)  :: Radius                             !< Coil radius.
   integer(I4P),      intent(in)  :: N_points                           !< Polyline points.
   real(R8P),         intent(in)  :: s_map(1:N_points)                  !< Polyline s = R theta.
   real(R8P),         intent(in)  :: csi_map(1:N_points)                !< Polyline axial coordinates.
   real(R8P),         intent(in)  :: eta                                !< Current sense.
   real(R8P),         intent(in)  :: theta_c                            !< Reference azimuth.
   real(R8P),         intent(in)  :: sigma                              !< Smearing.
   real(R8P),         intent(out) :: Ae(1:,1-ngc-hs:,1-ngc-hs:,1-ngc-hs:) !< Extended potential.
   real(R8P), allocatable         :: G(:,:,:)                           !< Radial primitive.
   real(R8P)                      :: xs(1-ngc-2*hs:ni+ngc+2*hs)         !< Cell centres along x.
   real(R8P)                      :: ys(1-ngc-2*hs:nj+ngc+2*hs)         !< Cell centres along y.
   real(R8P)                      :: zs(1-ngc-2*hs:nk+ngc+2*hs)         !< Cell centres along z.
   real(R8P)                      :: r, theta, axial                    !< Cylindrical coordinates.
   real(R8P)                      :: chi                                !< Inside indicator.
   real(R8P)                      :: grad_G(3)                          !< Gradient of G.
   integer(I4P)                   :: i, j, k, ng, ng2                   !< Counters, extended ghosts.

   ng = ngc + hs ; ng2 = ngc + 2*hs
   do i=1-ng2, ni+ng2 ; xs(i) = coil_ext_coord(ngc=ngc, xc=x_cell, n=ni, ds=dxyz(1), i=i) ; enddo
   do j=1-ng2, nj+ng2 ; ys(j) = coil_ext_coord(ngc=ngc, xc=y_cell, n=nj, ds=dxyz(2), i=j) ; enddo
   do k=1-ng2, nk+ng2 ; zs(k) = coil_ext_coord(ngc=ngc, xc=z_cell, n=nk, ds=dxyz(3), i=k) ; enddo
   allocate(G(1-ng2:ni+ng2,1-ng2:nj+ng2,1-ng2:nk+ng2))
   do k=1-ng2, nk+ng2
      do j=1-ng2, nj+ng2
         do i=1-ng2, ni+ng2
            call cartesian_to_cylindrical(x=xs(i), y=ys(j), z=zs(k), x_c=x_c, y_c=y_c, z_c=z_c, normal=normal, &
                                          r=r, theta=theta, axial=axial)
            G(i,j,k) = helicon_radial_primitive(r=r, Radius=Radius, sigma=sigma)
         enddo
      enddo
   enddo
   Ae = 0._R8P
   do k=1-ng, nk+ng
      do j=1-ng, nj+ng
         do i=1-ng, ni+ng
            if (count([i < 1-ngc .or. i > ni+ngc, j < 1-ngc .or. j > nj+ngc, k < 1-ngc .or. k > nk+ngc]) > 1) cycle
            chi = helicon_coil_chi_at_point(cell_coord=[xs(i), ys(j), zs(k)], x_c=x_c, y_c=y_c, z_c=z_c, normal=normal, &
                                            Radius=Radius, N_points=N_points, s_map=s_map, csi_map=csi_map,           &
                                            theta_c=theta_c, sigma=sigma)
            if (chi == 0._R8P) cycle
            call gideon_fd_d1_c(order=2*hs, q=G(i-hs:i+hs,j,k), ds=dxyz(1), d=grad_G(1))
            call gideon_fd_d1_c(order=2*hs, q=G(i,j-hs:j+hs,k), ds=dxyz(2), d=grad_G(2))
            call gideon_fd_d1_c(order=2*hs, q=G(i,j,k-hs:k+hs), ds=dxyz(3), d=grad_G(3))
            Ae(:,i,j,k) = eta * chi * grad_G
         enddo
      enddo
   enddo
   endsubroutine helicon_coil_block_A

   function crossproduct(a, b) result(cross)
   real(R8P), intent(in) :: a(3)     !< Left hand side.
   real(R8P), intent(in) :: b(3)     !< Left hand side.
   real(R8P)             :: cross(3) !< Cross product.

   cross(1) = (a(2) * b(3)) - (a(3) * b(2))
   cross(2) = (a(3) * b(1)) - (a(1) * b(3))
   cross(3) = (a(1) * b(2)) - (a(2) * b(1))
   endfunction crossproduct

endmodule adam_prism_common_object
