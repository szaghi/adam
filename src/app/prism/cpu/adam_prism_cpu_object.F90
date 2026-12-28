!< ADAM, PRISM (Plasma Research usIng Simulation Methods) equations system class definition, CPU backend.
module adam_prism_cpu_object
!< ADAM, PRISM (Plasma Research usIng Simulation Methods) equations system class definition, CPU backend.

! ADAM classes, libraries, parameters
use :: adam_common_library
! PRISM modules
use :: adam_prism_common_library
! third party modules
use :: penf
use :: mpi
use :: gideon, only : FD_D1, FV_FACE, GIDEON_S_MAX, gideon_fd_curl_c, gideon_fd_d1_c, gideon_fd_divergence_c, &
                      gideon_fd_face_c, gideon_fd_gradient_c, gideon_fv_face_c
use :: selah, only : box, box_interior, OPERATOR_FLOW
use :: seth,  only : seth_weno_descaling
use :: adam_prism_pic_removal_slab_object, only : prism_pic_removal_slab_object

implicit none
private
public :: prism_cpu_object

! pointer (abstract) procedures
procedure(compute_convective_fluxes_interface), pointer :: compute_fluxes_maxwell=>null() !< Compute convective fluxes.

integer(I4P), parameter :: PML_FACE_X_M = 1_I4P
integer(I4P), parameter :: PML_FACE_X_P = 2_I4P
integer(I4P), parameter :: PML_FACE_Y_M = 3_I4P
integer(I4P), parameter :: PML_FACE_Y_P = 4_I4P
integer(I4P), parameter :: PML_FACE_Z_M = 5_I4P
integer(I4P), parameter :: PML_FACE_Z_P = 6_I4P
real(R8P),    parameter :: GRMS_3DB_RATIO = 10.0_R8P**(-3.0_R8P/20.0_R8P)

type, extends(prism_common_object) :: prism_cpu_object !commentate procedure AMR e IB
   !< Maxwell equations system class definition, CPU backend.
   real(R8P), allocatable :: flxyz_c(:,:,:,:,:,:,:) !< Fluxes at cell center with +/- decomposition for all directions.
   real(R8P), allocatable ::   flx_f(:,:,:,:,:    ) !< Fluxes along x at cell face.
   real(R8P), allocatable ::   fly_f(:,:,:,:,:    ) !< Fluxes along y at cell face.
   real(R8P), allocatable ::   flz_f(:,:,:,:,:    ) !< Fluxes along z at cell face.
   real(R8P), allocatable :: charge_conservation_acc(:,:,:,:)  !< Accumulator for rho/dt + weighted div(J) diagnostic.
   real(R8P), allocatable :: charge_conservation_divj(:,:,:,:) !< Workspace for stage div(J) diagnostic.
   real(R8P), allocatable :: londrillo_current_matrix_x(:,:,:)    !< Cached factored x-line matrices for the londrillo PIC current.
   type(prism_pic_removal_slab_object) :: removal !< EXPERIMENTAL: removal at the PML planes with the static correction (R1s).
   real(R8P), allocatable :: londrillo_current_matrix_y(:,:,:)    !< Cached factored y-line matrices for the londrillo PIC current.
   real(R8P), allocatable :: londrillo_current_matrix_z(:,:,:)    !< Cached factored z-line matrices for the londrillo PIC current.
   integer(I4P), allocatable :: londrillo_current_pivot_x(:,:)    !< Cached x-line pivots for the londrillo PIC current.
   integer(I4P), allocatable :: londrillo_current_pivot_y(:,:)    !< Cached y-line pivots for the londrillo PIC current.
   integer(I4P), allocatable :: londrillo_current_pivot_z(:,:)    !< Cached z-line pivots for the londrillo PIC current.
   integer(I4P)          :: londrillo_current_cache_ni = 0_I4P    !< Cached x-line size.
   integer(I4P)          :: londrillo_current_cache_nj = 0_I4P    !< Cached y-line size.
   integer(I4P)          :: londrillo_current_cache_nk = 0_I4P    !< Cached z-line size.
   integer(I4P)          :: londrillo_current_cache_nb = 0_I4P    !< Cached block count.
   integer(I4P)          :: londrillo_current_cache_hs = 0_I4P    !< Cached half-stencil.
   logical               :: fv_add_phi_damping = .false. !< Apply phi damping in FV residuals.
   logical               :: fv_add_psi_damping = .false. !< Apply psi damping in FV residuals.
   integer(I4P)          :: fv_ivar_phi        = 0_I4P   !< Phi slot index in FV residuals.
   integer(I4P)          :: fv_ivar_psi        = 0_I4P   !< Psi slot index in FV residuals.
   real(R8P)             :: charge_conservation_error_max = 0._R8P !< Max continuity-equation residual over one PIC step.
   real(R8P)             :: current_solver_residual_max = 0._R8P !< Max residual of the direct current line solves.
   logical               :: charge_conservation_ready = .false. !< True when the current PIC step has a finalized diagnostic.
   logical               :: charge_conservation_step = .false. !< True when this PIC step feeds the history.
   logical               :: stage_ghosts_fresh = .false. !< update_ghost skips the exchange (boundary conditions and coil
                                                       !< re-stamp kept): the caller refreshed the ghosts and changed only
                                                       !< pointwise sources since. Set around one call, then cleared.
   !< Pointer (abstract) TBP.
   procedure(compute_residuals_interface), pass(self),pointer :: compute_residuals=>null()!< Compute residuals, space operator.
   procedure(integrate_interface),         pass(self),pointer :: integrate        =>null()!< Integrate, time operator.
   contains
      ! AMR methods (amr_update + mark_by_geometry promoted to prism_common_object, issue #22 F0)
      procedure, pass(self) :: mark_by_j_vec_total_variation !< Override: the working host TV marker (common default stops).
      ! auxiliary methods
      procedure, pass(self) :: allocate_cpu     !< Allocate CPU data.
      procedure, pass(self) :: initialize_prism !< Initialize PRSIM equation.
      ! IO methods
      procedure, pass(self) :: save_residuals       !< Save residuals history.
      procedure, pass(self) :: save_simulation_data !< Save all simulation data.
      ! IC/BC/sources
      procedure, pass(self) :: apply_fWL_correction       !< Apply fWLayer correction (if present)
      procedure, pass(self) :: apply_fwl_flows            !< The post-step flows (the fWLayer relaxation, #134 D9).
      procedure, pass(self) :: compute_coils_current      !< Compute current coils sources.
      procedure, pass(self) :: set_boundary_conditions    !< Set boundary conditions of equation.
      procedure, pass(self) :: set_initial_conditions     !< Set initial conditions (and coils) of equation.
      procedure, pass(self) :: update_ghost               !< Update ghost cells and set boundary conditions.
      procedure, pass(self) :: compute_field_mean_value   !< Compute field mean value.
      ! forest orchestrator contract methods overridings
      procedure, pass(self) :: initialize_app_forest             !< Template hook: the PRISM backend.
      procedure, pass(self) :: restart_state_forest              !< Template hook: the state from the restart files.
      procedure, pass(self) :: set_initial_state_forest          !< Template hook: the initial conditions.
      procedure, pass(self) :: post_initial_state_forest         !< Template hook: ghosts, t0 diagnostics, history files.
      procedure, pass(self) :: compute_local_dt_forest      !< Invoked by forest%compute_global_dt during the min reduction.
      procedure, pass(self) :: advance_one_step_forest      !< Invoked by forest%evolve_one_step per realm per timestep.
      procedure, pass(self) :: stages_per_step_forest       !< Number of integrator stages this realm exposes per step.
      procedure, pass(self) :: open_step_forest             !< Per-step prologue (multi-realm path).
      procedure, pass(self) :: begin_stage_forest           !< Begin one integrator stage on this realm (multi-realm path).
      procedure, pass(self) :: end_stage_forest             !< End the stage: residuals + assignment (multi-realm path).
      procedure, pass(self) :: close_step_forest            !< Per-step epilogue (multi-realm path).
      procedure, pass(self) :: post_step_forest             !< Invoked by forest%post_step per realm per timestep.
      procedure, pass(self) :: is_done_forest               !< Invoked by forest%is_done during the termination reduction.
      procedure, pass(self) :: finalize_forest              !< Invoked by forest%finalize per realm at shutdown.
      procedure, pass(self) :: fill_seam_from_peer_forest   !< Copy peer's interior into self's ghosts for peer slot p_idx.
      procedure, pass(self) :: pack_seam_cells_forest       !< Pack own cells of the cross-rank seam send rows.
      procedure, pass(self) :: unpack_seam_cells_forest     !< Unpack the cross-rank seam receive rows into own ghosts.
      procedure, pass(self) :: apply_reflux_to_stage_forest !< Apply end-of-step Berger-Colella reflux to self's committed q.
      procedure, pass(self) :: initialize_charge_conservation_diagnostic !< Initialize PIC continuity-equation diagnostic.
      procedure, pass(self) :: accumulate_charge_conservation_current !< Accumulate weighted stage div(J).
      procedure, pass(self) :: finalize_charge_conservation_diagnostic !< Finalize PIC continuity-equation diagnostic.
      procedure, pass(self) :: save_charge_conservation_diagnostic !< Save PIC charge-conservation diagnostic history.
      ! numerical methods
      procedure, pass(self) :: compute_dt                   !< Compute time step.
      procedure, pass(self) :: compute_plasma_frequencies   !< Plasma frequencies limiting the next PIC step.
      procedure, pass(self) :: compute_energy               !< Compute energy.
      procedure, pass(self) :: compute_energy_error         !< Compute energy error.
      procedure, pass(self) :: compute_grms                 !< Compute Grms of the rotating magnetic-field amplitude.
      procedure, pass(self) :: compute_magnetic_field_at_center_domain !< Compute B at the domain center.
      procedure, pass(self) :: simulate                     !< Perform the simulation.
endtype prism_cpu_object

interface
   subroutine compute_residuals_interface(self, q, dq, s, flux_register)
   !< Compute residuals of equation, space operator.
   !<
   !< Inter-realm seam ghost cells are filled by the forest BEFORE this
   !< routine fires (Phase 2 of the forest's substage loop, for β seams),
   !< so the stencil reads valid halo data without any peer-realm access
   !< here. α seams are filled into the committed `q` at the top of the step
   !< (Phase 0), which PRISM does not copy into its stage buffers: its α
   !< stages read stale seam ghosts (FLUME copies them, issue #113).
   import :: prism_cpu_object, R8P, I4P, flux_register_object
   class(prism_cpu_object),     intent(inout)           :: self          !< The equation.
   real(R8P),                   intent(inout)           :: q(1:,         &
                                                             1-self%ngc:,&
                                                             1-self%ngc:,&
                                                             1-self%ngc:,&
                                                             1:)         !< Conservative variables.
   real(R8P),                   intent(inout)           :: dq(1:,         &
                                                              1-self%ngc:,&
                                                              1-self%ngc:,&
                                                              1-self%ngc:,&
                                                              1:)        !< Residuals.
   integer(I4P),                intent(in),    optional :: s             !< Stage counter.
   class(flux_register_object), intent(inout), optional :: flux_register !< Forest's flux register for FV reflux.
   endsubroutine compute_residuals_interface

   subroutine integrate_interface(self)
   !< Integrate equation, time operator.
   import :: prism_cpu_object, R8P
   class(prism_cpu_object), intent(inout) :: self !< The equation.
   endsubroutine integrate_interface
endinterface

contains
   ! (restrict_fine_face_to_quadrant moved to adam_flux_register_object, issue #23 R3)

   ! AMR methods (amr_update + mark_by_geometry live on prism_common_object since issue #22 F0)
   subroutine mark_by_j_vec_total_variation(self, tv_tol, delta_type, delta_fine, delta_coarse, threshold, do_init)
   !< Mark blocks to be refined/derefined by the value of total variation of j_vec.
   class(prism_cpu_object), intent(inout)        :: self                     !< The equation.
   real(R8P),               intent(in)           :: tv_tol                   !< Total variation tolerance value.
   character(*),            intent(in)           :: delta_type               !< Delta criterion type.
   real(R8P),               intent(in)           :: delta_fine               !< Maximum cell delta in fine grids.
   real(R8P),               intent(in)           :: delta_coarse             !< Minimum cell delta in coarse grids.
   real(R8P),               intent(in), optional :: threshold                !< Threshold for sphere proximity.
   logical,                 intent(in), optional :: do_init                  !< Re-initialize refinements queries.
   logical                                       :: do_init_                 !< Re-initialize refinements queries, local var.
   real(R8P)                                     :: threshold_               !< Threshold for sphere proximity, local var.
   real(R8P)                                     :: max_cell_delta           !< Maximum cell delta.
   real(R8P)                                     :: max_total_variation      !< Total variation of j_vec, max on all coils.
   real(R8P)                                     :: total_variation          !< Total variation of j_vec.
   integer(I4P)                                  :: b,c                      !< Counter.
   real(R8P)                                     :: dc(1:self%blocks_number) !< Delta criterion.

   do_init_   = .true.  ; if (present(do_init  )) do_init_   = do_init
   threshold_ = 2.2_R8P ; if (present(threshold)) threshold_ = threshold
   if (do_init_) self%adam%field%refinements_needed = [(TO_BE_DEREFINED,b=1,self%blocks_number)]
   associate (ni=>self%ni, nj=>self%nj, nk=>self%nk, ngc=>self%ngc, &
              blocks_number=>self%blocks_number, hs=>self%fdv_half_stencils(1), dxyz=>self%adam%field%dxyz)
      select case(delta_type)
      case(AMR_DELTA_T_X) ; dc(1:blocks_number) = dxyz(1,1:blocks_number)
      case(AMR_DELTA_T_Y) ; dc(1:blocks_number) = dxyz(2,1:blocks_number)
      case(AMR_DELTA_T_Z) ; dc(1:blocks_number) = dxyz(3,1:blocks_number)
      case(AMR_DELTA_T_MAX)
         do b=1, blocks_number
            dc(b) = maxval(dxyz(:,b))
         enddo
      endselect
      call self%update_ghost(q=self%q)
      call self%initialize_coils
      do b=1, blocks_number
         max_total_variation = -huge(1._R8P)
         do c=1, 1!self%coil%total_coils_number
            call self%compute_block_total_variation(hs=hs, dxyz=dxyz(:,b), ivar=1,            &
                                                    q=self%coil%j_vec(:,:,:,:,b,c),           &
                                                    tot_var_field=self%divergence(4,:,:,:,b), &
                                                    total_variation=total_variation)
            max_total_variation = max(max_total_variation,total_variation)
         enddo
         call mpih%print_message('Block '//trim(str(b))//': max_total_variation = '//trim(str(max_total_variation)))
         max_cell_delta = max_cell_delta_tv(tv=max_total_variation)
         if ((dc(b)) > max_cell_delta) then
            self%adam%field%refinements_needed(b) = TO_BE_REFINED
         elseif ((dc(b)) * threshold_ < max_cell_delta) then
            self%adam%field%refinements_needed(b) = max(self%adam%field%refinements_needed(b), TO_BE_DEREFINED)
         else
            self%adam%field%refinements_needed(b) = max(self%adam%field%refinements_needed(b), TO_NOT_TOUCH)
         endif
      enddo
   endassociate
   contains
      function max_cell_delta_tv(tv) result(delta)
      !< Return the maximum cell delta given a total variation tollerance.
      real(R8P), intent(in) :: tv    !< Total variation value.
      real(R8P)             :: delta !< Maximum cell delta admissible.

      if (tv > tv_tol) then
         delta = delta_fine
      else
         delta = delta_coarse
      endif
      endfunction max_cell_delta_tv
   endsubroutine mark_by_j_vec_total_variation

   ! auxiliary methods
   subroutine allocate_cpu(self)
   !< Allocate CPU data.
   implicit none
   class(prism_cpu_object), intent(inout) :: self !< The equation.
   character(:), allocatable              :: msg_ !< Allocating message base.
   character(:), allocatable              :: msg  !< Allocating message.

   call mpih%print_message('prism_cpu_object%allocate_cpu start')
   msg_ = mpih%myrankstr//'prism_cpu_object%allocate_cpu '
   associate(nv=>self%nv, ngc=>self%ngc, ni=>self%ni, nj=>self%nj, nk=>self%nk, nb=>self%nb)
   ! flux arrays only for the schemes that use them, as compute_fields_number counts them (issue #112): the cell fluxes
   ! for FV and WENO, the face fluxes for FV; centered FD uses neither
   if (self%numerics%scheme_space /= NUM_SCHEME_SPACE_FD_CENTERED) then
      msg = msg_//' flxyz_c '
      call allocate_variable(var=self%flxyz_c,ulb=reshape([1,nv, &
                                                           1,3,  & ! f at center, f positive at center, f negative at center
                                                           1,3,  & ! direction x, y, z
                                                           1-ngc,ni+ngc,1-ngc,nj+ngc,1-ngc,nk+ngc,1,nb],[2,7]),msg=msg)
      self%flxyz_c = 0._R8P
   endif
   if (self%numerics%scheme_space == NUM_SCHEME_SPACE_FV_CENTERED) then
      msg = msg_//' flx_f '
      call allocate_variable(var=self%flx_f,ulb=reshape([1,nv,0,ni,1,nj,1,nk,1,nb],[2,5]),msg=msg)
      self%flx_f = 0._R8P
      msg = msg_//' fly_f '
      call allocate_variable(var=self%fly_f,ulb=reshape([1,nv,1,ni,0,nj,1,nk,1,nb],[2,5]),msg=msg)
      self%fly_f = 0._R8P
      msg = msg_//' flz_f '
      call allocate_variable(var=self%flz_f,ulb=reshape([1,nv,1,ni,1,nj,0,nk,1,nb],[2,5]),msg=msg)
      self%flz_f = 0._R8P
   endif
   if (is_pic_model(self%physics%physical_model) .and. self%pic%charge_conservation_save > 0_I4P) then
      msg = msg_//' charge_conservation_acc '
      call allocate_variable(var=self%charge_conservation_acc, &
                             ulb=reshape([1-ngc,ni+ngc,1-ngc,nj+ngc,1-ngc,nk+ngc,1,nb],[2,4]), msg=msg)
      self%charge_conservation_acc = 0._R8P
      msg = msg_//' charge_conservation_divj '
      call allocate_variable(var=self%charge_conservation_divj, &
                             ulb=reshape([1-ngc,ni+ngc,1-ngc,nj+ngc,1-ngc,nk+ngc,1,nb],[2,4]), msg=msg)
      self%charge_conservation_divj = 0._R8P
   endif
   endassociate
   call mpih%print_message('prism_cpu_object%allocate_cpu finish')
   endsubroutine allocate_cpu

   subroutine initialize_prism(self, filename, realms_number)
   !< Initialize PRSIM equation.
   class(prism_cpu_object), intent(inout)        :: self          !< The equation.
   character(*),            intent(in)           :: filename      !< Input file name.
   integer(I4P),            intent(in), optional :: realms_number !< Forest realm count; divides the per-process budget (default 1).
   real(R8P)                                     :: memory_avail_ !< Per-realm memory budget after the forest split.
   integer(I4P)                                  :: realms_number_!< Local realm count (>=1).

   realms_number_ = 1_I4P ; if (present(realms_number)) realms_number_ = max(realms_number, 1_I4P)
   call mpih%print_message('prism_cpu_object%initialize start')
   memory_avail_ = host_memory_avail() / real(realms_number_, R8P)
   ! the time integrator is SELAH's (stepper_object, #132 phase 4); Yoshida is SELAH's splitting of the two partitions,
   ! B (VAR_BX:VAR_BZ, advanced first) and D (VAR_DX:VAR_DZ)
   self%selah_partitions = reshape([VAR_BX, VAR_BZ, VAR_DX, VAR_DZ], [2, 2])
   call self%prism_common_object%initialize(filename=filename,memory_avail=memory_avail_,verbose=.true.)
   if (is_pic_model(self%physics%physical_model)) then
      if (trim(self%pic%current_weighting_model) == CONSERVING_CURRENT_WEIGHTING_MODEL) then
         if (self%numerics%scheme_space /= NUM_SCHEME_SPACE_FD_CENTERED .or. &
             self%numerics%scheme_time /= NUM_SCHEME_TIME_RUNGE_KUTTA .or. &
             self%pic%scheme_time /= NUM_SCHEME_TIME_PIC_RUNGE_KUTTA) &
            call mpih%error_stop(msg=': conserving PIC current requires centered FD and SSP Runge-Kutta')
         ! SELAH's admissibility of the stage currents (#134 D5): the Butcher form, a(k+1,k) /= 0, b(s) /= 0
         if (.not.(self%ts%is_butcher() .and. self%ts%st%stage_current_admissible())) &
            call mpih%error_stop(msg=': conserving PIC current requires a Runge-Kutta scheme of the Butcher form '// &
                                     'whose stage currents exist, a(k+1,k) /= 0 and b(s) /= 0 (runge-kutta-ssp-*)')
         call self%pic%check_esirkepov_q_order(fdv_order=self%fdv_order)
      endif
      call self%pic%set_coherent_gather(hs=self%fdv_half_stencils(1))
   endif
   call self%allocate_cpu

   ! set pointer (abstract) TBP
   if (self%physics%physical_model == EM_PHYSICAL_MODEL .or. &
         self%physics%physical_model == ADIM_EM_PHYSICAL_MODEL) then
      select case(self%numerics%scheme_time)
      ! the time integrators are SELAH's (szaghi/adam#134); those ADAM never made functional moved to SELAH (szaghi/SELAH#3)
      case(NUM_SCHEME_TIME_BLANES_MOAN)
         call mpih%error_stop(msg=': Blanes-Moan time integration is not available in ADAM (moved to SELAH, szaghi/SELAH#3)')
      case(NUM_SCHEME_TIME_CFM)
         call mpih%error_stop(msg=': Commutator-Free Magnus time integration is not available in ADAM (moved to SELAH, '// &
                                  'szaghi/SELAH#3)')
      case(NUM_SCHEME_TIME_LEAPFROG)
         call mpih%error_stop(msg=': leapfrog time integration is not available in ADAM (moved to SELAH, szaghi/SELAH#3)')
      case(NUM_SCHEME_TIME_RUNGE_KUTTA)
         ! the stepper's form picks the integrator (#134 D4)
         if (self%ts%is_two_register()) then
            self%integrate => integrate_rk_ls
         elseif (self%ts%is_butcher()) then
            self%integrate => integrate_rk_ssp
         elseif (self%ts%is_splitting()) then
            self%integrate => integrate_rk_yoshida
         endif
      endselect
   elseif (is_pic_model(self%physics%physical_model)) then
      select case(self%numerics%scheme_time)
      case(NUM_SCHEME_TIME_LEAPFROG)
         call mpih%error_stop(msg=': PIC leapfrog time integration is not available in ADAM (moved to SELAH, szaghi/SELAH#4)')
      case(NUM_SCHEME_TIME_RUNGE_KUTTA)
         select case(self%pic%scheme_time)
         case(NUM_SCHEME_TIME_PIC_LEAPFROG)
            call mpih%error_stop(msg=': PIC leapfrog time integration is not available in ADAM (moved to SELAH, '// &
                                     'szaghi/SELAH#4)')
         case(NUM_SCHEME_TIME_PIC_RUNGE_KUTTA)
            ! the particles are a SELAH companion of the field stepper (#134 D5): the Butcher form
            if (self%ts%is_butcher()) then
               if (trim(self%pic%current_weighting_model) == CONSERVING_CURRENT_WEIGHTING_MODEL) then
                  self%integrate => integrate_rk_ssp_pic_charge_conserving
               else
                  self%integrate => integrate_rk_ssp_pic
               endif
            else
               ! the two-register and splitting forms have no PIC integrator: self%integrate would stay null
               call mpih%error_stop(msg=': PIC needs a Runge-Kutta scheme of the Butcher form (runge-kutta-ssp-*)')
            endif
         case default
            call mpih%error_stop(msg=': PIC time integration combination not implemented')
         endselect
      case default
         call mpih%error_stop(msg=': PIC time integration combination not implemented')
      endselect
   endif

   select case(self%numerics%scheme_space)
   case(NUM_SCHEME_SPACE_WENO)        ; self%compute_residuals => compute_residuals_weno
   case(NUM_SCHEME_SPACE_FD_CENTERED) ; self%compute_residuals => compute_residuals_fd_centered
   case(NUM_SCHEME_SPACE_FV_CENTERED) ; self%compute_residuals => compute_residuals_fv_centered
   endselect

   self%fv_add_phi_damping = .false.
   self%fv_add_psi_damping = .false.
   self%fv_ivar_phi        = 0_I4P
   self%fv_ivar_psi        = 0_I4P
   select case(self%physics%physical_model)
   case(ADIM_EM_PHYSICAL_MODEL, ADIM_PIC_PHYSICAL_MODEL)
      select case(self%numerics%div_corr_var)
      case(DIV_CORR_VAR_HYPER)
         if (self%numerics%constrained_transport_D .and. .not.self%numerics%constrained_transport_B) then
            compute_fluxes_maxwell  => compute_convective_fluxes_maxwell_adim_div_d
            self%fv_add_phi_damping = .true.
            self%fv_ivar_phi        = self%nv_c
         elseif (.not.self%numerics%constrained_transport_D .and. self%numerics%constrained_transport_B) then
            compute_fluxes_maxwell  => compute_convective_fluxes_maxwell_adim_div_b
            self%fv_add_psi_damping = .true.
            self%fv_ivar_psi        = self%nv_c
         elseif (self%numerics%constrained_transport_D .and. self%numerics%constrained_transport_B) then
            compute_fluxes_maxwell  => compute_convective_fluxes_maxwell_adim_div_d_b
            self%fv_add_phi_damping = .true.
            self%fv_add_psi_damping = .true.
            self%fv_ivar_phi        = self%nv_c - 1_I4P
            self%fv_ivar_psi        = self%nv_c
         else
            compute_fluxes_maxwell => compute_convective_fluxes_maxwell_adim
         endif
      case default
         compute_fluxes_maxwell => compute_convective_fluxes_maxwell_adim
      endselect
   case default
      select case(self%numerics%div_corr_var)
      case(DIV_CORR_VAR_HYPER)
         if (self%numerics%constrained_transport_D .and. .not.self%numerics%constrained_transport_B) then
            compute_fluxes_maxwell  => compute_convective_fluxes_maxwell_div_d
            self%fv_add_phi_damping = .true.
            self%fv_ivar_phi        = self%nv_c
         elseif (.not.self%numerics%constrained_transport_D .and. self%numerics%constrained_transport_B) then
            compute_fluxes_maxwell  => compute_convective_fluxes_maxwell_div_b
            self%fv_add_psi_damping = .true.
            self%fv_ivar_psi        = self%nv_c
         elseif (self%numerics%constrained_transport_D .and. self%numerics%constrained_transport_B) then
            compute_fluxes_maxwell  => compute_convective_fluxes_maxwell_div_d_b
            self%fv_add_phi_damping = .true.
            self%fv_add_psi_damping = .true.
            self%fv_ivar_phi        = self%nv_c - 1_I4P
            self%fv_ivar_psi        = self%nv_c
         else
            compute_fluxes_maxwell => compute_convective_fluxes_maxwell
         endif
      case default
         compute_fluxes_maxwell => compute_convective_fluxes_maxwell
      endselect
   endselect

   call check_pml_configuration()

   print '(A)', mpih%description()
   call mpih%print_message('prism_cpu_object%initialize finish')
   contains
      subroutine check_pml_configuration()
      !< The first CPU implementation supports only classic/Bermudez/CFS ADE-PML on the pure-Maxwell SSP FD path.
      logical :: is_supported_ssp

      if (.not. self%pml%enabled) return

      is_supported_ssp = self%ts%is_butcher() ! the PML fields advance in step with the field's stages

      if (trim(self%pml%pml_type) /= 'CLASSIC' .and. trim(self%pml%pml_type) /= 'CLASSIC_DIRECT' .and. &
          trim(self%pml%pml_type) /= 'BERMUDEZ' .and. &
          trim(self%pml%pml_type) /= 'CFS') then
         call mpih%error_stop(msg= &
                                                ': CPU PML time integration is currently implemented only for PML_type ='// &
                             ' CLASSIC, CLASSIC_DIRECT, BERMUDEZ or CFS')
      endif
      if (trim(self%numerics%scheme_space) /= NUM_SCHEME_SPACE_FD_CENTERED) then
         call mpih%error_stop(msg=': CPU PML is currently implemented only for scheme_space = fd_centered')
      endif
      if (trim(adjustl(self%numerics%div_corr_var)) /= 'No') then
         call mpih%error_stop(msg=': CPU PML is currently implemented only without divergence correction')
      endif
      if (self%numerics%constrained_transport_D .or. self%numerics%constrained_transport_B) then
         call mpih%error_stop(msg=': CPU PML is currently implemented only for pure Maxwell states without CT variables')
      endif
      if (trim(self%numerics%scheme_time) /= NUM_SCHEME_TIME_RUNGE_KUTTA .or. .not. is_supported_ssp) then
         call mpih%error_stop(msg=': CPU PML is currently implemented only for SSP Runge-Kutta time integration')
      endif
   endsubroutine check_pml_configuration
   endsubroutine initialize_prism

   ! IO methods
   subroutine save_residuals(self)
   !< Save residuals history.
   class(prism_cpu_object), intent(inout) :: self !< The equation.
   integer(I4P)                           :: v    !< Counter.

   if (self%time%is_to_save(cadence=self%io%residuals_save)) then
      call self%adam%field%compute_normL2_residuals(grid=self%adam%grid, dq=self%dq, norm=self%adam%field%residuals)
      do v=1, self%nv
         call MPI_ALLREDUCE(MPI_IN_PLACE, self%adam%field%residuals(v), 1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
         self%adam%field%residuals(v) = sqrt(self%adam%field%residuals(v))/sqrt(real(self%ni*self%nj*self%nk, R8P))
      enddo
      if (mpih%myrank==0) call self%io%save_residuals(it=self%time%it, time=self%time%time, &
                                                      blocks_number=self%blocks_number, residuals=self%adam%field%residuals)
   endif
   endsubroutine save_residuals

   subroutine save_simulation_data(self)
   !< Save all simulation data.
   class(prism_cpu_object), intent(inout) :: self    !< The equation.
   real(R8P), allocatable :: q_view(:,:,:,:,:)

   if ((self%time%is_to_save(cadence=self%io%it_save)).or.      &
       (self%time%is_to_save(cadence=self%io%restart_save)).or. &
       (self%slices%is_to_save(it=self%time%it,it_max=self%time%it_max,time=self%time%time,time_max=self%time%time_max))) then
      call self%update_ghost(q=self%q)
      call self%compute_auxiliary_fields
      ! slices first: they refresh the ghost cells of the auxiliary fields, which the XH5F output then carries
      call self%save_slices

      if (self%time%is_to_save(cadence=self%io%it_save)) call self%save_xh5f(with_ghost=.true.)
      ! not on the iteration just restarted from: its restart files are those just read (issue #129, R6)
      if (self%time%is_on_cadence(self%io%restart_save) .and. self%time%it /= self%restarted_at) call self%save_restart_files
   endif
   ! the light particle snapshot
   if (is_pic_model(self%physics%physical_model) .and. self%pic%snapshot_save > 0_I4P) then
      if (self%time%is_to_save(cadence=self%pic%snapshot_save)) call self%save_pic_snapshot
   endif
   if (self%pic%problem_type == SINGLE_PARTICLE_TYPE_PROBLEM .and. &
       (.not. self%single_particle_output_written .or. self%time%time /= self%single_particle_output_last_time)) then
      ! the step leaves the ghosts of q as the last stage refilled them: refresh them, the gather reads interface/wall ghosts
      call self%update_ghost(q=self%q)
      call self%pic%particle_cartesian_grid_index(field=self%adam%field, grid=self%adam%grid, q_pic=self%q_pic)
      if (self%external_fields%ef_type /= EF_TYPE_NONE .or. self%coil%external_coils_number > 0_I4P) then
         allocate(q_view, mold=self%q)
         q_view = self%q
         if (self%external_fields%ef_type /= EF_TYPE_NONE) &
            call self%external_fields%add_external_fields(field=self%adam%field, grid=self%adam%grid, &
                                                          time=self%time%time, dt=0._R8P, q=q_view)
         call self%add_external_coil_field(q=q_view)
         call self%pic%field_weighting(field=self%adam%field, grid=self%adam%grid, q=q_view, q_pic=self%q_pic, &
                                       pic_fields=self%pic_fields, nv=self%nv)
      else
         call self%pic%field_weighting(field=self%adam%field, grid=self%adam%grid, q=self%q, q_pic=self%q_pic, &
                                       pic_fields=self%pic_fields, nv=self%nv)
      endif
      call write_single_particle_output(filename='single_particle_output.dat', time=self%time%time, q_pic=self%q_pic, &
                                        pic_fields=self%pic_fields, particle_number=self%pic%particle_number, &
                                         absorbed=self%pic%bc%absorbed_number)
      self%single_particle_output_last_time = self%time%time
      self%single_particle_output_written = .true.
   endif
   endsubroutine save_simulation_data

   ! IC/BC/sources
   subroutine compute_coils_current(self, q, gamma)
   !< Compute current coils sources (DC/AC with smooth envelope).
   class(prism_cpu_object), intent(inout)        :: self
   real(R8P),               intent(inout)        :: q(1:,          &
                                                      1-self%ngc:, &
                                                      1-self%ngc:, &
                                                      1-self%ngc:, &
                                                      1:)
   real(R8P),               intent(in), optional :: gamma
   real(R8P)                                     :: current_density
   real(R8P)                                     :: time_s
   real(R8P)                                     :: s, g
   real(R8P)                                     :: phi_rad, omega, theta
   real(R8P)                                     :: f_abs
   integer(I4P)                                  :: w_ac  ! =1 AC, =0 DC (branchless)
   integer(I4P)                                  :: coil_id
   integer(I4P)                                  :: i,j,k,b,n
   real(R8P), parameter                          :: f_tol = 1.0e-30_R8P

   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, blocks_number=>self%blocks_number,                     &
             time=>self%time%time, dt=>self%time%dt, td=>self%coil%td,                                     &
             A=>self%coil%coil_amplitude, f=>self%coil%f, phase=>self%coil%phase, J_vec=>self%coil%J_vec,  &
             var_Jx=>self%physics%var_Jx, var_Jy=>self%physics%var_Jy, var_Jz=>self%physics%var_Jz)

      if (present(gamma)) then
         time_s = time + dt*gamma
      else
         time_s = time
      end if
      if (self%coil%total_coils_number >= 1_I4P) then

         ! Azzeramento limitato al supporto coil: preserva il contributo PIC fuori dalle bobine.
         do b=1, blocks_number
            do k=1-self%ngc, nk+self%ngc
               do j=1-self%ngc, nj+self%ngc
                  do i=1-self%ngc, ni+self%ngc
                     if (any(J_vec(:,i,j,k,b,:) /= 0._R8P)) then
                        q(var_Jx,i,j,k,b) = 0._R8P
                        q(var_Jy,i,j,k,b) = 0._R8P
                        q(var_Jz,i,j,k,b) = 0._R8P
                     endif
                  enddo
               enddo
            enddo
         enddo
         ! the plasma current the last deposit into this state put on the support (none without overlap): a stage time
         ! means a stage state, else the committed q
         call self%coil%restore_plasma(q=q, slot=merge(COIL_SLOT_STAGE, COIL_SLOT_COMMITTED, present(gamma)), &
                                       var_jx=var_Jx, var_jy=var_Jy, var_jz=var_Jz)

         ! Envelope C^2: clamp(s) in [0,1], g(0)=0, g(1)=1, g'(0)=g'(1)=0, g''(0)=g''(1)=0
         if (td > 0._R8P) then
            s = time_s / td
         else
            s = 1._R8P
         end if
         s = max(0._R8P, min(1._R8P, s))
         g = 10._R8P*s**3 - 15._R8P*s**4 + 6._R8P*s**5
         do n=1, self%coil%total_coils_number
            coil_id = n

            phi_rad = phase(coil_id) * PI / 180._R8P
            omega   = 2._R8P * PI * f(coil_id)

            ! Se f ~ 0 -> DC (w_ac=0). Se f != 0 -> AC (w_ac=1). Branchless.
            f_abs = abs(f(coil_id))
            w_ac  = nint( (sign(1._R8P, f_abs - f_tol) + 1._R8P) * 0.5_R8P )

            ! Theta: DC -> theta = phi ; AC -> theta = omega*(t-td) + phi
            theta = w_ac * omega * (time_s - td) + phi_rad

            ! Unica formula: DC e AC
            current_density = A(coil_id) * g * cos(theta)

            do b=1, blocks_number
               do k=1-self%ngc, nk+self%ngc
                  do j=1-self%ngc, nj+self%ngc
                     do i=1-self%ngc, ni+self%ngc
                        q(var_Jx,i,j,k,b) = q(var_Jx,i,j,k,b) + current_density * J_vec(1,i,j,k,b,n)
                        q(var_Jy,i,j,k,b) = q(var_Jy,i,j,k,b) + current_density * J_vec(2,i,j,k,b,n)
                        q(var_Jz,i,j,k,b) = q(var_Jz,i,j,k,b) + current_density * J_vec(3,i,j,k,b,n)
                     enddo
                  enddo
               enddo
            enddo
         enddo
      endif
   endassociate
   endsubroutine compute_coils_current

   subroutine apply_fWL_correction(self, q, r)
   !< Apply correction if a fWL is present: the returning combination times f**r (r = h/tau over a flow sub-step h; 1 for
   !< the t0 projection of the initial data).
   class(prism_cpu_object), intent(inout) :: self            !< The equation.
   real(R8P),               intent(inout) :: q(1:,         &
                                               1-self%ngc:,&
                                               1-self%ngc:,&
                                               1-self%ngc:,&
                                               1:)           !< Conservative variables.
   real(R8P),               intent(in)    :: r               !< Exponent of the factor (fWLayer%flow_exponent).
   integer(I4P)                           :: face            !< Counter

   associate(ngc=>self%ngc, blocks_number=>self%blocks_number, dxyz=>self%adam%field%dxyz, layer=>self%fWLayer%layer, &
            ni_fWL=>self%fWLayer%ni_fWL, emin=>self%adam%field%emin, emax=>self%adam%field%emax,              &
            profile_extent=>self%fWLayer%profile_extent, profile_cells=>self%fWLayer%profile_cells,           &
            nj_fWL=>self%fWLayer%nj_fWL, nk_fWL=>self%fWLayer%nk_fWL, n=>self%fWLayer%n, s2=>self%fWLayer%s2, &
            alfa_D=>self%fWLayer%alfa_D, alfa_B=>self%fWLayer%alfa_B, beta_D=>self%fWLayer%beta_D,            &
            beta_B=>self%fWLayer%beta_B)
   if (allocated(self%fWLayer%C)) then
      do face=1, 6
         if (layer(face)) call apply_fWL_correction_fun(blocks_number = blocks_number,        &
                                                        ngc           = ngc,                  &
                                                        ni            = self%ni,             &
                                                        nj            = self%nj,             &
                                                        nk            = self%nk,             &
                                                        face          = face,                 &
                                                        profile_extent= profile_extent(face), &
                                                        profile_cells = profile_cells(face),  &
                                                        ni_fWL        = ni_fWL(:,:,face),    &
                                                        nj_fWL        = nj_fWL(:,:,face),    &
                                                        nk_fWL        = nk_fWL(:,:,face),    &
                                                        n             = n(face),             &
                                                        s2            = s2(face),            &
                                                        alfa_D        = alfa_D(face),        &
                                                        beta_D        = beta_D(face),        &
                                                        alfa_B        = alfa_B(face),        &
                                                        beta_B        = beta_B(face),        &
                                                        domain_emin   = self%adam%grid%domain_emin, &
                                                        domain_emax   = self%adam%grid%domain_emax, &
                                                        emin          = emin,                &
                                                        emax          = emax,                &
                                                        dxyz          = dxyz,                &
                                                        db_coupling   = self%fWLayer%db_coupling, &
                                                        bd_coupling   = self%fWLayer%bd_coupling, &
                                                        r             = r,                   &
                                                        q             = q)
      enddo
   endif
   endassociate
   endsubroutine apply_fWL_correction

   subroutine apply_fwl_flows(self)
   !< The post-step flows composed with the field step by SELAH (lie, the field first: one flow of the whole dt): the
   !< fWLayer relaxation, the returning combination times f**(h/tau) over the flow sub-step h (#134 D9).
   class(prism_cpu_object), intent(inout) :: self !< The equation.
   real(R8P)                              :: h    !< Step of a flow.
   integer(I4P)                           :: m    !< Substep.

   if (.not. self%fWLayer%is_active()) return
   call self%fWLayer%check_tau(dt=self%time%dt)
   do m=1, self%flows%substeps()
      if (self%flows%substep_operator(m) /= OPERATOR_FLOW) cycle
      h = self%flows%substep_fraction(m) * self%time%dt
      call self%apply_fWL_correction(q=self%q, r=self%fWLayer%flow_exponent(h))
   enddo
   endsubroutine apply_fwl_flows

   subroutine set_boundary_conditions(self, q, s)
   !< Set boundary conditions of equation.
   implicit none
   class(prism_cpu_object), intent(inout) :: self                         !< The equation.
   real(R8P),               intent(inout) :: q(1:,         &
                                               1-self%ngc:,&
                                               1-self%ngc:,&
                                               1-self%ngc:,1:)            !< Conservative variables.
   integer(I4P),  optional, intent(in)    :: s                            !< Stage counter.
   integer(I4P)                           :: b, c, i, j, k, v             !< Counter.
   integer(I4P)                           :: idelta,jdelta,kdelta         !< IJK delta step for extrapolation.
   integer(I4P)                           :: bc_type                      !< Boundary condition type.
   integer(I4P)                           :: crown                        !< Crown counter.
   integer(I4P)                           :: fec                          !< Boundary fec (1 to 26).
   integer(I4P)                           :: fec_1_6                      !< Boundary fec (1 to 6).
   integer(I4P)                           :: iref, jref, kref            !< Interior reference indexes for face BCs.
   integer(I4P)                           :: alfa_D, beta_D, gamma_D      !< Indici alfa beta gamma come in Barbas.
   integer(I4P)                           :: alfa_B, beta_B, gamma_B      !< Indici alfa beta gamma come in Barbas.
   integer(I4P) :: ivar_phi_D, ivar_phi_B !< Allocated electric/magnetic cleaning scalar slots.
   real(R8P)                              :: s1                           !< Coefficiente pari a +-1.
   real(R8P)                              :: sm_admittance
   real(R8P)                              :: ngc_r, crown_r               !< Numero di gc totale, reale
   real(R8P)                              :: ref(1:self%nv)               !< Vettore di stato di riferimento per assegnazione gc.

   ivar_phi_D = 0_I4P
   ivar_phi_B = 0_I4P
   if (self%physics%nv_cl == 2_I4P .and. self%numerics%constrained_transport_D .and. &
       self%numerics%constrained_transport_B) then
      ivar_phi_D = self%physics%nv_c - 1_I4P
      ivar_phi_B = self%physics%nv_c
   elseif (self%physics%nv_cl == 1_I4P) then
      if (self%numerics%constrained_transport_D) ivar_phi_D = self%physics%nv_c
      if (self%numerics%constrained_transport_B) ivar_phi_B = self%physics%nv_c
   endif

   sm_admittance = C0*EPS0
   if (is_adim_model(self%physics%physical_model)) sm_admittance = 1._R8P
   associate(local_map_bc_crown=>self%adam%maps%local_map_bc_crown,                                                              &
             nv=>self%nv, ngc=>self%ngc, q_bc_vars=>self%bc%q, dx=>self%adam%field%dxyz(1,:), dy=>self%adam%field%dxyz(2,:),     &
             dz=>self%adam%field%dxyz(3,:), ni=>self%ni, nj=>self%nj, nk=>self%nk, dt=>self%time%dt, chi=>self%physics%chi,      &
             nv_c=>self%physics%nv_c, nv_cl=>self%physics%nv_cl, constrained_transport_B=>self%numerics%constrained_transport_B, &
             constrained_transport_D=>self%numerics%constrained_transport_D)

   if (allocated(self%adam%maps%local_map_bc_crown)) then
      do crown=1, ngc
         do c=1, size(local_map_bc_crown, dim=1)
            b = local_map_bc_crown(c, 1 ,crown)
            if (b>0) then
               i       = local_map_bc_crown(c, 2 ,crown)
               j       = local_map_bc_crown(c, 3 ,crown)
               k       = local_map_bc_crown(c, 4 ,crown)
               idelta  = local_map_bc_crown(c, 5 ,crown)
               jdelta  = local_map_bc_crown(c, 6 ,crown)
               kdelta  = local_map_bc_crown(c, 7 ,crown)
               bc_type = local_map_bc_crown(c, 8 ,crown)
               fec     = local_map_bc_crown(c, 9 ,crown) !da qua la faccia e quindi la normale
               if (fec > 6_I4P) cycle
               fec_1_6 = fec_1_6_array(fec)
               if (bc_type == BC_EXTRAPOLATION) then
                  do v=1, nv!(nv_c-nv_cl)
                     q(v,i,j,k,b) = q(v,i-idelta,j-jdelta,k-kdelta,b) !ni,j,k coordinate della cella da cui prendo i valori
                  enddo
               elseif (bc_type == BC_NEUMANN) then
                  call compute_face_mirror_indexes(face=fec_1_6, ni=ni, nj=nj, nk=nk, i_gc=i, j_gc=j, k_gc=k, &
                                                   idelta=idelta, jdelta=jdelta, kdelta=kdelta,               &
                                                   i_d=iref, j_d=jref, k_d=kref)
                  do v=1, nv!(nv_c-nv_cl)
                     q(v,i,j,k,b) = q(v,iref,jref,kref,b)
                  enddo
               elseif (bc_type == BC_SILVER_MULLER) then
                  ! With outward normal n, the Silver-Muller conditions are
                  ! B_t = (n x E_d) / c, B_n = B_n,d, E_t = c (B_d x n), E_n = E_n,d.
                  call compute_face_mirror_indexes(face=fec_1_6, ni=ni, nj=nj, nk=nk, i_gc=i, j_gc=j, k_gc=k, &
                                                   idelta=idelta, jdelta=jdelta, kdelta=kdelta,               &
                                                   i_d=iref, j_d=jref, k_d=kref)
                  ref = q(:,iref,jref,kref,b)
                  select case(fec_1_6)
                  case(1)
                     s1 = -1.0_R8P
                     alfa_D = 2_I4P
                     beta_D = 3_I4P
                     gamma_D = 1_I4P
                     alfa_B = 5_I4P
                     beta_B = 6_I4P
                     gamma_B = 4_I4P
                  case(2)
                     s1 = 1.0_R8P
                     alfa_D = 2_I4P
                     beta_D = 3_I4P
                     gamma_D = 1_I4P
                     alfa_B = 5_I4P
                     beta_B = 6_I4P
                     gamma_B = 4_I4P
                  case(3)
                     s1 = -1.0_R8P
                     alfa_D = 3_I4P
                     beta_D = 1_I4P
                     gamma_D = 2_I4P
                     alfa_B = 6_I4P
                     beta_B = 4_I4P
                     gamma_B = 5_I4P
                  case(4)
                     s1 = 1.0_R8P
                     alfa_D = 3_I4P
                     beta_D = 1_I4P
                     gamma_D = 2_I4P
                     alfa_B = 6_I4P
                     beta_B = 4_I4P
                     gamma_B = 5_I4P
                  case(5)
                     s1 = -1.0_R8P
                     alfa_D = 1_I4P
                     beta_D = 2_I4P
                     gamma_D = 3_I4P
                     alfa_B = 4_I4P
                     beta_B = 5_I4P
                     gamma_B = 6_I4P
                  case(6)
                     s1 = 1.0_R8P
                     alfa_D = 1_I4P
                     beta_D = 2_I4P
                     gamma_D = 3_I4P
                     alfa_B = 4_I4P
                     beta_B = 5_I4P
                     gamma_B = 6_I4P
                  endselect
                  q(alfa_D, i,j,k,b) =  s1*sm_admittance*ref(beta_B)
                  q(beta_D, i,j,k,b) = -s1*sm_admittance*ref(alfa_B)
                  q(gamma_D,i,j,k,b) = ref(gamma_D)
                  q(alfa_B, i,j,k,b) = -s1*ref(beta_D)/sm_admittance
                  q(beta_B, i,j,k,b) =  s1*ref(alfa_D)/sm_admittance
                  q(gamma_B,i,j,k,b) = ref(gamma_B)

                  do v=(nv_c-nv_cl+1), nv
                     q(v,i,j,k,b) = q(v,iref,jref,kref,b)
                  enddo
               elseif (bc_type == BC_PEC) then
                  call compute_face_mirror_indexes(face=fec_1_6, ni=ni, nj=nj, nk=nk, i_gc=i, j_gc=j, k_gc=k, &
                                                   idelta=idelta, jdelta=jdelta, kdelta=kdelta,               &
                                                   i_d=iref, j_d=jref, k_d=kref)
                  ref = q(:,iref,jref,kref,b)
                  q(:,i,j,k,b) = ref
                  select case(fec_1_6)
                  case(1, 2)
                     q(VAR_DX,i,j,k,b) =  ref(VAR_DX)
                     q(VAR_DY,i,j,k,b) = -ref(VAR_DY)
                     q(VAR_DZ,i,j,k,b) = -ref(VAR_DZ)
                     q(VAR_BX,i,j,k,b) = -ref(VAR_BX)
                     q(VAR_BY,i,j,k,b) =  ref(VAR_BY)
                     q(VAR_BZ,i,j,k,b) =  ref(VAR_BZ)
                  case(3, 4)
                     q(VAR_DX,i,j,k,b) = -ref(VAR_DX)
                     q(VAR_DY,i,j,k,b) =  ref(VAR_DY)
                     q(VAR_DZ,i,j,k,b) = -ref(VAR_DZ)
                     q(VAR_BX,i,j,k,b) =  ref(VAR_BX)
                     q(VAR_BY,i,j,k,b) = -ref(VAR_BY)
                     q(VAR_BZ,i,j,k,b) =  ref(VAR_BZ)
                  case(5, 6)
                     q(VAR_DX,i,j,k,b) = -ref(VAR_DX)
                     q(VAR_DY,i,j,k,b) = -ref(VAR_DY)
                     q(VAR_DZ,i,j,k,b) =  ref(VAR_DZ)
                     q(VAR_BX,i,j,k,b) =  ref(VAR_BX)
                     q(VAR_BY,i,j,k,b) =  ref(VAR_BY)
                     q(VAR_BZ,i,j,k,b) = -ref(VAR_BZ)
                  endselect
                  if (ivar_phi_D > 0_I4P) q(ivar_phi_D,i,j,k,b) = -ref(ivar_phi_D)
                  if (ivar_phi_B > 0_I4P) q(ivar_phi_B,i,j,k,b) = ref(ivar_phi_B)
               elseif (bc_type == BC_DIRICHLET) then
                     do v=1, nv
                        q(v,i,j,k,b) = 0._R8P
                     enddo
               endif
               ! periodic faces (library BC_PERIODIC) are not boundary rows: the ghost exchange fills them
               ! Physical PIC ghosts carry no deposited charge or current.
               if (is_pic_model(self%physics%physical_model)) then
                  q(self%physics%var_Jx:self%physics%var_Jz,i,j,k,b) = 0._R8P
                  q(nv,i,j,k,b) = 0._R8P
               endif
            endif
         enddo
      enddo
   endif

   call enforce_silver_muller_normal_bc_cpu(self=self, q=q)

   if (self%bc%bc_type(1) == BC_radiative .or. self%bc%bc_type(2) == BC_radiative &
       .or. self%bc%bc_type(3) == BC_radiative .or. self%bc%bc_type(4) == BC_radiative &
       .or. self%bc%bc_type(5) == BC_radiative .or. self%bc%bc_type(6) == BC_radiative) then
                                                                                             !Al momento scritta per funzionare solo
                                                                                             !con un secondo ordine
      call mpih%error_stop(msg='radiative BC not already implemented')
   endif
   endassociate
   endsubroutine set_boundary_conditions

   subroutine compute_face_mirror_indexes(face, ni, nj, nk, i_gc, j_gc, k_gc, idelta, jdelta, kdelta, i_d, j_d, k_d)
   !< Return the donor indexes mirrored across the selected boundary face.
   integer(I4P), intent(in)  :: face                     !< Face index in 1:6 numbering.
   integer(I4P), intent(in)  :: ni, nj, nk               !< Grid dimensions.
   integer(I4P), intent(in)  :: i_gc, j_gc, k_gc         !< Ghost-cell indexes.
   integer(I4P), intent(in)  :: idelta, jdelta, kdelta   !< One-step inward deltas.
   integer(I4P), intent(out) :: i_d, j_d, k_d            !< Mirrored donor indexes.

   i_d = i_gc - idelta
   j_d = j_gc - jdelta
   k_d = k_gc - kdelta

   select case(face)
   case(1)
      i_d = 1_I4P - i_gc
   case(2)
      i_d = 2_I4P * ni + 1_I4P - i_gc
   case(3)
      j_d = 1_I4P - j_gc
   case(4)
      j_d = 2_I4P * nj + 1_I4P - j_gc
   case(5)
      k_d = 1_I4P - k_gc
   case(6)
      k_d = 2_I4P * nk + 1_I4P - k_gc
   case default
      call mpih%error_stop(msg='compute_face_mirror_indexes: invalid face index '//trim(str(face)))
   endselect
   endsubroutine compute_face_mirror_indexes

   subroutine enforce_silver_muller_normal_bc_cpu(self, q)
   class(prism_cpu_object), intent(in)    :: self
   real(R8P),               intent(inout) :: q(1:,         &
                                               1-self%ngc:,&
                                               1-self%ngc:,&
                                               1-self%ngc:,1:)
   integer(I4P), parameter                :: sm_face_sweeps = 2_I4P
   integer(I4P)                           :: b, c, face, face_stage, hs, sweep, var_rho
   integer(I4P)                           :: i, j, k
   logical                                :: has_rho

   if (.not. allocated(self%adam%maps%local_map_bc_crown)) return
   if (.not. any(self%bc%bc_type == BC_SILVER_MULLER)) return

   hs = self%fdv_half_stencils(1)
   if (hs <= 0) return
   if (self%ngc < hs) call mpih%error_stop(msg='Silver_Muller requires ngc >= fdv_half_stencils(1)')

   has_rho = is_pic_model(self%physics%physical_model)
   if (has_rho) then
      var_rho = self%nv
   else
      var_rho = 0_I4P
   endif

   do sweep=1, sm_face_sweeps
      do face_stage=1, 6
         do c=1, size(self%adam%maps%local_map_bc_crown, dim=1)
            b = self%adam%maps%local_map_bc_crown(c, 1, 1)
            if (b <= 0) cycle
            if (self%adam%maps%local_map_bc_crown(c, 8, 1) /= BC_SILVER_MULLER) cycle
            if (self%adam%maps%local_map_bc_crown(c, 9, 1) > 6_I4P) cycle

            i = self%adam%maps%local_map_bc_crown(c, 2, 1)
            j = self%adam%maps%local_map_bc_crown(c, 3, 1)
            k = self%adam%maps%local_map_bc_crown(c, 4, 1)
            face = fec_1_6_array(self%adam%maps%local_map_bc_crown(c, 9, 1))
            if (face /= face_stage) cycle
            if (.not. is_face_line_seed_cpu(face=face, i=i, j=j, k=k, ni=self%ni, nj=self%nj, nk=self%nk)) cycle

            call solve_silver_muller_normal_line_cpu(q=q, ngc=self%ngc, ni=self%ni, nj=self%nj, nk=self%nk,      &
                                                     b=b, face=face, i_seed=i, j_seed=j, k_seed=k, hs=hs,         &
                                                     dxyz=self%adam%field%dxyz(:,b), has_rho=has_rho, var_rho=var_rho)
         enddo
      enddo
      do face_stage=6, 1, -1
         do c=1, size(self%adam%maps%local_map_bc_crown, dim=1)
            b = self%adam%maps%local_map_bc_crown(c, 1, 1)
            if (b <= 0) cycle
            if (self%adam%maps%local_map_bc_crown(c, 8, 1) /= BC_SILVER_MULLER) cycle
            if (self%adam%maps%local_map_bc_crown(c, 9, 1) > 6_I4P) cycle

            i = self%adam%maps%local_map_bc_crown(c, 2, 1)
            j = self%adam%maps%local_map_bc_crown(c, 3, 1)
            k = self%adam%maps%local_map_bc_crown(c, 4, 1)
            face = fec_1_6_array(self%adam%maps%local_map_bc_crown(c, 9, 1))
            if (face /= face_stage) cycle
            if (.not. is_face_line_seed_cpu(face=face, i=i, j=j, k=k, ni=self%ni, nj=self%nj, nk=self%nk)) cycle

            call solve_silver_muller_normal_line_cpu(q=q, ngc=self%ngc, ni=self%ni, nj=self%nj, nk=self%nk,      &
                                                     b=b, face=face, i_seed=i, j_seed=j, k_seed=k, hs=hs,         &
                                                     dxyz=self%adam%field%dxyz(:,b), has_rho=has_rho, var_rho=var_rho)
         enddo
      enddo
   enddo
   endsubroutine enforce_silver_muller_normal_bc_cpu

   logical pure function is_face_line_seed_cpu(face, i, j, k, ni, nj, nk) result(is_seed)
   integer(I4P), intent(in) :: face, i, j, k, ni, nj, nk

   is_seed = .false.
   select case(face)
   case(1)
      is_seed = i == 0_I4P      .and. j >= 1_I4P .and. j <= nj .and. k >= 1_I4P .and. k <= nk
   case(2)
      is_seed = i == ni + 1_I4P .and. j >= 1_I4P .and. j <= nj .and. k >= 1_I4P .and. k <= nk
   case(3)
      is_seed = j == 0_I4P      .and. i >= 1_I4P .and. i <= ni .and. k >= 1_I4P .and. k <= nk
   case(4)
      is_seed = j == nj + 1_I4P .and. i >= 1_I4P .and. i <= ni .and. k >= 1_I4P .and. k <= nk
   case(5)
      is_seed = k == 0_I4P      .and. i >= 1_I4P .and. i <= ni .and. j >= 1_I4P .and. j <= nj
   case(6)
      is_seed = k == nk + 1_I4P .and. i >= 1_I4P .and. i <= ni .and. j >= 1_I4P .and. j <= nj
   endselect
   endfunction is_face_line_seed_cpu

   subroutine solve_silver_muller_normal_line_cpu(q, ngc, ni, nj, nk, b, face, i_seed, j_seed, k_seed, hs, dxyz, has_rho, var_rho)
   integer(I4P), intent(in)    :: ngc, ni, nj, nk, b, face, i_seed, j_seed, k_seed, hs, var_rho
   real(R8P),    intent(inout) :: q(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(in)    :: dxyz(3)
   logical,      intent(in)    :: has_rho
   integer(I4P)                :: dir_t1, dir_t2
   integer(I4P)                :: var_d_t1, var_d_t2, var_d_n
   integer(I4P)                :: var_b_t1, var_b_t2, var_b_n

   call silver_muller_face_metadata_cpu(face=face, dir_t1=dir_t1, dir_t2=dir_t2,                              &
                                        var_d_t1=var_d_t1, var_d_t2=var_d_t2, var_d_n=var_d_n,               &
                                        var_b_t1=var_b_t1, var_b_t2=var_b_t2, var_b_n=var_b_n)

   call solve_silver_muller_normal_field_cpu(q=q, ngc=ngc, ni=ni, nj=nj, nk=nk, b=b, face=face,            &
                                             i_seed=i_seed, j_seed=j_seed, k_seed=k_seed, hs=hs,            &
                                             dxyz=dxyz, dir_t1=dir_t1, dir_t2=dir_t2,                        &
                                             var_t1=var_d_t1, var_t2=var_d_t2, var_n=var_d_n,               &
                                             use_target_var=has_rho, target_var=var_rho)

   call solve_silver_muller_normal_field_cpu(q=q, ngc=ngc, ni=ni, nj=nj, nk=nk, b=b, face=face,            &
                                             i_seed=i_seed, j_seed=j_seed, k_seed=k_seed, hs=hs,            &
                                             dxyz=dxyz, dir_t1=dir_t1, dir_t2=dir_t2,                        &
                                             var_t1=var_b_t1, var_t2=var_b_t2, var_n=var_b_n,               &
                                             use_target_var=.false., target_var=0_I4P)
   endsubroutine solve_silver_muller_normal_line_cpu

   subroutine silver_muller_face_metadata_cpu(face, dir_t1, dir_t2, var_d_t1, var_d_t2, var_d_n, var_b_t1, var_b_t2, var_b_n)
   integer(I4P), intent(in)  :: face
   integer(I4P), intent(out) :: dir_t1, dir_t2
   integer(I4P), intent(out) :: var_d_t1, var_d_t2, var_d_n
   integer(I4P), intent(out) :: var_b_t1, var_b_t2, var_b_n

   select case(face)
   case(1, 2)
      dir_t1 = 2_I4P ; dir_t2 = 3_I4P
      var_d_t1 = VAR_DY ; var_d_t2 = VAR_DZ ; var_d_n = VAR_DX
      var_b_t1 = VAR_BY ; var_b_t2 = VAR_BZ ; var_b_n = VAR_BX
   case(3, 4)
      dir_t1 = 3_I4P ; dir_t2 = 1_I4P
      var_d_t1 = VAR_DZ ; var_d_t2 = VAR_DX ; var_d_n = VAR_DY
      var_b_t1 = VAR_BZ ; var_b_t2 = VAR_BX ; var_b_n = VAR_BY
   case(5, 6)
      dir_t1 = 1_I4P ; dir_t2 = 2_I4P
      var_d_t1 = VAR_DX ; var_d_t2 = VAR_DY ; var_d_n = VAR_DZ
      var_b_t1 = VAR_BX ; var_b_t2 = VAR_BY ; var_b_n = VAR_BZ
   case default
      call mpih%error_stop(msg='silver_muller_face_metadata_cpu: invalid face index '//trim(str(face)))
   endselect
   endsubroutine silver_muller_face_metadata_cpu

   subroutine solve_silver_muller_normal_field_cpu(q, ngc, ni, nj, nk, b, face, i_seed, j_seed, k_seed, hs, dxyz, &
                                                   dir_t1, dir_t2, var_t1, var_t2, var_n, use_target_var, target_var)
   integer(I4P), intent(in)    :: ngc, ni, nj, nk, b, face, i_seed, j_seed, k_seed, hs
   integer(I4P), intent(in)    :: dir_t1, dir_t2, var_t1, var_t2, var_n, target_var
   real(R8P),    intent(inout) :: q(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(in)    :: dxyz(3)
   logical,      intent(in)    :: use_target_var
   real(R8P)                   :: unknown(GIDEON_S_MAX)
   real(R8P)                   :: rhs, coeff, target
   integer(I4P)                :: eq, u, u_new, m, dir_n
   integer(I4P)                :: ic, jc, kc

   if (hs > GIDEON_S_MAX) call mpih%error_stop(msg='Silver_Muller hs exceeds GIDEON_S_MAX')

   unknown = 0._R8P
   dir_n = face_normal_direction_cpu(face)

   do eq=hs, 1, -1
      call interior_cell_from_face_cpu(face=face, eq=eq, ni=ni, nj=nj, nk=nk,                                 &
                                       i_seed=i_seed, j_seed=j_seed, k_seed=k_seed, ic=ic, jc=jc, kc=kc)

      if (use_target_var) then
         target = q(target_var, ic, jc, kc, b)
      else
         target = 0._R8P
      endif

      rhs = target
      rhs = rhs - tangential_divergence_at_cell_cpu(q=q, ngc=ngc, b=b, i=ic, j=jc, k=kc, hs=hs, dxyz=dxyz, &
                                                    dir_t1=dir_t1, dir_t2=dir_t2, var_t1=var_t1, var_t2=var_t2)
      rhs = rhs - normal_known_contribution_cpu(q=q, ngc=ngc, ni=ni, nj=nj, nk=nk, b=b, face=face,          &
                                                i=ic, j=jc, k=kc, hs=hs, dxyz=dxyz, var_n=var_n)

      u_new = hs - eq + 1_I4P
      do u=1, u_new-1
         m = eq + u - 1_I4P
         coeff = silver_muller_unknown_coefficient_cpu(face=face, m=m, hs=hs, ds=dxyz(dir_n))
         rhs = rhs - coeff * unknown(u)
      enddo

      coeff = silver_muller_unknown_coefficient_cpu(face=face, m=hs, hs=hs, ds=dxyz(dir_n))
      unknown(u_new) = rhs / coeff
   enddo

   do u=1, hs
      call ghost_cell_from_face_cpu(face=face, ghost_layer=u, ni=ni, nj=nj, nk=nk,                             &
                                    i_seed=i_seed, j_seed=j_seed, k_seed=k_seed, ic=ic, jc=jc, kc=kc)
      q(var_n, ic, jc, kc, b) = unknown(u)
   enddo
   endsubroutine solve_silver_muller_normal_field_cpu

   integer(I4P) pure function face_normal_direction_cpu(face) result(dir_n)
   integer(I4P), intent(in) :: face

   select case(face)
   case(1, 2)
      dir_n = 1_I4P
   case(3, 4)
      dir_n = 2_I4P
   case(5, 6)
      dir_n = 3_I4P
   case default
      dir_n = 0_I4P
   endselect
   endfunction face_normal_direction_cpu

   real(R8P) pure function silver_muller_unknown_coefficient_cpu(face, m, hs, ds) result(coeff)
   integer(I4P), intent(in) :: face, m, hs
   real(R8P),    intent(in) :: ds

   coeff = FD_D1(m, hs) / ds
   if (face == 1_I4P .or. face == 3_I4P .or. face == 5_I4P) coeff = -coeff
   endfunction silver_muller_unknown_coefficient_cpu

   subroutine interior_cell_from_face_cpu(face, eq, ni, nj, nk, i_seed, j_seed, k_seed, ic, jc, kc)
   integer(I4P), intent(in)  :: face, eq, ni, nj, nk, i_seed, j_seed, k_seed
   integer(I4P), intent(out) :: ic, jc, kc

   select case(face)
   case(1)
      ic = eq
      jc = j_seed
      kc = k_seed
   case(2)
      ic = ni - eq + 1_I4P
      jc = j_seed
      kc = k_seed
   case(3)
      ic = i_seed
      jc = eq
      kc = k_seed
   case(4)
      ic = i_seed
      jc = nj - eq + 1_I4P
      kc = k_seed
   case(5)
      ic = i_seed
      jc = j_seed
      kc = eq
   case(6)
      ic = i_seed
      jc = j_seed
      kc = nk - eq + 1_I4P
   case default
      ic = 0_I4P
      jc = 0_I4P
      kc = 0_I4P
   endselect
   endsubroutine interior_cell_from_face_cpu

   subroutine ghost_cell_from_face_cpu(face, ghost_layer, ni, nj, nk, i_seed, j_seed, k_seed, ic, jc, kc)
   integer(I4P), intent(in)  :: face, ghost_layer, ni, nj, nk, i_seed, j_seed, k_seed
   integer(I4P), intent(out) :: ic, jc, kc

   select case(face)
   case(1)
      ic = 1_I4P - ghost_layer
      jc = j_seed
      kc = k_seed
   case(2)
      ic = ni + ghost_layer
      jc = j_seed
      kc = k_seed
   case(3)
      ic = i_seed
      jc = 1_I4P - ghost_layer
      kc = k_seed
   case(4)
      ic = i_seed
      jc = nj + ghost_layer
      kc = k_seed
   case(5)
      ic = i_seed
      jc = j_seed
      kc = 1_I4P - ghost_layer
   case(6)
      ic = i_seed
      jc = j_seed
      kc = nk + ghost_layer
   case default
      ic = 0_I4P
      jc = 0_I4P
      kc = 0_I4P
   endselect
   endsubroutine ghost_cell_from_face_cpu

   real(R8P) pure function tangential_divergence_at_cell_cpu(q, ngc, b, i, j, k, hs, dxyz, dir_t1, dir_t2, var_t1, var_t2) &
                                                             result(div_t)
   integer(I4P), intent(in) :: ngc, b, i, j, k, hs, dir_t1, dir_t2, var_t1, var_t2
   real(R8P),    intent(in) :: q(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(in) :: dxyz(3)
   integer(I4P)             :: m

   div_t = 0._R8P
   do m=1, hs
      div_t = div_t + FD_D1(m, hs) * (component_along_direction_cpu(q, ngc, b, var_t1, dir_t1, i, j, k,  m) - &
                                       component_along_direction_cpu(q, ngc, b, var_t1, dir_t1, i, j, k, -m)) / dxyz(dir_t1)
      div_t = div_t + FD_D1(m, hs) * (component_along_direction_cpu(q, ngc, b, var_t2, dir_t2, i, j, k,  m) - &
                                       component_along_direction_cpu(q, ngc, b, var_t2, dir_t2, i, j, k, -m)) / dxyz(dir_t2)
   enddo
   endfunction tangential_divergence_at_cell_cpu

   real(R8P) pure function normal_known_contribution_cpu(q, ngc, ni, nj, nk, b, face, i, j, k, hs, dxyz, var_n) result(div_n_known)
   integer(I4P), intent(in) :: ngc, ni, nj, nk, b, face, i, j, k, hs, var_n
   real(R8P),    intent(in) :: q(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(in) :: dxyz(3)
   integer(I4P)             :: dir_n, m, depth

   dir_n = face_normal_direction_cpu(face)
   depth = normal_depth_from_cell_cpu(face=face, i=i, j=j, k=k, ni=ni, nj=nj, nk=nk)
   div_n_known = 0._R8P

   select case(face)
   case(1, 3, 5)
      do m=1, hs
         div_n_known = div_n_known + FD_D1(m, hs) * component_along_direction_cpu(q, ngc, b, var_n, dir_n, i, j, k,  m) &
                                     / dxyz(dir_n)
      enddo
      do m=1, depth-1
         div_n_known = div_n_known - FD_D1(m, hs) * component_along_direction_cpu(q, ngc, b, var_n, dir_n, i, j, k, -m) &
                                     / dxyz(dir_n)
      enddo
   case(2, 4, 6)
      do m=1, depth-1
         div_n_known = div_n_known + FD_D1(m, hs) * component_along_direction_cpu(q, ngc, b, var_n, dir_n, i, j, k,  m) &
                                     / dxyz(dir_n)
      enddo
      do m=1, hs
         div_n_known = div_n_known - FD_D1(m, hs) * component_along_direction_cpu(q, ngc, b, var_n, dir_n, i, j, k, -m) &
                                     / dxyz(dir_n)
      enddo
   endselect
   endfunction normal_known_contribution_cpu

   integer(I4P) pure function normal_depth_from_cell_cpu(face, i, j, k, ni, nj, nk) result(depth)
   integer(I4P), intent(in) :: face, i, j, k, ni, nj, nk

   select case(face)
   case(1)
      depth = i
   case(2)
      depth = ni - i + 1_I4P
   case(3)
      depth = j
   case(4)
      depth = nj - j + 1_I4P
   case(5)
      depth = k
   case(6)
      depth = nk - k + 1_I4P
   case default
      depth = 0_I4P
   endselect
   endfunction normal_depth_from_cell_cpu

   real(R8P) pure function component_along_direction_cpu(q, ngc, b, var, dir, i, j, k, offset) result(value_)
   integer(I4P), intent(in) :: ngc, b, var, dir, i, j, k, offset
   real(R8P),    intent(in) :: q(1:,1-ngc:,1-ngc:,1-ngc:,1:)

   select case(dir)
   case(1)
      value_ = q(var, i + offset, j, k, b)
   case(2)
      value_ = q(var, i, j + offset, k, b)
   case(3)
      value_ = q(var, i, j, k + offset, b)
   case default
      value_ = 0._R8P
   endselect
   endfunction component_along_direction_cpu

   subroutine set_initial_conditions(self, is_restart) !DA CORREGGERE CON NV_PIC QUANDO SERVE PER BC CARICA SE MODELLO PIC ATTIVO
   !< Set initial conditions and coils on field.
   class(prism_cpu_object), intent(inout) :: self       !< The equation.
   logical,                 intent(in)    :: is_restart !< Branching sentinel for restart/non restart path.
   real(R8P)                              :: max_div_D
   real(R8P)                              :: max_div_B
   real(R8P)                              :: max_div_J
   logical                                :: t0_solved !< A t0 elliptic solve corrected the field.
   logical                                :: static_t0 !< The t0 D is the static equilibrium of the CFS layers.

   if (.not.is_restart) call self%ic%set_initial_conditions(physics=self%physics, field=self%adam%field, &
                                                            grid=self%adam%grid, q=self%q)
   if (.not.is_restart) call self%initialize_pic_time_zero()
   if (.not.is_restart .and. is_pic_model(self%physics%physical_model)) then
      if (trim(self%pic%current_weighting_model) == CONSERVING_CURRENT_WEIGHTING_MODEL) then
         if (self%pic%matched_current()) call deposit_pic_modified_charge(self=self, q=self%q)
         call initialize_pic_conserving_current_time_zero(self=self)
      endif
   endif

   call self%initialize_coils
   call self%build_external_coils ! the split DC coils leave J_vec before the first stamp (at a restart too)
   if (self%coil%external_coils_number > 0_I4P) call fill_external_ghosts
   if (.not.is_restart) then
      call self%compute_coils_current_time_zero()

      ! PIC: each t0 elliptic solve can be switched off ([PIC] *_field_elliptic_initialization), the field then stays
      ! the IC one
      t0_solved = .false.
      static_t0 = self%static_t0_applies()
      if (is_pic_model(self%physics%physical_model)) then
         if (static_t0) then
            call start_layers_static(self=self)
            t0_solved = .true.
         elseif (self%pic%electric_field_elliptic_initialization) then
            call self%impose_pic_fields_time_zero(ivar=VAR_DX)
            t0_solved = .true.
         endif
      endif
      ! (the static start of the layers has set the magnetic field of the current too)
      if (.not.static_t0 .and. &
          (.not.is_pic_model(self%physics%physical_model) .or. self%pic%magnetic_field_elliptic_initialization)) then
         if (self%has_current_density()) then
            call self%impose_pic_fields_time_zero(ivar=VAR_BX)
            t0_solved = .true.
         endif
      endif
      ! the t0 solves correct the interior cells only: refresh the ghosts as a stage does (exchange and boundary
      ! conditions; no coil re-stamp, the coil current is stamped already), before the t0 gather and diagnostics read them
      if (t0_solved) then
         call self%adam%field%update_ghost_local(grid=self%adam%grid, maps=self%adam%maps, q=self%q)
         call self%adam%field%update_ghost_mpi(grid=self%adam%grid, maps=self%adam%maps, q=self%q)
         call self%set_boundary_conditions(q=self%q)
      endif

      call self%apply_fWL_correction(q=self%q, r=1._R8P) ! the t0 projection of the initial data, factor f (not a flow)
      call self%weight_pic_fields_time_zero()
   endif

   call self%compute_divergence(hs=self%fdv_half_stencils(1), ivar=1_I4P, q=self%q(VAR_DX:VAR_DZ,:,:,:,:), &
                                   divergence=self%divergence(1,:,:,:,:))
   call self%compute_divergence(hs=self%fdv_half_stencils(1), ivar=1_I4P, q=self%q(VAR_BX:VAR_BZ,:,:,:,:), &
                                   divergence=self%divergence(2,:,:,:,:))
   call compute_max_divergence_outside_absorbing_layers(self=self, hs=self%fdv_half_stencils(1), max_div_D=max_div_D, &
                                                        max_div_B=max_div_B, max_div_J=max_div_J)
   if (is_restart) then
      call mpih%print_message('Restart state ancillary initialization completed')
      if (self%physics%physical_model == EM_PHYSICAL_MODEL .or. self%physics%physical_model == ADIM_EM_PHYSICAL_MODEL) then
         call mpih%print_message('   max div(D) outside absorbing layers on restart state='//trim(str(max_div_D)))
      elseif (is_pic_model(self%physics%physical_model)) then
         call mpih%print_message('   max div(D)-rho outside absorbing layers on restart state='//trim(str(max_div_D)))
      endif
      call mpih%print_message('   max div(B) outside absorbing layers on restart state='//trim(str(max_div_B)))
   else
      call mpih%print_message('Initial conditions setting completed')
      if (self%physics%physical_model == EM_PHYSICAL_MODEL .or. self%physics%physical_model == ADIM_EM_PHYSICAL_MODEL) then
         call mpih%print_message('   max div(D) outside absorbing layers at t0='//trim(str(max_div_D)))
      elseif (is_pic_model(self%physics%physical_model)) then
         call mpih%print_message('   max div(D)-rho outside absorbing layers at t0='//trim(str(max_div_D)))
      endif
      call mpih%print_message('   max div(B) outside absorbing layers at t0='//trim(str(max_div_B)))
   endif
   contains
      subroutine fill_external_ghosts
      !< The ghost cells of the split DC coils field, as a stage fills those of B: exchange and boundary conditions (they
      !< are linear in the field, so the ghosts of the total field are those of the evolved one plus these). The output
      !< interpolates the cells to the nodes with them.
      real(R8P), allocatable :: work(:,:,:,:,:) !< State-shaped work array.

      allocate(work, mold=self%q)
      work = 0._R8P
      work(VAR_BX:VAR_BZ,:,:,:,:) = self%coil%b_external
      call self%adam%field%update_ghost_local(grid=self%adam%grid, maps=self%adam%maps, q=work)
      call self%adam%field%update_ghost_mpi(grid=self%adam%grid, maps=self%adam%maps, q=work)
      call self%set_boundary_conditions(q=work)
      self%coil%b_external = work(VAR_BX:VAR_BZ,:,:,:,:)
      endsubroutine fill_external_ghosts
   endsubroutine set_initial_conditions

   subroutine update_ghost(self, q, step, s)
   !< Update ghost cells (intra-realm only).
   !< If not specified all steps are performed, synchronous computation.
   !<
   !< Inter-realm seam ghost cells are NO LONGER filled here: the forest's
   !< Phase 2 seam fill (between begin_stage and end_stage) populates them
   !< via the `fill_seam_from_peer_forest` TBP operating on the realm's
   !< currently-active buffer (selected internally via `stage_active`).
   !< The `realm(:)` optional dummy that used to thread through this
   !< signature has been retired.
   class(prism_cpu_object), intent(inout)                   :: self            !< The equation.
   real(R8P),               intent(inout)                   :: q(1:,         &
                                                                 1-self%ngc:,&
                                                                 1-self%ngc:,&
                                                                 1-self%ngc:,&
                                                                 1:)           !< Conservative variables.
   integer(I4P),            intent(in),    optional         :: step            !< Step to be perfordmed in asyncronous comp.
   integer(I4P),            intent(in),    optional         :: s               !< Stage counter.
   logical                                                  :: do_local_update !< Flag for triggering local update.
   logical                                                  :: do_set_bc       !< Flag for triggering setting bc.
   ! perform local update if step is not specified or if first step is selected
   do_local_update = .false.
   do_set_bc       = .false.
   if (.not.present(step)) then
      do_local_update = .true.
      do_set_bc       = .true.
   else
      if (step==1) do_local_update = .true.
      if (step==3) do_set_bc       = .true.
   endif
   if (.not.self%stage_ghosts_fresh) then
      if (do_local_update) then
         call self%adam%field%update_ghost_local(grid=self%adam%grid, maps=self%adam%maps, q=q)
      endif
      call self%adam%field%update_ghost_mpi(grid=self%adam%grid, maps=self%adam%maps, q=q, step=step)
   endif
   if (do_set_bc) then
      call self%set_boundary_conditions(q=q, s=s)
   endif
   if (present(s)) then
      call self%compute_coils_current(q=q, gamma=self%ts%stage_time(s))
   else
      call self%compute_coils_current(q=q)
   endif
   endsubroutine update_ghost

   ! forest orchestrator contract methods overridings
   ! hooks of the library initialize_forest template (#80 P3)
   subroutine initialize_app_forest(self, filename, realms_number)
   !< Template hook: the PRISM backend (common data, dispatch, backend data).
   class(prism_cpu_object), intent(inout)        :: self          !< The realm.
   character(*),            intent(in)           :: filename      !< Input parameters file name.
   integer(I4P),            intent(in), optional :: realms_number !< Realm count; divides the budget.

   call self%initialize_prism(filename=filename, realms_number=realms_number)
   if (.not.self%io%restart) call mpih%print_message('impose initial conditions start')
   endsubroutine initialize_app_forest

   subroutine restart_state_forest(self)
   !< Template hook: the state from the restart files, then the coils and the t0 state on it.
   class(prism_cpu_object), intent(inout) :: self !< The realm.

   call mpih%print_message('restart simulation from "'//trim(self%io%restart_basename)//'" files')
   call self%load_restart_files(t=self%time%it, time=self%time%time)
   self%restarted_at = self%time%it
   call mpih%print_message('restart [t, time]: '//trim(str(self%time%it))//', '//trim(str(self%time%time)))
   call self%set_initial_conditions(is_restart=.true.)
   endsubroutine restart_state_forest

   subroutine set_initial_state_forest(self)
   !< Template hook: the initial conditions on the current grid (and the coils, the t0 solves).
   class(prism_cpu_object), intent(inout) :: self !< The realm.

   call self%set_initial_conditions(is_restart=.false.)
   endsubroutine set_initial_state_forest

   subroutine post_initial_state_forest(self)
   !< Template hook: the ghost update, the t0 diagnostics, the history files.
   class(prism_cpu_object), intent(inout) :: self !< The realm.
   real(R8P)                                        :: max_div_D     !< Maximum of divergence of D field.
   real(R8P)                                        :: max_div_B     !< Maximum of divergence of B
   real(R8P)                                        :: max_div_J     !< Maximum of divergence of J field.
   integer(I4P)                                     :: r             !< Auxiliary variable to identify fWL presence
   integer(I4P)                                     :: n, b, ind     !< Counters.

   if (.not.self%io%restart) call mpih%print_message('impose initial conditions finish')
   call self%update_ghost(q=self%q)
   !Il controllo sulla divergenza dei campi a t = 0 lo metterai poi a valle di questo update ghost
   call mpih%print_message('Coils initialization values')
   do n=1, self%coil%total_coils_number
      call self%compute_divergence(hs=self%fdv_half_stencils(1), ivar=1_I4P, q=self%coil%J_vec(1:3,:,:,:,:,n), &
                                   divergence=self%divergence(3,:,:,:,:))
      call mpih%print_message('Coil n='//trim(str(n,.true.)))
      call mpih%print_message('   max div(J)='//trim(str(maxval(abs(self%divergence(3,1:self%ni,1:self%nj,1:self%nk, &
                                                                         1:self%blocks_number))) &
                                                       *self%coil%coil_amplitude(n))))
   enddo

   call mpih%print_message('assigned block number: '//trim(str(self%adam%field%blocks_number,.true.)))
   do b = 1, self%adam%field%blocks_number
      call mpih%print_message('  b='//trim(str(b,.true.))//' code='//trim(str(self%adam%field%code(b))))
   enddo

   if (.not.self%io%restart .and. self%pic%problem_type == SINGLE_PARTICLE_TYPE_PROBLEM) then
      call initialize_single_particle_output(filename='single_particle_output.dat')
   endif

   associate(hs => self%fdv_half_stencil)
   call self%compute_divergence(hs=hs, ivar=1, q=self%q, divergence=self%divergence(1,:,:,:,:))
   call self%compute_divergence(hs=hs, ivar=4, q=self%q, divergence=self%divergence(2,:,:,:,:))
   call self%compute_divergence(hs=hs, ivar=self%physics%var_Jx, q=self%q, divergence=self%divergence(3,:,:,:,:))
   endassociate

   call compute_max_divergence_outside_absorbing_layers(self=self, hs=self%fdv_half_stencils(1), max_div_D=max_div_D, &
                                                        max_div_B=max_div_B, max_div_J=max_div_J)
   if (self%physics%physical_model == EM_PHYSICAL_MODEL .or. self%physics%physical_model == ADIM_EM_PHYSICAL_MODEL) then
      call mpih%print_message('   max div(D) outside absorbing layers at t0 after update_ghost='//trim(str(max_div_D)))
   elseif (is_pic_model(self%physics%physical_model)) then
      call mpih%print_message('   max div(D)-rho outside absorbing layers at t0 after update ghost='//trim(str(max_div_D)))
   endif
   call mpih%print_message('   max div(B) outside absorbing layers at t0 after update_ghost='//trim(str(max_div_B)))

   call self%save_simulation_data
   call self%compute_energy
   if (self%grms%do_save_history) call self%compute_grms
   if (self%magnetic_field_at_center_domain%do_save_history) call self%compute_magnetic_field_at_center_domain
   !call self%save_energy_error(is_to_open=.true.)
   call self%save_energy_history(is_to_open=.true.)
   call self%save_grms_history(is_to_open=.true.)
   call self%save_magnetic_field_at_center_domain_history(is_to_open=.true.)
   call self%save_probes_history(is_to_open=.true.)
   call self%save_divergence_history(is_to_open=.true., div_D=max_div_D, div_B=max_div_B, div_J=max_div_J)
   if (is_pic_model(self%physics%physical_model) .and. self%pic%charge_conservation_save > 0_I4P) &
      call self%io%save_charge_conservation_history(time=0._R8P, Q_particles=0._R8P, Q_deposited=0._R8P, &
                                                    Q_deposition_error=0._R8P, R_cont_L1=0._R8P, R_cont_L2=0._R8P, &
                                                    R_cont_Linf=0._R8P, dQ_num_net=0._R8P, dQ_num_abs=0._R8P, &
                                                    Gauss_L1=0._R8P, Gauss_L2=0._R8P, Gauss_Linf=0._R8P, &
                                                    is_to_open=.true., do_write=.false.)
   call self%io%open_file_residuals(nv=self%nv)
   if (self%plasma_freq%active) then
      ! on restart the particle terms are those of the restart file (issue #129, R7): only the cell term from the restored map
      call self%compute_plasma_frequencies(particles=.not.self%io%restart)
      call mpih%print_message(self%plasma_freq%description())
   endif
   endsubroutine post_initial_state_forest

   subroutine compute_local_dt_forest(self, dt_local)
   !< Compute this realm's local stability-limited dt (no MPI reduction).
   !<
   !< Invoked by forest%compute_global_dt during the min reduction across all realms in the forest. The reduction
   !< itself is the orchestrator's job; this method computes only the value local to `self`.
   class(prism_cpu_object), intent(in)  :: self     !< The realm.
   real(R8P),               intent(out) :: dt_local !< Local stability-limited dt.
   real(R8P)                            :: umax     !< Maximum speed of waves propagation (light speed).
   real(R8P)                            :: dxyz_min !< Minimal space step.

   dxyz_min = huge(1._R8P)
   associate(blocks_number=>self%blocks_number, dxyz=>self%adam%field%dxyz, chi=>self%physics%chi, evmax=>self%physics%evmax)
   call compute_dxyz_min(blocks_number=blocks_number, dxyz=dxyz, dxyz_min=dxyz_min)
   umax = evmax
   dt_local = self%time%CFL*dxyz_min / umax
   if (self%physics%alpha > 0._R8P) dt_local = min(dt_local, 1._R8P / self%physics%alpha)
   endassociate
   if (self%pml%enabled .and. self%pml%gamma_eff_max > 0._R8P) &
      dt_local = min(dt_local, self%pml%C_gamma / self%pml%gamma_eff_max)
   ! PIC: the plasma frequencies of the previous step (or t0) may lower the step (adam_prism_plasma_frequencies_object)
   dt_local = self%plasma_freq%dt_limit(dt_cfl=dt_local)
   endsubroutine compute_local_dt_forest

   subroutine advance_one_step_forest(self, dt)
   !< Advance this realm by one full timestep of size `dt`.
   !<
   !< Invoked by forest%evolve_one_step once per realm per timestep. Owns the integration itself, i.e. everything that turns
   !< `q` at time `t` into `q` at time `t + dt`.
   class(prism_cpu_object), intent(inout) :: self    !< The realm.
   real(R8P),               intent(in)    :: dt      !< Timestep size from the forest's global reduction.
   real(R8P)                              :: dt_step !< Local copy, possibly capped for time_max.

   self%time%it = self%time%it + 1
   dt_step = dt
   self%time%dt_source = self%plasma_freq%dt_source(dt=dt)
   self%time%omega_dt = self%plasma_freq%wmax*dt
   call self%plasma_freq%check_step(dt=dt)
   if ((self%time%it_max <= 0).and.(self%time%time+dt_step > self%time%time_max)) dt_step = self%time%time_max - self%time%time
   self%time%dt = dt_step
   call self%integrate
   self%time%time = self%time%time + dt_step
   call self%time%print_progress(nodes_number=self%adam%tree%nodes_number)
   endsubroutine advance_one_step_forest

   function stages_per_step_forest(self) result(K)
   !< Number of integrator stages this realm exposes per step.
   !<
   !< For the multi-realm path the forest drives the stage loop, so it
   !< needs to know `K` up front. ONLY `runge-kutta-ssp-*` is split into
   !< per-stage TBPs (`begin_stage_forest` / `end_stage_forest`): the
   !< staged protocol needs every stage on a register of its own (SELAH's
   !< Butcher form, `ts%is_butcher()`), which the two-register schemes
   !< (`runge-kutta-1/2/3`) and the Yoshida splitting do not have (issue
   !< #25: low-storage schemes once passed this gate silently and crashed
   !< far downstream). The forest queries this TBP only on the STAGED
   !< branch, so refusing here leaves the fused N=1/no-seam fast path —
   !< where those schemes run — untouched. Leapfrog, Blanes-Moan and CFM
   !< are refused at initialization (moved to SELAH, szaghi/SELAH#3).
   class(prism_cpu_object), intent(in) :: self !< The realm.
   integer(I4P)                        :: K    !< Number of integrator stages per step.

   K = 0
   if (self%ts%is_butcher()) then
      K = self%ts%stages()
   else
      call mpih%error_stop(msg=': RK scheme "'//trim(adjustl(self%ts%scheme))//'" is not stage-splittable: '// &
                               'the staged forest path (multi-realm, or intra-realm AMR seam faces) requires '// &
                               'an SSP scheme (runge-kutta-ssp-*); low-storage schemes run only on the fused '// &
                               'single-realm/no-seam fast path')
   endif
   endfunction stages_per_step_forest

   subroutine open_step_forest(self, dt)
   !< Per-step prologue on the multi-realm path: set dt, open the stepper's step.
   !<
   !< Mirrors the head of `integrate_rk_ssp`: `ts_begin_step` and the PML companions' `pml_begin_step`, and
   !< the per-step time bookkeeping `advance_one_step_forest` does inline (it increment, dt cap for time_max, self%time%dt update).
   !< Time advance and progress print run in `close_step_forest`, mirroring the legacy ordering.
   class(prism_cpu_object), intent(inout) :: self    !< The realm.
   real(R8P),               intent(in)    :: dt      !< Timestep size from the forest.
   real(R8P)                              :: dt_step !< Local copy, possibly capped for time_max.

   ! the staged path steps the fields and the PML only: the particles' SELAH companion could follow the stages, but the
   ! per-stage deposit and gather across the forest's realms and 2:1 faces and the migration across realms do not exist
   if (is_pic_model(self%physics%physical_model)) &
      call mpih%error_stop(msg=': PIC is not implemented in the staged forest path (multi-realm runs, or a refined '// &
                               'grid with coarse-fine faces): the particles are not deposited, gathered and migrated across realms and '// &
                               '2:1 faces there (szaghi/adam#137)')
   self%time%it = self%time%it + 1
   dt_step = dt
   if ((self%time%it_max <= 0).and.(self%time%time+dt_step > self%time%time_max)) dt_step = self%time%time_max - self%time%time
   self%time%dt = dt_step
   call ts_begin_step(self)
   ! the PML auxiliary fields advance with the field stages, as on the fused path and the FNL backend (#134 L1)
   call pml_begin_step(self)
   endsubroutine open_step_forest

   subroutine begin_stage_forest(self, k, K_total, dt, realm)
   !< Begin integrator stage `k` on the multi-realm path.
   !<
   !< Mirrors the FIRST line of `integrate_rk_ssp`'s substage body:
   !< `ts_begin_stage(self, s=k)`. SELAH builds the stage state of k from
   !< the previous stages and `self%q`, and this publishes the stage buffer to peers by setting
   !< `self%stage_active = k`. No ghost reads, no peer-realm access — peer
   !< realms may not yet have opened their stage-`k` buffer when this fires.
   class(prism_cpu_object), intent(inout)                   :: self     !< The realm.
   integer(I4P),            intent(in)                      :: k        !< Stage index (1..K_total).
   integer(I4P),            intent(in)                      :: K_total  !< Forest-wide stage count for this step.
   real(R8P),               intent(in)                      :: dt       !< Timestep size from the forest.
   type(realm_pointer),     intent(inout), optional, target :: realm(:) !< Sibling realms (contract parity).

   self%stage_active = k
   call ts_begin_stage(self, s=k)
   ! the end_of_step seams (#132 rule 1, closes #116): SELAH never writes a ghost cell, so the stage state, when it is
   ! not q itself, takes the seam ghosts of q, which hold the peer state of the step's alpha fill (#113)
   if (.not.self%ts%state_is_q(k)) call seam_ghosts_to_state(maps=self%adam%maps, cadence=CADENCE_END_OF_STEP, &
                                                            ngc=self%ngc, q=self%q, u=self%ts%stage_state())
   call pml_begin_stage(self, k=k)
   endsubroutine begin_stage_forest

   subroutine end_stage_forest(self, k, K_total, dt, realm, flux_register)
   !< Close integrator stage `k`: residuals + stage assignment in one sweep.
   class(prism_cpu_object),     intent(inout)                   :: self          !< The realm.
   integer(I4P),                intent(in)                      :: k             !< Stage index (1..K_total).
   integer(I4P),                intent(in)                      :: K_total       !< Forest-wide stage count for this step.
   real(R8P),                   intent(in)                      :: dt            !< Timestep size from the forest.
   type(realm_pointer),         intent(inout), optional, target :: realm(:)      !< Sibling realms (FNL parity only).
   class(flux_register_object), intent(inout), optional         :: flux_register !< Forest's flux register for FV reflux.

   real(R8P), pointer                                           :: u(:,:,:,:,:)  !< Stage state.

   if (present(realm)) continue
   u => self%ts%stage_state()
   if (present(flux_register)) then
      call self%compute_residuals(q=u, dq=self%dq, s=k, flux_register=flux_register)
   else
      call self%compute_residuals(q=u, dq=self%dq, s=k)
   endif
   call self%ts%set_rhs(field=self%adam%field, dq=self%dq)
   call ts_end_stage(self, s=k)
   call pml_end_stage(self, k=k)
   endsubroutine end_stage_forest

   subroutine close_step_forest(self, dt)
   !< Per-step epilogue on the multi-realm path: q assembly, BC, div-clean,
   !< residual save, coil source refresh, time advance, progress print.
   !<
   !< Mirrors the post-substage tail of `integrate_rk_ssp`:
   !< `ts%finish_step + save_residuals + compute_coils_current +
   !< external_fields add`, plus the post-loop time
   !< advance + progress print that `advance_one_step_forest` does inline.
   class(prism_cpu_object), intent(inout) :: self !< The realm.
   real(R8P),               intent(in)    :: dt   !< Timestep size from the forest.

   associate(dt_unused => dt) ! dt is the global reduction; self%time%dt is the local capped value
   end associate
   if (self%ib%solids_number>0) then
      call ts_finish_step(self, with_dq=.false.)
   else
      call ts_finish_step(self, with_dq=.true.)
      call self%save_residuals
   endif
   call pml_finish_step(self)
   call self%apply_fwl_flows
   call self%compute_coils_current(q=self%q)
   self%time%time = self%time%time + self%time%dt
   call self%time%print_progress(nodes_number=self%adam%tree%nodes_number)
   ! Clear active-stage marker so any `fill_seam_from_peer_forest`
   ! query between steps reads from self%q (committed state) rather than
   ! a stale stage state of the previous step's last stage.
   self%stage_active = 0_I4P
   endsubroutine close_step_forest

   subroutine fill_seam_from_peer_forest(self, peer, p_idx)
   !< Fill THIS realm's seam ghost cells for peer slot `p_idx` from
   !< `peer`'s interior cells. Single-TBP roundtrip: walks the receiver's
   !< sorted seam-map slice for the peer, and for each row copies
   !<     peer's INTERIOR(b_send, i_send, j_send, k_send, v)
   !<  →  self's GHOST (b_recv, i_recv, j_recv, k_recv, v)
   !< on the active conservative buffer (`q` when `stage_active == 0`, or
   !< the stepper's stage state when active). The PEER's `stage_active`
   !< controls its read source; SELF's `stage_active` controls its write
   !< target.
   !<
   !< `select type(peer)` is confined here — the only place that needs
   !< to know the peer's concrete backend type. Cross-backend mixing
   !< (CPU realm reading from FNL peer) is not supported and triggers
   !< `error_stop`.
   class(prism_cpu_object), intent(inout)         :: self
   class(realm_object),     intent(in),    target :: peer
   integer(I4P),            intent(in)            :: p_idx
   integer(I4P)                                   :: c, row_start, row_count, row
   integer(I4P)                                   :: b_send, i_send, j_send, k_send
   integer(I4P)                                   :: b_recv, i_recv, j_recv, k_recv
   logical                                        :: on_stage, peer_on_stage
   real(R8P), pointer                             :: u(:,:,:,:,:), u_peer(:,:,:,:,:)

   row_start = self%adam%maps%seam_local_peer_row_start(p_idx)
   row_count = self%adam%maps%seam_local_peer_row_count(p_idx)
   select type (peer)
   class is (prism_cpu_object)
      ! the active buffers (#132 rule 2): the stepper's stage state while a stage is open and its state is not q, else q
      on_stage = .false. ; peer_on_stage = .false.
      if (self%stage_active > 0_I4P) on_stage = .not.self%ts%state_is_q(self%stage_active)
      if (peer%stage_active > 0_I4P) peer_on_stage = .not.peer%ts%state_is_q(peer%stage_active)
      if (on_stage) u => self%ts%stage_state()
      if (peer_on_stage) u_peer => peer%ts%stage_state()
      associate(rows => self%adam%maps%seam_local_map_ghost_cell)
      do c = 1_I4P, row_count
         row = row_start + c - 1_I4P
         b_send = rows(row, 2) ; i_send = rows(row, 4) ; j_send = rows(row, 5) ; k_send = rows(row, 6)
         b_recv = rows(row, 3) ; i_recv = rows(row, 7) ; j_recv = rows(row, 8) ; k_recv = rows(row, 9)
         if (on_stage) then
            if (peer_on_stage) then
               u(:, i_recv, j_recv, k_recv, b_recv) = u_peer(:, i_send, j_send, k_send, b_send)
            else
               u(:, i_recv, j_recv, k_recv, b_recv) = peer%q(:, i_send, j_send, k_send, b_send)
            endif
         else
            if (peer_on_stage) then
               self%q(:, i_recv, j_recv, k_recv, b_recv) = u_peer(:, i_send, j_send, k_send, b_send)
            else
               self%q(:, i_recv, j_recv, k_recv, b_recv) = peer%q(:, i_send, j_send, k_send, b_send)
            endif
         endif
      enddo
      endassociate
   class default
      call mpih%error_stop(msg='prism_cpu_object%fill_seam_from_peer_forest: peer realm is not prism_cpu_object')
   end select
   endsubroutine fill_seam_from_peer_forest

   subroutine pack_seam_cells_forest(self, p_idx, buf)
   !< Pack the ghost values of the cross-rank seam send rows of peer slot `p_idx` from the active buffer (`q` when
   !< `stage_active == 0`, else the active stage state): cell copies, or the 2:1 interpolations and restrictions of a
   !< refined seam (issues #40, #52; `adam_seam_exchange%pack_seam_rows`).
   class(prism_cpu_object), intent(in)  :: self   !< The realm.
   integer(I4P),            intent(in)  :: p_idx  !< Peer slot (the realm owning the ghosts).
   real(R8P),               intent(out) :: buf(:) !< Packed values.
   real(R8P), pointer                   :: u(:,:,:,:,:) !< Stage state.
   logical                              :: on_stage     !< The active buffer is the stage state (#132 rule 2).

   on_stage = .false.
   if (self%stage_active > 0_I4P) on_stage = .not.self%ts%state_is_q(self%stage_active)
   associate(maps=>self%adam%maps)
   if (on_stage) then
      u => self%ts%stage_state()
      call pack_seam_rows(rows=maps%seam_mpi_send_cell, row_start=maps%seam_mpi_send_row_start(p_idx),            &
                          row_count=maps%seam_mpi_send_row_count(p_idx), regime=maps%seam_ghost_fill, ngc=self%ngc, &
                          q=u, buf=buf, density_var=maps%seam_density_var, ratio=maps%refine_ratio)
   else
      call pack_seam_rows(rows=maps%seam_mpi_send_cell, row_start=maps%seam_mpi_send_row_start(p_idx),            &
                          row_count=maps%seam_mpi_send_row_count(p_idx), regime=maps%seam_ghost_fill, ngc=self%ngc, &
                          q=self%q, buf=buf, density_var=maps%seam_density_var, ratio=maps%refine_ratio)
   endif
   endassociate
   endsubroutine pack_seam_cells_forest

   subroutine unpack_seam_cells_forest(self, p_idx, buf)
   !< Unpack `buf` into this realm's seam ghosts of the cross-rank receive rows of peer slot `p_idx`, on the active
   !< buffer (issue #40; `adam_seam_exchange%unpack_seam_rows`).
   class(prism_cpu_object), intent(inout) :: self   !< The realm.
   integer(I4P),            intent(in)    :: p_idx  !< Peer slot (the realm owning the cells).
   real(R8P),               intent(in)    :: buf(:) !< Packed values.
   real(R8P), pointer                     :: u(:,:,:,:,:) !< Stage state.
   logical                                :: on_stage     !< The active buffer is the stage state (#132 rule 2).

   on_stage = .false.
   if (self%stage_active > 0_I4P) on_stage = .not.self%ts%state_is_q(self%stage_active)
   associate(maps=>self%adam%maps)
   if (on_stage) then
      u => self%ts%stage_state()
      call unpack_seam_rows(rows=maps%seam_mpi_recv_cell, row_start=maps%seam_mpi_recv_row_start(p_idx),          &
                            row_count=maps%seam_mpi_recv_row_count(p_idx), ngc=self%ngc, buf=buf, q=u)
   else
      call unpack_seam_rows(rows=maps%seam_mpi_recv_cell, row_start=maps%seam_mpi_recv_row_start(p_idx),          &
                            row_count=maps%seam_mpi_recv_row_count(p_idx), ngc=self%ngc, buf=buf, q=self%q)
   endif
   endassociate
   endsubroutine unpack_seam_cells_forest

   subroutine apply_reflux_to_stage_forest(self, stage, dt, flux_register)
   !< PRISM-CPU override of the Berger-Colella reflux correction TBP.
   !<
   !< **α.r1 cadence: end-of-step barrier.** The body fires exactly once per
   !< realm per step, at `stage == self%ts%stages()` (the realm's own final RK
   !< substage). Earlier stages return immediately as a no-op. The
   !< accumulators `F_coarse(:,:,1)` / `F_fine_sum(:,:,1)` hold the step
   !< flux `sum_s beta_s F_s` of each side (`accumulate_seam_fluxes_fv`
   !< fires at every stage, weighted by beta_s), i.e. the flux each side's
   !< committed update used, so the correction restores conservation to
   !< round-off; same-K and asymmetric-K realms alike, each side summing its
   !< own beta. This is the AMReX non-subcycled `Reflux` cadence.
   !<
   !< For each face in `flux_register` where `face%coarse_realm == self%realm_index`,
   !< writes the per-cell correction to the committed `q` (after `close_step_forest`)
   !<     q(:, seam_cell, b_coarse) +=
   !<         sign * (dt / dx_coarse) * (F_coarse(:,:,1) - F_fine_sum(:,:,1))
   !< on the matching one-cell-thick seam slice (i ∈ {1, ni} for x-normal
   !< faces, etc.). The third-axis index is **hardcoded to 1** under α.r1
   !< (register collapsed by M2); the `stage` parameter is retained on the
   !< signature for API stability and used only for the cadence gate.
   !<
   !< Empty-register / out-of-range guards short-circuit to a no-op, so a
   !< realm with no seam faces returns cleanly.
   class(prism_cpu_object),     intent(inout) :: self          !< The realm.
   integer(I4P),                intent(in)    :: stage         !< Integrator stage 1..K_total.
   real(R8P),                   intent(in)    :: dt            !< Time step.
   class(flux_register_object), intent(in)    :: flux_register !< Forest's flux register.
   integer(I4P)                               :: f, c, c0
   integer(I4P)                               :: axis, sgn
   integer(I4P)                               :: i_coarse, j_coarse, k_coarse
   integer(I4P)                               :: ni_, nj_, nk_
   real(R8P)                                  :: dx_coarse, scale_

   if (.not. flux_register%is_initialized_)    return
   if (flux_register%nfaces == 0_I4P)          return
   if (.not. allocated(flux_register%face))    return
   if (stage < 1_I4P .or. stage > self%ts%stages()) return
   ! α.r1 end-of-step gate: reflux fires once per realm per step at the
   ! realm's own final RK substage. Earlier stages no-op.
   if (stage /= self%ts%stages())    return

   ni_ = self%adam%grid%ni
   nj_ = self%adam%grid%nj
   nk_ = self%adam%grid%nk

   do f = 1_I4P, flux_register%nfaces
      associate(face_f => flux_register%face(f))
      if (face_f%coarse_realm /= self%realm_index) cycle
      ! Issue #28 D4: only the coarse block's OWNER rank applies (and prints)
      ! this face — `coarse_block` is an owner-rank-LOCAL field slot, and on
      ! any other rank it aliases an unrelated local block. The accumulators
      ! are complete on every rank after reduce_fine_sums (#28 D3), so the
      ! owner applies the full correction exactly once.
      if (face_f%coarse_rank /= mpih%myrank)      cycle
      if (.not. allocated(face_f%F_coarse))       cycle
      if (.not. allocated(face_f%F_fine_sum))     cycle

      call face_axis_sign(face_f%coarse_face, axis, sgn)
      if (axis == 0_I4P) cycle  ! malformed face_code; defensive.

      dx_coarse = self%adam%field%dxyz(axis, face_f%coarse_block)
      if (dx_coarse <= 0._R8P) cycle  ! defensive (uninitialised block geometry)
      ! Register-level diagnostic (issue #23 R3): the flux mismatch this face is about
      ! to correct with. Format matched with the FNL twin so the two backends'
      ! register contents are directly comparable from the logs.
      call mpih%print_message('reflux face '//trim(str(f, .true.))//' coarse_block '//                     &
                              trim(str(face_f%coarse_block, .true.))//' max|F_coarse-F_fine_sum| = '//     &
                              trim(str(maxval(abs(face_f%F_coarse(:,:,1) - face_f%F_fine_sum(:,:,1))))))
      ! α.r1 end-of-step Berger-Colella correction applied DIRECTLY to the
      ! committed solution `self%q` (this TBP runs AFTER close_step_forest's
      ! update_q). The full step weight is `dt/dx_coarse` — NOT a stage RK
      ! coefficient: the AMReX convention reflux corrects the committed q once
      ! per step with the end-of-step flux mismatch, decoupled from the stage
      ! integration. (The earlier `ark(stage)*dt/dx` form was wrong on two
      ! counts: `ark` is allocated only for the low-storage RK family, never for
      ! the SSP family the staged forest path uses — so it silently no-op'd for
      ! every SSP run — and writing q_rk(stage) pre-update_q would entangle the
      ! correction with the stage beta weight.)
      ! Scale by the step the update used, self%time%dt: on the last step of a time-driven run
      ! open_step_forest caps it to land on time_max, while the forest's `dt` argument is the
      ! uncapped value (issue #38; measured on FLUME: 1.3e-9 of the mass lost on that step).
      scale_ = real(sgn, R8P) * self%time%dt / dx_coarse

      do c = 1_I4P, face_f%nface_cells
         c0 = c - 1_I4P
         select case (axis)
         case (1_I4P)  ! x-normal face: i fixed; tangentials (j, k) walk (mod nj, div nj).
            i_coarse = merge(ni_, 1_I4P, sgn > 0_I4P)
            j_coarse = 1_I4P + mod(c0, nj_)
            k_coarse = 1_I4P + c0 / nj_
         case (2_I4P)  ! y-normal face: j fixed; tangentials (i, k) walk (mod ni, div ni).
            i_coarse = 1_I4P + mod(c0, ni_)
            j_coarse = merge(nj_, 1_I4P, sgn > 0_I4P)
            k_coarse = 1_I4P + c0 / ni_
         case (3_I4P)  ! z-normal face: k fixed; tangentials (i, j) walk (mod ni, div ni).
            i_coarse = 1_I4P + mod(c0, ni_)
            j_coarse = 1_I4P + c0 / ni_
            k_coarse = merge(nk_, 1_I4P, sgn > 0_I4P)
         case default
            cycle
         end select

         ! α.r1: third axis hardcoded to 1 (register collapsed by M2).
         self%q(:, i_coarse, j_coarse, k_coarse, face_f%coarse_block) = &
            self%q(:, i_coarse, j_coarse, k_coarse, face_f%coarse_block) &
            + scale_ * (face_f%F_coarse(:, c, 1) - face_f%F_fine_sum(:, c, 1))
      enddo
      end associate
   enddo
   endsubroutine apply_reflux_to_stage_forest

   subroutine post_step_forest(self, dt, t, it, do_save_state, do_save_residuals, do_save_restart, do_amr, realm)
   !< Run PRISM-CPU's per-timestep post-step work: state IO, energy
   !< diagnostics, divergence diagnostics.
   !<
   !< Invoked by forest%post_step. v1 implementation is the verbatim post-
   !< step block formerly inline in `simulate` — every action runs every
   !< step, since today's cadence is enforced inside the save_* routines
   !< themselves (e.g. save_simulation_data honours `io%it_save`). The
   !< `do_*` flags are signature-only for now: when the forest takes over
   !< cadence the flags will gate the individual calls. For now they are
   !< accepted but unused, preserving present-day behavior bit-for-bit.
   !<
   !< `dt`, `t`, `it` are not consumed by the current body; they are on
   !< the contract so the forest can supply them once it owns time-state
   !< (today they are still read from the `time` module singleton).
   !<
   !< `realm` is accepted on contract parity with FNL; unused on CPU.
   class(prism_cpu_object), intent(inout)                   :: self              !< The realm.
   real(R8P),               intent(in)                      :: dt                !< Timestep size just advanced.
   real(R8P),               intent(in)                      :: t                 !< Simulation time after the advance.
   integer(I4P),            intent(in)                      :: it                !< Iteration index after the advance.
   logical,                 intent(in),    optional         :: do_save_state     !< Save state output this step.
   logical,                 intent(in),    optional         :: do_save_residuals !< Save residuals output this step.
   logical,                 intent(in),    optional         :: do_save_restart   !< Save restart dump this step.
   logical,                 intent(in),    optional         :: do_amr            !< Run AMR update this step.
   type(realm_pointer),     intent(inout), optional, target :: realm(:)          !< Sibling realms.
   real(R8P) :: current_residual !< Maximum current linear-solve residual.
   real(R8P)                                                :: max_div_D         !< Maximum of divergence of D field.
   real(R8P)                                                :: max_div_B         !< Maximum of divergence of B
   real(R8P)                                                :: max_div_J         !< Maximum of divergence of J field.

   if (self%io_prism%save_memory_status) then
      call save_memory_status(file_name='memory_cpu-'//mpih%myrankstr//'.dat', tag=str(self%time%it,.true.))
   endif
   if (self%time%is_on_cadence(self%amr%frequency)) then
      ! call mpih%barrier(tictoc=.true.)
      !call self%amr_update
      ! call mpih%barrier(tictoc=.true.)
   endif
   associate(hs => self%fdv_half_stencil)
   call self%save_simulation_data
   call self%update_ghost(q=self%q)
   ! Issue #31: self%update_ghost fills the intra-realm ghosts + physical BCs but NOT the
   ! inter-realm seam (the forest owns that). The divergence diagnostic below reads an
   ! s1-deep stencil that, at seam-adjacent cells, needs the seam ghosts — which
   ! update_ghost leaves stale/BC-filled, producing a spurious div(B) at the seam skin
   ! (the evolved field is div-free; verified). Re-establish the inter-realm seam from
   ! peers on the committed q (stage_active==0 → fill writes self%q) before the diagnostic.
   ! Local and cross-rank seam rows (issue #40); every rank calls it for every realm, in the same order.
   if (present(realm)) call seam_fill_all(self=self, realm=realm)
   call self%compute_energy
   if (self%grms%do_save_history) call self%compute_grms
   if (self%magnetic_field_at_center_domain%do_save_history) call self%compute_magnetic_field_at_center_domain
   !call self%save_energy_error
   call self%save_energy_history
   call self%save_coils_current_diagnostics
   call self%save_grms_history
   call self%save_magnetic_field_at_center_domain_history
   call self%save_probes_history
   call self%compute_divergence(hs=hs, ivar=1, q=self%q, divergence=self%divergence(1,:,:,:,:))
   call self%compute_divergence(hs=hs, ivar=4, q=self%q, divergence=self%divergence(2,:,:,:,:))
   call self%compute_divergence(hs=hs, ivar=self%physics%var_Jx, q=self%q, divergence=self%divergence(3,:,:,:,:))
   endassociate
   call compute_max_divergence_outside_absorbing_layers(self=self, hs=self%fdv_half_stencils(1), max_div_D=max_div_D, &
                                                        max_div_B=max_div_B, max_div_J=max_div_J)
   current_residual = 0._R8P
   if (is_pic_model(self%physics%physical_model) .and. &
       trim(self%pic%current_weighting_model) == CONSERVING_CURRENT_WEIGHTING_MODEL) then
      current_residual = self%current_solver_residual_max
      call MPI_ALLREDUCE(MPI_IN_PLACE, current_residual, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)
   endif
   call self%save_divergence_history(div_D=max_div_D, div_B=max_div_B, div_J=max_div_J, &
                                     current_solver_residual=current_residual)
   call self%save_charge_conservation_diagnostic
   ! plasma frequencies of the state just reached: they limit the next step (the particle terms were taken at the end of
   ! the step, before the wrap and the migration, issue #129 R7)
   if (self%plasma_freq%active) call self%compute_plasma_frequencies(particles=.false.)
   endsubroutine post_step_forest

   subroutine is_done_forest(self, done)
   !< Decide whether this realm has reached its local termination criterion.
   !<
   !< Invoked by forest%is_done. PRISM-CPU override: matches the legacy
   !< condition inline in simulate — terminate when either the simulated
   !< time has reached self%time%time_max (time-driven mode, it_max <= 0) or
   !< the iteration count has reached self%time%it_max (iteration-driven mode).
   !< Today the test reads time-state from the `time` module singleton,
   !< so `self` is unused; once the forest takes over time bookkeeping
   !< the body will consume self%time%* instead.
   class(prism_cpu_object), intent(in)  :: self !< The realm.
   logical,                 intent(out) :: done !< True if this realm is done evolving.

   associate(self_unused => self)
   end associate
   done = ((self%time%it_max <= 0).and.(self%time%time >= self%time%time_max)).or.&
          ((self%time%it >= self%time%it_max).and.(self%time%it_max > 0))
   endsubroutine is_done_forest

   subroutine finalize_forest(self)
   !< Shut this realm down: final state dump, close residuals/energy/
   !< divergence history files, post-loop divergence diagnostics, finalize
   !< MPI handler.
   !<
   !< Invoked by forest%finalize. v1 implementation is the verbatim post-
   !< loop block formerly inline in `simulate`. Behavior unchanged.
   class(prism_cpu_object), intent(inout) :: self !< The realm.
   logical                                :: is_open !< Guard close() against unopened units.
   !call self%compute_energy_error
   call self%save_simulation_data
   call self%io%close_file_residuals
   call self%report_plasma_on_coils
   !call self%save_energy_error(is_to_close=.true.)
   !call mpih%print_message('Initial/final energy of D field: '//trim(str(sqrt(self%energy_D(1))))//' '//&
   !                                                                  trim(str(sqrt(self%energy_D(size(self%energy_D))))))
   !call mpih%print_message('Initial/final energy of B field: '//trim(str(sqrt(self%energy_B(1))))//' '//&
   !                                                                  trim(str(sqrt(self%energy_D(size(self%energy_B))))))
   !call mpih%print_message('RMS Error of D field: '//trim(str(self%rms_energy_error_D)))
   !call mpih%print_message('RMS Error of B field: '//trim(str(self%rms_energy_error_B)))
   ! The final post_step_forest already writes the terminal energy/divergence row when
   ! the stop criterion is hit. finalize_forest must only close the files, otherwise the
   ! last iteration is appended twice in the CPU backend.
   if (mpih%myrank == 0) then
      inquire(unit=self%io%energy_history_unit, opened=is_open)
      if (is_open) close(self%io%energy_history_unit)
      if (self%grms%history_unit > 0_I4P) then
         inquire(unit=self%grms%history_unit, opened=is_open)
         if (is_open) close(self%grms%history_unit)
      endif
      if (self%magnetic_field_at_center_domain%history_unit > 0_I4P) then
         inquire(unit=self%magnetic_field_at_center_domain%history_unit, opened=is_open)
         if (is_open) close(self%magnetic_field_at_center_domain%history_unit)
      endif
      call self%probes%close_files
      ! unit 0 (stderr): no history was opened ([PIC].(charge_conservation_save) absent)
      if (is_pic_model(self%physics%physical_model) .and. self%io%charge_conservation_history_unit /= 0_I4P) then
         inquire(unit=self%io%charge_conservation_history_unit, opened=is_open)
         if (is_open) close(self%io%charge_conservation_history_unit)
      endif
      inquire(unit=self%io%divergence_history_unit, opened=is_open)
      if (is_open) close(self%io%divergence_history_unit)
   endif

   ! NB: MPI_FINALIZE is NOT called here — it is process-global and runs once via
   ! forest%finalize -> finalize_mpi_forest after ALL realms finish.
   endsubroutine finalize_forest

   ! numerical methods
   subroutine compute_dt(self)
   !< Compute the global stability-limited dt and store it on `self%time%dt`.
   !<
   !< Body delegates the local computation to compute_local_dt_forest
   !< (orchestrator contract method), then performs the legacy
   !< MPI_ALLREDUCE on MPI_COMM_WORLD for backward compatibility with
   !< simulate. The forest's `compute_global_dt`
   !< will perform its own reduction, possibly on a per-realm sub-comm;
   !< the redundancy disappears once the legacy compute_dt is retired.
   class(prism_cpu_object), intent(inout) :: self !< The equation.

   call self%compute_local_dt_forest(dt_local=self%time%dt)
   call MPI_ALLREDUCE(MPI_IN_PLACE, self%time%dt, 1, MPI_REAL8, MPI_MIN, MPI_COMM_WORLD, mpih%error)
   endsubroutine compute_dt

   subroutine compute_plasma_frequencies(self, particles, cells)
   !< Maxima of the plasma frequencies over the cells and the particles (collective): they limit the next PIC step.
   !< `particles` (Omega_c, transit: q_pic, pic_fields and the particle-cell map aligned, before the end-of-step wrap and
   !< migration) and `cells` (omega_p and the composite frequencies: the map of the final positions), both by default
   !< (issue #129, R7).
   class(prism_cpu_object), intent(inout)        :: self      !< The equation.
   logical,                 intent(in), optional :: particles !< Particle terms (default true).
   logical,                 intent(in), optional :: cells     !< Cell term (default true).
   logical                                       :: do_p, do_c !< Terms.

   do_p = .true. ; if (present(particles)) do_p = particles
   do_c = .true. ; if (present(cells))     do_c = cells
   if (allocated(self%q_pic) .and. allocated(self%pic_fields)) then
      call self%plasma_freq%compute_cpu(pic=self%pic, field=self%adam%field, q_pic=self%q_pic, pic_fields=self%pic_fields, &
                                        blocks_number=self%blocks_number, ni=self%ni, nj=self%nj, nk=self%nk, &
                                        particles=do_p, cells=do_c)
   else
      if (do_p) call self%plasma_freq%set_particle_maxima(wce=0._R8P, wci=0._R8P, transit=0._R8P)
      if (do_c) call self%plasma_freq%set_cell_maxima(wpe2=0._R8P, wpi2=0._R8P)
   endif
   endsubroutine compute_plasma_frequencies

   subroutine compute_energy(self)
   !< Compute energy.
   class(prism_cpu_object), intent(inout) :: self          !< The equation.
   real(R8P)                              :: energy_D      !< Energy of D field.
   real(R8P)                              :: energy_B      !< Energy of B field.
   real(R8P)                              :: coil_power    !< Coil power.
   real(R8P)                              :: poynting_flux !< Total Poynting flux from boundary.

   call compute_e(ivar=VAR_DX, energy=energy_D)
   call compute_e(ivar=VAR_BX, energy=energy_B)
   if (self%coil%maxwell_coils_number > 0_I4P) then
      call compute_coil_power(ivar=self%physics%var_Jx, coil_power=coil_power)
   else
      coil_power = 0.0_R8P
   endif
   coil_power = coil_power + self%external_coil_power() ! the split DC coils, outside Maxwell
   call compute_Poynting_flux(Poynting_flux=Poynting_flux)
   if (is_adim_model(self%physics%physical_model)) then
      energy_D = energy_D*EPS0
      energy_B = energy_B*MU0
      coil_power = coil_power*EPS0
      poynting_flux = poynting_flux*MU0
   endif
   call MPI_ALLREDUCE(MPI_IN_PLACE, energy_D, 1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, energy_B, 1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, coil_power, 1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, Poynting_flux, 1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   if (allocated(self%energy_D).and.allocated(self%energy_B) &
      .and.allocated(self%coil_power).and.allocated(self%Poynting_flux)) then
      self%energy_D      = [self%energy_D,      energy_D     ]
      self%energy_B      = [self%energy_B,      energy_B     ]
      self%coil_power    = [self%coil_power,    coil_power   ]
      self%poynting_flux = [self%poynting_flux, poynting_flux]
   else
      allocate(self%energy_D(     1:self%time%it))
      allocate(self%energy_B(     1:self%time%it))
      allocate(self%coil_power(   1:self%time%it))
      allocate(self%poynting_flux(1:self%time%it))
      self%energy_D      = energy_D
      self%energy_B      = energy_B
      self%coil_power    = coil_power
      self%poynting_flux = poynting_flux
   endif
   contains
      subroutine compute_e(ivar, energy)
      !< Compute electric/magnetic energy of vector field starting from ivar.
      integer(I4P), intent(in)  :: ivar    !< Starting position of vector field.
      real(R8P),    intent(out) :: energy  !< Energy of the vector field starting from ivar.
      integer(I4P)              :: i,j,k,b !< Counter.
      real(R8P)                 :: const   !< Costant for the energy computation.

      if (ivar==VAR_DX) then
         const = EPS0
      elseif (ivar==VAR_BX) then
         const = MU0
      endif
      energy = 0.0_R8P
      associate(ni=>self%ni,nj=>self%nj,nk=>self%nk,ngc=>self%ngc,blocks_number=>self%blocks_number, &
                dx=>self%adam%field%dxyz(1,:), dy=>self%adam%field%dxyz(2,:), dz=>self%adam%field%dxyz(3,:))
      if (ivar==VAR_BX .and. self%coil%external_coils_number > 0_I4P) then
         ! the total field: the split DC coils field plus the evolved one
         do b=1, blocks_number
         do k=1, nk
         do j=1, nj
         do i=1, ni
            energy = energy + 0.5_R8P * sum((self%q(VAR_BX:VAR_BZ,i,j,k,b) + self%coil%b_external(:,i,j,k,b))**2) / &
                              const*(dx(b)*dy(b)*dz(b))
         enddo
         enddo
         enddo
         enddo
         return
      endif
      do b=1, blocks_number
      do k=1, nk
      do j=1, nj
      do i=1, ni
         energy = energy + 0.5_R8P * (self%q(ivar  ,i,j,k,b)*self%q(ivar  ,i,j,k,b) + &
                                      self%q(ivar+1,i,j,k,b)*self%q(ivar+1,i,j,k,b) + &
                                      self%q(ivar+2,i,j,k,b)*self%q(ivar+2,i,j,k,b))/const*(dx(b)*dy(b)*dz(b))
      enddo
      enddo
      enddo
      enddo
      endassociate
      endsubroutine compute_e

      subroutine compute_coil_power(ivar, coil_power)
      !< Compute coil power of vector field starting from ivar.
      integer(I4P), intent(in)  :: ivar        !< Starting position of vector field.
      real(R8P),    intent(out) :: coil_power  !< Coil power of the vector field.
      integer(I4P)              :: i,j,k,b,c   !< Counter.

      coil_power = 0.0_R8P
      associate(ni=>self%ni,nj=>self%nj,nk=>self%nk,ngc=>self%ngc,blocks_number=>self%blocks_number,         &
                dx=>self%adam%field%dxyz(1,:), dy=>self%adam%field%dxyz(2,:), dz=>self%adam%field%dxyz(3,:), &
                J_vec=>self%coil%J_vec)
      do b=1, blocks_number
      do k=1, nk
      do j=1, nj
      do i=1, ni
         if (abs(minval(J_vec(:,i,j,k,b,:))) >= 1E-12_R8P) then
            coil_power = coil_power - (self%q(VAR_DX  ,i,j,k,b)*self%q(ivar  ,i,j,k,b) + &
                                       self%q(VAR_DX+1,i,j,k,b)*self%q(ivar+1,i,j,k,b) + &
                                       self%q(VAR_DX+2,i,j,k,b)*self%q(ivar+2,i,j,k,b))/EPS0*(dx(b)*dy(b)*dz(b))
         endif
      enddo
      enddo
      enddo
      enddo
      ! the plasma current summed on the coil support is not the coil's: take its work out (no overlap, nothing kept)
      if (self%coil%support_valid .and. self%coil%plasma_j_active(COIL_SLOT_COMMITTED)) then
         do c=1, self%coil%support_interior
            b = self%coil%support(1,c) ; i = self%coil%support(2,c)
            j = self%coil%support(3,c) ; k = self%coil%support(4,c)
            if (abs(minval(J_vec(:,i,j,k,b,:))) >= 1E-12_R8P) then
               coil_power = coil_power + (self%q(VAR_DX  ,i,j,k,b)*self%coil%plasma_j(1,c,COIL_SLOT_COMMITTED) + &
                                          self%q(VAR_DX+1,i,j,k,b)*self%coil%plasma_j(2,c,COIL_SLOT_COMMITTED) + &
                                          self%q(VAR_DX+2,i,j,k,b)*self%coil%plasma_j(3,c,COIL_SLOT_COMMITTED))/EPS0* &
                                         (dx(b)*dy(b)*dz(b))
            endif
         enddo
      endif
      endassociate
      endsubroutine compute_coil_power

      subroutine compute_Poynting_flux(poynting_flux)
      !< Compute Poynting flux.
      real(R8P),    intent(out) :: poynting_flux  !< Power irradiated outside computational domain.
      real(R8P) :: sf(1-GIDEON_S_MAX:GIDEON_S_MAX) !< Contiguous face stencil of one line (GIDEON's window, #159).
      integer(I4P)              :: i,j,k,b,v      !< Counter.
      real(R8P)                 :: q_boundary(6)  !< Variables at boundary for the Poynting flux computation.
      real(R8P)                 :: n(3)           !< Boundary normal direction

      associate(ni=>self%ni,nj=>self%nj,nk=>self%nk,ngc=>self%ngc,blocks_number=>self%blocks_number,        &
                s=>self%fdv_half_stencils(1), dx=>self%adam%field%dxyz(1,:), dy=>self%adam%field%dxyz(2,:), &
                dz=>self%adam%field%dxyz(3,:))
      poynting_flux = 0.0_R8P
      !Faccia -x
      n = [-1.0_R8P, 0.0_R8P, 0.0_R8P]
      do b=1, blocks_number
      do k=1, nk
      do j=1, nj
         do v=1, 6
            sf(1-s:s) = self%q(v,1-s:s,j,k,b)
            call gideon_fd_face_c(order=2*s, q=sf(1-s:s), f=q_boundary(v))
         enddo
         Poynting_flux = Poynting_flux + dotproduct(crossproduct(q_boundary(1:3), q_boundary(4:6))/MU0,n)*(dy(b)*dz(b))
      enddo
      enddo
      enddo
      !Faccia +x
      n = [1.0_R8P, 0.0_R8P, 0.0_R8P]
      do b=1, blocks_number
      do k=1, nk
      do j=1, nj
         do v=1, 6
            sf(1-s:s) = self%q(v,ni+1-s:ni+s,j,k,b)
            call gideon_fd_face_c(order=2*s, q=sf(1-s:s), f=q_boundary(v))
         enddo
         Poynting_flux = Poynting_flux + dotproduct(crossproduct(q_boundary(1:3),q_boundary(4:6))/MU0,n)*(dy(b)*dz(b))
      enddo
      enddo
      enddo
      !Faccia -y
      n = [0.0_R8P, -1.0_R8P, 0.0_R8P]
      do b=1, blocks_number
      do k=1, nk
      do i=1, ni
         do v=1, 6
            sf(1-s:s) = self%q(v,i,1-s:s,k,b)
            call gideon_fd_face_c(order=2*s, q=sf(1-s:s), f=q_boundary(v))
         enddo
         Poynting_flux = Poynting_flux + dotproduct(crossproduct(q_boundary(1:3),q_boundary(4:6))/MU0,n)*(dx(b)*dz(b))
      enddo
      enddo
      enddo
      !Faccia +y
      n = [0.0_R8P, 1.0_R8P, 0.0_R8P]
      do b=1, blocks_number
      do k=1, nk
      do i=1, ni
         do v=1, 6
            sf(1-s:s) = self%q(v,i,nj+1-s:nj+s,k,b)
            call gideon_fd_face_c(order=2*s, q=sf(1-s:s), f=q_boundary(v))
         enddo
         Poynting_flux = Poynting_flux + dotproduct(crossproduct(q_boundary(1:3),q_boundary(4:6))/MU0,n)*(dx(b)*dz(b))
      enddo
      enddo
      enddo
      !Faccia -z
      n = [0.0_R8P, 0.0_R8P, -1.0_R8P]
      do b=1, blocks_number
      do j=1, nj
      do i=1, ni
         do v=1, 6
            sf(1-s:s) = self%q(v,i,j,1-s:s,b)
            call gideon_fd_face_c(order=2*s, q=sf(1-s:s), f=q_boundary(v))
         enddo
         Poynting_flux = Poynting_flux + dotproduct(crossproduct(q_boundary(1:3),q_boundary(4:6))/MU0,n)*(dx(b)*dy(b))
      enddo
      enddo
      enddo
      !Faccia +z
      n = [0.0_R8P, 0.0_R8P, 1.0_R8P]
      do b=1, blocks_number
      do j=1, nj
      do i=1, ni
         do v=1, 6
            sf(1-s:s) = self%q(v,i,j,nk+1-s:nk+s,b)
            call gideon_fd_face_c(order=2*s, q=sf(1-s:s), f=q_boundary(v))
         enddo
         Poynting_flux = Poynting_flux + dotproduct(crossproduct(q_boundary(1:3),q_boundary(4:6))/MU0,n)*(dx(b)*dy(b))
      enddo
      enddo
      enddo
      endassociate
   endsubroutine compute_Poynting_flux
   endsubroutine compute_energy

   subroutine compute_energy_error(self)
   !< Compute energy error.
   class(prism_cpu_object), intent(inout) :: self       !< The equation.
   real(R8P)                              :: energy_D0  !< Initial energy of D field.
   real(R8P)                              :: energy_B0  !< Initial energy of B field.
   real(R8P), allocatable                 :: error_D(:) !< Error (normalized) of energy of D field.
   real(R8P), allocatable                 :: error_B(:) !< Error (normalized) of energy of B field.

   if (allocated(self%energy_D).and.allocated(self%energy_B)) then
      energy_D0 = self%energy_D(1)
      energy_B0 = self%energy_B(1)

      error_D = abs(self%energy_D - energy_D0) / abs(energy_D0)
      error_B = abs(self%energy_B - energy_B0) / abs(energy_B0)

      self%rms_energy_error_D = sqrt(sum(error_D)/size(error_D))
      self%rms_energy_error_B = sqrt(sum(error_B)/size(error_B))
   endif
   endsubroutine compute_energy_error

   subroutine compute_grms(self)
   !< Compute the RMS gradient of the rotating magnetic-field amplitude over the selected domain
   !< and over its -3 dB subset.
   class(prism_cpu_object), intent(inout) :: self
   integer(I4P)                          :: b, i, j, k, s
   integer(I4P)                          :: lo_i, hi_i, lo_j, hi_j, lo_k, hi_k
   integer(I4P)                          :: b_ref, i_ref, j_ref, k_ref
   integer(I8P)                          :: cells_local_3db, cells_global_3db
   integer(I8P)                          :: cells_local_domain, cells_global_domain
   real(R8P)                             :: absdiff
   real(R8P)                             :: b_amp
   real(R8P)                             :: b_minus, b_plus
   real(R8P)                             :: best_r2_local, best_r2_global
   real(R8P)                             :: bref_candidate, bref_local, bref_global
   real(R8P)                             :: dBdx, dBdy, dBdz
   real(R8P)                             :: domain_center(3)
   real(R8P)                             :: grad2
   real(R8P)                             :: half_length, radius2
   real(R8P)                             :: measure_local_3db, measure_global_3db
   real(R8P)                             :: measure_local_domain, measure_global_domain
   real(R8P)                             :: threshold
   real(R8P)                             :: weighted_absdiff_local_3db, weighted_absdiff_global_3db
   real(R8P)                             :: weighted_absdiff_local_domain, weighted_absdiff_global_domain
   real(R8P)                             :: weighted_sum_local_3db, weighted_sum_global_3db
   real(R8P)                             :: weighted_sum_local_domain, weighted_sum_global_domain
   real(R8P)                             :: x, y, z
   logical                               :: use_cylinder

   use_cylinder = self%grms%use_cylindrical_region
   domain_center = 0.5_R8P * (self%adam%grid%domain_emin + self%adam%grid%domain_emax)
   half_length = 0.5_R8P * self%grms%length
   radius2 = self%grms%radius * self%grms%radius
   best_r2_local = huge(1.0_R8P)
   bref_local = 0.0_R8P
   b_ref = 0_I4P ; i_ref = 1_I4P ; j_ref = 1_I4P ; k_ref = 1_I4P
   do b = 1, self%blocks_number
      call get_valid_window(self=self, hs=self%fdv_half_stencils(1), b=b, lo_i=lo_i, hi_i=hi_i, lo_j=lo_j, hi_j=hi_j, &
                            lo_k=lo_k, hi_k=hi_k)
      if (lo_i > hi_i .or. lo_j > hi_j .or. lo_k > hi_k) cycle
      do k = lo_k, hi_k
         z = self%adam%field%z_cell(k,b)
         do j = lo_j, hi_j
            y = self%adam%field%y_cell(j,b)
            do i = lo_i, hi_i
               x = self%adam%field%x_cell(i,b)
               if (reference_distance2(x=x, y=y, z=z) < best_r2_local) then
                  best_r2_local = reference_distance2(x=x, y=y, z=z)
                  b_ref = b ; i_ref = i ; j_ref = j ; k_ref = k
               endif
            enddo
         enddo
      enddo
   enddo

   if (best_r2_local < huge(1.0_R8P)) then
      bref_local = sqrt(self%q(VAR_BX,i_ref,j_ref,k_ref,b_ref)**2 + self%q(VAR_BY,i_ref,j_ref,k_ref,b_ref)**2)
   endif
   call MPI_ALLREDUCE(best_r2_local, best_r2_global, 1, MPI_REAL8, MPI_MIN, MPI_COMM_WORLD, mpih%error)
   bref_candidate = 0.0_R8P
   if (abs(best_r2_local - best_r2_global) <= 1.0E-12_R8P * max(1.0_R8P, abs(best_r2_global))) bref_candidate = bref_local
   bref_global = bref_candidate
   call MPI_ALLREDUCE(MPI_IN_PLACE, bref_global, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)

   threshold = GRMS_3DB_RATIO * bref_global
   weighted_sum_local_domain = 0.0_R8P
   weighted_sum_local_3db = 0.0_R8P
   weighted_absdiff_local_domain = 0.0_R8P
   weighted_absdiff_local_3db = 0.0_R8P
   measure_local_domain = 0.0_R8P
   measure_local_3db = 0.0_R8P
   cells_local_domain = 0_I8P
   cells_local_3db = 0_I8P
   do b = 1, self%blocks_number
      call get_valid_window(self=self, hs=self%fdv_half_stencils(1), b=b, lo_i=lo_i, hi_i=hi_i, lo_j=lo_j, hi_j=hi_j, &
                            lo_k=lo_k, hi_k=hi_k)
      if (lo_i > hi_i .or. lo_j > hi_j .or. lo_k > hi_k) cycle
      do k = lo_k, hi_k
         z = self%adam%field%z_cell(k,b)
         do j = lo_j, hi_j
            y = self%adam%field%y_cell(j,b)
            do i = lo_i, hi_i
               x = self%adam%field%x_cell(i,b)
               if (.not. is_inside_selected_domain(x=x, y=y, z=z)) cycle
               b_amp = sqrt(self%q(VAR_BX,i,j,k,b)**2 + self%q(VAR_BY,i,j,k,b)**2)
               dBdx = 0.0_R8P
               dBdy = 0.0_R8P
               dBdz = 0.0_R8P
               do s = 1, self%fdv_half_stencils(1)
                  b_plus = sqrt(self%q(VAR_BX,i+s,j,k,b)**2 + self%q(VAR_BY,i+s,j,k,b)**2)
                  b_minus = sqrt(self%q(VAR_BX,i-s,j,k,b)**2 + self%q(VAR_BY,i-s,j,k,b)**2)
                  dBdx = dBdx + FD_D1(s,self%fdv_half_stencils(1)) * (b_plus - b_minus) / self%adam%field%dxyz(1,b)
                  b_plus = sqrt(self%q(VAR_BX,i,j+s,k,b)**2 + self%q(VAR_BY,i,j+s,k,b)**2)
                  b_minus = sqrt(self%q(VAR_BX,i,j-s,k,b)**2 + self%q(VAR_BY,i,j-s,k,b)**2)
                  dBdy = dBdy + FD_D1(s,self%fdv_half_stencils(1)) * (b_plus - b_minus) / self%adam%field%dxyz(2,b)
                  b_plus = sqrt(self%q(VAR_BX,i,j,k+s,b)**2 + self%q(VAR_BY,i,j,k+s,b)**2)
                  b_minus = sqrt(self%q(VAR_BX,i,j,k-s,b)**2 + self%q(VAR_BY,i,j,k-s,b)**2)
                  dBdz = dBdz + FD_D1(s,self%fdv_half_stencils(1)) * (b_plus - b_minus) / self%adam%field%dxyz(3,b)
               enddo
               grad2 = dBdx*dBdx + dBdy*dBdy + dBdz*dBdz
               absdiff = abs(b_amp - bref_global)
               weighted_sum_local_domain = weighted_sum_local_domain + grad2 * product(self%adam%field%dxyz(:,b))
               weighted_absdiff_local_domain = weighted_absdiff_local_domain + absdiff * product(self%adam%field%dxyz(:,b))
               measure_local_domain = measure_local_domain + product(self%adam%field%dxyz(:,b))
               cells_local_domain = cells_local_domain + 1_I8P
               if (b_amp >= threshold) then
                  weighted_sum_local_3db = weighted_sum_local_3db + grad2 * product(self%adam%field%dxyz(:,b))
                  weighted_absdiff_local_3db = weighted_absdiff_local_3db + absdiff * product(self%adam%field%dxyz(:,b))
                  measure_local_3db = measure_local_3db + product(self%adam%field%dxyz(:,b))
                  cells_local_3db = cells_local_3db + 1_I8P
               endif
            enddo
         enddo
      enddo
   enddo

   weighted_sum_global_domain = weighted_sum_local_domain
   weighted_sum_global_3db = weighted_sum_local_3db
   weighted_absdiff_global_domain = weighted_absdiff_local_domain
   weighted_absdiff_global_3db = weighted_absdiff_local_3db
   measure_global_domain = measure_local_domain
   measure_global_3db = measure_local_3db
   cells_global_domain = cells_local_domain
   cells_global_3db = cells_local_3db
   call MPI_ALLREDUCE(MPI_IN_PLACE, weighted_sum_global_domain, 1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, weighted_sum_global_3db, 1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, weighted_absdiff_global_domain, 1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, weighted_absdiff_global_3db, 1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, measure_global_domain, 1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, measure_global_3db, 1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, cells_global_domain, 1, MPI_INTEGER8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, cells_global_3db, 1, MPI_INTEGER8, MPI_SUM, MPI_COMM_WORLD, mpih%error)

   self%grms%reference_B = bref_global
   self%grms%threshold_B = threshold
   self%grms%domain_measure = measure_global_domain
   self%grms%measure_3db = measure_global_3db
   self%grms%domain_cells_number = cells_global_domain
   self%grms%cells_number_3db = cells_global_3db
   self%grms%grms_domain_B = 0.0_R8P
   self%grms%grms_3db_B = 0.0_R8P
   self%grms%grms_domain_B_normalized = 0.0_R8P
   self%grms%grms_3db_B_normalized = 0.0_R8P
   self%grms%absdiff_domain_B = 0.0_R8P
   self%grms%absdiff_3db_B = 0.0_R8P
   self%grms%absdiff_domain_B_normalized = 0.0_R8P
   self%grms%absdiff_3db_B_normalized = 0.0_R8P
   if (measure_global_domain > 0.0_R8P) self%grms%grms_domain_B = sqrt(weighted_sum_global_domain / measure_global_domain)
   if (measure_global_3db > 0.0_R8P) self%grms%grms_3db_B = sqrt(weighted_sum_global_3db / measure_global_3db)
   if (measure_global_domain > 0.0_R8P) self%grms%absdiff_domain_B = weighted_absdiff_global_domain / measure_global_domain
   if (measure_global_3db > 0.0_R8P) self%grms%absdiff_3db_B = weighted_absdiff_global_3db / measure_global_3db
   if (bref_global > 0.0_R8P) then
      self%grms%grms_domain_B_normalized = self%grms%grms_domain_B / bref_global
      self%grms%grms_3db_B_normalized = self%grms%grms_3db_B / bref_global
      self%grms%absdiff_domain_B_normalized = self%grms%absdiff_domain_B / bref_global
      self%grms%absdiff_3db_B_normalized = self%grms%absdiff_3db_B / bref_global
   endif
   contains
      subroutine get_valid_window(self, hs, b, lo_i, hi_i, lo_j, hi_j, lo_k, hi_k)
      class(prism_cpu_object), intent(in)  :: self
      integer(I4P),            intent(in)  :: hs
      integer(I4P),            intent(in)  :: b
      integer(I4P),            intent(out) :: lo_i, hi_i, lo_j, hi_j, lo_k, hi_k

      lo_i = 1_I4P ; hi_i = self%ni
      lo_j = 1_I4P ; hi_j = self%nj
      lo_k = 1_I4P ; hi_k = self%nk
      if (allocated(self%fWLayer%ni_fWL)) then
         call exclude_stencil_contaminated_face(lo=lo_i, hi=hi_i, face_first=self%fWLayer%ni_fWL(1,b,PML_FACE_X_M), &
                                                face_last=self%fWLayer%ni_fWL(2,b,PML_FACE_X_M), is_minus=.true., hs=hs)
         call exclude_stencil_contaminated_face(lo=lo_i, hi=hi_i, face_first=self%fWLayer%ni_fWL(1,b,PML_FACE_X_P), &
                                                face_last=self%fWLayer%ni_fWL(2,b,PML_FACE_X_P), is_minus=.false., hs=hs)
         call exclude_stencil_contaminated_face(lo=lo_j, hi=hi_j, face_first=self%fWLayer%nj_fWL(1,b,PML_FACE_Y_M), &
                                                face_last=self%fWLayer%nj_fWL(2,b,PML_FACE_Y_M), is_minus=.true., hs=hs)
         call exclude_stencil_contaminated_face(lo=lo_j, hi=hi_j, face_first=self%fWLayer%nj_fWL(1,b,PML_FACE_Y_P), &
                                                face_last=self%fWLayer%nj_fWL(2,b,PML_FACE_Y_P), is_minus=.false., hs=hs)
         call exclude_stencil_contaminated_face(lo=lo_k, hi=hi_k, face_first=self%fWLayer%nk_fWL(1,b,PML_FACE_Z_M), &
                                                face_last=self%fWLayer%nk_fWL(2,b,PML_FACE_Z_M), is_minus=.true., hs=hs)
         call exclude_stencil_contaminated_face(lo=lo_k, hi=hi_k, face_first=self%fWLayer%nk_fWL(1,b,PML_FACE_Z_P), &
                                                face_last=self%fWLayer%nk_fWL(2,b,PML_FACE_Z_P), is_minus=.false., hs=hs)
      endif
      if (allocated(self%pml%ni_pml)) then
         call exclude_stencil_contaminated_face(lo=lo_i, hi=hi_i, face_first=self%pml%ni_pml(1,b,PML_FACE_X_M), &
                                                face_last=self%pml%ni_pml(2,b,PML_FACE_X_M), is_minus=.true., hs=hs)
         call exclude_stencil_contaminated_face(lo=lo_i, hi=hi_i, face_first=self%pml%ni_pml(1,b,PML_FACE_X_P), &
                                                face_last=self%pml%ni_pml(2,b,PML_FACE_X_P), is_minus=.false., hs=hs)
         call exclude_stencil_contaminated_face(lo=lo_j, hi=hi_j, face_first=self%pml%nj_pml(1,b,PML_FACE_Y_M), &
                                                face_last=self%pml%nj_pml(2,b,PML_FACE_Y_M), is_minus=.true., hs=hs)
         call exclude_stencil_contaminated_face(lo=lo_j, hi=hi_j, face_first=self%pml%nj_pml(1,b,PML_FACE_Y_P), &
                                                face_last=self%pml%nj_pml(2,b,PML_FACE_Y_P), is_minus=.false., hs=hs)
         call exclude_stencil_contaminated_face(lo=lo_k, hi=hi_k, face_first=self%pml%nk_pml(1,b,PML_FACE_Z_M), &
                                                face_last=self%pml%nk_pml(2,b,PML_FACE_Z_M), is_minus=.true., hs=hs)
         call exclude_stencil_contaminated_face(lo=lo_k, hi=hi_k, face_first=self%pml%nk_pml(1,b,PML_FACE_Z_P), &
                                                face_last=self%pml%nk_pml(2,b,PML_FACE_Z_P), is_minus=.false., hs=hs)
      endif
      endsubroutine get_valid_window

      logical function is_inside_selected_domain(x, y, z)
      real(R8P), intent(in) :: x, y, z
      real(R8P)             :: axial_distance, radial2_local

      if (.not. use_cylinder) then
         is_inside_selected_domain = .true.
         return
      endif
      axial_distance = (x - self%grms%center(1)) * self%grms%axis(1) + &
                       (y - self%grms%center(2)) * self%grms%axis(2) + &
                       (z - self%grms%center(3)) * self%grms%axis(3)
      if (abs(axial_distance) > half_length) then
         is_inside_selected_domain = .false.
         return
      endif
      radial2_local = (x - self%grms%center(1))**2 + (y - self%grms%center(2))**2 + (z - self%grms%center(3))**2 - &
                      axial_distance * axial_distance
      is_inside_selected_domain = radial2_local <= radius2
      endfunction is_inside_selected_domain

      real(R8P) function reference_distance2(x, y, z)
      real(R8P), intent(in) :: x, y, z

      reference_distance2 = (x - domain_center(1))**2 + (y - domain_center(2))**2 + (z - domain_center(3))**2
      endfunction reference_distance2
   endsubroutine compute_grms

   subroutine compute_magnetic_field_at_center_domain(self)
   !< Compute the magnetic field interpolated at the geometrical domain center.
   class(prism_cpu_object), intent(inout) :: self
   integer(I4P)                          :: b, i, j, k
   integer(I4P)                          :: owner_rank
   real(R8P)                             :: best_r2_global(2)
   real(R8P)                             :: best_r2_local(2)
   real(R8P)                             :: center(3)
   real(R8P)                             :: distance2
   real(R8P)                             :: magnetic_field(3)
   real(R8P)                             :: sample_point(3)
   real(R8P)                             :: weighted_field_global(4)
   real(R8P)                             :: weighted_field_local(4)
   real(R8P)                             :: weight
   real(R8P)                             :: wx, wy, wz
   real(R8P)                             :: x, y, z

   center = 0.5_R8P * (self%adam%grid%domain_emin + self%adam%grid%domain_emax)
   best_r2_local = [huge(1.0_R8P), real(mpih%myrank, R8P)]
   magnetic_field = 0.0_R8P
   sample_point = center
   weighted_field_local = 0.0_R8P

   do b = 1, self%blocks_number
      do k = 1, self%nk
         z = self%adam%field%z_cell(k,b)
         do j = 1, self%nj
            y = self%adam%field%y_cell(j,b)
            do i = 1, self%ni
               x = self%adam%field%x_cell(i,b)
               distance2 = (x - center(1))**2 + (y - center(2))**2 + (z - center(3))**2
               if (distance2 < best_r2_local(1)) then
                  best_r2_local(1) = distance2
                  magnetic_field = [self%q(VAR_BX,i,j,k,b), self%q(VAR_BY,i,j,k,b), self%q(VAR_BZ,i,j,k,b)]
                  sample_point = [x, y, z]
               endif
               wx = max(0.0_R8P, 1.0_R8P - abs(x - center(1)) / self%adam%field%dxyz(1,b))
               wy = max(0.0_R8P, 1.0_R8P - abs(y - center(2)) / self%adam%field%dxyz(2,b))
               wz = max(0.0_R8P, 1.0_R8P - abs(z - center(3)) / self%adam%field%dxyz(3,b))
               weight = wx * wy * wz
               if (weight > 0.0_R8P) then
                  weighted_field_local(1) = weighted_field_local(1) + weight * self%q(VAR_BX,i,j,k,b)
                  weighted_field_local(2) = weighted_field_local(2) + weight * self%q(VAR_BY,i,j,k,b)
                  weighted_field_local(3) = weighted_field_local(3) + weight * self%q(VAR_BZ,i,j,k,b)
                  weighted_field_local(4) = weighted_field_local(4) + weight
               endif
            enddo
         enddo
      enddo
   enddo

   self%magnetic_field_at_center_domain%center = center
   weighted_field_global = weighted_field_local
   call MPI_ALLREDUCE(MPI_IN_PLACE, weighted_field_global, 4, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   if (weighted_field_global(4) > 100.0_R8P * epsilon(1.0_R8P)) then
      self%magnetic_field_at_center_domain%sample_point = center
      self%magnetic_field_at_center_domain%magnetic_field = weighted_field_global(1:3) / weighted_field_global(4)
      self%magnetic_field_at_center_domain%distance = 0.0_R8P
   else
      call MPI_ALLREDUCE(best_r2_local, best_r2_global, 1, MPI_2DOUBLE_PRECISION, MPI_MINLOC, MPI_COMM_WORLD, mpih%error)
      owner_rank = nint(best_r2_global(2), I4P)
      call MPI_BCAST(magnetic_field, 3, MPI_REAL8, owner_rank, MPI_COMM_WORLD, mpih%error)
      call MPI_BCAST(sample_point, 3, MPI_REAL8, owner_rank, MPI_COMM_WORLD, mpih%error)
      self%magnetic_field_at_center_domain%sample_point = sample_point
      self%magnetic_field_at_center_domain%magnetic_field = magnetic_field
      self%magnetic_field_at_center_domain%distance = sqrt(best_r2_global(1))
   endif
   ! the split DC coils field, sampled the same way at initialization
   self%magnetic_field_at_center_domain%magnetic_field = self%magnetic_field_at_center_domain%magnetic_field + &
                                                         self%coil%b_external_center
   endsubroutine compute_magnetic_field_at_center_domain

   subroutine compute_max_divergence_outside_absorbing_layers(self, hs, max_div_D, max_div_B, max_div_J)
   !< Compute divergence maxima excluding absorbing layers and any cell whose
   !< centered-divergence stencil intersects them.
   implicit none
   class(prism_cpu_object), intent(in)  :: self
   integer(I4P),            intent(in)  :: hs
   real(R8P),               intent(out) :: max_div_D
   real(R8P),               intent(out) :: max_div_B
   real(R8P),               intent(out) :: max_div_J
   integer(I4P)                         :: b
   integer(I4P)                         :: lo_i, hi_i, lo_j, hi_j, lo_k, hi_k
   integer(I4P)                         :: rho_ivar

   max_div_D = 0._R8P
   max_div_B = 0._R8P
   max_div_J = 0._R8P
   rho_ivar = self%nv
   do b = 1, self%blocks_number
      lo_i = 1_I4P ; hi_i = self%ni
      lo_j = 1_I4P ; hi_j = self%nj
      lo_k = 1_I4P ; hi_k = self%nk
      if (allocated(self%fWLayer%ni_fWL)) then
         call exclude_stencil_contaminated_face(lo=lo_i, hi=hi_i, face_first=self%fWLayer%ni_fWL(1,b,PML_FACE_X_M), &
                                                face_last=self%fWLayer%ni_fWL(2,b,PML_FACE_X_M), is_minus=.true., hs=hs)
         call exclude_stencil_contaminated_face(lo=lo_i, hi=hi_i, face_first=self%fWLayer%ni_fWL(1,b,PML_FACE_X_P), &
                                                face_last=self%fWLayer%ni_fWL(2,b,PML_FACE_X_P), is_minus=.false., hs=hs)
         call exclude_stencil_contaminated_face(lo=lo_j, hi=hi_j, face_first=self%fWLayer%nj_fWL(1,b,PML_FACE_Y_M), &
                                                face_last=self%fWLayer%nj_fWL(2,b,PML_FACE_Y_M), is_minus=.true., hs=hs)
         call exclude_stencil_contaminated_face(lo=lo_j, hi=hi_j, face_first=self%fWLayer%nj_fWL(1,b,PML_FACE_Y_P), &
                                                face_last=self%fWLayer%nj_fWL(2,b,PML_FACE_Y_P), is_minus=.false., hs=hs)
         call exclude_stencil_contaminated_face(lo=lo_k, hi=hi_k, face_first=self%fWLayer%nk_fWL(1,b,PML_FACE_Z_M), &
                                                face_last=self%fWLayer%nk_fWL(2,b,PML_FACE_Z_M), is_minus=.true., hs=hs)
         call exclude_stencil_contaminated_face(lo=lo_k, hi=hi_k, face_first=self%fWLayer%nk_fWL(1,b,PML_FACE_Z_P), &
                                                face_last=self%fWLayer%nk_fWL(2,b,PML_FACE_Z_P), is_minus=.false., hs=hs)
      endif
      if (allocated(self%pml%ni_pml)) then
         call exclude_stencil_contaminated_face(lo=lo_i, hi=hi_i, face_first=self%pml%ni_pml(1,b,PML_FACE_X_M), &
                                                face_last=self%pml%ni_pml(2,b,PML_FACE_X_M), is_minus=.true., hs=hs)
         call exclude_stencil_contaminated_face(lo=lo_i, hi=hi_i, face_first=self%pml%ni_pml(1,b,PML_FACE_X_P), &
                                                face_last=self%pml%ni_pml(2,b,PML_FACE_X_P), is_minus=.false., hs=hs)
         call exclude_stencil_contaminated_face(lo=lo_j, hi=hi_j, face_first=self%pml%nj_pml(1,b,PML_FACE_Y_M), &
                                                face_last=self%pml%nj_pml(2,b,PML_FACE_Y_M), is_minus=.true., hs=hs)
         call exclude_stencil_contaminated_face(lo=lo_j, hi=hi_j, face_first=self%pml%nj_pml(1,b,PML_FACE_Y_P), &
                                                face_last=self%pml%nj_pml(2,b,PML_FACE_Y_P), is_minus=.false., hs=hs)
         call exclude_stencil_contaminated_face(lo=lo_k, hi=hi_k, face_first=self%pml%nk_pml(1,b,PML_FACE_Z_M), &
                                                face_last=self%pml%nk_pml(2,b,PML_FACE_Z_M), is_minus=.true., hs=hs)
         call exclude_stencil_contaminated_face(lo=lo_k, hi=hi_k, face_first=self%pml%nk_pml(1,b,PML_FACE_Z_P), &
                                                face_last=self%pml%nk_pml(2,b,PML_FACE_Z_P), is_minus=.false., hs=hs)
      endif
      if (lo_i > hi_i .or. lo_j > hi_j .or. lo_k > hi_k) cycle
      if (is_pic_model(self%physics%physical_model)) then
         ! In PIC runs rho is appended as the last state variable, so the most useful
         ! electric-field constraint monitor is max|div(D) - rho|.
         max_div_D = max(max_div_D, maxval(abs(self%divergence(1,lo_i:hi_i,lo_j:hi_j,lo_k:hi_k,b:b) - &
                                               self%q(rho_ivar,lo_i:hi_i,lo_j:hi_j,lo_k:hi_k,b:b))))
      else
         max_div_D = max(max_div_D, maxval(abs(self%divergence(1,lo_i:hi_i,lo_j:hi_j,lo_k:hi_k,b:b))))
      endif
      max_div_B = max(max_div_B, maxval(abs(self%divergence(2,lo_i:hi_i,lo_j:hi_j,lo_k:hi_k,b:b))))
      max_div_J = max(max_div_J, maxval(abs(self%divergence(3,lo_i:hi_i,lo_j:hi_j,lo_k:hi_k,b:b))))
   enddo
   call MPI_ALLREDUCE(MPI_IN_PLACE, max_div_D, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)
   if (mpih%error /= MPI_SUCCESS) call mpih%error_stop(msg=': failed to reduce D divergence diagnostic')
   call MPI_ALLREDUCE(MPI_IN_PLACE, max_div_B, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)
   if (mpih%error /= MPI_SUCCESS) call mpih%error_stop(msg=': failed to reduce B divergence diagnostic')
   call MPI_ALLREDUCE(MPI_IN_PLACE, max_div_J, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)
   if (mpih%error /= MPI_SUCCESS) call mpih%error_stop(msg=': failed to reduce J divergence diagnostic')
   endsubroutine compute_max_divergence_outside_absorbing_layers

   pure subroutine exclude_stencil_contaminated_face(lo, hi, face_first, face_last, is_minus, hs)
   !< Shrink a 1D diagnostic window so that no retained cell uses a centered
   !< divergence stencil intersecting the selected absorbing layer face.
   integer(I4P), intent(inout) :: lo
   integer(I4P), intent(inout) :: hi
   integer(I4P), intent(in)    :: face_first
   integer(I4P), intent(in)    :: face_last
   logical,      intent(in)    :: is_minus
   integer(I4P), intent(in)    :: hs

   if (face_first <= 0_I4P .or. face_last <= 0_I4P) return

   if (is_minus) then
      lo = max(lo, face_last + hs + 1_I4P)
   else
      hi = min(hi, face_first - hs - 1_I4P)
   endif
   endsubroutine exclude_stencil_contaminated_face

   subroutine simulate(self, filename)
   !< Perform the simulation: legacy single-realm entry point.
   class(prism_cpu_object), intent(inout) :: self      !< The equation.
   character(*),            intent(in)    :: filename  !< Input file name.
   logical                                :: loop_done !< Termination predicate.

   call self%initialize_process_context(verbose=.true.) ! the forest does it once; this legacy entry bypasses it
   call self%initialize_forest(filename=filename)
   integration: do
      call self%compute_dt
      call self%advance_one_step_forest(dt=self%time%dt)
      call self%post_step_forest(dt=self%time%dt, t=self%time%time, it=self%time%it)
      call self%is_done_forest(done=loop_done)
      if (loop_done) exit integration
   enddo integration
   call self%finalize_forest
   call self%finalize_mpi_forest ! finalize_forest no longer finalizes MPI; single-realm legacy path
   endsubroutine simulate

   ! pointer TBP concrete implementations
   subroutine compute_residuals_fd_centered(self, q, dq, s, flux_register)
   !< Compute residuals of equation, space operator, centered finite difference schemes.
   class(prism_cpu_object),     intent(inout)                   :: self                     !< The equation.
   real(R8P),                   intent(inout)                   :: q(1:,          &
                                                                     1-self%ngc:, &
                                                                     1-self%ngc:, &
                                                                     1-self%ngc:, &
                                                                     1:)                    !< Conservative variables.
   real(R8P),                   intent(inout)                   :: dq(1:,          &
                                                                      1-self%ngc:, &
                                                                      1-self%ngc:, &
                                                                      1-self%ngc:, &
                                                                      1:)                   !< Residuals.
   integer(I4P),                intent(in),    optional         :: s                        !< Stage counter.
   class(flux_register_object), intent(inout), optional         :: flux_register            !< Flux register.
   integer(I4P)                                                 :: i,j,k,b                  !< Counter
   real(R8P)                                                    :: curlD(3), curlB(3)       !< Curl of D and B.
   real(R8P)                                                    :: gradphi(3), gradpsi(3)   !< Graident of phi and psi.
   real(R8P)                                                    :: divergenceD, divergenceB !< Divergence of D and B.
   real(R8P)                                                    :: KO_Dx_x,KO_Dx_y,KO_Dx_z  !< Buffer for KO correction, D x.
   real(R8P)                                                    :: KO_Dy_x,KO_Dy_y,KO_Dy_z  !< Buffer for KO correction, D y.
   real(R8P)                                                    :: KO_Dz_x,KO_Dz_y,KO_Dz_z  !< Buffer for KO correction, D z.
   real(R8P)                                                    :: KO_Bx_x,KO_Bx_y,KO_Bx_z  !< Buffer for KO correction, B x.
   real(R8P)                                                    :: KO_By_x,KO_By_y,KO_By_z  !< Buffer for KO correction, B y.
   real(R8P)                                                    :: KO_Bz_x,KO_Bz_y,KO_Bz_z  !< Buffer for KO correction, B z.
   real(R8P), parameter                                         :: sigma = 1000.01_R8P
   real(R8P)                                                    :: min_curlD,max_curlD
   integer(I4P)                                                 :: rho_ivar
   logical                                                      :: use_rho

   min_curlD =  huge(1._R8P)
   max_curlD = -huge(1._R8P)
   use_rho = is_pic_model(self%physics%physical_model)
   rho_ivar = self%nv

   !call self%apply_fWL_correction(q=q)
   if (present(s)) then
      call self%update_ghost(q=q, s=s)
   else
      call self%update_ghost(q=q)
   endif
   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, ngc=>self%ngc, nv_c=>self%nv_c,blocks_number=>self%blocks_number, &
             dxyz=>self%adam%field%dxyz,                                                                              &
             s1=>self%fdv_half_stencils(1),                                                                           &
             s4=>self%fdv_half_stencils(4),                                                                           &
             chi=>self%physics%chi, alpha=>self%physics%alpha,                                                      &
             constrained_transport_D=>self%numerics%constrained_transport_D,                                         &
             constrained_transport_B=>self%numerics%constrained_transport_B,                                          &
             var_Jx=>self%physics%var_Jx, var_Jy=>self%physics%var_Jy, var_Jz=>self%physics%var_Jz)
   if (blocks_number > 0) then
      if (self%physics%physical_model == ADIM_EM_PHYSICAL_MODEL .or. &
          self%physics%physical_model == ADIM_PIC_PHYSICAL_MODEL) then !Adimensional equations
         if (self%numerics%div_corr_var == DIV_CORR_VAR_HYPER .and. constrained_transport_D .and. &
            .not.constrained_transport_B) then
            ! RHS:
            ! dD/dt = curl(B) - grad(phi) - J
            ! dB/dt = -curl(D)
            ! dphi/dt = -ch^2*div(D)

            do b=1,blocks_number
            do k=1,nk
            do j=1,nj
            do i=1,ni
               call cube_curl_fd(s=s1,dxyz=dxyz(1:3,b),                                   &
                                           q=q(VAR_DX:VAR_DZ,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b),        &
                                           curl=curlD)
               call cube_curl_fd(s=s1,dxyz=dxyz(1:3,b),                                   &
                                           q=q(VAR_BX:VAR_BZ,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b),        &
                                           curl=curlB)
               call cube_gradient_fd(s=s1,dxyz=dxyz(1:3,b),                               &
                                                 q=q(nv_c,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b),           &
                                                 gradient=gradphi)
               call cube_divergence_fd(s=s1,dxyz=dxyz(1:3,b),                             &
                                                   q=q(VAR_DX:VAR_DZ,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b),&
                                                   divergence = divergenceD)
               if (use_rho) divergenceD = divergenceD - q(rho_ivar,i,j,k,b)
               dq(VAR_DX,i,j,k,b) =  curlB(1) - gradphi(1) - q(var_Jx,i,j,k,b)
               dq(VAR_DY,i,j,k,b) =  curlB(2) - gradphi(2) - q(var_Jy,i,j,k,b)
               dq(VAR_DZ,i,j,k,b) =  curlB(3) - gradphi(3) - q(var_Jz,i,j,k,b)
               dq(VAR_BX,i,j,k,b) = -curlD(1)                                 
               dq(VAR_BY,i,j,k,b) = -curlD(2)                                 
               dq(VAR_BZ,i,j,k,b) = -curlD(3)                                 
               dq(nv_c,i,j,k,b)   = -(chi)**2*divergenceD - alpha * q(nv_c,i,j,k,b)
            enddo
            enddo
            enddo
            enddo
         elseif (self%numerics%div_corr_var == DIV_CORR_VAR_HYPER .and. .not.constrained_transport_D .and. &
                 constrained_transport_B) then
            ! RHS:
            ! dD/dt = curl(B) - J
            ! dB/dt = -curl(D) -grad(psi)
            ! dpsi/dt = -ch^2*div(B)

            do b=1,blocks_number
            do k=1,nk
            do j=1,nj
            do i=1,ni
               call cube_curl_fd(s=s1,dxyz=dxyz(1:3,b),                                    &
                                           q=q(VAR_DX:VAR_DZ,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b),         &
                                           curl=curlD)
               call cube_curl_fd(s=s1,dxyz=dxyz(1:3,b),                                    &
                                           q=q(VAR_BX:VAR_BZ,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b),         &
                                           curl=curlB)
               call cube_gradient_fd(s=s1,dxyz=dxyz(1:3,b),                                &
                                                 q=q(nv_c,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b),            &
                                                 gradient=gradpsi)
               call cube_divergence_fd(s=s1,dxyz=dxyz(1:3,b),                              &
                                                   q=q(VAR_BX:VAR_BZ,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b), &
                                                   divergence = divergenceB)
               dq(VAR_DX,i,j,k,b) =  curlB(1) - q(var_Jx,i,j,k,b)
               dq(VAR_DY,i,j,k,b) =  curlB(2) - q(var_Jy,i,j,k,b)
               dq(VAR_DZ,i,j,k,b) =  curlB(3) - q(var_Jz,i,j,k,b)
               dq(VAR_BX,i,j,k,b) = -curlD(1) - gradpsi(1)       
               dq(VAR_BY,i,j,k,b) = -curlD(2) - gradpsi(2)       
               dq(VAR_BZ,i,j,k,b) = -curlD(3) - gradpsi(3)       
               dq(nv_c,i,j,k,b)   = -(chi)**2*divergenceB - alpha * q(nv_c,i,j,k,b)
            enddo
            enddo
            enddo
            enddo
         elseif (self%numerics%div_corr_var == DIV_CORR_VAR_HYPER .and. constrained_transport_D .and. &
                  constrained_transport_B) then
            ! RHS:
            ! dD/dt = curl(B) - grad(phi) - J
            ! dB/dt = -curl(D) -grad(psi)
            ! dphi/dt = -ch^2*div(D)
            ! dpsi/dt = -ch^2*div(B)
            do b=1,blocks_number
            do k=1,nk
            do j=1,nj
            do i=1,ni
               call cube_curl_fd(s=s1,dxyz=dxyz(1:3,b),                                        &
                                           q=q(VAR_DX:VAR_DZ,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b),             &
                                           curl=curlD)
               call cube_curl_fd(s=s1,dxyz=dxyz(1:3,b),                                        &
                                           q=q(VAR_BX:VAR_BZ,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b),             &
                                           curl=curlB)
               call cube_gradient_fd(s=s1,dxyz=dxyz(1:3,b),                                    &
                                                 q=q(nv_c-1_I4P,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b),          &
                                                 gradient=gradphi)
               call cube_gradient_fd(s=s1,dxyz=dxyz(1:3,b),                                    &
                                                 q=q(nv_c,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b),                &
                                                 gradient=gradpsi)
               call cube_divergence_fd(s=s1,dxyz=dxyz(1:3,b),                                  &
                                                   q=q(VAR_DX:VAR_DZ,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b),     &
                                                   divergence = divergenceD)
               if (use_rho) divergenceD = divergenceD - q(rho_ivar,i,j,k,b)
               call cube_divergence_fd(s=s1,dxyz=dxyz(1:3,b),                                  &
                                                   q=q(VAR_BX:VAR_BZ,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b),     &
                                                   divergence = divergenceB)
               dq(VAR_DX,i,j,k,b)      =  curlB(1)  - gradphi(1) - q(var_Jx,i,j,k,b)
               dq(VAR_DY,i,j,k,b)      =  curlB(2)  - gradphi(2) - q(var_Jy,i,j,k,b)
               dq(VAR_DZ,i,j,k,b)      =  curlB(3)  - gradphi(3) - q(var_Jz,i,j,k,b)
               dq(VAR_BX,i,j,k,b)      = -curlD(1) - gradpsi(1)
               dq(VAR_BY,i,j,k,b)      = -curlD(2) - gradpsi(2)
               dq(VAR_BZ,i,j,k,b)      = -curlD(3) - gradpsi(3)
               dq(nv_c-1_I4P,i,j,k,b)  = -(chi)**2*divergenceD - alpha * q(nv_c-1_I4P,i,j,k,b)
               dq(nv_c,i,j,k,b)        = -(chi)**2*divergenceB - alpha * q(nv_c,i,j,k,b)
            enddo
            enddo
            enddo
            enddo
         else
            ! RHS:
            ! dD/dt = curl(B) - J
            ! dB/dt = -curl(D)
            do b=1,blocks_number
            do k=1,nk
            do j=1,nj
            do i=1,ni
               call cube_curl_fd(s=s1,dxyz=dxyz(1:3,b),                             &
                                          q=q(VAR_DX:VAR_DZ,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b),   &
                                          curl=curlD)
               call cube_curl_fd(s=s1,dxyz=dxyz(1:3,b),                             &
                                          q=q(VAR_BX:VAR_BZ,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b),   &
                                          curl=curlB)
               dq(VAR_DX,i,j,k,b) =  curlB(1) - q(var_Jx,i,j,k,b)
               dq(VAR_DY,i,j,k,b) =  curlB(2) - q(var_Jy,i,j,k,b)
               dq(VAR_DZ,i,j,k,b) =  curlB(3) - q(var_Jz,i,j,k,b)
               dq(VAR_BX,i,j,k,b) = -curlD(1)                    
               dq(VAR_BY,i,j,k,b) = -curlD(2)                    
               dq(VAR_BZ,i,j,k,b) = -curlD(3)                    
            enddo
            enddo
            enddo
            enddo
         endif
      else !Dimensional equations
         if (self%numerics%div_corr_var == DIV_CORR_VAR_HYPER .and. constrained_transport_D .and. &
            .not.constrained_transport_B) then
            ! RHS:
            ! dD/dt = curl(B/MU0) - grad(phi) - J
            ! dB/dt = -curl(D/EPS0)
            ! dphi/dt = -ch^2*div(D)
            do b=1,blocks_number
            do k=1,nk
            do j=1,nj
            do i=1,ni
               call cube_curl_fd(s=s1,dxyz=dxyz(1:3,b),                                   &
                                           q=q(VAR_DX:VAR_DZ,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b),        &
                                           curl=curlD)
               call cube_curl_fd(s=s1,dxyz=dxyz(1:3,b),                                   &
                                           q=q(VAR_BX:VAR_BZ,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b),        &
                                           curl=curlB)
               call cube_gradient_fd(s=s1,dxyz=dxyz(1:3,b),                               &
                                                 q=q(nv_c,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b),           &
                                                 gradient=gradphi)
               call cube_divergence_fd(s=s1,dxyz=dxyz(1:3,b),                             &
                                                   q=q(VAR_DX:VAR_DZ,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b),&
                                                   divergence = divergenceD)
               if (use_rho) divergenceD = divergenceD - q(rho_ivar,i,j,k,b)
               dq(VAR_DX,i,j,k,b) =  curlB(1)/MU0 - gradphi(1) - q(var_Jx,i,j,k,b) !- sigma*C0*(KO_Dx_x+KO_Dx_y+KO_Dx_z)/16._R8P
               dq(VAR_DY,i,j,k,b) =  curlB(2)/MU0 - gradphi(2) - q(var_Jy,i,j,k,b) !- sigma*C0*(KO_Dy_x+KO_Dy_y+KO_Dy_z)/16._R8P
               dq(VAR_DZ,i,j,k,b) =  curlB(3)/MU0 - gradphi(3) - q(var_Jz,i,j,k,b) !- sigma*C0*(KO_Dz_x+KO_Dz_y+KO_Dz_z)/16._R8P
               dq(VAR_BX,i,j,k,b) = -curlD(1)/EPS0                                 !- sigma*C0*(KO_Bx_x+KO_Bx_y+KO_Bx_z)/16._R8P
               dq(VAR_BY,i,j,k,b) = -curlD(2)/EPS0                                 !- sigma*C0*(KO_By_x+KO_By_y+KO_By_z)/16._R8P
               dq(VAR_BZ,i,j,k,b) = -curlD(3)/EPS0                                 !- sigma*C0*(KO_Bz_x+KO_Bz_y+KO_Bz_z)/16._R8P
               dq(nv_c,  i,j,k,b) = -(chi*C0)**2*divergenceD - alpha * q(nv_c,i,j,k,b)
            enddo
            enddo
            enddo
            enddo
         elseif (self%numerics%div_corr_var == DIV_CORR_VAR_HYPER .and. .not.constrained_transport_D .and. &
                 constrained_transport_B) then
            ! RHS:
            ! dD/dt = curl(B/MU0)  - J
            ! dB/dt = -curl(D/EPS0) - grad(psi)
            ! dpsi/dt = -ch^2*div(B)
            do b=1,blocks_number
            do k=1,nk
            do j=1,nj
            do i=1,ni
               call cube_curl_fd(s=s1,dxyz=dxyz(1:3,b),                                    &
                                           q=q(VAR_DX:VAR_DZ,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b),         &
                                           curl=curlD)
               call cube_curl_fd(s=s1,dxyz=dxyz(1:3,b),                                    &
                                           q=q(VAR_BX:VAR_BZ,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b),         &
                                           curl=curlB)
               call cube_gradient_fd(s=s1,dxyz=dxyz(1:3,b),                                &
                                                 q=q(nv_c,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b),            &
                                                 gradient=gradpsi)
               call cube_divergence_fd(s=s1,dxyz=dxyz(1:3,b),                              &
                                                   q=q(VAR_BX:VAR_BZ,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b), &
                                                   divergence = divergenceB)
               dq(VAR_DX,i,j,k,b) =  curlB(1)/MU0 - q(var_Jx,i,j,k,b) !- sigma*C0*(KO_Dx_x+KO_Dx_y+KO_Dx_z)/16._R8P
               dq(VAR_DY,i,j,k,b) =  curlB(2)/MU0 - q(var_Jy,i,j,k,b) !- sigma*C0*(KO_Dy_x+KO_Dy_y+KO_Dy_z)/16._R8P
               dq(VAR_DZ,i,j,k,b) =  curlB(3)/MU0 - q(var_Jz,i,j,k,b) !- sigma*C0*(KO_Dz_x+KO_Dz_y+KO_Dz_z)/16._R8P
               dq(VAR_BX,i,j,k,b) = -curlD(1)/EPS0 - gradpsi(1)       !- sigma*C0*(KO_Bx_x+KO_Bx_y+KO_Bx_z)/16._R8P
               dq(VAR_BY,i,j,k,b) = -curlD(2)/EPS0 - gradpsi(2)       !- sigma*C0*(KO_By_x+KO_By_y+KO_By_z)/16._R8P
               dq(VAR_BZ,i,j,k,b) = -curlD(3)/EPS0 - gradpsi(3)       !- sigma*C0*(KO_Bz_x+KO_Bz_y+KO_Bz_z)/16._R8P
               dq(nv_c,  i,j,k,b) = -(chi*C0)**2*divergenceB - alpha * q(nv_c,i,j,k,b)
            enddo
            enddo
            enddo
            enddo
         elseif (self%numerics%div_corr_var == DIV_CORR_VAR_HYPER .and. constrained_transport_D .and. &
                 constrained_transport_B) then
            ! RHS:
            ! dD/dt = curl(B/MU0) - grad(phi) - J
            ! dB/dt = -curl(D/EPS0) - grad(psi)
            ! dphi/dt = -ch^2*div(D)
            ! dpsi/dt = -ch^2*div(B)
            do b=1,blocks_number
            do k=1,nk
            do j=1,nj
            do i=1,ni
               call cube_curl_fd(s=s1,dxyz=dxyz(1:3,b),                                    &
                                             q=q(VAR_DX:VAR_DZ,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b),       &
                                             curl=curlD)
               call cube_curl_fd(s=s1,dxyz=dxyz(1:3,b),                                    &
                                             q=q(VAR_BX:VAR_BZ,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b),       &
                                             curl=curlB)
               call cube_gradient_fd(s=s1,dxyz=dxyz(1:3,b),                                &
                                                 q=q(nv_c-1_I4P,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b),      &
                                                 gradient=gradphi)
               call cube_gradient_fd(s=s1,dxyz=dxyz(1:3,b),                                &
                                                 q=q(nv_c,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b),            &
                                                 gradient=gradpsi)
               call cube_divergence_fd(s=s1,dxyz=dxyz(1:3,b),                              &
                                                   q=q(VAR_DX:VAR_DZ,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b), &
                                                   divergence = divergenceD)
               if (use_rho) divergenceD = divergenceD - q(rho_ivar,i,j,k,b)
               call cube_divergence_fd(s=s1,dxyz=dxyz(1:3,b),                              &
                                                   q=q(VAR_BX:VAR_BZ,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b), &
                                                   divergence = divergenceB)
               dq(VAR_DX,    i,j,k,b) =  curlB(1)/MU0  - gradphi(1) - q(var_Jx,i,j,k,b)
               dq(VAR_DY,    i,j,k,b) =  curlB(2)/MU0  - gradphi(2) - q(var_Jy,i,j,k,b)
               dq(VAR_DZ,    i,j,k,b) =  curlB(3)/MU0  - gradphi(3) - q(var_Jz,i,j,k,b)
               dq(VAR_BX,    i,j,k,b) = -curlD(1)/EPS0 - gradpsi(1)                    
               dq(VAR_BY,    i,j,k,b) = -curlD(2)/EPS0 - gradpsi(2)                    
               dq(VAR_BZ,    i,j,k,b) = -curlD(3)/EPS0 - gradpsi(3)                    
               dq(nv_c-1_I4P,i,j,k,b) = -(chi*C0)**2*divergenceD - alpha * q(nv_c-1_I4P,i,j,k,b)
               dq(nv_c,      i,j,k,b) = -(chi*C0)**2*divergenceB - alpha * q(nv_c,i,j,k,b)
            enddo
            enddo
            enddo
            enddo
         else
            ! RHS:
            ! dD/dt = curl(B/MU0) - J
            ! dB/dt = -curl(D/EPS0)
            do b=1,blocks_number
            do k=1,nk
            do j=1,nj
            do i=1,ni
               call cube_curl_fd(s=s1,dxyz=dxyz(1:3,b),                             &
                                          q=q(VAR_DX:VAR_DZ,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b),   &
                                          curl=curlD)
               call cube_curl_fd(s=s1,dxyz=dxyz(1:3,b),                             &
                                          q=q(VAR_BX:VAR_BZ,i-s1:i+s1,j-s1:j+s1,k-s1:k+s1,b),   &
                                          curl=curlB)
               dq(VAR_DX,i,j,k,b) =  curlB(1)/MU0 - q(var_Jx,i,j,k,b)
               dq(VAR_DY,i,j,k,b) =  curlB(2)/MU0 - q(var_Jy,i,j,k,b)
               dq(VAR_DZ,i,j,k,b) =  curlB(3)/MU0 - q(var_Jz,i,j,k,b)
               dq(VAR_BX,i,j,k,b) = -curlD(1)/EPS0                   
               dq(VAR_BY,i,j,k,b) = -curlD(2)/EPS0                   
               dq(VAR_BZ,i,j,k,b) = -curlD(3)/EPS0                   
            enddo
            enddo
            enddo
            enddo
         endif
      endif
   endif
   ! Issue #29: the matched-difference-operator 2:1-seam correction (E3) was removed
   ! here — measured eigenvalue-unstable (both-operator horizon diverged to 1e18),
   ! the non-SBP construction Mattsson-Carpenter 2010 / Ranocha 2019 predict. The
   ! prototype is archived (untracked/c3-fine-side-prototype-*.bak) and its reusable
   ! seam derivative primitives were in adam_fdv_operators_library (GIDEON's since #159). The standing seam
   ! div(B) fix is fix-class A (SBP-norm-compatible seam + weak SAT), still to build.
   endassociate
   if (self%pml%enabled) call apply_pml_fd_centered_ade(self=self, q=q, dq=dq, s=s)
   endsubroutine compute_residuals_fd_centered

   subroutine apply_pml_fd_centered_ade(self, q, dq, s)
   !< Add ADE-PML source terms to the FD-centered Maxwell residuals and build the 12 auxiliary RHSs.
   class(prism_cpu_object), intent(inout)           :: self
   real(R8P),               intent(in)              :: q(1:,          &
                                                         1-self%ngc:, &
                                                         1-self%ngc:, &
                                                         1-self%ngc:, &
                                                         1:)
   real(R8P),               intent(inout)           :: dq(1:,          &
                                                          1-self%ngc:, &
                                                          1-self%ngc:, &
                                                          1-self%ngc:, &
                                                          1:)
   integer(I4P),            intent(in), optional    :: s
   real(R8P)                                      :: inv_eps_scale
   real(R8P)                                      :: inv_mu_scale
   real(R8P), pointer                             :: q_face(:,:,:,:,:)  !< Stage state of a face (companion).
   real(R8P), pointer                             :: dq_face(:,:,:,:,:) !< Residual register of a face (companion).
   integer(I4P)                                   :: f                  !< Face.

   if (.not. self%pml%enabled) return

   if (trim(self%pml%pml_type) == 'CLASSIC_DIRECT') then
      if (allocated(self%pml%blocks_x_m)) &
         call apply_direct_damping(self=self, q=q, dq=dq, block_ids=self%pml%blocks_x_m, face=PML_FACE_X_M)
      if (allocated(self%pml%blocks_x_p)) &
         call apply_direct_damping(self=self, q=q, dq=dq, block_ids=self%pml%blocks_x_p, face=PML_FACE_X_P)
      if (allocated(self%pml%blocks_y_m)) &
         call apply_direct_damping(self=self, q=q, dq=dq, block_ids=self%pml%blocks_y_m, face=PML_FACE_Y_M)
      if (allocated(self%pml%blocks_y_p)) &
         call apply_direct_damping(self=self, q=q, dq=dq, block_ids=self%pml%blocks_y_p, face=PML_FACE_Y_P)
      if (allocated(self%pml%blocks_z_m)) &
         call apply_direct_damping(self=self, q=q, dq=dq, block_ids=self%pml%blocks_z_m, face=PML_FACE_Z_M)
      if (allocated(self%pml%blocks_z_p)) &
         call apply_direct_damping(self=self, q=q, dq=dq, block_ids=self%pml%blocks_z_p, face=PML_FACE_Z_P)
      return
   endif

   call select_pml_field_scales(self=self, inv_eps_scale=inv_eps_scale, inv_mu_scale=inv_mu_scale)
   ! the auxiliary fields are SELAH companions of the field stepper (#134 D5): each face reads the stage state of its
   ! companion and writes its residual into the companion's register (zeroed: the kernels write the cells only)
   if (.not.present(s)) call mpih%error_stop(msg=': the ADE-PML residual is a stage residual (the auxiliary fields '// &
                                                 'advance with the field stages): no stage given')
   do f=PML_FACE_X_M, PML_FACE_Z_P
      if (.not.self%pml_st%active(f)) cycle
      call self%pml_st%zero_rhs(f)
      q_face => self%pml_st%stage_state(f)
      dq_face => self%pml_st%rhs_register(f)
      select case(f)
      case(PML_FACE_X_M)
         call face_x(block_ids=self%pml%blocks_x_m)
      case(PML_FACE_X_P)
         call face_x(block_ids=self%pml%blocks_x_p)
      case(PML_FACE_Y_M)
         call face_y(block_ids=self%pml%blocks_y_m)
      case(PML_FACE_Y_P)
         call face_y(block_ids=self%pml%blocks_y_p)
      case(PML_FACE_Z_M)
         call face_z(block_ids=self%pml%blocks_z_m)
      case(PML_FACE_Z_P)
         call face_z(block_ids=self%pml%blocks_z_p)
      endselect
   enddo
   contains
      subroutine face_x(block_ids)
      !< The field correction and the auxiliary residual of an x face.
      integer(I4P), intent(in) :: block_ids(:) !< Blocks of the face.

      call apply_x_face_field_correction(self=self, q=q, q_face=q_face, dq=dq, block_ids=block_ids, face=f, &
                                         inv_eps_scale=inv_eps_scale, inv_mu_scale=inv_mu_scale)
      call compute_x_face_pml_rhs(self=self, q=q, q_face=q_face, dq_face=dq_face, block_ids=block_ids, face=f, &
                                  inv_eps_scale=inv_eps_scale, inv_mu_scale=inv_mu_scale,                     &
                                  exact=self%pml_st%exact_decay, lam_face=self%pml_st%decay(f)%lam)
      endsubroutine face_x

      subroutine face_y(block_ids)
      !< The field correction and the auxiliary residual of a y face.
      integer(I4P), intent(in) :: block_ids(:) !< Blocks of the face.

      call apply_y_face_field_correction(self=self, q=q, q_face=q_face, dq=dq, block_ids=block_ids, face=f, &
                                         inv_eps_scale=inv_eps_scale, inv_mu_scale=inv_mu_scale)
      call compute_y_face_pml_rhs(self=self, q=q, q_face=q_face, dq_face=dq_face, block_ids=block_ids, face=f, &
                                  inv_eps_scale=inv_eps_scale, inv_mu_scale=inv_mu_scale,                     &
                                  exact=self%pml_st%exact_decay, lam_face=self%pml_st%decay(f)%lam)
      endsubroutine face_y

      subroutine face_z(block_ids)
      !< The field correction and the auxiliary residual of a z face.
      integer(I4P), intent(in) :: block_ids(:) !< Blocks of the face.

      call apply_z_face_field_correction(self=self, q=q, q_face=q_face, dq=dq, block_ids=block_ids, face=f, &
                                         inv_eps_scale=inv_eps_scale, inv_mu_scale=inv_mu_scale)
      call compute_z_face_pml_rhs(self=self, q=q, q_face=q_face, dq_face=dq_face, block_ids=block_ids, face=f, &
                                  inv_eps_scale=inv_eps_scale, inv_mu_scale=inv_mu_scale,                     &
                                  exact=self%pml_st%exact_decay, lam_face=self%pml_st%decay(f)%lam)
      endsubroutine face_z
   endsubroutine apply_pml_fd_centered_ade

   subroutine apply_direct_damping(self, q, dq, block_ids, face)
   !< Apply diagnostic direct damping on components transverse to the selected PML normal.
   class(prism_cpu_object), intent(in)    :: self
   real(R8P),               intent(in)    :: q(1:,          &
                                               1-self%ngc:, &
                                               1-self%ngc:, &
                                               1-self%ngc:, &
                                               1:)
   real(R8P),               intent(inout) :: dq(1:,          &
                                                 1-self%ngc:, &
                                                 1-self%ngc:, &
                                                 1-self%ngc:, &
                                                 1:)
   integer(I4P),            intent(in)    :: block_ids(1:)
   integer(I4P),            intent(in)    :: face
   integer(I4P)                           :: b, cells, i, i0, j, j0, k, k0, lid, li, lj, lk
   real(R8P)                              :: alpha, center_distance, gamma, kappa, span

   span = self%pml%profile_span(face)
   do lid = 1, size(block_ids)
      b = block_ids(lid)
      select case (face)
      case (PML_FACE_X_M, PML_FACE_X_P)
         i0 = self%pml%ni_pml(1,b,face)
         cells = self%pml%ni_pml(2,b,face) - i0 + 1_I4P
         do k = 1, self%nk
            do j = 1, self%nj
               do li = 1, cells
                  i = i0 + li - 1_I4P
                  center_distance = merge(self%adam%field%emin(1,b) - self%adam%grid%domain_emin(1) + real(i - 1_I4P, R8P) * &
                                          self%adam%field%dxyz(1,b),                                                          &
                                          self%adam%grid%domain_emax(1) - self%adam%field%emax(1,b) + real(self%ni - i, R8P) * &
                                          self%adam%field%dxyz(1,b), face == PML_FACE_X_M)
                  call compute_pml_coefficients(self=self, center_distance=center_distance, span=span, gamma=gamma, alpha=alpha, &
                                                kappa=kappa)
                  dq(VAR_DY,i,j,k,b) = dq(VAR_DY,i,j,k,b) - gamma * q(VAR_DY,i,j,k,b)
                  dq(VAR_DZ,i,j,k,b) = dq(VAR_DZ,i,j,k,b) - gamma * q(VAR_DZ,i,j,k,b)
                  dq(VAR_BY,i,j,k,b) = dq(VAR_BY,i,j,k,b) - gamma * q(VAR_BY,i,j,k,b)
                  dq(VAR_BZ,i,j,k,b) = dq(VAR_BZ,i,j,k,b) - gamma * q(VAR_BZ,i,j,k,b)
               enddo
            enddo
         enddo
      case (PML_FACE_Y_M, PML_FACE_Y_P)
         j0 = self%pml%nj_pml(1,b,face)
         cells = self%pml%nj_pml(2,b,face) - j0 + 1_I4P
         do k = 1, self%nk
            do lj = 1, cells
               j = j0 + lj - 1_I4P
               center_distance = merge(self%adam%field%emin(2,b) - self%adam%grid%domain_emin(2) + real(j - 1_I4P, R8P) * &
                                       self%adam%field%dxyz(2,b),                                                          &
                                       self%adam%grid%domain_emax(2) - self%adam%field%emax(2,b) + real(self%nj - j, R8P) * &
                                       self%adam%field%dxyz(2,b), face == PML_FACE_Y_M)
               call compute_pml_coefficients(self=self, center_distance=center_distance, span=span, gamma=gamma, alpha=alpha, &
                                             kappa=kappa)
               do i = 1, self%ni
                  dq(VAR_DX,i,j,k,b) = dq(VAR_DX,i,j,k,b) - gamma * q(VAR_DX,i,j,k,b)
                  dq(VAR_DZ,i,j,k,b) = dq(VAR_DZ,i,j,k,b) - gamma * q(VAR_DZ,i,j,k,b)
                  dq(VAR_BX,i,j,k,b) = dq(VAR_BX,i,j,k,b) - gamma * q(VAR_BX,i,j,k,b)
                  dq(VAR_BZ,i,j,k,b) = dq(VAR_BZ,i,j,k,b) - gamma * q(VAR_BZ,i,j,k,b)
               enddo
            enddo
         enddo
      case (PML_FACE_Z_M, PML_FACE_Z_P)
         k0 = self%pml%nk_pml(1,b,face)
         cells = self%pml%nk_pml(2,b,face) - k0 + 1_I4P
         do lk = 1, cells
            k = k0 + lk - 1_I4P
            center_distance = merge(self%adam%field%emin(3,b) - self%adam%grid%domain_emin(3) + real(k - 1_I4P, R8P) * &
                                    self%adam%field%dxyz(3,b),                                                          &
                                    self%adam%grid%domain_emax(3) - self%adam%field%emax(3,b) + real(self%nk - k, R8P) * &
                                    self%adam%field%dxyz(3,b), face == PML_FACE_Z_M)
            call compute_pml_coefficients(self=self, center_distance=center_distance, span=span, gamma=gamma, alpha=alpha, &
                                          kappa=kappa)
            do j = 1, self%nj
               do i = 1, self%ni
                  dq(VAR_DX,i,j,k,b) = dq(VAR_DX,i,j,k,b) - gamma * q(VAR_DX,i,j,k,b)
                  dq(VAR_DY,i,j,k,b) = dq(VAR_DY,i,j,k,b) - gamma * q(VAR_DY,i,j,k,b)
                  dq(VAR_BX,i,j,k,b) = dq(VAR_BX,i,j,k,b) - gamma * q(VAR_BX,i,j,k,b)
                  dq(VAR_BY,i,j,k,b) = dq(VAR_BY,i,j,k,b) - gamma * q(VAR_BY,i,j,k,b)
               enddo
            enddo
         enddo
      endselect
   enddo
   endsubroutine apply_direct_damping

   subroutine select_pml_field_scales(self, inv_eps_scale, inv_mu_scale)
   !< Convert D/B derivatives into E/H derivatives for the current physical scaling.
   class(prism_cpu_object), intent(in)  :: self
   real(R8P),               intent(out) :: inv_eps_scale
   real(R8P),               intent(out) :: inv_mu_scale

   select case (self%physics%physical_model)
   case (ADIM_EM_PHYSICAL_MODEL, ADIM_PIC_PHYSICAL_MODEL)
      inv_eps_scale = 1._R8P
      inv_mu_scale  = 1._R8P
   case default
      inv_eps_scale = 1._R8P / EPS0
      inv_mu_scale  = 1._R8P / MU0
   endselect
   endsubroutine select_pml_field_scales

   subroutine apply_x_face_field_correction(self, q, q_face, dq, block_ids, face, inv_eps_scale, inv_mu_scale)
   class(prism_cpu_object), intent(in)    :: self
   real(R8P) :: st(-GIDEON_S_MAX:GIDEON_S_MAX) !< Contiguous stencil of one line (GIDEON's window, #159).
   real(R8P),               intent(in)    :: q(1:,          &
                                               1-self%ngc:, &
                                               1-self%ngc:, &
                                               1-self%ngc:, &
                                               1:)
   real(R8P),               intent(in)    :: q_face(1:,1:,1:,1:,1:)
   real(R8P),               intent(inout) :: dq(1:,          &
                                                 1-self%ngc:, &
                                                 1-self%ngc:, &
                                                 1-self%ngc:, &
                                                 1:)
   integer(I4P),            intent(in)    :: block_ids(1:)
   integer(I4P),            intent(in)    :: face
   real(R8P),               intent(in)    :: inv_eps_scale
   real(R8P),               intent(in)    :: inv_mu_scale
   integer(I4P)                           :: b, i, j, k, lid, li
   integer(I4P)                           :: cells
   integer(I4P)                           :: i0
   integer(I4P)                           :: s1
   real(R8P)                              :: center_distance
   real(R8P)                              :: d_field
   real(R8P)                              :: kappa
   real(R8P)                              :: span

   s1 = self%fdv_half_stencils(1)
   span = self%pml%profile_span(face)
   do lid=1, size(block_ids) !itero sul numero di blocchi che hanno PML sul lato x
      b     = block_ids(lid) !ottengo l'id globale del blocco lid-esimo di pml
      i0    = self%pml%ni_pml(1,b,face) !ottengo l'indice di cella in cui il pml inizia nel blocco lid-esimo
      cells = self%pml%ni_pml(2,b,face) - i0 + 1_I4P !calcolo il numero di celle del pml nel blocco lid-esimo
      do k=1, self%nk
         do j=1, self%nj
            do li=1, cells
               i = i0 + li - 1_I4P !ottengo l'indice globale della cella li-esima del pml nel blocco lid-esimo.
                                   ! Ho così ottenuto l'indice globale della cella in cui applicare la correzione del pml
               center_distance = merge(self%adam%field%emin(1,b) - self%adam%grid%domain_emin(1) + real(i - 1_I4P, R8P) * &
                                       self%adam%field%dxyz(1,b),                                                          &
                                       self%adam%grid%domain_emax(1) - self%adam%field%emax(1,b) + real(self%ni - i, R8P) * &
                                       self%adam%field%dxyz(1,b), face == PML_FACE_X_M)
               kappa = compute_pml_kappa(self=self, center_distance=center_distance, span=span)
               st(-s1:s1) = q(VAR_BZ,i-s1:i+s1,j,k,b)
               call gideon_fd_d1_c(order=2*s1, q=st(-s1:s1), ds=self%adam%field%dxyz(1,b), d=d_field)
               dq(VAR_DY,i,j,k,b) = dq(VAR_DY,i,j,k,b) + (1._R8P / kappa - 1._R8P) * (-d_field * inv_mu_scale)
               dq(VAR_DY,i,j,k,b) = dq(VAR_DY,i,j,k,b) + q_face(4,li,j,k,lid)
               st(-s1:s1) = q(VAR_BY,i-s1:i+s1,j,k,b)
               call gideon_fd_d1_c(order=2*s1, q=st(-s1:s1), ds=self%adam%field%dxyz(1,b), d=d_field)
               dq(VAR_DZ,i,j,k,b) = dq(VAR_DZ,i,j,k,b) + (1._R8P / kappa - 1._R8P) * (d_field * inv_mu_scale)
               dq(VAR_DZ,i,j,k,b) = dq(VAR_DZ,i,j,k,b) - q_face(3,li,j,k,lid)
               st(-s1:s1) = q(VAR_DZ,i-s1:i+s1,j,k,b)
               call gideon_fd_d1_c(order=2*s1, q=st(-s1:s1), ds=self%adam%field%dxyz(1,b), d=d_field)
               dq(VAR_BY,i,j,k,b) = dq(VAR_BY,i,j,k,b) + (1._R8P / kappa - 1._R8P) * (d_field * inv_eps_scale)
               dq(VAR_BY,i,j,k,b) = dq(VAR_BY,i,j,k,b) - q_face(2,li,j,k,lid)
               st(-s1:s1) = q(VAR_DY,i-s1:i+s1,j,k,b)
               call gideon_fd_d1_c(order=2*s1, q=st(-s1:s1), ds=self%adam%field%dxyz(1,b), d=d_field)
               dq(VAR_BZ,i,j,k,b) = dq(VAR_BZ,i,j,k,b) + (1._R8P / kappa - 1._R8P) * (-d_field * inv_eps_scale)
               dq(VAR_BZ,i,j,k,b) = dq(VAR_BZ,i,j,k,b) + q_face(1,li,j,k,lid)
            enddo
         enddo
      enddo
   enddo
   endsubroutine apply_x_face_field_correction

   subroutine apply_y_face_field_correction(self, q, q_face, dq, block_ids, face, inv_eps_scale, inv_mu_scale)
   class(prism_cpu_object), intent(in)    :: self
   real(R8P) :: st(-GIDEON_S_MAX:GIDEON_S_MAX) !< Contiguous stencil of one line (GIDEON's window, #159).
   real(R8P),               intent(in)    :: q(1:,          &
                                               1-self%ngc:, &
                                               1-self%ngc:, &
                                               1-self%ngc:, &
                                               1:)
   real(R8P),               intent(in)    :: q_face(1:,1:,1:,1:,1:)
   real(R8P),               intent(inout) :: dq(1:,          &
                                                 1-self%ngc:, &
                                                 1-self%ngc:, &
                                                 1-self%ngc:, &
                                                 1:)
   integer(I4P),            intent(in)    :: block_ids(1:)
   integer(I4P),            intent(in)    :: face
   real(R8P),               intent(in)    :: inv_eps_scale
   real(R8P),               intent(in)    :: inv_mu_scale
   integer(I4P)                           :: b, i, j, k, lid, lj
   integer(I4P)                           :: cells
   integer(I4P)                           :: j0
   integer(I4P)                           :: s1
   real(R8P)                              :: center_distance
   real(R8P)                              :: d_field
   real(R8P)                              :: kappa
   real(R8P)                              :: span

   s1 = self%fdv_half_stencils(1)
   span = self%pml%profile_span(face)
   do lid=1, size(block_ids)
      b     = block_ids(lid)
      j0    = self%pml%nj_pml(1,b,face)
      cells = self%pml%nj_pml(2,b,face) - j0 + 1_I4P
      do k=1, self%nk
         do lj=1, cells
            j = j0 + lj - 1_I4P
            center_distance = merge(self%adam%field%emin(2,b) - self%adam%grid%domain_emin(2) + real(j - 1_I4P, R8P) * &
                                    self%adam%field%dxyz(2,b),                                                          &
                                    self%adam%grid%domain_emax(2) - self%adam%field%emax(2,b) + real(self%nj - j, R8P) * &
                                    self%adam%field%dxyz(2,b), face == PML_FACE_Y_M)
            kappa = compute_pml_kappa(self=self, center_distance=center_distance, span=span)
            do i=1, self%ni
               st(-s1:s1) = q(VAR_BZ,i,j-s1:j+s1,k,b)
               call gideon_fd_d1_c(order=2*s1, q=st(-s1:s1), ds=self%adam%field%dxyz(2,b), d=d_field)
               dq(VAR_DX,i,j,k,b) = dq(VAR_DX,i,j,k,b) + (1._R8P / kappa - 1._R8P) * (d_field * inv_mu_scale)
               dq(VAR_DX,i,j,k,b) = dq(VAR_DX,i,j,k,b) - q_face(4,i,lj,k,lid)
               st(-s1:s1) = q(VAR_BX,i,j-s1:j+s1,k,b)
               call gideon_fd_d1_c(order=2*s1, q=st(-s1:s1), ds=self%adam%field%dxyz(2,b), d=d_field)
               dq(VAR_DZ,i,j,k,b) = dq(VAR_DZ,i,j,k,b) + (1._R8P / kappa - 1._R8P) * (-d_field * inv_mu_scale)
               dq(VAR_DZ,i,j,k,b) = dq(VAR_DZ,i,j,k,b) + q_face(3,i,lj,k,lid)
               st(-s1:s1) = q(VAR_DZ,i,j-s1:j+s1,k,b)
               call gideon_fd_d1_c(order=2*s1, q=st(-s1:s1), ds=self%adam%field%dxyz(2,b), d=d_field)
               dq(VAR_BX,i,j,k,b) = dq(VAR_BX,i,j,k,b) + (1._R8P / kappa - 1._R8P) * (-d_field * inv_eps_scale)
               dq(VAR_BX,i,j,k,b) = dq(VAR_BX,i,j,k,b) + q_face(2,i,lj,k,lid)
               st(-s1:s1) = q(VAR_DX,i,j-s1:j+s1,k,b)
               call gideon_fd_d1_c(order=2*s1, q=st(-s1:s1), ds=self%adam%field%dxyz(2,b), d=d_field)
               dq(VAR_BZ,i,j,k,b) = dq(VAR_BZ,i,j,k,b) + (1._R8P / kappa - 1._R8P) * (d_field * inv_eps_scale)
               dq(VAR_BZ,i,j,k,b) = dq(VAR_BZ,i,j,k,b) - q_face(1,i,lj,k,lid)
            enddo
         enddo
      enddo
   enddo
   endsubroutine apply_y_face_field_correction

   subroutine apply_z_face_field_correction(self, q, q_face, dq, block_ids, face, inv_eps_scale, inv_mu_scale)
   class(prism_cpu_object), intent(in)    :: self
   real(R8P) :: st(-GIDEON_S_MAX:GIDEON_S_MAX) !< Contiguous stencil of one line (GIDEON's window, #159).
   real(R8P),               intent(in)    :: q(1:,          &
                                               1-self%ngc:, &
                                               1-self%ngc:, &
                                               1-self%ngc:, &
                                               1:)
   real(R8P),               intent(in)    :: q_face(1:,1:,1:,1:,1:)
   real(R8P),               intent(inout) :: dq(1:,          &
                                                 1-self%ngc:, &
                                                 1-self%ngc:, &
                                                 1-self%ngc:, &
                                                 1:)
   integer(I4P),            intent(in)    :: block_ids(1:)
   integer(I4P),            intent(in)    :: face
   real(R8P),               intent(in)    :: inv_eps_scale
   real(R8P),               intent(in)    :: inv_mu_scale
   integer(I4P)                           :: b, i, j, k, lid, lk
   integer(I4P)                           :: cells
   integer(I4P)                           :: k0
   integer(I4P)                           :: s1
   real(R8P)                              :: center_distance
   real(R8P)                              :: d_field
   real(R8P)                              :: kappa
   real(R8P)                              :: span

   s1 = self%fdv_half_stencils(1)
   span = self%pml%profile_span(face)
   do lid=1, size(block_ids)
      b     = block_ids(lid)
      k0    = self%pml%nk_pml(1,b,face)
      cells = self%pml%nk_pml(2,b,face) - k0 + 1_I4P
      do lk=1, cells
         k = k0 + lk - 1_I4P
         center_distance = merge(self%adam%field%emin(3,b) - self%adam%grid%domain_emin(3) + real(k - 1_I4P, R8P) * &
                                 self%adam%field%dxyz(3,b),                                                          &
                                 self%adam%grid%domain_emax(3) - self%adam%field%emax(3,b) + real(self%nk - k, R8P) * &
                                 self%adam%field%dxyz(3,b), face == PML_FACE_Z_M)
         kappa = compute_pml_kappa(self=self, center_distance=center_distance, span=span)
         do j=1, self%nj
            do i=1, self%ni
               st(-s1:s1) = q(VAR_BY,i,j,k-s1:k+s1,b)
               call gideon_fd_d1_c(order=2*s1, q=st(-s1:s1), ds=self%adam%field%dxyz(3,b), d=d_field)
               dq(VAR_DX,i,j,k,b) = dq(VAR_DX,i,j,k,b) + (1._R8P / kappa - 1._R8P) * (-d_field * inv_mu_scale)
               dq(VAR_DX,i,j,k,b) = dq(VAR_DX,i,j,k,b) + q_face(4,i,j,lk,lid)
               st(-s1:s1) = q(VAR_BX,i,j,k-s1:k+s1,b)
               call gideon_fd_d1_c(order=2*s1, q=st(-s1:s1), ds=self%adam%field%dxyz(3,b), d=d_field)
               dq(VAR_DY,i,j,k,b) = dq(VAR_DY,i,j,k,b) + (1._R8P / kappa - 1._R8P) * (d_field * inv_mu_scale)
               dq(VAR_DY,i,j,k,b) = dq(VAR_DY,i,j,k,b) - q_face(3,i,j,lk,lid)
               st(-s1:s1) = q(VAR_DY,i,j,k-s1:k+s1,b)
               call gideon_fd_d1_c(order=2*s1, q=st(-s1:s1), ds=self%adam%field%dxyz(3,b), d=d_field)
               dq(VAR_BX,i,j,k,b) = dq(VAR_BX,i,j,k,b) + (1._R8P / kappa - 1._R8P) * (d_field * inv_eps_scale)
               dq(VAR_BX,i,j,k,b) = dq(VAR_BX,i,j,k,b) - q_face(2,i,j,lk,lid)
               st(-s1:s1) = q(VAR_DX,i,j,k-s1:k+s1,b)
               call gideon_fd_d1_c(order=2*s1, q=st(-s1:s1), ds=self%adam%field%dxyz(3,b), d=d_field)
               dq(VAR_BY,i,j,k,b) = dq(VAR_BY,i,j,k,b) + (1._R8P / kappa - 1._R8P) * (-d_field * inv_eps_scale)
               dq(VAR_BY,i,j,k,b) = dq(VAR_BY,i,j,k,b) + q_face(1,i,j,lk,lid)
            enddo
         enddo
      enddo
   enddo
   endsubroutine apply_z_face_field_correction

   subroutine compute_x_face_pml_rhs(self, q, q_face, dq_face, block_ids, face, inv_eps_scale, inv_mu_scale, exact, &
                                     lam_face)
   class(prism_cpu_object), intent(in)    :: self
   real(R8P) :: st(-GIDEON_S_MAX:GIDEON_S_MAX) !< Contiguous stencil of one line (GIDEON's window, #159).
   real(R8P),               intent(in)    :: q(1:,          &
                                               1-self%ngc:, &
                                               1-self%ngc:, &
                                               1-self%ngc:, &
                                               1:)
   real(R8P),               intent(in)    :: q_face(1:,1:,1:,1:,1:)
   real(R8P),               intent(inout) :: dq_face(1:,1:,1:,1:,1:)
   logical,                 intent(in)    :: exact                    !< Exact decay: the residual is the source alone.
   real(R8P),               intent(inout) :: lam_face(1:,1:,1:,1:,1:) !< Decay rate (written with the exact decay).
   integer(I4P),            intent(in)    :: block_ids(1:)
   integer(I4P),            intent(in)    :: face
   real(R8P),               intent(in)    :: inv_eps_scale
   real(R8P),               intent(in)    :: inv_mu_scale
   integer(I4P)                           :: b, i, j, k, lid, li
   integer(I4P)                           :: cells
   integer(I4P)                           :: i0
   integer(I4P)                           :: s1
   real(R8P)                              :: center_distance
   real(R8P)                              :: gamma
   real(R8P)                              :: alpha
   real(R8P)                              :: kappa
   real(R8P)                              :: d_field
   real(R8P)                              :: span

   s1 = self%fdv_half_stencils(1)
   span = self%pml%profile_span(face)
   do lid=1, size(block_ids)
      b     = block_ids(lid)
      i0    = self%pml%ni_pml(1,b,face)
      cells = self%pml%ni_pml(2,b,face) - i0 + 1_I4P
      do k=1, self%nk
         do j=1, self%nj
            do li=1, cells
               i     = i0 + li - 1_I4P
               center_distance = merge(self%adam%field%emin(1,b) - self%adam%grid%domain_emin(1) + real(i - 1_I4P, R8P) * &
                                       self%adam%field%dxyz(1,b),                                                          &
                                       self%adam%grid%domain_emax(1) - self%adam%field%emax(1,b) + real(self%ni - i, R8P) * &
                                       self%adam%field%dxyz(1,b), face == PML_FACE_X_M)
               call compute_pml_coefficients(self=self, center_distance=center_distance, span=span, gamma=gamma, alpha=alpha, &
                                             kappa=kappa)
               st(-s1:s1) = q(VAR_DY,i-s1:i+s1,j,k,b)
               call gideon_fd_d1_c(order=2*s1, q=st(-s1:s1), ds=self%adam%field%dxyz(1,b), d=d_field)
               if (exact) then ! the decay integrated by SELAH: the source alone, lambda for its decay=
                  lam_face(1,li,j,k,lid) = alpha + gamma / kappa
                  dq_face(1,li,j,k,lid) = gamma / kappa**2 * d_field * inv_eps_scale
               else
                  dq_face(1,li,j,k,lid) = gamma / kappa**2 * d_field * inv_eps_scale - (alpha + gamma / kappa) * q_face(1,li,j,k,lid)
               endif
               st(-s1:s1) = q(VAR_DZ,i-s1:i+s1,j,k,b)
               call gideon_fd_d1_c(order=2*s1, q=st(-s1:s1), ds=self%adam%field%dxyz(1,b), d=d_field)
               if (exact) then ! the decay integrated by SELAH: the source alone, lambda for its decay=
                  lam_face(2,li,j,k,lid) = alpha + gamma / kappa
                  dq_face(2,li,j,k,lid) = gamma / kappa**2 * d_field * inv_eps_scale
               else
                  dq_face(2,li,j,k,lid) = gamma / kappa**2 * d_field * inv_eps_scale - (alpha + gamma / kappa) * q_face(2,li,j,k,lid)
               endif
               st(-s1:s1) = q(VAR_BY,i-s1:i+s1,j,k,b)
               call gideon_fd_d1_c(order=2*s1, q=st(-s1:s1), ds=self%adam%field%dxyz(1,b), d=d_field)
               if (exact) then ! the decay integrated by SELAH: the source alone, lambda for its decay=
                  lam_face(3,li,j,k,lid) = alpha + gamma / kappa
                  dq_face(3,li,j,k,lid) = gamma / kappa**2 * d_field * inv_mu_scale
               else
                  dq_face(3,li,j,k,lid) = gamma / kappa**2 * d_field * inv_mu_scale - (alpha + gamma / kappa) * q_face(3,li,j,k,lid)
               endif
               st(-s1:s1) = q(VAR_BZ,i-s1:i+s1,j,k,b)
               call gideon_fd_d1_c(order=2*s1, q=st(-s1:s1), ds=self%adam%field%dxyz(1,b), d=d_field)
               if (exact) then ! the decay integrated by SELAH: the source alone, lambda for its decay=
                  lam_face(4,li,j,k,lid) = alpha + gamma / kappa
                  dq_face(4,li,j,k,lid) = gamma / kappa**2 * d_field * inv_mu_scale
               else
                  dq_face(4,li,j,k,lid) = gamma / kappa**2 * d_field * inv_mu_scale - (alpha + gamma / kappa) * q_face(4,li,j,k,lid)
               endif
            enddo
         enddo
      enddo
   enddo
   endsubroutine compute_x_face_pml_rhs

   subroutine compute_y_face_pml_rhs(self, q, q_face, dq_face, block_ids, face, inv_eps_scale, inv_mu_scale, exact, &
                                     lam_face)
   class(prism_cpu_object), intent(in)    :: self
   real(R8P) :: st(-GIDEON_S_MAX:GIDEON_S_MAX) !< Contiguous stencil of one line (GIDEON's window, #159).
   real(R8P),               intent(in)    :: q(1:,          &
                                               1-self%ngc:, &
                                               1-self%ngc:, &
                                               1-self%ngc:, &
                                               1:)
   real(R8P),               intent(in)    :: q_face(1:,1:,1:,1:,1:)
   real(R8P),               intent(inout) :: dq_face(1:,1:,1:,1:,1:)
   logical,                 intent(in)    :: exact                    !< Exact decay: the residual is the source alone.
   real(R8P),               intent(inout) :: lam_face(1:,1:,1:,1:,1:) !< Decay rate (written with the exact decay).
   integer(I4P),            intent(in)    :: block_ids(1:)
   integer(I4P),            intent(in)    :: face
   real(R8P),               intent(in)    :: inv_eps_scale
   real(R8P),               intent(in)    :: inv_mu_scale
   integer(I4P)                           :: b, i, j, k, lid, lj
   integer(I4P)                           :: cells
   integer(I4P)                           :: j0
   integer(I4P)                           :: s1
   real(R8P)                              :: center_distance
   real(R8P)                              :: gamma
   real(R8P)                              :: alpha
   real(R8P)                              :: kappa
   real(R8P)                              :: d_field
   real(R8P)                              :: span

   s1 = self%fdv_half_stencils(1)
   span = self%pml%profile_span(face)
   do lid=1, size(block_ids)
      b     = block_ids(lid)
      j0    = self%pml%nj_pml(1,b,face)
      cells = self%pml%nj_pml(2,b,face) - j0 + 1_I4P
      do k=1, self%nk
         do lj=1, cells
            j     = j0 + lj - 1_I4P
            center_distance = merge(self%adam%field%emin(2,b) - self%adam%grid%domain_emin(2) + real(j - 1_I4P, R8P) * &
                                    self%adam%field%dxyz(2,b),                                                          &
                                    self%adam%grid%domain_emax(2) - self%adam%field%emax(2,b) + real(self%nj - j, R8P) * &
                                    self%adam%field%dxyz(2,b), face == PML_FACE_Y_M)
            call compute_pml_coefficients(self=self, center_distance=center_distance, span=span, gamma=gamma, alpha=alpha, &
                                          kappa=kappa)
            do i=1, self%ni
               st(-s1:s1) = q(VAR_DX,i,j-s1:j+s1,k,b)
               call gideon_fd_d1_c(order=2*s1, q=st(-s1:s1), ds=self%adam%field%dxyz(2,b), d=d_field)
               if (exact) then ! the decay integrated by SELAH: the source alone, lambda for its decay=
                  lam_face(1,i,lj,k,lid) = alpha + gamma / kappa
                  dq_face(1,i,lj,k,lid) = gamma / kappa**2 * d_field * inv_eps_scale
               else
                  dq_face(1,i,lj,k,lid) = gamma / kappa**2 * d_field * inv_eps_scale - (alpha + gamma / kappa) * q_face(1,i,lj,k,lid)
               endif
               st(-s1:s1) = q(VAR_DZ,i,j-s1:j+s1,k,b)
               call gideon_fd_d1_c(order=2*s1, q=st(-s1:s1), ds=self%adam%field%dxyz(2,b), d=d_field)
               if (exact) then ! the decay integrated by SELAH: the source alone, lambda for its decay=
                  lam_face(2,i,lj,k,lid) = alpha + gamma / kappa
                  dq_face(2,i,lj,k,lid) = gamma / kappa**2 * d_field * inv_eps_scale
               else
                  dq_face(2,i,lj,k,lid) = gamma / kappa**2 * d_field * inv_eps_scale - (alpha + gamma / kappa) * q_face(2,i,lj,k,lid)
               endif
               st(-s1:s1) = q(VAR_BX,i,j-s1:j+s1,k,b)
               call gideon_fd_d1_c(order=2*s1, q=st(-s1:s1), ds=self%adam%field%dxyz(2,b), d=d_field)
               if (exact) then ! the decay integrated by SELAH: the source alone, lambda for its decay=
                  lam_face(3,i,lj,k,lid) = alpha + gamma / kappa
                  dq_face(3,i,lj,k,lid) = gamma / kappa**2 * d_field * inv_mu_scale
               else
                  dq_face(3,i,lj,k,lid) = gamma / kappa**2 * d_field * inv_mu_scale - (alpha + gamma / kappa) * q_face(3,i,lj,k,lid)
               endif
               st(-s1:s1) = q(VAR_BZ,i,j-s1:j+s1,k,b)
               call gideon_fd_d1_c(order=2*s1, q=st(-s1:s1), ds=self%adam%field%dxyz(2,b), d=d_field)
               if (exact) then ! the decay integrated by SELAH: the source alone, lambda for its decay=
                  lam_face(4,i,lj,k,lid) = alpha + gamma / kappa
                  dq_face(4,i,lj,k,lid) = gamma / kappa**2 * d_field * inv_mu_scale
               else
                  dq_face(4,i,lj,k,lid) = gamma / kappa**2 * d_field * inv_mu_scale - (alpha + gamma / kappa) * q_face(4,i,lj,k,lid)
               endif
            enddo
         enddo
      enddo
   enddo
   endsubroutine compute_y_face_pml_rhs

   subroutine compute_z_face_pml_rhs(self, q, q_face, dq_face, block_ids, face, inv_eps_scale, inv_mu_scale, exact, &
                                     lam_face)
   class(prism_cpu_object), intent(in)    :: self
   real(R8P) :: st(-GIDEON_S_MAX:GIDEON_S_MAX) !< Contiguous stencil of one line (GIDEON's window, #159).
   real(R8P),               intent(in)    :: q(1:,          &
                                               1-self%ngc:, &
                                               1-self%ngc:, &
                                               1-self%ngc:, &
                                               1:)
   real(R8P),               intent(in)    :: q_face(1:,1:,1:,1:,1:)
   real(R8P),               intent(inout) :: dq_face(1:,1:,1:,1:,1:)
   logical,                 intent(in)    :: exact                    !< Exact decay: the residual is the source alone.
   real(R8P),               intent(inout) :: lam_face(1:,1:,1:,1:,1:) !< Decay rate (written with the exact decay).
   integer(I4P),            intent(in)    :: block_ids(1:)
   integer(I4P),            intent(in)    :: face
   real(R8P),               intent(in)    :: inv_eps_scale
   real(R8P),               intent(in)    :: inv_mu_scale
   integer(I4P)                           :: b, i, j, k, lid, lk
   integer(I4P)                           :: cells
   integer(I4P)                           :: k0
   integer(I4P)                           :: s1
   real(R8P)                              :: center_distance
   real(R8P)                              :: gamma
   real(R8P)                              :: alpha
   real(R8P)                              :: kappa
   real(R8P)                              :: d_field
   real(R8P)                              :: span

   s1 = self%fdv_half_stencils(1)
   span = self%pml%profile_span(face)
   do lid=1, size(block_ids)
      b     = block_ids(lid)
      k0    = self%pml%nk_pml(1,b,face)
      cells = self%pml%nk_pml(2,b,face) - k0 + 1_I4P
      do lk=1, cells
         k     = k0 + lk - 1_I4P
         center_distance = merge(self%adam%field%emin(3,b) - self%adam%grid%domain_emin(3) + real(k - 1_I4P, R8P) * &
                                 self%adam%field%dxyz(3,b),                                                          &
                                 self%adam%grid%domain_emax(3) - self%adam%field%emax(3,b) + real(self%nk - k, R8P) * &
                                 self%adam%field%dxyz(3,b), face == PML_FACE_Z_M)
         call compute_pml_coefficients(self=self, center_distance=center_distance, span=span, gamma=gamma, alpha=alpha, &
                                       kappa=kappa)
         do j=1, self%nj
            do i=1, self%ni
               st(-s1:s1) = q(VAR_DX,i,j,k-s1:k+s1,b)
               call gideon_fd_d1_c(order=2*s1, q=st(-s1:s1), ds=self%adam%field%dxyz(3,b), d=d_field)
               if (exact) then ! the decay integrated by SELAH: the source alone, lambda for its decay=
                  lam_face(1,i,j,lk,lid) = alpha + gamma / kappa
                  dq_face(1,i,j,lk,lid) = gamma / kappa**2 * d_field * inv_eps_scale
               else
                  dq_face(1,i,j,lk,lid) = gamma / kappa**2 * d_field * inv_eps_scale - (alpha + gamma / kappa) * q_face(1,i,j,lk,lid)
               endif
               st(-s1:s1) = q(VAR_DY,i,j,k-s1:k+s1,b)
               call gideon_fd_d1_c(order=2*s1, q=st(-s1:s1), ds=self%adam%field%dxyz(3,b), d=d_field)
               if (exact) then ! the decay integrated by SELAH: the source alone, lambda for its decay=
                  lam_face(2,i,j,lk,lid) = alpha + gamma / kappa
                  dq_face(2,i,j,lk,lid) = gamma / kappa**2 * d_field * inv_eps_scale
               else
                  dq_face(2,i,j,lk,lid) = gamma / kappa**2 * d_field * inv_eps_scale - (alpha + gamma / kappa) * q_face(2,i,j,lk,lid)
               endif
               st(-s1:s1) = q(VAR_BX,i,j,k-s1:k+s1,b)
               call gideon_fd_d1_c(order=2*s1, q=st(-s1:s1), ds=self%adam%field%dxyz(3,b), d=d_field)
               if (exact) then ! the decay integrated by SELAH: the source alone, lambda for its decay=
                  lam_face(3,i,j,lk,lid) = alpha + gamma / kappa
                  dq_face(3,i,j,lk,lid) = gamma / kappa**2 * d_field * inv_mu_scale
               else
                  dq_face(3,i,j,lk,lid) = gamma / kappa**2 * d_field * inv_mu_scale - (alpha + gamma / kappa) * q_face(3,i,j,lk,lid)
               endif
               st(-s1:s1) = q(VAR_BY,i,j,k-s1:k+s1,b)
               call gideon_fd_d1_c(order=2*s1, q=st(-s1:s1), ds=self%adam%field%dxyz(3,b), d=d_field)
               if (exact) then ! the decay integrated by SELAH: the source alone, lambda for its decay=
                  lam_face(4,i,j,lk,lid) = alpha + gamma / kappa
                  dq_face(4,i,j,lk,lid) = gamma / kappa**2 * d_field * inv_mu_scale
               else
                  dq_face(4,i,j,lk,lid) = gamma / kappa**2 * d_field * inv_mu_scale - (alpha + gamma / kappa) * q_face(4,i,j,lk,lid)
               endif
            enddo
         enddo
      enddo
   enddo
   endsubroutine compute_z_face_pml_rhs

   pure subroutine compute_pml_coefficients(self, center_distance, span, gamma, alpha, kappa)
   !< Return the face-local ADE-PML coefficients for the supported variants.
   implicit none
   class(prism_cpu_object), intent(in) :: self
   real(R8P),               intent(in) :: center_distance
   real(R8P),               intent(in) :: span
   real(R8P),               intent(out):: gamma
   real(R8P),               intent(out):: alpha
   real(R8P),               intent(out):: kappa
   real(R8P)                           :: depth
   real(R8P)                           :: distance_to_outer
   integer(I4P), parameter             :: CFS_PROFILE_EXPONENT = 2_I4P

   if (span < 0._R8P) then
      gamma = 0._R8P
      alpha = 0._R8P
      kappa = 1._R8P
      return
   endif

   gamma = 0._R8P
   alpha = 0._R8P
   kappa = 1._R8P

   select case (trim(self%pml%pml_type))
   case ('CLASSIC', 'CLASSIC_DIRECT')
      if (span > 0._R8P) then
         depth = 1._R8P - center_distance / span
      else
         depth = 1._R8P
      endif
      depth = max(0._R8P, min(1._R8P, depth))
      gamma = self%pml%gamma_max * depth**self%pml%gamma_exponent
   case ('BERMUDEZ')
      if (span > 0._R8P) then
         depth = 1._R8P - center_distance / span
         distance_to_outer = self%pml%width * center_distance / span + self%pml%bermudez_eps
      else
         depth = 1._R8P
         distance_to_outer = self%pml%bermudez_eps
      endif
      depth = max(0._R8P, min(1._R8P, depth))
      gamma = self%pml%beta / distance_to_outer**self%pml%gamma_exponent
   case ('CFS')
      if (span > 0._R8P) then
         depth = 1._R8P - center_distance / span
      else
         depth = 1._R8P
      endif
      depth = max(0._R8P, min(1._R8P, depth))
      gamma = self%pml%gamma_max * depth**CFS_PROFILE_EXPONENT
      alpha = self%pml%alpha_min + (self%pml%alpha_max - self%pml%alpha_min) * (1._R8P - depth)**CFS_PROFILE_EXPONENT
      kappa = 1._R8P + (self%pml%k_max - 1._R8P) * depth**CFS_PROFILE_EXPONENT
   case default
      gamma = 0._R8P
   endselect
   endsubroutine compute_pml_coefficients

   pure real(R8P) function compute_pml_kappa(self, center_distance, span) result(kappa)
   class(prism_cpu_object), intent(in) :: self
   real(R8P),               intent(in) :: center_distance
   real(R8P),               intent(in) :: span
   real(R8P)                           :: gamma
   real(R8P)                           :: alpha

   call compute_pml_coefficients(self=self, center_distance=center_distance, span=span, gamma=gamma, alpha=alpha, kappa=kappa)
   endfunction compute_pml_kappa

   subroutine compute_residuals_fv_centered(self, q, dq, s, flux_register)
   !< Compute residuals of equation, space operator, centered finite volume schemes.
   class(prism_cpu_object),     intent(inout)                    :: self                      !< The equation.
   real(R8P) :: sf(1-GIDEON_S_MAX:GIDEON_S_MAX) !< Contiguous face stencil of one line (GIDEON's window, #159).
   real(R8P),                   intent(inout)                    :: q(1:,       &
                                                                    1-self%ngc:,&
                                                                    1-self%ngc:,&
                                                                    1-self%ngc:,&
                                                                    1:)                       !< Conservative variables.
   real(R8P),                   intent(inout)                    :: dq(1:,       &
                                                                     1-self%ngc:,&
                                                                     1-self%ngc:,&
                                                                     1-self%ngc:,&
                                                                     1:)                      !< Residuals.
   integer(I4P),                intent(in),    optional         :: s                          !< Stage counter.
   class(flux_register_object), intent(inout), optional         :: flux_register              !< Forest's flux register; FV reflux.
   integer(I4P)                                                 :: i,j,k,b,d,v                !< Counter
   integer(I4P)                                                 :: stage_idx                  !< Integrator stage index.
   real(R8P), parameter                                         :: sir(3,3) = reshape([1._R8P,0._R8P,0._R8P,  &
                                                                                       0._R8P,1._R8P,0._R8P,  &
                                                                                       0._R8P,0._R8P,1._R8P], &
                                                                                       [3,3]) !< Direction versor, real.
   real(R8P)                                                    :: chi_wave2
   logical                                                      :: use_rho

   ! Capture stage BEFORE the associate block rebinds `s` to the
   ! reconstruction stencil half-width. The inter-realm FV reflux hook
   ! below needs the stage index to address `forest_flux_register`'s
   ! per-stage accumulators.
   if (present(s)) then
      stage_idx = s
   else
      stage_idx = 0_I4P
   endif

   if (present(s)) then
      call self%update_ghost(q=q, s=s)
   else
      call self%update_ghost(q=q)
   endif
   use_rho = is_pic_model(self%physics%physical_model) .and. self%fv_add_phi_damping
   chi_wave2 = self%physics%chi * C0
   if (self%physics%physical_model == ADIM_EM_PHYSICAL_MODEL .or. &
       self%physics%physical_model == ADIM_PIC_PHYSICAL_MODEL) chi_wave2 = self%physics%chi
   chi_wave2 = chi_wave2 * chi_wave2
   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, ngc=>self%ngc, nv_c=>self%nv_c,blocks_number=>self%blocks_number, &
             dxyz=>self%adam%field%dxyz, flxyz_c=>self%flxyz_c, flx_f=>self%flx_f, fly_f=>self%fly_f, flz_f=>self%flz_f,        &
             s=>self%fdv_half_stencils(1),                                                                            &
             var_Jx=>self%physics%var_Jx, var_Jy=>self%physics%var_Jy, var_Jz=>self%physics%var_Jz, chi=>self%physics%chi,      &
             alpha=>self%physics%alpha)
   if (blocks_number > 0) then
      ! compute fluxes at cell centers
      do b=1, blocks_number
      do k=1-ngc, nk+ngc
      do j=1-ngc, nj+ngc
      do i=1-ngc, ni+ngc
         do d=1,3 ! x, y, z
            call compute_fluxes_maxwell(sir=sir(:,d),q=q(:,i,j,k,b),f=flxyz_c(:,1,d,i,j,k,b),chi=chi)
         enddo
      enddo
      enddo
      enddo
      enddo
      ! reconstruct fluxes at cell faces
      d = 1
      do b=1, blocks_number
      do k=1, nk
      do j=1, nj
      do i=0, ni
         do v=1, nv_c
            sf(1-s:s) = flxyz_c(v,1,d,1+i-s:i+s,j,k,b)
            call gideon_fv_face_c(order=2*s, q=sf(1-s:s), f=flx_f(v,i,j,k,b))
         enddo
      enddo
      enddo
      enddo
      enddo
      d = 2
      do b=1, blocks_number
      do k=1, nk
      do j=0, nj
      do i=1, ni
         do v=1, nv_c
            sf(1-s:s) = flxyz_c(v,1,d,i,1+j-s:j+s,k,b)
            call gideon_fv_face_c(order=2*s, q=sf(1-s:s), f=fly_f(v,i,j,k,b))
         enddo
      enddo
      enddo
      enddo
      enddo
      d = 3
      do b=1, blocks_number
      do k=0, nk
      do j=1, nj
      do i=1, ni
         do v=1, nv_c
            sf(1-s:s) = flxyz_c(v,1,d,i,j,1+k-s:k+s,b)
            call gideon_fv_face_c(order=2*s, q=sf(1-s:s), f=flz_f(v,i,j,k,b))
         enddo
      enddo
      enddo
      enddo
      enddo
      ! Inter-realm seam flux accumulation.
      !
      ! After face fluxes are reconstructed, before the conservative
      ! update consumes them, walk every (block, fec) pair and check the
      ! per-realm signed register lookup. Non-zero entries name a seam
      ! face: pack the corresponding flux skin from `flx_f`/`fly_f`/
      ! `flz_f` into the register's `(nv, nface_cells)` accumulator
      ! shape, then dispatch by sign (+ = coarse side → F_coarse, − =
      ! fine side → F_fine_sum). Symmetric mirror seams produce equal
      ! coarse/fine fluxes → end-of-step reflux is round-off zero by
      ! expectation and the FD-centered case is unreachable here (the
      ! hook only fires for fv_centered).
      !
      ! Every RK stage accumulates, weighted by its SSP coefficient beta_s: the single
      ! end-of-step register bucket then holds sum_s beta_s F_s, exactly the flux the
      ! committed update q + dt sum_s beta_s dq_s used, and the end-of-step reflux
      ! restores conservation to round-off (the AMReX non-subcycled flux register;
      ! ported from FLUME, issue #35 P5). The former final-substage-only gate stored
      ! F_K alone, which cannot cancel the seam mismatch of a multi-stage scheme. The
      ! weight is the stepper's (ts%stage_weight); the staged forest path is SSP-only.
      if (present(flux_register) .and. stage_idx >= 1_I4P &
                                  .and. allocated(self%adam%maps%inter_realm_face_register_index)) then
         if (flux_register%nfaces > 0_I4P) then
            call accumulate_seam_fluxes_fv(self, ni, nj, nk, nv_c, blocks_number, self%ts%stage_weight(stage_idx), flux_register)
         endif
      endif
      ! compute fluxes difference for RHS, dF/ds = (F(i+1/2)-F(i-1/2))/Ds
      do b=1,blocks_number
      do k=1,nk
      do j=1,nj
      do i=1,ni
         do v=1, nv_c
            dq(v,i,j,k,b) = - (flx_f(v,i,j,k,b) - flx_f(v,i-1,j,k,b)) / dxyz(1,b) &
                            - (fly_f(v,i,j,k,b) - fly_f(v,i,j-1,k,b)) / dxyz(2,b) &
                            - (flz_f(v,i,j,k,b) - flz_f(v,i,j,k-1,b)) / dxyz(3,b)
         enddo
         ! J sources
         dq(VAR_DX,i,j,k,b) = dq(VAR_DX,i,j,k,b) - q(var_Jx,i,j,k,b)
         dq(VAR_DY,i,j,k,b) = dq(VAR_DY,i,j,k,b) - q(var_Jy,i,j,k,b)
         dq(VAR_DZ,i,j,k,b) = dq(VAR_DZ,i,j,k,b) - q(var_Jz,i,j,k,b)
         if (use_rho) dq(self%fv_ivar_phi,i,j,k,b) = dq(self%fv_ivar_phi,i,j,k,b) + chi_wave2 * q(self%nv,i,j,k,b)
         if (self%fv_add_phi_damping) dq(self%fv_ivar_phi,i,j,k,b) = dq(self%fv_ivar_phi,i,j,k,b) - &
                                                                     alpha * q(self%fv_ivar_phi,i,j,k,b)
         if (self%fv_add_psi_damping) dq(self%fv_ivar_psi,i,j,k,b) = dq(self%fv_ivar_psi,i,j,k,b) - &
                                                                     alpha * q(self%fv_ivar_psi,i,j,k,b)
      enddo
      enddo
      enddo
      enddo
   endif
   endassociate
   endsubroutine compute_residuals_fv_centered

   subroutine accumulate_seam_fluxes_fv(self, ni, nj, nk, nv_c, blocks_number, weight, flux_register)
   !< Accumulate the face fluxes of one RK stage, weighted by the stage's SSP
   !< coefficient `weight = beta_s`, on the seam faces of the FV-centered scheme.
   !<
   !< Walks every (block, fec) pair and, for non-zero entries in
   !< `self%adam%maps%inter_realm_face_register_index(b, fec)`, packs
   !< the appropriate `flx_f`/`fly_f`/`flz_f` face skin into a
   !< `(nv, nface_cells)` slab and routes it to the right register
   !< accumulator: positive index → coarse side → `accumulate_coarse_flux`,
   !< negative index → fine side → `accumulate_fine_flux`. The call site
   !< fires at every stage, so the register sums the stage fluxes into the
   !< step flux `sum_s beta_s F_s` of both sides.
   !<
   !< The register accumulators are sized `(nv, nface_cells, 1)` under
   !< α.r1 (M2 reshape) with the full state-vector width `nv` (set at
   !< `register_face` time from `realm%adam%field%nv`). The FV scheme
   !< only fills the conservative slice `1:nv_c` of the flux arrays;
   !< the remaining rows are left at zero in `flux_slab` so the
   !< register's `F_coarse - F_fine_sum` correction is identically zero
   !< outside the conservative variables. The third-axis index passed
   !< to `accumulate_*_flux` is hardcoded to `1` (collapsed register).
   !<
   !< For a same-resolution mirror seam (rmf-2realm), each coarse and fine side
   !< carries an identical end-of-step flux; `F_coarse - F_fine_sum` is round-off
   !< zero in expectation and the downstream q-correction is a no-op. For a true
   !< 2:1 intra-realm AMR jump (#13 §7.5 M3) the coarse and fine sides differ:
   !<
   !<   * Coarse side (`sgn_idx > 0`): packs its full `nface_cells`-cell face skin
   !<     directly — the linear index `c` runs (inner axis fastest, outer axis
   !<     slowest) over the coarse cells, exactly as before.
   !<   * Fine side (`sgn_idx < 0`): each of the `ratio/2` (4 in 3D) fine blocks
   !<     covers ONE quadrant of the coarse face. Its `nj*nk` fine-face cells are
   !<     2:1-restricted (2x2 conservative average) onto the `(nj/2)*(nk/2)` coarse
   !<     cells of that quadrant, written into the coarse-skin-shaped slab at the
   !<     quadrant offset (zero elsewhere), then accumulated. The quadrant offset
   !<     is read from `maps%amr_seam_quadrant`, precomputed at registration from
   !<     the two blocks' Morton codes (issue #28 D2 — the coarse partner may
   !<     live on another rank, so its geometry is not readable here). The fine
   !<     blocks' `accumulate_fine_flux` calls sum into disjoint quadrants, so
   !<     `F_fine_sum` ends up holding the area-averaged fine flux over the WHOLE
   !<     coarse face, matching `F_coarse`'s shape for the Berger-Colella delta.
   !<
   !< Conservative 2:1 averaging (arithmetic mean of the 2x2 fine sub-faces) is the
   !< correct restriction for a face FLUX (Berger-Colella 1989 §4; Olivares 2019
   !< Eq. 26-27): the coarse-face flux equals the average of the fine-face fluxes
   !< covering it, so the telescoping `∮F·n` across the seam cancels to round-off.
   !<
   !< The FD-centered case does not reach this routine (different residual target).
   class(prism_cpu_object),     intent(inout) :: self            !< The realm.
   integer(I4P),                intent(in)    :: ni, nj, nk      !< Interior cell counts.
   integer(I4P),                intent(in)    :: nv_c            !< Number of conservative variables.
   integer(I4P),                intent(in)    :: blocks_number   !< Number of local blocks.
   real(R8P),                   intent(in)    :: weight          !< Stage weight, the SSP coefficient beta_s.
   class(flux_register_object), intent(inout) :: flux_register   !< Forest's flux register.
   integer(I4P)                               :: sgn_idx         !< Signed register index for (b, fec).
   integer(I4P)                               :: face_idx        !< |sgn_idx| → register face.
   integer(I4P)                               :: nv_reg          !< Register state-vector width.
   integer(I4P)                               :: nface_cells     !< Coarse-face skin cell count.
   integer(I4P)                               :: fec, b          !< Face, block counters.
   integer(I4P)                               :: inner_n, outer_n   !< Coarse cell counts along tangential axes.
   integer(I4P)                               :: ioff, joff      !< Fine-block quadrant offset (inner,outer) ∈ {0,1}.
   real(R8P), allocatable                     :: flux_slab(:,:)  !< Coarse-skin-shaped contribution.

   do b=1, blocks_number
      do fec=1, 6
         sgn_idx = self%adam%maps%inter_realm_face_register_index(b, fec)
         if (sgn_idx == 0_I4P) cycle
         face_idx = abs(sgn_idx)
         if (face_idx > flux_register%nfaces) cycle
         if (.not. allocated(flux_register%face(face_idx)%F_coarse)) cycle
         nv_reg      = size(flux_register%face(face_idx)%F_coarse, dim=1)
         nface_cells = flux_register%face(face_idx)%nface_cells
         if (allocated(flux_slab)) deallocate(flux_slab)
         allocate(flux_slab(1:nv_reg, 1:nface_cells))
         flux_slab = 0._R8P
         ! Tangential axes per face (inner fastest in the linear index c):
         ! x-faces (1,2): inner=y(2), outer=z(3); y-faces (3,4): inner=x(1),
         ! outer=z(3); z-faces (5,6): inner=x(1), outer=y(2).
         select case (fec)
         case (1_I4P, 2_I4P) ; inner_n = nj ; outer_n = nk
         case (3_I4P, 4_I4P) ; inner_n = ni ; outer_n = nk
         case (5_I4P, 6_I4P) ; inner_n = ni ; outer_n = nj
         case default ; cycle
         end select

         if (sgn_idx > 0_I4P) then
            ! Coarse side: pack the full face skin directly.
            call pack_coarse_face(self, fec, ni, nj, nk, nv_c, b, inner_n, outer_n, flux_slab)
            call flux_register%accumulate_coarse_flux(face_index=face_idx, stage=1_I4P, flux_face=weight*flux_slab)
         elseif (flux_register%face(face_idx)%seam_kind == SEAM_KIND_INTER_REALM) then
            ! Fine side of an inter-realm mirror seam (same resolution): the skin is accumulated unrestricted (issue #52
            ! P0; the FLUME twin of #37) into every register face it overlaps (issue #51: the blocks of the two realms
            ! need not line up, so the skin is this block's, not the register face's). The quadrant table is allocated
            ! whenever the forest has a register, so the 2:1 branch below would restrict this skin too: 2x2 averages
            ! written into a quarter of the coarse skin, measured F_coarse - F_fine_sum = 0.24 at step 1 on an FV mirror
            ! split.
            if (allocated(flux_slab)) deallocate(flux_slab)
            allocate(flux_slab(1:nv_reg, 1:inner_n*outer_n))
            flux_slab = 0._R8P
            call pack_coarse_face(self, fec, ni, nj, nk, nv_c, b, inner_n, outer_n, flux_slab)
            associate(mp => self%adam%maps)
               call flux_register%accumulate_fine_overlaps(                                                          &
                  overlaps=mp%seam_overlap(:, mp%seam_overlap_start(b, fec):mp%seam_overlap_start(b, fec) +           &
                                              mp%seam_overlap_count(b, fec) - 1_I4P),                               &
                  inner_n=inner_n, skin=flux_slab, weight=weight)
            endassociate
         else
            ! Fine side: 2:1-restrict this fine block's face into its quadrant of
            ! the coarse skin. Quadrant offsets are PRECOMPUTED at registration
            ! from the two blocks' Morton codes (issue #28 D2): the register's
            ! `coarse_block` is an owner-rank-LOCAL index, so deriving the
            ! quadrant from that block's emin/emax here would read an unrelated
            ! local block's geometry whenever the coarse partner lives on
            ! another rank.
            if (allocated(self%adam%maps%amr_seam_quadrant)) then
               ioff = self%adam%maps%amr_seam_quadrant(1, b, fec)
               joff = self%adam%maps%amr_seam_quadrant(2, b, fec)
            else
               ioff = 0_I4P ; joff = 0_I4P
            endif
            call restrict_fine_face(self, fec, ni, nj, nk, nv_c, b, inner_n, outer_n, ioff, joff, flux_slab)
            call flux_register%accumulate_fine_flux(face_index=face_idx, stage=1_I4P, flux_face=weight*flux_slab)
         endif
      enddo
   enddo
   if (allocated(flux_slab)) deallocate(flux_slab)

   contains
      subroutine pack_coarse_face(self, fec, ni, nj, nk, nv_c, b, inner_n, outer_n, slab)
      !< Pack a coarse block's face skin into `slab(1:nv, 1:inner_n*outer_n)`,
      !< inner axis fastest. Conservative slice `1:nv_c` only; rest left zero.
      class(prism_cpu_object), intent(in)    :: self
      integer(I4P),            intent(in)    :: fec, ni, nj, nk, nv_c, b
      integer(I4P),            intent(in)    :: inner_n, outer_n
      real(R8P),               intent(inout) :: slab(:,:)
      integer(I4P)                           :: i, j, k, v, c

      c = 0_I4P
      select case (fec)
      case (1_I4P) ; do k=1,nk ; do j=1,nj ; c=c+1 ; do v=1,nv_c ; slab(v,c)=self%flx_f(v,0_I4P,j,k,b) ; enddo ; enddo ; enddo
      case (2_I4P) ; do k=1,nk ; do j=1,nj ; c=c+1 ; do v=1,nv_c ; slab(v,c)=self%flx_f(v,ni,j,k,b)   ; enddo ; enddo ; enddo
      case (3_I4P) ; do k=1,nk ; do i=1,ni ; c=c+1 ; do v=1,nv_c ; slab(v,c)=self%fly_f(v,i,0_I4P,k,b) ; enddo ; enddo ; enddo
      case (4_I4P) ; do k=1,nk ; do i=1,ni ; c=c+1 ; do v=1,nv_c ; slab(v,c)=self%fly_f(v,i,nj,k,b)   ; enddo ; enddo ; enddo
      case (5_I4P) ; do j=1,nj ; do i=1,ni ; c=c+1 ; do v=1,nv_c ; slab(v,c)=self%flz_f(v,i,j,0_I4P,b) ; enddo ; enddo ; enddo
      case (6_I4P) ; do j=1,nj ; do i=1,ni ; c=c+1 ; do v=1,nv_c ; slab(v,c)=self%flz_f(v,i,j,nk,b)   ; enddo ; enddo ; enddo
      end select
      if (c /= inner_n*outer_n) &
         call mpih%error_stop(msg='prism_cpu_object: FV coarse seam-flux pack count != nface_cells')
      endsubroutine pack_coarse_face

      subroutine restrict_fine_face(self, fec, ni, nj, nk, nv_c, b, inner_n, outer_n, ioff, joff, slab)
      !< Pack fine block `b`'s tangential face flux into a raw (nv_c, inner_n,
      !< outer_n) array, then delegate the 2:1 restriction to the pure module
      !< helper `restrict_fine_face_to_quadrant`. `slab` is the coarse-skin slab;
      !< only this block's (ioff,joff) quadrant is written.
      class(prism_cpu_object), intent(in)    :: self
      integer(I4P),            intent(in)    :: fec, ni, nj, nk, nv_c, b
      integer(I4P),            intent(in)    :: inner_n, outer_n, ioff, joff
      real(R8P),               intent(inout) :: slab(:,:)
      real(R8P)                              :: fine_face(1:nv_c, 1:inner_n, 1:outer_n)
      integer(I4P)                           :: fi, fo
      integer(I4P)                           :: ratios(2) !< Refinement ratios of the tangential axes (issue #46).

      do fo = 1_I4P, outer_n
         do fi = 1_I4P, inner_n
            fine_face(1:nv_c, fi, fo) = fine_face_cell(self, fec, ni, nj, nk, nv_c, b, fi, fo)
         enddo
      enddo
      ratios = face_tangential_ratios(fec=fec, refine_ratio=self%adam%maps%refine_ratio)
      call restrict_fine_face_to_quadrant(fine_face=fine_face, inner_n=inner_n, outer_n=outer_n, &
                                          ioff=ioff, joff=joff, slab=slab, inner_ratio=ratios(1), outer_ratio=ratios(2))
      endsubroutine restrict_fine_face

      function fine_face_cell(self, fec, ni, nj, nk, nv_c, b, fi, fo) result(val)
      !< Conservative-slice face flux at fine-block cell (inner=fi, outer=fo) on
      !< face `fec` of block `b`. Maps (fi,fo) onto the face's (i,j,k) per fec.
      class(prism_cpu_object), intent(in) :: self
      integer(I4P),            intent(in) :: fec, ni, nj, nk, nv_c, b, fi, fo
      real(R8P)                           :: val(1:nv_c)

      select case (fec)
      case (1_I4P) ; val(1:nv_c) = self%flx_f(1:nv_c, 0_I4P, fi, fo, b)   ! -x: inner=j, outer=k
      case (2_I4P) ; val(1:nv_c) = self%flx_f(1:nv_c, ni,    fi, fo, b)   ! +x
      case (3_I4P) ; val(1:nv_c) = self%fly_f(1:nv_c, fi, 0_I4P, fo, b)   ! -y: inner=i, outer=k
      case (4_I4P) ; val(1:nv_c) = self%fly_f(1:nv_c, fi, nj,    fo, b)   ! +y
      case (5_I4P) ; val(1:nv_c) = self%flz_f(1:nv_c, fi, fo, 0_I4P, b)   ! -z: inner=i, outer=j
      case (6_I4P) ; val(1:nv_c) = self%flz_f(1:nv_c, fi, fo, nk,    b)   ! +z
      case default ; val(1:nv_c) = 0._R8P
      end select
      endfunction fine_face_cell
   endsubroutine accumulate_seam_fluxes_fv

   subroutine compute_residuals_weno(self, q, dq, s, flux_register)
   !< Compute residuals of equation, space operator, WENO schemes.
   class(prism_cpu_object),     intent(inout)                   :: self          !< The equation.
   real(R8P),                   intent(inout)                   :: q(1:,         &
                                                                     1-self%ngc:,&
                                                                     1-self%ngc:,&
                                                                     1-self%ngc:,&
                                                                     1:)         !< Conservative variables.
   real(R8P),                   intent(inout)                   :: dq(1:,         &
                                                                      1-self%ngc:,&
                                                                      1-self%ngc:,&
                                                                      1-self%ngc:,&
                                                                      1:)        !< Residuals.
   integer(I4P),                intent(in),    optional         :: s             !< Stage counter.
   class(flux_register_object), intent(inout), optional         :: flux_register !< Flux register.
   real(R8P)                                                    :: chi_wave2
   logical                                                      :: use_rho

   if (present(s)) then
      call self%update_ghost(q=q, s=s)
   else
      call self%update_ghost(q=q)
   endif
   use_rho = is_pic_model(self%physics%physical_model)
   chi_wave2 = self%physics%chi
   if (.not. is_adim_model(self%physics%physical_model)) chi_wave2 = chi_wave2 * C0
   chi_wave2 = chi_wave2 * chi_wave2
   !call self%integrate_eikonal_coils(q=q)
   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, ngc=>self%ngc, nv=>self%nv, nv_c=>self%nv_c,blocks_number=>self%blocks_number,&
             dx=>self%adam%field%dxyz(1,:), dy=>self%adam%field%dxyz(2,:), dz=>self%adam%field%dxyz(3,:),                         &
             flx=>self%flxyz_c(:,1,1,:,:,:,:), fly=>self%flxyz_c(:,1,2,:,:,:,:), flz=>self%flxyz_c(:,1,3,:,:,:,:),                &
             weno_s=>self%weno%S, weno_eps=>self%weno%eps, weno_sigma=>self%weno%sigma,                                           &
             var_Jx=>self%physics%var_Jx, var_Jy=>self%physics%var_Jy, var_Jz=>self%physics%var_Jz, chi=>self%physics%chi,        &
             evmax=>self%physics%evmax, erw=>self%physics%erw, elw=>self%physics%elw)

   if (blocks_number > 0) then
      call compute_fluxes_convective_weno(dir=1,blocks_number=blocks_number,ni=ni,nj=nj,nk=nk,ngc=ngc,nv_c=nv_c,               &
                                     weno_s=weno_S,weno_eps=weno_eps,weno_sigma=weno_sigma,evmax=evmax,erw=erw,elw=elw,chi=chi,&
                                     q=q,fluxes=flx)
      call compute_fluxes_convective_weno(dir=2,blocks_number=blocks_number,ni=ni,nj=nj,nk=nk,ngc=ngc,nv_c=nv_c,               &
                                     weno_s=weno_S,weno_eps=weno_eps,weno_sigma=weno_sigma,evmax=evmax,erw=erw,elw=elw,chi=chi,&
                                     q=q,fluxes=fly)
      call compute_fluxes_convective_weno(dir=3,blocks_number=blocks_number,ni=ni,nj=nj,nk=nk,ngc=ngc,nv_c=nv_c,               &
                                     weno_s=weno_S,weno_eps=weno_eps,weno_sigma=weno_sigma,evmax=evmax,erw=erw,elw=elw,chi=chi,&
                                     q=q,fluxes=flz)
      call compute_fluxes_difference(blocks_number=blocks_number, ni=ni, nj=nj, nk=nk, ngc=ngc, nv_c=nv_c, &
                                     var_Jx=var_Jx, var_Jy=var_Jy, var_Jz=var_Jz,                          &
                                     phi_ivar=self%fv_ivar_phi, psi_ivar=self%fv_ivar_psi,                &
                                     rho_ivar=self%nv, use_rho=use_rho, chi_wave2=chi_wave2,              &
                                     alpha=self%physics%alpha,                                            &
                                     dx=dx, dy=dy, dz=dz, flx=flx, fly=fly, flz=flz, dq=dq, q=q)
   endif
   endassociate
   endsubroutine compute_residuals_weno

   function pic_box(self) result(bx)
   !< The particles' companion box: the active particles, every component (q_pic(8, capacity)).
   class(prism_cpu_object), intent(in) :: self !< The equation.
   type(box)                           :: bx   !< Box.

   bx = box_interior(lb=[1_I4P, 1_I4P], ub=[PIC_VARIABLES, self%pic%particle_number], ngc=0_I4P, components=.true.)
   endfunction pic_box

   subroutine pic_begin_step(self)
   !< Open the step of the particles' companion (#134 D5).
   class(prism_cpu_object), intent(inout) :: self !< The equation.

   call self%pic_st%begin_step(pic_box(self), self%q_pic)
   endsubroutine pic_begin_step

   subroutine pic_begin_stage(self, k, up)
   !< Open stage k of the particles' companion: SELAH builds the particles' stage state, `up`.
   class(prism_cpu_object), intent(inout) :: self    !< The equation.
   integer(I4P),            intent(in)    :: k       !< Stage.
   real(R8P), pointer,      intent(out)   :: up(:,:) !< Particles' stage state.

   call self%pic_st%begin_stage(k, pic_box(self), self%time%dt, self%q_pic)
   call self%pic_st%stage_state_view(up)
   endsubroutine pic_begin_stage

   subroutine pic_residual(self, up)
   !< The particles' residual at their stage state, into the companion's register: x' = v, v' = (q/m) (E + v x B), the
   !< fields gathered at the stage positions (`pic_fields`, D scaled to E); charge and mass constant.
   class(prism_cpu_object), intent(inout) :: self      !< The equation.
   real(R8P), pointer,      intent(in)    :: up(:,:)   !< Particles' stage state.
   real(R8P), pointer                     :: r(:,:)    !< Residual register.
   real(R8P)                              :: inv_eps   !< D to E.
   real(R8P)                              :: v(3), e(3), b(3), f(3) !< Velocity, fields, force.
   real(R8P)                              :: lo(3), hi(3) !< Thresholds of the ballistic zone.
   integer(I4P)                           :: p         !< Counter.

   inv_eps = 1._R8P / EPS0 ; if (is_adim_model(self%physics%physical_model)) inv_eps = 1._R8P
   call self%pic_st%rhs_register_view(r)
   lo = self%pml%ballistic_lo ; hi = self%pml%ballistic_hi
   !$omp parallel do default(shared) private(p, v, e, b, f)
   do p=1, self%pic%particle_number
      v = up(4:6,p)
      e = self%pic_fields(1:3,p) * inv_eps
      b = self%pic_fields(4:6,p)
      f(1) = up(7,p) * (e(1) + (v(2) * b(3) - v(3) * b(2)))
      f(2) = up(7,p) * (e(2) + (v(3) * b(1) - v(1) * b(3)))
      f(3) = up(7,p) * (e(3) + (v(1) * b(2) - v(2) * b(1)))
      ! ballistic zone deep in the PML (prism_pml_object%set_ballistic): no field acts on the particle
      if (any(up(1:3,p) <= lo) .or. any(up(1:3,p) >= hi)) f = 0._R8P
      r(1:3,p) = v
      r(4:6,p) = f / up(8,p)
      r(7:PIC_VARIABLES,p) = 0._R8P ! charge, mass and identifier are constant
   enddo
   !$omp end parallel do
   endsubroutine pic_residual

   subroutine pic_end_stage(self, k)
   !< Close stage k of the particles' companion, its residual written (`pic_residual`).
   class(prism_cpu_object), intent(inout) :: self !< The equation.
   integer(I4P),            intent(in)    :: k    !< Stage.

   call self%pic_st%end_stage(k, pic_box(self), self%time%dt, self%q_pic)
   endsubroutine pic_end_stage

   subroutine pic_finish_step(self)
   !< Close the step of the particles' companion: SELAH advances the particles.
   class(prism_cpu_object), intent(inout) :: self !< The equation.

   call self%pic_st%finish_step(pic_box(self), self%time%dt, self%q_pic)
   endsubroutine pic_finish_step

   subroutine pml_begin_step(self)
   !< Open the step of every PML face companion (#134 D5; nothing without an integrated PML).
   class(prism_cpu_object), intent(inout) :: self !< The equation.

   if (.not.self%pml_st%enabled) return
   if (self%pml_st%active(PML_FACE_X_M)) call self%pml_st%begin_step(f=PML_FACE_X_M, q=self%pml%q_pml_x_m)
   if (self%pml_st%active(PML_FACE_X_P)) call self%pml_st%begin_step(f=PML_FACE_X_P, q=self%pml%q_pml_x_p)
   if (self%pml_st%active(PML_FACE_Y_M)) call self%pml_st%begin_step(f=PML_FACE_Y_M, q=self%pml%q_pml_y_m)
   if (self%pml_st%active(PML_FACE_Y_P)) call self%pml_st%begin_step(f=PML_FACE_Y_P, q=self%pml%q_pml_y_p)
   if (self%pml_st%active(PML_FACE_Z_M)) call self%pml_st%begin_step(f=PML_FACE_Z_M, q=self%pml%q_pml_z_m)
   if (self%pml_st%active(PML_FACE_Z_P)) call self%pml_st%begin_step(f=PML_FACE_Z_P, q=self%pml%q_pml_z_p)
   endsubroutine pml_begin_step

   subroutine pml_begin_stage(self, k)
   !< Open stage k of every PML face companion: SELAH builds the faces' stage states.
   class(prism_cpu_object), intent(inout) :: self !< The equation.
   integer(I4P),            intent(in)    :: k    !< Stage.

   if (.not.self%pml_st%enabled) return
   if (self%pml_st%active(PML_FACE_X_M)) call self%pml_st%begin_stage(f=PML_FACE_X_M, k=k, dt=self%time%dt, q=self%pml%q_pml_x_m)
   if (self%pml_st%active(PML_FACE_X_P)) call self%pml_st%begin_stage(f=PML_FACE_X_P, k=k, dt=self%time%dt, q=self%pml%q_pml_x_p)
   if (self%pml_st%active(PML_FACE_Y_M)) call self%pml_st%begin_stage(f=PML_FACE_Y_M, k=k, dt=self%time%dt, q=self%pml%q_pml_y_m)
   if (self%pml_st%active(PML_FACE_Y_P)) call self%pml_st%begin_stage(f=PML_FACE_Y_P, k=k, dt=self%time%dt, q=self%pml%q_pml_y_p)
   if (self%pml_st%active(PML_FACE_Z_M)) call self%pml_st%begin_stage(f=PML_FACE_Z_M, k=k, dt=self%time%dt, q=self%pml%q_pml_z_m)
   if (self%pml_st%active(PML_FACE_Z_P)) call self%pml_st%begin_stage(f=PML_FACE_Z_P, k=k, dt=self%time%dt, q=self%pml%q_pml_z_p)
   endsubroutine pml_begin_stage

   subroutine pml_end_stage(self, k)
   !< Close stage k of every PML face companion, the residuals written by the stage's residual.
   class(prism_cpu_object), intent(inout) :: self !< The equation.
   integer(I4P),            intent(in)    :: k    !< Stage.

   if (.not.self%pml_st%enabled) return
   if (self%pml_st%active(PML_FACE_X_M)) call self%pml_st%end_stage(f=PML_FACE_X_M, k=k, dt=self%time%dt, q=self%pml%q_pml_x_m)
   if (self%pml_st%active(PML_FACE_X_P)) call self%pml_st%end_stage(f=PML_FACE_X_P, k=k, dt=self%time%dt, q=self%pml%q_pml_x_p)
   if (self%pml_st%active(PML_FACE_Y_M)) call self%pml_st%end_stage(f=PML_FACE_Y_M, k=k, dt=self%time%dt, q=self%pml%q_pml_y_m)
   if (self%pml_st%active(PML_FACE_Y_P)) call self%pml_st%end_stage(f=PML_FACE_Y_P, k=k, dt=self%time%dt, q=self%pml%q_pml_y_p)
   if (self%pml_st%active(PML_FACE_Z_M)) call self%pml_st%end_stage(f=PML_FACE_Z_M, k=k, dt=self%time%dt, q=self%pml%q_pml_z_m)
   if (self%pml_st%active(PML_FACE_Z_P)) call self%pml_st%end_stage(f=PML_FACE_Z_P, k=k, dt=self%time%dt, q=self%pml%q_pml_z_p)
   endsubroutine pml_end_stage

   subroutine pml_finish_step(self)
   !< Close the step of every PML face companion: SELAH advances the face arrays.
   class(prism_cpu_object), intent(inout) :: self !< The equation.

   if (.not.self%pml_st%enabled) return
   if (self%pml_st%active(PML_FACE_X_M)) call self%pml_st%finish_step(f=PML_FACE_X_M, dt=self%time%dt, q=self%pml%q_pml_x_m)
   if (self%pml_st%active(PML_FACE_X_P)) call self%pml_st%finish_step(f=PML_FACE_X_P, dt=self%time%dt, q=self%pml%q_pml_x_p)
   if (self%pml_st%active(PML_FACE_Y_M)) call self%pml_st%finish_step(f=PML_FACE_Y_M, dt=self%time%dt, q=self%pml%q_pml_y_m)
   if (self%pml_st%active(PML_FACE_Y_P)) call self%pml_st%finish_step(f=PML_FACE_Y_P, dt=self%time%dt, q=self%pml%q_pml_y_p)
   if (self%pml_st%active(PML_FACE_Z_M)) call self%pml_st%finish_step(f=PML_FACE_Z_M, dt=self%time%dt, q=self%pml%q_pml_z_m)
   if (self%pml_st%active(PML_FACE_Z_P)) call self%pml_st%finish_step(f=PML_FACE_Z_P, dt=self%time%dt, q=self%pml%q_pml_z_p)
   endsubroutine pml_finish_step

   subroutine integrate_rk_ls(self)
   !< Integrate equation, time operator, RK classical low storage schemes: SELAH's two-register form (#132), every stage
   !< on q; the residual of each stage into dq (the residual log is stage 1's), copied into the stepper's register.
   class(prism_cpu_object), intent(inout) :: self !< The equation.
   integer(I4P)                           :: s    !< Counter.

   call self%compute_coils_current(q=self%q)
   call ts_begin_step(self)
   do s=1, self%ts%stages()
      call ts_begin_stage(self, s=s)
      call self%compute_residuals(q=self%q, dq=self%dq, s=s) ! the coils at the stage time (#134 L2)
      if (s==1) call self%save_residuals
      call self%ts%set_rhs(field=self%adam%field, dq=self%dq)
      call ts_end_stage(self, s=s)
   enddo
   call ts_finish_step(self, with_dq=.false.)
   call self%apply_fwl_flows
   call self%compute_coils_current(q=self%q)
   endsubroutine integrate_rk_ls

   subroutine integrate_rk_ssp(self)
   !< Integrate equation, time operator, SSP RK schemes: SELAH's Butcher form (#132), each stage state on the stepper's
   !< register, its residual into dq, copied into the stepper's residual register; the PML auxiliary fields advance in
   !< step on their own storage with the same tableau.
   class(prism_cpu_object), intent(inout) :: self         !< The equation.
   real(R8P), pointer                     :: u(:,:,:,:,:) !< Stage state.
   integer(I4P)                           :: s            !< Counter.

   call ts_begin_step(self)
   call pml_begin_step(self)
   do s=1, self%ts%stages()
      call ts_begin_stage(self, s=s)
      call pml_begin_stage(self, k=s)
      u => self%ts%stage_state()
      call self%compute_residuals(q=u, dq=self%dq, s=s)
      call self%ts%set_rhs(field=self%adam%field, dq=self%dq)
      call ts_end_stage(self, s=s)
      call pml_end_stage(self, k=s)
   enddo
   if (self%ib%solids_number>0) then
      call ts_finish_step(self, with_dq=.false.)
   else
      call ts_finish_step(self, with_dq=.true.)
      call self%save_residuals
   endif
   call pml_finish_step(self)
   call self%apply_fwl_flows
   call self%compute_coils_current(q=self%q)
   endsubroutine integrate_rk_ssp

   subroutine integrate_rk_ssp_pic(self)
   !< Integrate equation, time operator, SSP RK schemes.
   !< SSP RK on SELAH's Butcher form, the stage states on the stepper's registers.
   implicit none
   class(prism_cpu_object), intent(inout) :: self !< The equation.
   integer(I4P)                           :: s    !< Counter.
   real(R8P), pointer                     :: up(:,:) !< Particles' stage state (companion).
   real(R8P), allocatable                 :: q_stage(:,:,:,:,:) !< Contiguous stage scratch to avoid huge slice temporaries.

   !Inizializzo stadi RK per campi e PIC
   call ts_begin_step(self)
   call pic_begin_step(self)
   call pml_begin_step(self)
   call allocate_variable(var=q_stage,                              &
                          ulb=reshape([1,self%nv,                   &
                                       1-self%ngc,self%ni+self%ngc, &
                                       1-self%ngc,self%nj+self%ngc, &
                                       1-self%ngc,self%nk+self%ngc, &
                                       1,self%nb],[2,5]),           &
                          msg=mpih%myrankstr//'integrate_rk_ssp_pic allocate q_stage')

   call self%initialize_charge_conservation_diagnostic

   do s=1, self%ts%stages()
      !Calcolo stadio RK per campi e PIC
      call ts_begin_stage(self, s=s)
      call pic_begin_stage(self, k=s, up=up)
      call pml_begin_stage(self, k=s)
      call copy_stage_state(self, q=q_stage)
      !Calcolo termini sorgente Maxwell da particelle e bobine
      call self%pic%particle_cartesian_grid_index(field=self%adam%field, grid=self%adam%grid, q_pic=up)
      call self%pic%current_weighting(field=self%adam%field, grid=self%adam%grid, q=q_stage, &
                                       q_pic=up, nv=self%nv)
      call self%fold_deposited_ghosts(q=q_stage, v_first=self%physics%var_Jx, v_last=self%physics%var_Jz)
      call self%accumulate_charge_conservation_current(q=q_stage, weight=self%ts%stage_weight(s))
      call self%register_pic_deposition_on_coils(q=q_stage, stage=.true., check_current=.true., &
                                                 context='integrate_rk_ssp_pic(stage current)')
      call self%compute_coils_current(q=q_stage, gamma=self%ts%stage_time(s))
      !Calcolo residui Maxwell
      call self%compute_residuals(q=q_stage, dq=self%dq, s=s)
      if (s==1) call self%save_residuals
      !Calcolo residui PIC: calcolati direttamente nell'assegnazione dello stadio RK
      if (self%external_fields%ef_type/=EF_TYPE_NONE) &
         call self%external_fields%add_external_fields(field=self%adam%field, grid=self%adam%grid, &
                                                       time=self%time%time, dt=self%time%dt, gamm=self%ts%stage_time(s), q=q_stage)
      call self%pic%field_weighting(field=self%adam%field, grid=self%adam%grid, q=q_stage, &
                                    q_pic=up, pic_fields=self%pic_fields, nv=self%nv)
      if (self%external_fields%ef_type/=EF_TYPE_NONE) &
         call self%external_fields%sub_external_fields(field=self%adam%field, grid=self%adam%grid, &
                                                       time=self%time%time, dt=self%time%dt, gamm=self%ts%stage_time(s), q=q_stage)
      !Assegno lo stadio RK per campi e PIC
      call self%ts%set_rhs(field=self%adam%field, dq=self%dq)
      call ts_end_stage(self, s=s)
      call pic_residual(self, up=up)
      call pic_end_stage(self, k=s)
      call pml_end_stage(self, k=s)
   enddo
   ! Completo l'integrazione temporale
   call ts_finish_step(self, with_dq=.false.)
   call pic_finish_step(self)
   call pml_finish_step(self)
   !Aggiorno i termini sorgente di Maxwell al tempo in cui andrò a plottare i risultati
   call self%apply_fwl_flows
   call self%pic%particle_cartesian_grid_index(field=self%adam%field, grid=self%adam%grid, q_pic=self%q_pic)
   call self%pic%current_weighting(field=self%adam%field, grid=self%adam%grid, q=self%q, q_pic=self%q_pic, nv=self%nv)
   call self%fold_deposited_ghosts(q=self%q, v_first=self%physics%var_Jx, v_last=self%physics%var_Jz)
   call self%pic%particle_weighting(field=self%adam%field, grid=self%adam%grid, q=self%q, q_pic=self%q_pic, nv=self%nv)
   call self%fold_deposited_ghosts(q=self%q, v_first=self%nv, v_last=self%nv)
   call self%finalize_charge_conservation_diagnostic
   call self%register_pic_deposition_on_coils(q=self%q, stage=.false., check_current=.true., check_charge=.true., &
                                              context='integrate_rk_ssp_pic(final deposition)')
   call self%compute_coils_current(q=self%q)
   ! the particle terms of the plasma frequencies, while q_pic, pic_fields and the map are aligned (issue #129, R7)
   if (self%plasma_freq%active) call self%compute_plasma_frequencies(cells=.false.)
   ! bring the particles beyond a periodic face back in the domain only now: until the end-of-step deposit is done they
   ! stay in the ghost halo of the block on that face (wrapped, they would jump to the blocks of another rank)
   call self%pic%bc%wrap_periodic_positions(q_pic=self%q_pic, particle_number=self%pic%particle_number)
   ! hand the particles that left the blocks of this rank to their new owners (it locates them again with more ranks)
   call self%pic%migrate_particles(field=self%adam%field, grid=self%adam%grid, q_pic=self%q_pic)
   ! one rank: the map of the wrapped positions (issue #129, R7)
   if (mpih%procs_number == 1_I4P .and. any(self%pic%bc%is_periodic)) &
      call self%pic%particle_cartesian_grid_index(field=self%adam%field, grid=self%adam%grid, q_pic=self%q_pic)
   endsubroutine integrate_rk_ssp_pic

   subroutine integrate_rk_ssp_pic_charge_conserving(self)
   !< Integrate PIC equations with SSP RK and charge-conserving current reconstruction.
   implicit none
   class(prism_cpu_object), intent(inout) :: self
   integer(I4P)                           :: s, np, nrk
   real(R8P), pointer                     :: up(:,:)              !< Particles' stage state (companion).
   real(R8P), allocatable                 :: h_s(:,:,:,:,:)       !< Charge change of the stage's look-ahead.
   type(box)                              :: bx_h, bx_j           !< Boxes of the charge changes and box currents.
   real(R8P), allocatable                 :: q_stage(:,:,:,:,:)
   real(R8P), allocatable                 :: q_gather(:,:,:,:,:)
   real(R8P), allocatable                 :: q_pic_next(:,:)
   real(R8P), allocatable                 :: q_pic_to_stage(:,:,:)
   real(R8P), allocatable                 :: q_pic_ref(:,:)
   real(R8P), allocatable                 :: h_q(:,:,:,:,:,:,:)
   real(R8P), allocatable                 :: j_stage(:,:,:,:,:,:) !< Stage currents of the matched box solver.
   real(R8P), allocatable                 :: j_box(:,:,:,:,:)     !< Matched current of the stage trajectories.
   logical                                :: box_current          !< Matched current built particle by particle.


   call check_conserving_single_block(self=self)
   ! the matched currents are built particle by particle on the trajectory boxes and folded (deposit_matched_current),
   ! the stage currents combined as the stage sources were (the solve is linear): always, but with the tail cleanup (its
   ! line solves); the box current reproduces the line solve of the summed source to roundoff
   box_current = self%pic%matched_current() .and. (.not.self%pic%esirkepov_tail_cleanup)
   np = self%pic%particle_number
   nrk = self%ts%stages()
   call ts_begin_step(self)
   call pic_begin_step(self)
   call pml_begin_step(self)

   call allocate_variable(var=q_stage,                              &
                          ulb=reshape([1,self%nv,                   &
                                       1-self%ngc,self%ni+self%ngc, &
                                       1-self%ngc,self%nj+self%ngc, &
                                       1-self%ngc,self%nk+self%ngc, &
                                       1,self%nb],[2,5]),           &
                          msg=mpih%myrankstr//'integrate_rk_ssp_pic_charge_conserving allocate q_stage')
   ! the look-ahead state has the particle array's shape (the companion's field), only the active particles set
   allocate(q_pic_next(1:PIC_VARIABLES, 1:size(self%q_pic, dim=2))) ; q_pic_next = 0._R8P
   if (self%pic%esirkepov_tail_cleanup) then
      if (.not.self%pic%matched_current()) &
         call mpih%error_stop(msg=': esirkepov_tail_cleanup requires totorica or an esirkepov_Q<N> solver')
      allocate(q_pic_to_stage(1:PIC_VARIABLES,1:np,1:nrk))
      allocate(q_pic_ref,source=self%q_pic)
   endif
   if (box_current) then
      allocate(j_stage(1:3,1:self%ni,1:self%nj,1:self%nk,1:self%nb,1:nrk), j_box(1:3,1:self%ni,1:self%nj,1:self%nk,1:self%nb))
      bx_j = box_interior(lb=[1_I4P, 1_I4P, 1_I4P, 1_I4P, 1_I4P], ub=[3_I4P, self%ni, self%nj, self%nk, self%nb], &
                          ngc=0_I4P, components=.true.)
   else
      allocate(h_q(1:3, 1-self%ngc:self%ni+self%ngc, 1-self%ngc:self%nj+self%ngc, &
                   1-self%ngc:self%nk+self%ngc, 1:self%nb, 1:nrk, 1:1))
      h_q = 0._R8P
      allocate(h_s, mold=h_q(:,:,:,:,:,1,1))
      bx_h = box_interior(lb=[1_I4P, 1_I4P-self%ngc, 1_I4P-self%ngc, 1_I4P-self%ngc, 1_I4P],                       &
                          ub=[3_I4P, self%ni+self%ngc, self%nj+self%ngc, self%nk+self%ngc, self%nb], ngc=0_I4P, &
                          components=.true.)
   endif
   self%current_solver_residual_max = 0._R8P
   call self%initialize_charge_conservation_diagnostic

   do s=1, nrk
      call ts_begin_stage(self, s=s)
      call pic_begin_stage(self, k=s, up=up)
      call pml_begin_stage(self, k=s)

      call copy_stage_state(self, q=q_stage)
      ! compute_stage fills only the interior cells and the stage ghosts are refreshed by compute_residuals, which here
      ! runs after the gather: refresh them now, or the gather reads stale ghosts at the walls
      ! (no coil re-stamp: the stage current is solved and stamped below)
      call self%adam%field%update_ghost_local(grid=self%adam%grid, maps=self%adam%maps, q=q_stage)
      call self%adam%field%update_ghost_mpi(grid=self%adam%grid, maps=self%adam%maps, q=q_stage)
      call self%set_boundary_conditions(q=q_stage, s=s)
      call self%pic%particle_cartesian_grid_index(field=self%adam%field, grid=self%adam%grid, &
                                                   q_pic=up)
      if (self%external_fields%ef_type /= EF_TYPE_NONE .or. self%coil%external_coils_number > 0_I4P) then
         if (.not.allocated(q_gather)) allocate(q_gather, mold=q_stage)
         q_gather = q_stage
         if (self%external_fields%ef_type /= EF_TYPE_NONE) &
            call self%external_fields%add_external_fields(field=self%adam%field, grid=self%adam%grid, &
                                                          time=self%time%time, dt=self%time%dt, &
                                                          gamm=self%ts%stage_time(s), q=q_gather)
         call self%add_external_coil_field(q=q_gather) ! the split DC coils (the coherent gather reads the interior)
         call self%pic%field_weighting(field=self%adam%field, grid=self%adam%grid, q=q_gather, &
                                       q_pic=up, pic_fields=self%pic_fields, nv=self%nv)
      else
         call self%pic%field_weighting(field=self%adam%field, grid=self%adam%grid, q=q_stage, &
                                       q_pic=up, pic_fields=self%pic_fields, nv=self%nv)
      endif
      call pic_residual(self, up=up)

      ! the charge-conserving stage current (#134 D5, SELAH): the look-ahead state, the state of stage s+1 (the step's
      ! result at the last stage), the current H of the displacement q^n -> it, the stage current J_s whose weighted sum
      ! with the earlier ones is H: J_s = (H - sum_{r<s} a(s+1,r) J_r) / a(s+1,s)
      call self%pic_st%lookahead(s, pic_box(self), self%time%dt, self%q_pic, q_pic_next)
      if (self%pic%esirkepov_tail_cleanup) q_pic_to_stage(:,:,s) = q_pic_next(:,1:np)
      if (box_current) then
         call deposit_matched_current(self=self, q_ref=self%q_pic, q_to=q_pic_next, jc=j_box)
         call self%ts%st%stage_current(s, bx_j, j_box, j_stage(:,:,:,:,:,1:s-1), j_stage(:,:,:,:,:,s))
      else
         call compute_pic_esirkepov_displacement(self=self, q_ref=self%q_pic, q_to=q_pic_next, h_dir=h_s)
         call self%ts%st%stage_current(s, bx_h, h_s, h_q(:,:,:,:,:,1:s-1,1), h_q(:,:,:,:,:,s,1))
      endif

      if (box_current) then
         call store_matched_current(self=self, q=q_stage, jc=j_stage(:,:,:,:,:,s))
      elseif (self%pic%esirkepov_tail_cleanup) then
         call solve_modified_current_with_cleanup(self=self, q=q_stage, q_ref=self%q_pic, &
                                                  q_to_history=q_pic_to_stage(:,:,1:s), active_stage=s, &
                                                  mixed_source=h_q(:,:,:,:,:,s,1))
      else
         call solve_pic_charge_conserving_current_dispatch(self=self, q=q_stage, hq=h_q(:,:,:,:,:,s,1))
      endif
      call self%accumulate_charge_conservation_current(q=q_stage, weight=self%ts%stage_weight(s))
      call self%register_pic_deposition_on_coils(q=q_stage, stage=.true., check_current=.true., &
                                                 context='integrate_rk_ssp_pic_charge_conserving(stage current)')
      call self%compute_coils_current(q=q_stage, gamma=self%ts%stage_time(s))
      ! the field ghosts were exchanged before the gather and since then only the current changed, which the residual
      ! reads pointwise: skip the residual's exchange (#111), keep its boundary conditions and coil re-stamp
      self%stage_ghosts_fresh = .true.
      call self%compute_residuals(q=q_stage, dq=self%dq, s=s)
      self%stage_ghosts_fresh = .false.
      if (s==1) call self%save_residuals

      call self%ts%set_rhs(field=self%adam%field, dq=self%dq)
      call ts_end_stage(self, s=s)
      call pic_end_stage(self, k=s)
      call pml_end_stage(self, k=s)
   enddo

   call ts_finish_step(self, with_dq=.false.)
   call pic_finish_step(self)
   call pml_finish_step(self)
   call self%apply_fwl_flows
   call self%pic%particle_cartesian_grid_index(field=self%adam%field, grid=self%adam%grid, q_pic=self%q_pic)
   if (self%pic%matched_current()) then
      call deposit_pic_modified_charge(self=self, q=self%q)
   else
      call self%pic%particle_weighting(field=self%adam%field, grid=self%adam%grid, q=self%q, q_pic=self%q_pic, nv=self%nv)
   endif
   call self%finalize_charge_conservation_diagnostic
   if (box_current) then
      call store_matched_current(self=self, q=self%q, jc=j_stage(:,:,:,:,:,nrk))
   elseif (self%pic%esirkepov_tail_cleanup) then
      call solve_modified_current_with_cleanup(self=self, q=self%q, q_ref=q_pic_ref, &
                                               q_to_history=q_pic_to_stage, active_stage=nrk, &
                                               mixed_source=h_q(:,:,:,:,:,nrk,1))
   else
      call solve_pic_charge_conserving_current_dispatch(self=self, q=self%q, hq=h_q(:,:,:,:,:,nrk,1))
   endif
   call self%register_pic_deposition_on_coils(q=self%q, stage=.false., check_current=.true., check_charge=.true., &
                                              context='integrate_rk_ssp_pic_charge_conserving(final deposition)')
   call self%compute_coils_current(q=self%q)
   ! the particle terms of the plasma frequencies, while q_pic, pic_fields and the map are aligned (issue #129, R7)
   if (self%plasma_freq%active) call self%compute_plasma_frequencies(cells=.false.)
   ! EXPERIMENTAL (outflow R1s): the particles absorbed at the PML planes, removed with the static correction
   if (self%pic%bc%absorb_at_plane) call remove_at_planes_with_correction(self=self)
   ! absorbing faces: the particles whose shape has left the domain are removed after the end-of-step deposit
   if (self%pic%bc%any_absorbing()) then
      call self%pic%remove_absorbed(q_pic=self%q_pic, dxyz=self%adam%field%dxyz(:,1))
      call self%pic%particle_cartesian_grid_index(field=self%adam%field, grid=self%adam%grid, q_pic=self%q_pic)
   endif
   ! reflecting faces: the particles beyond them mirrored back (the deposited positions), velocities by the wall model
   if (self%pic%bc%any_reflecting()) then
      call self%pic%bc%reflect_particles(q_pic=self%q_pic, particle_number=self%pic%particle_number, &
                                         step=self%time%it)
      call self%pic%particle_cartesian_grid_index(field=self%adam%field, grid=self%adam%grid, q_pic=self%q_pic)
   endif
   ! the wall fates of the next contacts (barrier selector), before the next deposit
   call self%pic%bc%decide_fates(q_pic=self%q_pic, particle_number=self%pic%particle_number)
   ! periodic faces: positions wrapped after the end-of-step deposit (as integrate_rk_ssp_pic, single rank here)
   call self%pic%bc%wrap_periodic_positions(q_pic=self%q_pic, particle_number=self%pic%particle_number)
   ! the map of the wrapped positions (issue #129, R7)
   if (any(self%pic%bc%is_periodic)) &
      call self%pic%particle_cartesian_grid_index(field=self%adam%field, grid=self%adam%grid, q_pic=self%q_pic)
   if (allocated(q_stage)) deallocate(q_stage)
   if (allocated(q_pic_next)) deallocate(q_pic_next)
   if (allocated(q_pic_to_stage)) deallocate(q_pic_to_stage)
   if (allocated(q_pic_ref)) deallocate(q_pic_ref)
   if (allocated(h_q)) deallocate(h_q)
   if (allocated(j_stage)) deallocate(j_stage)
   if (allocated(j_box)) deallocate(j_box)
   endsubroutine integrate_rk_ssp_pic_charge_conserving

   subroutine compute_pic_esirkepov_displacement(self, q_ref, q_to, h_dir, particle, linear)
   !< Symmetric Esirkepov density decomposition for the same separable shape used by rho.
   !< linear = .true. (the t0 current): the first order in dt of the decomposition of the chord q_ref -+ dt/2 v, i.e. the
   !< instantaneous directional charge change of the particles at q_ref with their velocities, h_d = rho_q dt v_d
   !< dw_d/dx w_e1 w_e2 (exact shape derivative; Gaussian and unfiltered B-splines of order >= 1 only). q_to is not read.
   implicit none
   class(prism_cpu_object), intent(in)    :: self
   real(R8P),               intent(in)    :: q_ref(1:,1:), q_to(1:,1:)
   real(R8P),               intent(inout) :: h_dir(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:)
   integer(I4P), optional,  intent(in)    :: particle
   logical,      optional,  intent(in)    :: linear
   logical                                :: lin
   real(R8P)                              :: hx, hy, hz
   integer(I4P)                           :: p, b, bt, ip, jp, kp, it, jt, kt
   integer(I4P)                           :: p_first, p_last
   integer(I4P)                           :: rx, ry, rz, i0, i1, j0, j1, k0, k1, i, j, k
   real(R8P)                              :: a0, a1, da, b0, b1, db, c0, c1, dc, charge_density
   real(R8P)                              :: shift(3), xr(3), xt(3)
   real(R8P), allocatable                 :: wx(:,:), wy(:,:), wz(:,:)
   integer(I4P)                           :: mw, d, lo(3), hi(3), nn(3), cell(3), slot(3)
   real(R8P), parameter                   :: tau_pu = 1.e-10_R8P !< Max |raw weight sum - 1| before the closure.
   integer(I4P)                           :: order
   logical                                :: gaussian, closed

   gaussian = trim(self%pic%particle_weighting_model) == 'Gaussian'
   ! Unfiltered B-spline shapes use closed weights (bspline_closed_weights), the same ones the charge deposit uses.
   select case(trim(self%pic%particle_weighting_model))
   case('NGP')     ; order = 0_I4P
   case('CIC')     ; order = 1_I4P
   case('TSC')     ; order = 2_I4P
   case('cubic')   ; order = 3_I4P
   case('quartic') ; order = 4_I4P
   case('quintic') ; order = 5_I4P
   case('sextic')  ; order = 6_I4P
   case default    ; order = -1_I4P
   endselect
   closed = order >= 0_I4P .and. .not.(self%pic%filter_deposition .and. &
            (.not.self%pic%matched_current()))
   lin = .false. ; if (present(linear)) lin = linear
   if (lin .and. .not.(gaussian .or. (closed .and. order >= 1_I4P))) &
      call mpih%error_stop(msg=': the t0 current limit needs a Gaussian or an unfiltered B-spline of order >= 1')
   if (gaussian .or. closed) then
      if (gaussian .and. (self%pic%sigma <= 0._R8P .or. self%pic%cutoff_sigma <= 0._R8P .or. &
          self%pic%gaussian_support_cells < 0_I4P)) &
         call mpih%error_stop(msg=': invalid Gaussian width, cutoff or support in Esirkepov current')
      ! absorbing faces: the weights of a shape beyond the face too (its interior part is deposited, the normal flux of
      ! the part beyond is summed into the boundary slot, the rest dropped)
      mw = 0_I4P ; if (self%pic%bc%any_absorbing()) mw = self%ngc + 8_I4P
      call allocate_variable(var=wx, ulb=reshape([1-mw,self%ni+mw,1,2],[2,2]), &
                             msg=mpih%myrankstr//'compute_pic_esirkepov_displacement allocate wx')
      call allocate_variable(var=wy, ulb=reshape([1-mw,self%nj+mw,1,2],[2,2]), &
                             msg=mpih%myrankstr//'compute_pic_esirkepov_displacement allocate wy')
      call allocate_variable(var=wz, ulb=reshape([1-mw,self%nk+mw,1,2],[2,2]), &
                             msg=mpih%myrankstr//'compute_pic_esirkepov_displacement allocate wz')
   endif
   h_dir = 0._R8P
   p_first = 1_I4P ; p_last = self%pic%particle_number
   if (present(particle)) then
      p_first = particle ; p_last = particle
   endif
   ! odd esirkepov_Q<N>: the base shape lives on the dual nodes x_c+dx/2, i.e. the particle seen at x-dx/2 (zero otherwise)
   shift = modified_position_shift(self)
   do p=p_first,p_last
      xr = q_ref(1:3,p) - shift
      xt = q_to(1:3,p) - shift
      if (lin) xt = xr
      call find_pic_position_cell(self=self, q_pos=xr, b=b, i=ip, j=jp, k=kp)
      call find_pic_position_cell(self=self, q_pos=xt, b=bt, i=it, j=jt, k=kt)
      if (bt /= b) call mpih%error_stop(msg=': esirkepov particle crossed a block; inter-block current is unsupported')
      if (.not.lin) then
         if (q_ref(7,p) /= q_to(7,p)) call mpih%error_stop(msg=': esirkepov particle charge changed during an RK stage')
      endif
      call particle_weighting_radius(self=self, b=b, rx=rx, ry=ry, rz=rz)
      if (self%pic%filter_deposition .and. &
          (.not.self%pic%matched_current())) then
         rx = rx + 1_I4P ; ry = ry + 1_I4P ; rz = rz + 1_I4P
      endif
      i0 = min(ip,it) - rx ; i1 = max(ip,it) + rx
      j0 = min(jp,jt) - ry ; j1 = max(jp,jt) + ry
      k0 = min(kp,kt) - rz ; k1 = max(kp,kt) + rz
      lo = [i0, j0, k0] ; hi = [i1, j1, k1] ; nn = [self%ni, self%nj, self%nk]
      ! a face without particle closure: the shape (and the P filter of a matched current) must stay off it
      do d=1, 3
         if (.not.self%pic%bc%is_absorbing(2*d-1)) then
            if (lo(d) < 1_I4P) &
               call mpih%error_stop(msg=': esirkepov particle shape touches a boundary; charge flux BC is unsupported')
            if (self%pic%matched_current() .and. lo(d) <= modified_filter_radius(self)) &
               call mpih%error_stop(msg=': '//self%pic%conserving_solver_name()//' P filter support reaches a boundary')
         endif
         if (.not.self%pic%bc%is_absorbing(2*d)) then
            if (hi(d) > nn(d)) &
               call mpih%error_stop(msg=': esirkepov particle shape touches a boundary; charge flux BC is unsupported')
            if (self%pic%matched_current() .and. nn(d)-hi(d) <= modified_filter_radius(self)) &
               call mpih%error_stop(msg=': '//self%pic%conserving_solver_name()//' P filter support reaches a boundary')
         endif
      enddo
      if (any(lo < 1_I4P-mw) .or. any(hi > nn+mw)) &
         call mpih%error_stop(msg=': esirkepov particle shape beyond an absorbing face by more than its weight arrays')
      if (lin .and. gaussian) then
         ! slot 2 holds the first-order weight change dt v dw/dx
         call compute_esirkepov_gaussian_shape_1d(self=self, x=xr(1), x_cell=self%adam%field%x_cell(1:self%ni,b), &
                                                   dx=self%adam%field%dxyz(1,b), ip=ip, radius=rx, &
                                                   lo=i0, hi=i1, w=wx(i0:i1,1), dw=wx(i0:i1,2))
         call compute_esirkepov_gaussian_shape_1d(self=self, x=xr(2), x_cell=self%adam%field%y_cell(1:self%nj,b), &
                                                   dx=self%adam%field%dxyz(2,b), ip=jp, radius=ry, &
                                                   lo=j0, hi=j1, w=wy(j0:j1,1), dw=wy(j0:j1,2))
         call compute_esirkepov_gaussian_shape_1d(self=self, x=xr(3), x_cell=self%adam%field%z_cell(1:self%nk,b), &
                                                   dx=self%adam%field%dxyz(3,b), ip=kp, radius=rz, &
                                                   lo=k0, hi=k1, w=wz(k0:k1,1), dw=wz(k0:k1,2))
         wx(i0:i1,2) = self%time%dt*q_ref(4,p)*wx(i0:i1,2)
         wy(j0:j1,2) = self%time%dt*q_ref(5,p)*wy(j0:j1,2)
         wz(k0:k1,2) = self%time%dt*q_ref(6,p)*wz(k0:k1,2)
      elseif (lin) then
         wx = 0._R8P ; wy = 0._R8P ; wz = 0._R8P
         call closed_shape_1d(x=xr(1), x_cell=self%adam%field%x_cell(:,b), ic=ip, dx=self%adam%field%dxyz(1,b), &
                              lw=1_I4P-mw, w=wx(:,1), dw=wx(:,2))
         call closed_shape_1d(x=xr(2), x_cell=self%adam%field%y_cell(:,b), ic=jp, dx=self%adam%field%dxyz(2,b), &
                              lw=1_I4P-mw, w=wy(:,1), dw=wy(:,2))
         call closed_shape_1d(x=xr(3), x_cell=self%adam%field%z_cell(:,b), ic=kp, dx=self%adam%field%dxyz(3,b), &
                              lw=1_I4P-mw, w=wz(:,1), dw=wz(:,2))
         wx(:,2) = self%time%dt*q_ref(4,p)*wx(:,2)
         wy(:,2) = self%time%dt*q_ref(5,p)*wy(:,2)
         wz(:,2) = self%time%dt*q_ref(6,p)*wz(:,2)
      elseif (gaussian) then
         call compute_esirkepov_gaussian_shape_1d(self=self, x=xr(1), x_cell=self%adam%field%x_cell(1:self%ni,b), &
                                                   dx=self%adam%field%dxyz(1,b), ip=ip, radius=rx, &
                                                   lo=i0, hi=i1, w=wx(i0:i1,1))
         call compute_esirkepov_gaussian_shape_1d(self=self, x=xt(1), x_cell=self%adam%field%x_cell(1:self%ni,b), &
                                                   dx=self%adam%field%dxyz(1,b), ip=it, radius=rx, &
                                                   lo=i0, hi=i1, w=wx(i0:i1,2))
         call compute_esirkepov_gaussian_shape_1d(self=self, x=xr(2), x_cell=self%adam%field%y_cell(1:self%nj,b), &
                                                   dx=self%adam%field%dxyz(2,b), ip=jp, radius=ry, &
                                                   lo=j0, hi=j1, w=wy(j0:j1,1))
         call compute_esirkepov_gaussian_shape_1d(self=self, x=xt(2), x_cell=self%adam%field%y_cell(1:self%nj,b), &
                                                   dx=self%adam%field%dxyz(2,b), ip=jt, radius=ry, &
                                                   lo=j0, hi=j1, w=wy(j0:j1,2))
         call compute_esirkepov_gaussian_shape_1d(self=self, x=xr(3), x_cell=self%adam%field%z_cell(1:self%nk,b), &
                                                   dx=self%adam%field%dxyz(3,b), ip=kp, radius=rz, &
                                                   lo=k0, hi=k1, w=wz(k0:k1,1))
         call compute_esirkepov_gaussian_shape_1d(self=self, x=xt(3), x_cell=self%adam%field%z_cell(1:self%nk,b), &
                                                   dx=self%adam%field%dxyz(3,b), ip=kt, radius=rz, &
                                                   lo=k0, hi=k1, w=wz(k0:k1,2))
      elseif (closed) then
         wx = 0._R8P ; wy = 0._R8P ; wz = 0._R8P
         call closed_shape_1d(x=xr(1), x_cell=self%adam%field%x_cell(:,b), ic=ip, dx=self%adam%field%dxyz(1,b), &
                              lw=1_I4P-mw, w=wx(:,1))
         call closed_shape_1d(x=xt(1),  x_cell=self%adam%field%x_cell(:,b), ic=it, dx=self%adam%field%dxyz(1,b), &
                              lw=1_I4P-mw, w=wx(:,2))
         call closed_shape_1d(x=xr(2), x_cell=self%adam%field%y_cell(:,b), ic=jp, dx=self%adam%field%dxyz(2,b), &
                              lw=1_I4P-mw, w=wy(:,1))
         call closed_shape_1d(x=xt(2),  x_cell=self%adam%field%y_cell(:,b), ic=jt, dx=self%adam%field%dxyz(2,b), &
                              lw=1_I4P-mw, w=wy(:,2))
         call closed_shape_1d(x=xr(3), x_cell=self%adam%field%z_cell(:,b), ic=kp, dx=self%adam%field%dxyz(3,b), &
                              lw=1_I4P-mw, w=wz(:,1))
         call closed_shape_1d(x=xt(3),  x_cell=self%adam%field%z_cell(:,b), ic=kt, dx=self%adam%field%dxyz(3,b), &
                              lw=1_I4P-mw, w=wz(:,2))
      endif
      charge_density = q_ref(7,p) / product(self%adam%field%dxyz(:,b))
      do k=k0,k1
         if (gaussian .or. closed) then
            c0 = wz(k,1) ; c1 = wz(k,2)
         else
            call esirkepov_shape_weight_1d(self=self, x=xr(3), xc=self%adam%field%z_cell(k,b), &
                                           dx=self%adam%field%dxyz(3,b), w=c0)
            call esirkepov_shape_weight_1d(self=self, x=xt(3), xc=self%adam%field%z_cell(k,b), &
                                           dx=self%adam%field%dxyz(3,b), w=c1)
         endif
         dc = c1-c0
         if (lin) dc = c1
         do j=j0,j1
            if (gaussian .or. closed) then
               b0 = wy(j,1) ; b1 = wy(j,2)
            else
               call esirkepov_shape_weight_1d(self=self, x=xr(2), xc=self%adam%field%y_cell(j,b), &
                                              dx=self%adam%field%dxyz(2,b), w=b0)
               call esirkepov_shape_weight_1d(self=self, x=xt(2), xc=self%adam%field%y_cell(j,b), &
                                              dx=self%adam%field%dxyz(2,b), w=b1)
            endif
            db = b1-b0
            if (lin) db = b1
            do i=i0,i1
               if (gaussian .or. closed) then
                  a0 = wx(i,1) ; a1 = wx(i,2)
               else
                  call esirkepov_shape_weight_1d(self=self, x=xr(1), xc=self%adam%field%x_cell(i,b), &
                                                 dx=self%adam%field%dxyz(1,b), w=a0)
                  call esirkepov_shape_weight_1d(self=self, x=xt(1), xc=self%adam%field%x_cell(i,b), &
                                                 dx=self%adam%field%dxyz(1,b), w=a1)
               endif
               da = a1-a0
               if (lin) then
                  ! first order: the transverse weights at q_ref, no transverse change
                  da = a1
                  hx = charge_density*da*(b0*c0)
                  hy = charge_density*db*(a0*c0)
                  hz = charge_density*dc*(a0*b0)
               else
                  hx = charge_density*da*(b0*c0 + 0.5_R8P*(db*c0+b0*dc) + db*dc/3._R8P)
                  hy = charge_density*db*(a0*c0 + 0.5_R8P*(da*c0+a0*dc) + da*dc/3._R8P)
                  hz = charge_density*dc*(a0*b0 + 0.5_R8P*(da*b0+a0*db) + da*db/3._R8P)
               endif
               if (i >= 1_I4P .and. i <= self%ni .and. j >= 1_I4P .and. j <= self%nj .and. k >= 1_I4P .and. k <= self%nk) then
               h_dir(1,i,j,k,b) = h_dir(1,i,j,k,b) + hx
               h_dir(2,i,j,k,b) = h_dir(2,i,j,k,b) + hy
               h_dir(3,i,j,k,b) = h_dir(3,i,j,k,b) + hz
               else
                  ! beyond an absorbing face (truncated shape): only the normal component of a cell beyond one face only
                  ! is kept, summed into the boundary slot of its line (ghost 0 or n+1, read by modified_current_line as
                  ! the flux entering the low face / leaving the high face); the rest is the part gone to ground
                  cell = [i, j, k]
                  if (count(cell < 1_I4P .or. cell > nn) == 1_I4P) then
                     d = findloc(cell < 1_I4P .or. cell > nn, .true., dim=1)
                     slot = cell ; slot(d) = merge(0_I4P, nn(d)+1_I4P, cell(d) < 1_I4P)
                     select case(d)
                     case(1)
                        h_dir(1,slot(1),j,k,b) = h_dir(1,slot(1),j,k,b) + hx
                     case(2)
                        h_dir(2,i,slot(2),k,b) = h_dir(2,i,slot(2),k,b) + hy
                     case(3)
                        h_dir(3,i,j,slot(3),b) = h_dir(3,i,j,slot(3),b) + hz
                     endselect
                  endif
               endif
            enddo
         enddo
      enddo
   enddo
   contains
      subroutine closed_shape_1d(x, x_cell, ic, dx, lw, w, dw)
      !< Closed B-spline weights of one endpoint on its deposition stencil (zero elsewhere). Beyond the cell-center arrays
      !< (a shape beyond an absorbing face) the centers are the analytic ones of the uniform block. dw, when present: the
      !< derivative of the weights with respect to x (the t0 current).
      real(R8P),    intent(in)              :: x, x_cell(1-self%ngc:), dx
      integer(I4P), intent(in)              :: ic, lw
      real(R8P),    intent(inout)           :: w(lw:)
      real(R8P),    intent(inout), optional :: dw(lw:)
      real(R8P)                   :: pu_error
      integer(I4P)                :: smin, smax

      call set_bspline_stencil(order=order, x_p=x, x_c=x_cell(1)+real(ic-1_I4P,R8P)*dx, i_p=ic, i_min=smin, i_max=smax)
      if (smin >= lbound(x_cell,1) .and. smax <= ubound(x_cell,1)) then
         call set_bspline_stencil(order=order, x_p=x, x_c=x_cell(ic), i_p=ic, i_min=smin, i_max=smax)
         call bspline_closed_weights(order=order, x_p=x, x_cell=x_cell(smin:smax), dx=dx, w=w(smin:smax), pu_error=pu_error)
         if (present(dw)) call bspline_closed_derivative_weights(order=order, x_p=x, x_cell=x_cell(smin:smax), dx=dx, &
                                                                 dw=dw(smin:smax))
      else
         call bspline_closed_weights(order=order, x_p=x, x_cell=analytic_centers(x_cell(1), dx, smin, smax), dx=dx, &
                                     w=w(smin:smax), pu_error=pu_error)
         if (present(dw)) call bspline_closed_derivative_weights(order=order, x_p=x, &
                                                                 x_cell=analytic_centers(x_cell(1), dx, smin, smax), &
                                                                 dx=dx, dw=dw(smin:smax))
      endif
      ! NGP is discontinuous: a raw weight of 0 on the owning cell (tie between ceiling and x_cell) is closed to 1, not an error
      if (order > 0_I4P .and. pu_error > tau_pu) &
         call mpih%error_stop(msg=': esirkepov B-spline weights do not sum to one on the deposition stencil')
      endsubroutine closed_shape_1d
   endsubroutine compute_pic_esirkepov_displacement


   subroutine compute_esirkepov_gaussian_shape_1d(self, x, x_cell, dx, ip, radius, lo, hi, w, dw)
   !< Normalize the filtered Gaussian on the endpoint's own deposition stencil.
   !< Its tensor product equals Gaussian_charge_weighting's 3D normalization up to roundoff.
   !< dw, when present: the derivative of the normalized weights with respect to x (the t0 current).
   implicit none
   class(prism_cpu_object), intent(in)            :: self
   real(R8P),               intent(in)            :: x, x_cell(1:), dx
   integer(I4P),            intent(in)            :: ip, radius, lo, hi
   real(R8P),               intent(out)           :: w(lo:hi)
   real(R8P),               intent(out), optional :: dw(lo:hi)
   integer(I4P)                         :: i
   real(R8P)                            :: cutoff_limit, weight_sum, shift

   cutoff_limit = self%pic%cutoff_sigma + 64._R8P*epsilon(self%pic%cutoff_sigma)* &
                                           max(1._R8P, abs(self%pic%cutoff_sigma))
   shift = dx / self%pic%sigma
   w = 0._R8P
   do i=ip-radius, ip+radius
      w(i) = effective_gaussian_weight(r=(x-x_cell(i))/self%pic%sigma, shift=shift, &
                                        cutoff_limit=cutoff_limit, filter=self%pic%filter_deposition .and. &
                                        (.not.self%pic%matched_current()))
   enddo
   weight_sum = sum(w)
   if (weight_sum <= tiny(1._R8P)) &
      call mpih%error_stop(msg=': empty Gaussian deposition support in Esirkepov current')
   w = w / weight_sum
   if (present(dw)) then
      dw = 0._R8P
      do i=ip-radius, ip+radius
         dw(i) = effective_gaussian_derivative(r=(x-x_cell(i))/self%pic%sigma, shift=shift, &
                                               cutoff_limit=cutoff_limit, filter=self%pic%filter_deposition .and. &
                                               (.not.self%pic%matched_current()))/self%pic%sigma
      enddo
      dw = (dw - w*sum(dw)) / weight_sum
   endif
   endsubroutine compute_esirkepov_gaussian_shape_1d

   subroutine esirkepov_shape_weight_1d(self, x, xc, dx, w)
   !< Apply the optional binomial filter to the B-spline before computing particle fluxes.
   implicit none
   class(prism_cpu_object), intent(in) :: self
   real(R8P),               intent(in) :: x, xc, dx
   real(R8P),               intent(out) :: w
   real(R8P)                           :: wm, wc, wp
   real(R8P)                           :: r
   real(R8P), parameter                :: tol = 64._R8P*epsilon(1._R8P)

   if (trim(self%pic%particle_weighting_model) == 'NGP') then
      r = (x-xc)/dx
      if (self%pic%filter_deposition .and. &
          (.not.self%pic%matched_current())) then
         w = 0._R8P
         if (r > -0.5_R8P+tol .and. r <= 0.5_R8P+tol) then
            w = 0.5_R8P
         elseif ((r > 0.5_R8P-tol .and. r <= 1.5_R8P+tol) .or. &
                 (r > -1.5_R8P-tol .and. r <= -0.5_R8P+tol)) then
            w = 0.25_R8P
         endif
      else
         w = 0._R8P
         if (r > -0.5_R8P .and. r <= 0.5_R8P) w = 1._R8P
      endif
      return
   endif

   call particle_shape_weight_1d(self=self, model=trim(self%pic%particle_weighting_model), x=x, xc=xc, dx=dx, w=wc)
   w = wc
   if (self%pic%filter_deposition .and. &
       (.not.self%pic%matched_current())) then
      call particle_shape_weight_1d(self=self, model=trim(self%pic%particle_weighting_model), &
                                    x=x, xc=xc-dx, dx=dx, w=wm)
      call particle_shape_weight_1d(self=self, model=trim(self%pic%particle_weighting_model), &
                                    x=x, xc=xc+dx, dx=dx, w=wp)
      w = 0.25_R8P*wm + 0.5_R8P*wc + 0.25_R8P*wp
   endif
   endsubroutine esirkepov_shape_weight_1d

   subroutine initialize_charge_conservation_diagnostic(self)
   !< Initialize rho_n/dt + sum_s beta_s div(J_s) diagnostic accumulator.
   implicit none
   class(prism_cpu_object), intent(inout) :: self

   self%charge_conservation_error_max = 0._R8P
   self%charge_conservation_ready = .false.
   self%charge_conservation_step = .false.
   if (.not. is_pic_model(self%physics%physical_model)) return
   if (.not. allocated(self%charge_conservation_acc)) return
   ! [PIC].(charge_conservation_save): only the steps written to the history accumulate (time%it is this step)
   if (self%pic%charge_conservation_save <= 0_I4P) return
   if (mod(self%time%it, self%pic%charge_conservation_save) /= 0_I4P) return
   if (self%time%dt <= 0._R8P) return
   self%charge_conservation_step = .true.

   self%charge_conservation_acc = -self%q(self%nv,:,:,:,:) / self%time%dt
   self%charge_conservation_divj = 0._R8P
   endsubroutine initialize_charge_conservation_diagnostic

   subroutine accumulate_charge_conservation_current(self, q, weight)
   !< Accumulate beta_s div(J_s) for the current PIC RK stage.
   implicit none
   class(prism_cpu_object), intent(inout) :: self
   real(R8P),               intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:)
   real(R8P),               intent(in)    :: weight

   if (.not. is_pic_model(self%physics%physical_model)) return
   if (.not. self%charge_conservation_step) return
   if (.not. allocated(self%charge_conservation_acc)) return

   call self%adam%field%update_ghost_local(grid=self%adam%grid, maps=self%adam%maps, q=q)
   call self%adam%field%update_ghost_mpi(grid=self%adam%grid, maps=self%adam%maps, q=q)
   if (trim(self%pic%current_weighting_model) == CONSERVING_CURRENT_WEIGHTING_MODEL) then
      call impose_odd_current_ghosts(self=self, q=q)
   else
      call impose_zero_current_ghosts(self=self, q=q)
   endif
   call self%compute_divergence(hs=self%fdv_half_stencils(1), ivar=self%physics%var_Jx, q=q, &
                                divergence=self%charge_conservation_divj)
   self%charge_conservation_acc = self%charge_conservation_acc + weight * self%charge_conservation_divj
   endsubroutine accumulate_charge_conservation_current

   subroutine finalize_charge_conservation_diagnostic(self)
   !< Finalize max |(rho_np1-rho_n)/dt + sum_s beta_s div(J_s)|.
   implicit none
   class(prism_cpu_object), intent(inout) :: self
   integer(I4P)                           :: i, j, k, b
   real(R8P)                              :: local_error

   if (.not. is_pic_model(self%physics%physical_model)) return
   if (.not. self%charge_conservation_step) return
   if (.not. allocated(self%charge_conservation_acc)) return
   if (self%time%dt <= 0._R8P) return

   self%charge_conservation_acc = self%charge_conservation_acc + self%q(self%nv,:,:,:,:) / self%time%dt
   local_error = 0._R8P
   do b=1, self%blocks_number
      do k=1, self%nk
         do j=1, self%nj
            do i=1, self%ni
               local_error = max(local_error, abs(self%charge_conservation_acc(i,j,k,b)))
            enddo
         enddo
      enddo
   enddo
   self%charge_conservation_error_max = local_error
   self%charge_conservation_ready = .true.
   endsubroutine finalize_charge_conservation_diagnostic

   subroutine save_charge_conservation_diagnostic(self)
   !< Save the 12-column PIC charge-conservation diagnostic for the current completed step.
   implicit none
   class(prism_cpu_object), intent(inout) :: self
   integer(I4P)                           :: i, j, k, b
   real(R8P)                              :: cell_volume
   real(R8P)                              :: volume_local
   real(R8P)                              :: volume_global
   real(R8P)                              :: Q_particles
   real(R8P)                              :: Q_deposited
   real(R8P)                              :: R_sum
   real(R8P)                              :: R_abs_sum
   real(R8P)                              :: R2_sum
   real(R8P)                              :: R_linf
   real(R8P)                              :: Gauss_abs_sum
   real(R8P)                              :: Gauss2_sum
   real(R8P)                              :: Gauss_linf
   real(R8P)                              :: residual
   real(R8P)                              :: gauss_error
   real(R8P)                              :: R_cont_L1
   real(R8P)                              :: R_cont_L2
   real(R8P)                              :: dQ_num_net
   real(R8P)                              :: dQ_num_abs
   real(R8P)                              :: Gauss_L1
   real(R8P)                              :: Gauss_L2

   if (.not. is_pic_model(self%physics%physical_model)) return
   if (.not. self%charge_conservation_ready) return
   if (.not. allocated(self%charge_conservation_acc)) return
   if (self%time%dt <= 0._R8P) return

   Q_particles = 0._R8P
   if (allocated(self%q_pic)) Q_particles = sum(self%q_pic(7,:))
   Q_deposited   = 0._R8P
   R_sum         = 0._R8P
   R_abs_sum     = 0._R8P
   R2_sum        = 0._R8P
   R_linf        = 0._R8P
   Gauss_abs_sum = 0._R8P
   Gauss2_sum    = 0._R8P
   Gauss_linf    = 0._R8P
   volume_local  = 0._R8P

   do b=1, self%blocks_number
      cell_volume = product(self%adam%field%dxyz(:,b))
      volume_local = volume_local + real(self%ni*self%nj*self%nk, R8P) * cell_volume
      do k=1, self%nk
         do j=1, self%nj
            do i=1, self%ni
               residual = self%charge_conservation_acc(i,j,k,b)
               gauss_error = self%divergence(1,i,j,k,b) - self%q(self%nv,i,j,k,b)
               Q_deposited   = Q_deposited   + self%q(self%nv,i,j,k,b) * cell_volume
               R_sum         = R_sum         + residual * cell_volume
               R_abs_sum     = R_abs_sum     + abs(residual) * cell_volume
               R2_sum        = R2_sum        + residual * residual * cell_volume
               R_linf        = max(R_linf, abs(residual))
               Gauss_abs_sum = Gauss_abs_sum + abs(gauss_error) * cell_volume
               Gauss2_sum    = Gauss2_sum    + gauss_error * gauss_error * cell_volume
               Gauss_linf    = max(Gauss_linf, abs(gauss_error))
            enddo
         enddo
      enddo
   enddo

   call MPI_ALLREDUCE(MPI_IN_PLACE, Q_particles,   1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, Q_deposited,   1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, R_sum,         1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, R_abs_sum,     1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, R2_sum,        1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, Gauss_abs_sum, 1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, Gauss2_sum,    1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, volume_local,  1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, R_linf,        1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, Gauss_linf,    1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)

   volume_global = volume_local
   if (volume_global <= 0._R8P) return

   R_cont_L1  = R_abs_sum / volume_global
   R_cont_L2  = sqrt(R2_sum / volume_global)
   dQ_num_net = self%time%dt * R_sum
   dQ_num_abs = self%time%dt * R_abs_sum
   Gauss_L1   = Gauss_abs_sum / volume_global
   Gauss_L2   = sqrt(Gauss2_sum / volume_global)

   call self%io%save_charge_conservation_history(time=self%time%time, Q_particles=Q_particles,                  &
                                                 Q_deposited=Q_deposited,                                      &
                                                 Q_deposition_error=Q_deposited-Q_particles,                   &
                                                 R_cont_L1=R_cont_L1, R_cont_L2=R_cont_L2, R_cont_Linf=R_linf, &
                                                 dQ_num_net=dQ_num_net, dQ_num_abs=dQ_num_abs,                 &
                                                 Gauss_L1=Gauss_L1, Gauss_L2=Gauss_L2, Gauss_Linf=Gauss_linf)
   endsubroutine save_charge_conservation_diagnostic

   subroutine solve_pic_charge_conserving_current_dispatch(self, q, hq)
   !< Select the configured charge-conserving current reconstruction.
   implicit none
   class(prism_cpu_object), intent(inout) :: self
   real(R8P),               intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:)
   real(R8P),               intent(in)    :: hq(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:)

   select case(trim(self%pic%current_conserving_solver))
   case(LONDRILLO_CURRENT_CONSERVING_SOLVER)
      call solve_pic_charge_conserving_current_londrillo(self=self, q=q, hq=hq)
   case(TOTORICA_CURRENT_CONSERVING_SOLVER, ESIRKEPOV_MODIFIED_CURRENT_CONSERVING_SOLVER)
      call solve_pic_charge_conserving_current_modified(self=self, q=q, hq=hq)
   case default
      call mpih%error_stop(msg=': unsupported current_conserving_solver '//trim(self%pic%current_conserving_solver))
   endselect
   endsubroutine solve_pic_charge_conserving_current_dispatch

   subroutine ensure_londrillo_current_solver_cache(self)
   !< Factor the interior face map plus one checkerboard constraint per line.
   implicit none
   class(prism_cpu_object), intent(inout) :: self
   real(R8P), allocatable                 :: face_map(:,:)
   integer(I4P)                           :: b, dir, n, face, col, maxn

   if (allocated(self%londrillo_current_matrix_x)) then
      if (self%londrillo_current_cache_ni == self%ni .and. self%londrillo_current_cache_nj == self%nj .and. &
          self%londrillo_current_cache_nk == self%nk .and. self%londrillo_current_cache_nb == self%blocks_number .and. &
          self%londrillo_current_cache_hs == self%fdv_half_stencils(1)) return
   endif
   if (allocated(self%londrillo_current_matrix_x)) deallocate(self%londrillo_current_matrix_x)
   if (allocated(self%londrillo_current_matrix_y)) deallocate(self%londrillo_current_matrix_y)
   if (allocated(self%londrillo_current_matrix_z)) deallocate(self%londrillo_current_matrix_z)
   if (allocated(self%londrillo_current_pivot_x)) deallocate(self%londrillo_current_pivot_x)
   if (allocated(self%londrillo_current_pivot_y)) deallocate(self%londrillo_current_pivot_y)
   if (allocated(self%londrillo_current_pivot_z)) deallocate(self%londrillo_current_pivot_z)
   allocate(self%londrillo_current_matrix_x(self%ni,self%ni,self%blocks_number), &
            self%londrillo_current_matrix_y(self%nj,self%nj,self%blocks_number), &
            self%londrillo_current_matrix_z(self%nk,self%nk,self%blocks_number))
   allocate(self%londrillo_current_pivot_x(self%ni,self%blocks_number), &
            self%londrillo_current_pivot_y(self%nj,self%blocks_number), &
            self%londrillo_current_pivot_z(self%nk,self%blocks_number))
   maxn = max(self%ni,self%nj,self%nk)
   allocate(face_map(0:maxn,1:maxn))
   do b=1,self%blocks_number
      do dir=1,3
         select case(dir)
         case(1)
            n = self%ni
         case(2)
            n = self%nj
         case(3)
            n = self%nk
         endselect
         call build_centered_reconstruction_matrix(self=self, n=n, a=face_map(0:n,1:n))
         select case(dir)
         case(1)
            do face=1,n-1
               self%londrillo_current_matrix_x(face,1:n,b) = face_map(face,1:n)
            enddo
            do col=1,n
               self%londrillo_current_matrix_x(n,col,b) = (-1._R8P)**col
            enddo
            call factorize_matrix_pivot(a=self%londrillo_current_matrix_x(:,:,b), &
                                        pivot=self%londrillo_current_pivot_x(:,b), n=n)
         case(2)
            do face=1,n-1
               self%londrillo_current_matrix_y(face,1:n,b) = face_map(face,1:n)
            enddo
            do col=1,n
               self%londrillo_current_matrix_y(n,col,b) = (-1._R8P)**col
            enddo
            call factorize_matrix_pivot(a=self%londrillo_current_matrix_y(:,:,b), &
                                        pivot=self%londrillo_current_pivot_y(:,b), n=n)
         case(3)
            do face=1,n-1
               self%londrillo_current_matrix_z(face,1:n,b) = face_map(face,1:n)
            enddo
            do col=1,n
               self%londrillo_current_matrix_z(n,col,b) = (-1._R8P)**col
            enddo
            call factorize_matrix_pivot(a=self%londrillo_current_matrix_z(:,:,b), &
                                        pivot=self%londrillo_current_pivot_z(:,b), n=n)
         endselect
      enddo
   enddo
   deallocate(face_map)
   self%londrillo_current_cache_ni = self%ni
   self%londrillo_current_cache_nj = self%nj
   self%londrillo_current_cache_nk = self%nk
   self%londrillo_current_cache_nb = self%blocks_number
   self%londrillo_current_cache_hs = self%fdv_half_stencils(1)
   endsubroutine ensure_londrillo_current_solver_cache

   subroutine solve_pic_charge_conserving_current_londrillo(self, q, hq)
   !< Londrillo et al. 2010 (P = I, rho unfiltered): integrate Esirkepov's directional charge changes to faces and invert
   !< D = G A along every line, the collocated null mode of A fixed by the checkerboard constraint.
   implicit none
   class(prism_cpu_object), intent(inout) :: self
   real(R8P),               intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:)
   real(R8P),               intent(in)    :: hq(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:)
   integer(I4P)                           :: b, i, j, k, n, maxn
   real(R8P), allocatable                 :: flux(:), rhs(:), sol(:)

   call ensure_londrillo_current_solver_cache(self=self)
   maxn = max(self%ni,self%nj,self%nk)
   allocate(flux(0:maxn), rhs(maxn), sol(maxn))
   q(self%physics%var_Jx:self%physics%var_Jz,:,:,:,:) = 0._R8P
   do b=1,self%blocks_number
      n = self%ni
      do k=1,self%nk
         do j=1,self%nj
            call build_esirkepov_face_line(self=self, source=hq(1,1:n,j,k,b), dir=1_I4P, b=b, n=n, flux=flux)
            rhs(1:n-1) = flux(1:n-1) ; rhs(n) = 0._R8P
            call solve_factored_matrix_pivot(a=self%londrillo_current_matrix_x(:,:,b), pivot=self%londrillo_current_pivot_x(:,b), &
                                             rhs=rhs(1:n), sol=sol(1:n), n=n)
            call update_esirkepov_face_residual(self=self, n=n, sol=sol, flux=flux)
            q(self%physics%var_Jx,1:n,j,k,b) = sol(1:n)
         enddo
      enddo
      n = self%nj
      do k=1,self%nk
         do i=1,self%ni
            call build_esirkepov_face_line(self=self, source=hq(2,i,1:n,k,b), dir=2_I4P, b=b, n=n, flux=flux)
            rhs(1:n-1) = flux(1:n-1) ; rhs(n) = 0._R8P
            call solve_factored_matrix_pivot(a=self%londrillo_current_matrix_y(:,:,b), pivot=self%londrillo_current_pivot_y(:,b), &
                                             rhs=rhs(1:n), sol=sol(1:n), n=n)
            call update_esirkepov_face_residual(self=self, n=n, sol=sol, flux=flux)
            q(self%physics%var_Jy,i,1:n,k,b) = sol(1:n)
         enddo
      enddo
      n = self%nk
      do j=1,self%nj
         do i=1,self%ni
            call build_esirkepov_face_line(self=self, source=hq(3,i,j,1:n,b), dir=3_I4P, b=b, n=n, flux=flux)
            rhs(1:n-1) = flux(1:n-1) ; rhs(n) = 0._R8P
            call solve_factored_matrix_pivot(a=self%londrillo_current_matrix_z(:,:,b), pivot=self%londrillo_current_pivot_z(:,b), &
                                             rhs=rhs(1:n), sol=sol(1:n), n=n)
            call update_esirkepov_face_residual(self=self, n=n, sol=sol, flux=flux)
            q(self%physics%var_Jz,i,j,1:n,b) = sol(1:n)
         enddo
      enddo
   enddo
   call impose_odd_current_ghosts(self=self, q=q)
   endsubroutine solve_pic_charge_conserving_current_londrillo

   integer(I4P) function modified_filter_radius(self) result(radius)
   !< Cells reached by the P filter, plus one for the half-cell shift of the odd filters (boundary margin).
   implicit none
   class(prism_cpu_object), intent(in) :: self
   real(R8P)                           :: p(-7:7), qw(0:9)
   integer(I4P)                        :: qfirst, nq

   call modified_kernels(self=self, p=p, qw=qw, radius=radius, qfirst=qfirst, nq=nq)
   endfunction modified_filter_radius

   function modified_position_shift(self) result(shift)
   !< Odd esirkepov_Q<N> deposit the base shape on the dual nodes x_c+dx/2 (P has an even number of taps, dual nodes to
   !< centers): this equals the regular deposit of the particle at x-dx/2. Zero for the even filters and the other solvers.
   implicit none
   class(prism_cpu_object), intent(in) :: self
   real(R8P)                           :: shift(3)

   shift = 0._R8P
   if (trim(self%pic%current_conserving_solver) /= ESIRKEPOV_MODIFIED_CURRENT_CONSERVING_SOLVER) return
   if (mod(self%pic%esirkepov_q, 2_I4P) == 1_I4P) shift = 0.5_R8P*self%adam%field%dxyz(:,1)
   endfunction modified_position_shift

   subroutine modified_kernels(self, p, qw, radius, qfirst, nq)
   !< P and Q kernels of the matched current in use (matched_kernels of prism_pic_object).
   implicit none
   class(prism_cpu_object), intent(in)  :: self
   real(R8P),               intent(out) :: p(-7:7), qw(0:9)
   integer(I4P),            intent(out) :: radius, qfirst, nq

   call matched_kernels(solver=self%pic%current_conserving_solver, q=self%pic%esirkepov_q, hs=self%fdv_half_stencils(1), &
                        p=p, qw=qw, radius=radius, qfirst=qfirst, nq=nq)
   endsubroutine modified_kernels

   subroutine filter_modified_axis(input, output, axis, p, radius, odd_lo, odd_hi)
   !< Zero extension outside the block (supported particles stay in the bulk), odd mirror of the centers across an
   !< absorbing PEC face (odd_lo/odd_hi: the odd image of the charge, and of the fluxes tangential to the face).
   implicit none
   real(R8P),    intent(in)  :: input(1:,1:,1:), p(-7:7)
   real(R8P),    intent(out) :: output(1:,1:,1:)
   integer(I4P), intent(in)  :: axis, radius
   logical,      intent(in), optional :: odd_lo, odd_hi
   integer(I4P)             :: i,j,k,s,ii,jj,kk,m,n
   logical                  :: olo, ohi
   real(R8P)                :: sgn

   olo = .false. ; if (present(odd_lo)) olo = odd_lo
   ohi = .false. ; if (present(odd_hi)) ohi = odd_hi
   n = size(input, axis)
   if (olo .or. ohi) then
      output = 0._R8P
      do k=1,size(input,3)
         do j=1,size(input,2)
            do i=1,size(input,1)
               do s=-radius,radius
                  ii=i ; jj=j ; kk=k
                  select case(axis)
                  case(1) ; m=i+s
                  case(2) ; m=j+s
                  case(3) ; m=k+s
                  endselect
                  sgn = 1._R8P
                  if (m < 1 .and. olo) then
                     m = 1 - m ; sgn = -1._R8P
                  elseif (m > n .and. ohi) then
                     m = 2*n + 1 - m ; sgn = -1._R8P
                  endif
                  if (m < 1 .or. m > n) cycle
                  select case(axis)
                  case(1) ; ii=m
                  case(2) ; jj=m
                  case(3) ; kk=m
                  endselect
                  output(i,j,k) = output(i,j,k) + sgn*p(s)*input(ii,jj,kk)
               enddo
            enddo
         enddo
      enddo
      return
   endif

   output = 0._R8P
   do k=1,size(input,3)
      do j=1,size(input,2)
         do i=1,size(input,1)
            do s=-radius,radius
               ii=i ; jj=j ; kk=k
               select case(axis)
               case(1) ; ii=i+s
               case(2) ; jj=j+s
               case(3) ; kk=k+s
               endselect
               if (ii<1 .or. ii>size(input,1) .or. jj<1 .or. jj>size(input,2) .or. &
                   kk<1 .or. kk>size(input,3)) cycle
               output(i,j,k) = output(i,j,k) + p(s)*input(ii,jj,kk)
            enddo
         enddo
      enddo
   enddo
   endsubroutine filter_modified_axis

   subroutine filter_matched_box_axis(input, output, axis, w, first, periodic, odd_lo, odd_hi)
   !< Convolution along one axis of the matched box current, output_c = sum_t w(t) input_{c+first+t}: circular along a
   !< periodic axis (the fold of deposit_matched_current), the odd mirror of the centers across an absorbing face
   !< (odd_lo/odd_hi: c <-> 1-c, c <-> 2n+1-c, negated; P of the charge and of the transverse current, the image of the
   !< grounded wall, as filter_modified_axis), zero extension otherwise (supports stay off the other faces,
   !< check_matched_support). Q: w = qw(0:nq-1), first = qfirst (faces to cells, face f stored at cell f);
   !< P: w = p(-radius:radius), first = -radius. FNL twin: box_filter_axis.
   implicit none
   real(R8P),    intent(in)           :: input(1:,1:,1:), w(0:)
   real(R8P),    intent(out)          :: output(1:,1:,1:)
   integer(I4P), intent(in)           :: axis, first
   logical,      intent(in)           :: periodic
   logical,      intent(in), optional :: odd_lo, odd_hi
   integer(I4P)                       :: i, j, k, t, ii, jj, kk, m, n(3)
   logical                            :: olo, ohi
   real(R8P)                          :: sgn

   olo = .false. ; if (present(odd_lo)) olo = odd_lo
   ohi = .false. ; if (present(odd_hi)) ohi = odd_hi
   n = shape(input)
   output = 0._R8P
   do k=1, n(3)
      do j=1, n(2)
         do i=1, n(1)
            do t=0, size(w)-1
               ii = i ; jj = j ; kk = k
               select case(axis)
               case(1) ; m = i + first + t
               case(2) ; m = j + first + t
               case(3) ; m = k + first + t
               endselect
               sgn = 1._R8P
               if (periodic) then
                  m = modulo(m-1_I4P, n(axis)) + 1_I4P
               elseif (m < 1 .and. olo) then
                  m = 1 - m ; sgn = -1._R8P
               elseif (m > n(axis) .and. ohi) then
                  m = 2*n(axis) + 1 - m ; sgn = -1._R8P
               endif
               if (m < 1 .or. m > n(axis)) cycle
               select case(axis)
               case(1) ; ii = m
               case(2) ; jj = m
               case(3) ; kk = m
               endselect
               output(i,j,k) = output(i,j,k) + sgn*w(t)*input(ii,jj,kk)
            enddo
         enddo
      enddo
   enddo
   endsubroutine filter_matched_box_axis

   subroutine filter_matched_faces_axis(input, slot, output, axis, qw, qfirst, nq, even_lo, even_hi)
   !< Q of the matched box current along its own axis (faces to cells), with the low absorbing face: input holds the
   !< faces 1..n (face f stored at cell f), slot the face 0 (the flux through the low wall, one value per transverse cell).
   !< Across an absorbing face Q reads the even mirror of the face fluxes (f <-> -f, f <-> 2n-f), the faces past the
   !< others are zero (supports stay off them). Same taps and order as modified_current_line (the line solve).
   implicit none
   real(R8P),    intent(in)  :: input(1:,1:,1:), slot(1:,1:), qw(0:9)
   real(R8P),    intent(out) :: output(1:,1:,1:)
   integer(I4P), intent(in)  :: axis, qfirst, nq
   logical,      intent(in)  :: even_lo, even_hi
   real(R8P), allocatable    :: flux(:)
   integer(I4P)              :: i, t1, t2, t, f, n, n1, n2

   n = size(input, axis)
   select case(axis)
   case(1) ; n1 = size(input,2) ; n2 = size(input,3)
   case(2) ; n1 = size(input,1) ; n2 = size(input,3)
   case(3) ; n1 = size(input,1) ; n2 = size(input,2)
   endselect
   allocate(flux(0:n))
   output = 0._R8P
   do t2=1, n2
      do t1=1, n1
         flux(0) = slot(t1,t2)
         select case(axis)
         case(1) ; flux(1:n) = input(:,t1,t2)
         case(2) ; flux(1:n) = input(t1,:,t2)
         case(3) ; flux(1:n) = input(t1,t2,:)
         endselect
         do i=1, n
            do t=0, nq-1
               f = i + qfirst + t
               if (f < 0 .and. even_lo) f = -f
               if (f > n .and. even_hi) f = 2*n - f
               if (f < 0 .or. f > n) cycle
               select case(axis)
               case(1) ; output(i,t1,t2) = output(i,t1,t2) + qw(t)*flux(f)
               case(2) ; output(t1,i,t2) = output(t1,i,t2) + qw(t)*flux(f)
               case(3) ; output(t1,t2,i) = output(t1,t2,i) + qw(t)*flux(f)
               endselect
            enddo
         enddo
      enddo
   enddo
   endsubroutine filter_matched_faces_axis

   subroutine filter_matched_passes(self, kernel, fa, fb, axis)
   !< The P or Q kernel of the matched current along one axis as the passes of matched_factors (issue #112, M3 F2), each
   !< a filter_matched_box_axis: fa in, fa out (fb scratch). Equal to the single convolution up to roundoff (zero
   !< extension between the passes only near a non-periodic face, which no support reaches).
   implicit none
   class(prism_cpu_object), intent(in)    :: self
   character(1),            intent(in)    :: kernel
   real(R8P),               intent(inout) :: fa(1:,1:,1:), fb(1:,1:,1:)
   integer(I4P),            intent(in)    :: axis
   real(R8P)                              :: w(0:6,3)
   integer(I4P)                           :: nf, first(3), ntaps(3), f

   call matched_factors(solver=self%pic%current_conserving_solver, q=self%pic%esirkepov_q, hs=self%fdv_half_stencils(1), &
                        kernel=kernel, nf=nf, first=first, ntaps=ntaps, w=w)
   do f=1, nf
      call filter_matched_box_axis(input=fa, output=fb, axis=axis, w=w(0:ntaps(f)-1,f), first=first(f), &
                                   periodic=self%pic%bc%is_periodic(axis))
      fa = fb
   enddo
   endsubroutine filter_matched_passes

   subroutine matched_shape_1d(self, axis, b, x, ic, radius, w, dw)
   !< Base-shape weights of the matched current and charge along one axis, on the cells ic-radius..ic+radius: closed
   !< B-spline (bspline_closed_weights) or Gaussian normalized on the stencil, as compute_pic_esirkepov_displacement. Cell
   !< indices are unwrapped (any i, center emin+(i-1/2)dx), so that a shape across a periodic face is built in one piece and
   !< folded afterwards; the current and the charge take the same weights, so the continuity is exact to roundoff.
   !< dw, when present: the derivative of the weights with respect to x (the t0 current, deposit_matched_current linear).
   implicit none
   class(prism_cpu_object), intent(in)            :: self
   integer(I4P),            intent(in)            :: axis, b, ic, radius
   real(R8P),               intent(in)            :: x
   real(R8P),               intent(out)           :: w(ic-radius:ic+radius)
   real(R8P),               intent(out), optional :: dw(ic-radius:ic+radius)
   real(R8P), parameter                 :: tau_pu = 1.e-10_R8P !< Max |raw weight sum - 1| before the closure.
   real(R8P)                            :: xc(ic-radius:ic+radius), dx, cutoff_limit, weight_sum, pu_error, dweight_sum
   integer(I4P)                         :: i, order, smin, smax

   dx = self%adam%field%dxyz(axis,b)
   do i=ic-radius, ic+radius
      xc(i) = self%adam%field%emin(axis,b) + (real(i,R8P) - 0.5_R8P)*dx
   enddo
   w = 0._R8P
   select case(trim(self%pic%particle_weighting_model))
   case('NGP')     ; order = 0_I4P
   case('CIC')     ; order = 1_I4P
   case('TSC')     ; order = 2_I4P
   case('cubic')   ; order = 3_I4P
   case('quartic') ; order = 4_I4P
   case('quintic') ; order = 5_I4P
   case('sextic')  ; order = 6_I4P
   case('Gaussian')
      cutoff_limit = self%pic%cutoff_sigma + 64._R8P*epsilon(self%pic%cutoff_sigma)*max(1._R8P, abs(self%pic%cutoff_sigma))
      do i=ic-radius, ic+radius
         w(i) = effective_gaussian_weight(r=(x-xc(i))/self%pic%sigma, shift=dx/self%pic%sigma, &
                                           cutoff_limit=cutoff_limit, filter=.false.)
      enddo
      weight_sum = sum(w)
      if (weight_sum <= tiny(1._R8P)) call mpih%error_stop(msg=': empty Gaussian support in the matched current')
      w = w / weight_sum
      if (present(dw)) then
         ! d/dx of g_i / sum g: (g_i' - w_i sum g') / sum g, g' = d g / d r / sigma
         do i=ic-radius, ic+radius
            dw(i) = effective_gaussian_derivative(r=(x-xc(i))/self%pic%sigma, shift=dx/self%pic%sigma, &
                                                  cutoff_limit=cutoff_limit, filter=.false.)/self%pic%sigma
         enddo
         dweight_sum = sum(dw)
         dw = (dw - w*dweight_sum) / weight_sum
      endif
      return
   case default
      call mpih%error_stop(msg=': unsupported particle weighting in the matched current')
   endselect
   call set_bspline_stencil(order=order, x_p=x, x_c=xc(ic), i_p=ic, i_min=smin, i_max=smax)
   call bspline_closed_weights(order=order, x_p=x, x_cell=xc(smin:smax), dx=dx, w=w(smin:smax), pu_error=pu_error)
   if (present(dw)) then
      if (order < 1_I4P) call mpih%error_stop(msg=': the t0 current needs a shape derivative: NGP has none')
      dw = 0._R8P
      call bspline_closed_derivative_weights(order=order, x_p=x, x_cell=xc(smin:smax), dx=dx, dw=dw(smin:smax))
   endif
   ! NGP is discontinuous: a raw weight of 0 on the owning cell (tie between ceiling and x_cell) is closed to 1, not an error
   if (order > 0_I4P .and. pu_error > tau_pu) &
      call mpih%error_stop(msg=': matched-current B-spline weights do not sum to one on the deposition stencil')
   endsubroutine matched_shape_1d

   subroutine check_matched_support(self, lo, hi)
   !< Along a non-periodic axis the cells lo..hi of a particle support, widened by the P taps, must stay inside the block.
   implicit none
   class(prism_cpu_object), intent(in) :: self
   integer(I4P),            intent(in) :: lo(3), hi(3)
   integer(I4P)                        :: a, n(3), margin

   n = [self%ni, self%nj, self%nk]
   margin = modified_filter_radius(self)
   do a=1, 3
      if (self%pic%bc%is_periodic(a)) cycle
      if ((lo(a) <= margin .and. .not.self%pic%bc%is_wall(2*a-1)) .or. &
          (n(a)-hi(a) <= margin .and. .not.self%pic%bc%is_wall(2*a))) &
         call mpih%error_stop(msg=': '//self%pic%conserving_solver_name()//' P filter support reaches a boundary '// &
                                  'without particle closure')
   enddo
   endsubroutine check_matched_support

   function fold_matched_cell(self, idx, face_axis, sgn, fold, windex) result(kind)
   !< Fold an unwrapped cell into the block interior along the periodic axes. Across an absorbing face the cell is
   !< dropped (the charge gone to ground; its image is made by the odd/even mirrors of the filters), except the face 0
   !< of the low wall along face_axis (the axis of a face-centered current, 0 for the charge): the boundary slot of the
   !< flux through that wall. Across a reflecting face the cell is folded back even (centers c <-> 1-c, c <-> 2n+1-c) and
   !< the faces along face_axis odd (f <-> -f, f <-> 2n-f, sgn negated; the face on the wall itself dropped: its folded
   !< flux is zero): a reflection is the sum of two sinks, the unfolded particle going into the wall and its mirror image
   !< coming out of it, whose wall fluxes cancel; so the filters close as at an absorbing face (P odd, Q even, the PEC
   !< images of the field ghosts) and Gauss holds as for the sink. Along the other axes the cell must be inside. kind: 0
   !< dropped, 1 interior, 2 slot.
   !< The walls that fold come per particle (prism_pic_bc_object%particle_folds: the faces that reflect it, phase R6) with
   !< their global face index p along the normal (0 or n at a PEC face, the inner plane of a PML face, the block being
   !< the domain): centers c beyond p go to 2p+1-c, faces f beyond p to 2p-f (odd), the face p itself dropped. At an
   !< inner plane the filters stay open (no conductor, no field images): the fold of the raw weights alone keeps the
   !< continuity, the folded raw current of a cell being minus the change of the folded raw charge.
   implicit none
   class(prism_cpu_object), intent(in)    :: self
   integer(I4P),            intent(inout) :: idx(3)
   integer(I4P),            intent(in)    :: face_axis
   real(R8P),               intent(out)   :: sgn       !< Sign of the folded value (-1: odd image of a normal flux).
   logical,                 intent(in)    :: fold(6)   !< The wall of the face folds the particle.
   integer(I4P),            intent(in)    :: windex(6) !< Global face index of the walls.
   integer(I4P)                           :: kind
   integer(I4P)                           :: a, n(3), p
   logical                                :: on_wall   !< The face lies on a folding wall (dropped).

   n = [self%ni, self%nj, self%nk]
   kind = 1_I4P
   sgn = 1._R8P
   do a=1, 3
      if (self%pic%bc%is_periodic(a)) then
         idx(a) = modulo(idx(a)-1_I4P, n(a)) + 1_I4P
         cycle
      endif
      on_wall = .false.
      if (fold(2*a-1)) then
         p = windex(2*a-1)
         if (a == face_axis) then
            if (idx(a) == p) then
               kind = 0_I4P ; on_wall = .true.
            elseif (idx(a) < p) then
               idx(a) = 2_I4P*p - idx(a) ; sgn = -sgn
            endif
         elseif (idx(a) <= p) then
            idx(a) = 2_I4P*p + 1_I4P - idx(a)
         endif
      endif
      if (fold(2*a)) then
         p = windex(2*a)
         if (a == face_axis) then
            if (idx(a) == p) then
               kind = 0_I4P ; on_wall = .true.
            elseif (idx(a) > p) then
               idx(a) = 2_I4P*p - idx(a) ; sgn = -sgn
            endif
         elseif (idx(a) > p) then
            idx(a) = 2_I4P*p + 1_I4P - idx(a)
         endif
      endif
      if (on_wall) then
         cycle
      elseif (idx(a) < 1_I4P .and. self%pic%bc%is_absorbing(2*a-1) .and. .not.fold(2*a-1)) then
         if (a == face_axis .and. idx(a) == 0_I4P) then
            if (kind == 1_I4P) kind = 2_I4P
         else
            kind = 0_I4P
         endif
      elseif (idx(a) > n(a) .and. self%pic%bc%is_absorbing(2*a) .and. .not.fold(2*a)) then
         kind = 0_I4P
      elseif (idx(a) < 1_I4P .or. idx(a) > n(a)) then
         call mpih%error_stop(msg=': '//self%pic%conserving_solver_name()//' support leaves the block along a '// &
                                  'non-periodic axis')
      endif
   enddo
   endfunction fold_matched_cell

   subroutine deposit_matched_current(self, q_ref, q_to, jc, linear)
   !< Matched current (totorica, esirkepov_Q<N>) of the trajectories q_ref -> q_to, folded into the block interior:
   !<   J_d = Q_d P_e1 P_e2 F_d^E,   F_d^E(f) = -dx_d/dt sum_{i<=f} W_d(i),
   !< W_d being Esirkepov's directional charge change. W_d = rho_q dL (x) [t0 (x) (s0 + ds/2) + dt (x) (s0/2 + ds/3)], with dL,
   !< t0, dt, s0, ds the 1-D weights (and their changes) along d and the transverse axes e1 < e2. Q and P are finite
   !< shift-invariant stencils, so they commute with the sum over the particles: each particle deposits only F_d^E on its
   !< box (face f stored at cell f), then Q_d P_e1 P_e2 are applied once on the block (filter_matched_box_axis, circular
   !< along the periodic axes). The prefix sum stays per particle: F_d^E vanishes past the box (sum of dL = 0, its roundoff
   !< residual cut as the zero-flux closure of the line solve did), so the current of a particle is exactly zero outside
   !< its box widened by the P and Q taps (no tails between particles) and the current through a periodic face is kept; a
   !< prefix sum on the grid would make J nonlocal and lose that k = 0 mode. Cells are unwrapped and folded modulo n along
   !< the periodic axes on writing. Absorbing (grounded PEC) faces: the prefix sum runs on the whole shape, the faces past
   !< a wall and the transverse cells beyond it are dropped (charge gone to ground) but the face 0 of a low wall, the flux
   !< through it, kept in a slot; Q reads the even mirror of the face fluxes across the wall, P the odd mirror of the
   !< centers (the image). In exact arithmetic it equals the line solve of the summed source
   !< (solve_pic_charge_conserving_current_modified, its boundary slots included). Single block
   !< (check_conserving_single_block). FNL twin: deposit_matched_current_box.
   !<
   !< linear = .true. (the t0 current, initialize_pic_conserving_current_time_zero): the dt -> 0 limit of the chord, the
   !< instantaneous current of the particles at q_ref with their velocities. The weight change along d is its first order
   !< dt v_d dw_d/dx (exact derivative of the shape, matched_shape_1d) and the transverse factors are the weights at q_ref
   !< (their changes are of higher order): J_d = rho_q v_d dx_d (-sum_{i<=f} dw_d/dx) w_e1 w_e2, then Q P P as above. A
   !< symmetric chord q -+ dt/2 v across a point where the shape's second derivative jumps (a TSC face) is off it by O(dt);
   !< the limit is not. q_to is not read.
   implicit none
   class(prism_cpu_object), intent(inout) :: self
   real(R8P),               intent(in)    :: q_ref(1:,1:), q_to(1:,1:)
   real(R8P),               intent(out)   :: jc(1:,1:,1:,1:,1:) !< Current (3, ni, nj, nk, nb), block interior.
   logical, optional,       intent(in)    :: linear             !< The instantaneous current of q_ref (t0).
   real(R8P), allocatable               :: w0(:,:), w1(:,:)    !< Endpoint weights (cell, axis).
   real(R8P), allocatable               :: dl(:,:), dt_(:,:)   !< Weight change along d, transverse weight change.
   logical                              :: lin
   real(R8P), allocatable               :: g(:), fa(:,:,:), fb(:,:,:)
   real(R8P), allocatable               :: slot_x(:,:), slot_y(:,:), slot_z(:,:) !< Flux through the low walls (face 0).
   real(R8P)                            :: p(-7:7), qw(0:9), shift(3), xr(3), xt(3), rho_q, value, s0, ds, sgn
   integer(I4P)                         :: radius, qfirst, nq, part, b, a, d, e1, e2, j, k, f, last
   integer(I4P)                         :: r(3), icr(3), ict(3), lo(3), hi(3), idx(3), windex(6)
   logical                              :: absorbing, fold(6)

   lin = .false. ; if (present(linear)) lin = linear
   call modified_kernels(self=self, p=p, qw=qw, radius=radius, qfirst=qfirst, nq=nq)
   shift = modified_position_shift(self)
   jc = 0._R8P
   absorbing = self%pic%bc%any_wall()
   allocate(slot_x(self%nj,self%nk), slot_y(self%ni,self%nk), slot_z(self%ni,self%nj))
   slot_x = 0._R8P ; slot_y = 0._R8P ; slot_z = 0._R8P
   b = 1_I4P
   call particle_weighting_radius(self=self, b=b, rx=r(1), ry=r(2), rz=r(3))
   do part=1, self%pic%particle_number
      if (.not.lin) then
         if (q_ref(7,part) /= q_to(7,part)) call mpih%error_stop(msg=': particle charge changed during an RK stage')
      endif
      xr = q_ref(1:3,part) - shift
      xt = q_to(1:3,part) - shift
      if (lin) xt = xr
      call self%pic%bc%particle_folds(qp=q_ref(:,part), fold=fold, index=windex)
      do a=1, 3
         icr(a) = ceiling((xr(a) - self%adam%field%emin(a,b)) / self%adam%field%dxyz(a,b))
         ict(a) = ceiling((xt(a) - self%adam%field%emin(a,b)) / self%adam%field%dxyz(a,b))
         lo(a) = min(icr(a), ict(a)) - r(a)
         hi(a) = max(icr(a), ict(a)) + r(a)
      enddo
      call check_matched_support(self=self, lo=lo, hi=hi)
      allocate(w0(minval(lo):maxval(hi),3), w1(minval(lo):maxval(hi),3))
      allocate(dl(minval(lo):maxval(hi),3), dt_(minval(lo):maxval(hi),3))
      w0 = 0._R8P ; w1 = 0._R8P
      if (lin) then
         ! the first order of the weight change along d, dt v_d dw_d/dx; no transverse change
         do a=1, 3
            call matched_shape_1d(self=self, axis=a, b=b, x=xr(a), ic=icr(a), radius=r(a), &
                                  w=w0(icr(a)-r(a):icr(a)+r(a),a), dw=w1(icr(a)-r(a):icr(a)+r(a),a))
            dl(:,a) = self%time%dt*q_ref(3+a,part)*w1(:,a)
         enddo
         dt_ = 0._R8P
      else
         do a=1, 3
            call matched_shape_1d(self=self, axis=a, b=b, x=xr(a), ic=icr(a), radius=r(a), w=w0(icr(a)-r(a):icr(a)+r(a),a))
            call matched_shape_1d(self=self, axis=a, b=b, x=xt(a), ic=ict(a), radius=r(a), w=w1(ict(a)-r(a):ict(a)+r(a),a))
         enddo
         dl = w1 - w0
         dt_ = dl
      endif
      rho_q = q_ref(7,part) / product(self%adam%field%dxyz(:,b))
      do d=1, 3
         select case(d)
         case(1) ; e1 = 2_I4P ; e2 = 3_I4P
         case(2) ; e1 = 1_I4P ; e2 = 3_I4P
         case(3) ; e1 = 1_I4P ; e2 = 2_I4P
         endselect
         ! longitudinal: face prefix sum of the weight change, zero-flux closure past the last change
         allocate(g(lo(d)-1:hi(d)))
         g(lo(d)-1) = 0._R8P
         last = lo(d) - 1_I4P
         do f=lo(d), hi(d)
            g(f) = g(f-1) - self%adam%field%dxyz(d,b)*rho_q*dl(f,d)/self%time%dt
            if (dl(f,d) /= 0._R8P) last = f
         enddo
         ! closure residual (sum of the weight change): the current_solver_residual of the line solves
         self%current_solver_residual_max = max(self%current_solver_residual_max, abs(g(hi(d))))
         ! Esirkepov current on the faces lo..last-1 times the transverse weights t0, dt (e1) and s0+ds/2, s0/2+ds/3 (e2)
         do k=lo(e2), hi(e2)
            s0 = w0(k,e2) ; ds = dt_(k,e2)
            do j=lo(e1), hi(e1)
               do f=lo(d), last-1
                  value = g(f)*(w0(j,e1)*(s0 + 0.5_R8P*ds) + dt_(j,e1)*(0.5_R8P*s0 + ds/3._R8P))
                  if (value == 0._R8P) cycle
                  idx(d) = f ; idx(e1) = j ; idx(e2) = k
                  select case(fold_matched_cell(self=self, idx=idx, face_axis=d, sgn=sgn, fold=fold, windex=windex))
                  case(1)
                     jc(d,idx(1),idx(2),idx(3),b) = jc(d,idx(1),idx(2),idx(3),b) + sgn*value
                  case(2)
                     select case(d)
                     case(1) ; slot_x(idx(2),idx(3)) = slot_x(idx(2),idx(3)) + value
                     case(2) ; slot_y(idx(1),idx(3)) = slot_y(idx(1),idx(3)) + value
                     case(3) ; slot_z(idx(1),idx(2)) = slot_z(idx(1),idx(2)) + value
                     endselect
                  endselect
               enddo
            enddo
         enddo
         deallocate(g)
      enddo
      deallocate(w0, w1, dl, dt_)
   enddo
   ! Q along d (faces to cells), then P along the transverse axes, on the block
   allocate(fa(self%ni,self%nj,self%nk), fb(self%ni,self%nj,self%nk))
   do d=1, 3
      select case(d)
      case(1) ; e1 = 2_I4P ; e2 = 3_I4P
      case(2) ; e1 = 1_I4P ; e2 = 3_I4P
      case(3) ; e1 = 1_I4P ; e2 = 2_I4P
      endselect
      if (absorbing) then
         ! absorbing faces: the full Q with the even mirror of the face fluxes and the wall slot along d, the full P with
         ! the odd mirror of the centers across the transverse walls (the taps and closures of the line solve)
         if (self%pic%bc%is_periodic(d)) then
            call filter_matched_box_axis(input=jc(d,:,:,:,b), output=fa, axis=d, w=qw(0:nq-1), first=qfirst, &
                                         periodic=.true.)
         else
            select case(d)
            case(1)
               call filter_matched_faces_axis(input=jc(d,:,:,:,b), slot=slot_x, output=fa, axis=d, qw=qw, qfirst=qfirst, &
                                              nq=nq, even_lo=self%pic%bc%is_wall(1), even_hi=self%pic%bc%is_wall(2))
            case(2)
               call filter_matched_faces_axis(input=jc(d,:,:,:,b), slot=slot_y, output=fa, axis=d, qw=qw, qfirst=qfirst, &
                                              nq=nq, even_lo=self%pic%bc%is_wall(3), even_hi=self%pic%bc%is_wall(4))
            case(3)
               call filter_matched_faces_axis(input=jc(d,:,:,:,b), slot=slot_z, output=fa, axis=d, qw=qw, qfirst=qfirst, &
                                              nq=nq, even_lo=self%pic%bc%is_wall(5), even_hi=self%pic%bc%is_wall(6))
            endselect
         endif
         call filter_matched_box_axis(input=fa, output=fb, axis=e1, w=p(-radius:radius), first=-radius, &
                                      periodic=self%pic%bc%is_periodic(e1), &
                                      odd_lo=self%pic%bc%is_wall(2*e1-1), odd_hi=self%pic%bc%is_wall(2*e1))
         call filter_matched_box_axis(input=fb, output=fa, axis=e2, w=p(-radius:radius), first=-radius, &
                                      periodic=self%pic%bc%is_periodic(e2), &
                                      odd_lo=self%pic%bc%is_wall(2*e2-1), odd_hi=self%pic%bc%is_wall(2*e2))
      elseif (self%pic%factorized_filters) then
         fa = jc(d,:,:,:,b)
         call filter_matched_passes(self=self, kernel='Q', fa=fa, fb=fb, axis=d)
         call filter_matched_passes(self=self, kernel='P', fa=fa, fb=fb, axis=e1)
         call filter_matched_passes(self=self, kernel='P', fa=fa, fb=fb, axis=e2)
      else
         call filter_matched_box_axis(input=jc(d,:,:,:,b), output=fa, axis=d, w=qw(0:nq-1), first=qfirst, &
                                      periodic=self%pic%bc%is_periodic(d))
         call filter_matched_box_axis(input=fa, output=fb, axis=e1, w=p(-radius:radius), first=-radius, &
                                      periodic=self%pic%bc%is_periodic(e1))
         call filter_matched_box_axis(input=fb, output=fa, axis=e2, w=p(-radius:radius), first=-radius, &
                                      periodic=self%pic%bc%is_periodic(e2))
      endif
      jc(d,:,:,:,b) = fa
   enddo
   deallocate(fa, fb)
   endsubroutine deposit_matched_current

   subroutine store_matched_current(self, q, jc)
   !< Write a matched current (block interior) into q and set its ghosts as the line solves did (impose_odd_current_ghosts).
   implicit none
   class(prism_cpu_object), intent(inout) :: self
   real(R8P),               intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:)
   real(R8P),               intent(in)    :: jc(1:,1:,1:,1:,1:)

   q(self%physics%var_Jx:self%physics%var_Jz,:,:,:,:) = 0._R8P
   q(self%physics%var_Jx:self%physics%var_Jz,1:self%ni,1:self%nj,1:self%nk,1:self%blocks_number) = jc
   call impose_odd_current_ghosts(self=self, q=q)
   endsubroutine store_matched_current

   subroutine deposit_matched_charge_box(self, q)
   !< Matched charge rho = P S rho^P of totorica and esirkepov_Q<N>: the unfiltered base shape (on the dual nodes x_c+dx/2 for
   !< the odd esirkepov_Q<N>, i.e. the particle seen at x-dx/2) filtered by P along every axis. P is a finite shift-invariant
   !< stencil, so it commutes with the sum over the particles: each particle deposits only its base shape, from the 1-D
   !< weights of matched_shape_1d (those of the matched current), folded into the block interior along the periodic axes as
   !< deposit_matched_current (the deposit with periodic faces), then P is applied once on the block along every axis
   !< (filter_matched_box_axis, circular along the periodic axes). Ghosts are zero. FNL twin: deposit_matched_charge_box.
   implicit none
   class(prism_cpu_object), intent(inout) :: self
   real(R8P),               intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:)
   real(R8P), allocatable                 :: w(:,:), fa(:,:,:), fb(:,:,:)
   real(R8P)                              :: p(-7:7), qw(0:9), shift(3), x(3), rho_q, value, sgn
   integer(I4P)                           :: radius, qfirst, nq, part, b, a, i, j, k
   integer(I4P)                           :: r(3), ic(3), lo(3), hi(3), idx(3), windex(6)
   logical                                :: fold(6)

   call modified_kernels(self=self, p=p, qw=qw, radius=radius, qfirst=qfirst, nq=nq)
   shift = modified_position_shift(self)
   b = 1_I4P
   call particle_weighting_radius(self=self, b=b, rx=r(1), ry=r(2), rz=r(3))
   q(self%nv,:,:,:,:) = 0._R8P
   allocate(w(0:2*maxval(r),3))
   do part=1, self%pic%particle_number
      x = self%q_pic(1:3,part) - shift
      call self%pic%bc%particle_folds(qp=self%q_pic(:,part), fold=fold, index=windex)
      do a=1, 3
         ic(a) = ceiling((x(a) - self%adam%field%emin(a,b)) / self%adam%field%dxyz(a,b))
         lo(a) = ic(a) - r(a) ; hi(a) = ic(a) + r(a)
      enddo
      call check_matched_support(self=self, lo=lo, hi=hi)
      do a=1, 3
         call matched_shape_1d(self=self, axis=a, b=b, x=x(a), ic=ic(a), radius=r(a), w=w(0:2*r(a),a))
      enddo
      rho_q = self%q_pic(7,part) / product(self%adam%field%dxyz(:,b))
      do k=lo(3), hi(3)
         do j=lo(2), hi(2)
            do i=lo(1), hi(1)
               value = rho_q*w(i-lo(1),1)*w(j-lo(2),2)*w(k-lo(3),3)
               if (value == 0._R8P) cycle
               idx = [i, j, k]
               if (fold_matched_cell(self=self, idx=idx, face_axis=0_I4P, sgn=sgn, fold=fold, windex=windex) /= 1_I4P) cycle
               q(self%nv,idx(1),idx(2),idx(3),b) = q(self%nv,idx(1),idx(2),idx(3),b) + value
            enddo
         enddo
      enddo
   enddo
   ! P along every axis, on the block
   allocate(fa(self%ni,self%nj,self%nk), fb(self%ni,self%nj,self%nk))
   if (self%pic%bc%any_wall()) then
      ! absorbing and reflecting faces: the full P with the odd mirror of the centers (the image of the PEC wall; a
      ! reflection is the sum of two sinks, the unfolded particle and its mirror image, see fold_matched_cell)
      call filter_matched_box_axis(input=q(self%nv,1:self%ni,1:self%nj,1:self%nk,b), output=fa, axis=1_I4P, &
                                   w=p(-radius:radius), first=-radius, periodic=self%pic%bc%is_periodic(1), &
                                   odd_lo=self%pic%bc%is_wall(1), odd_hi=self%pic%bc%is_wall(2))
      call filter_matched_box_axis(input=fa, output=fb, axis=2_I4P, w=p(-radius:radius), first=-radius, &
                                   periodic=self%pic%bc%is_periodic(2), &
                                   odd_lo=self%pic%bc%is_wall(3), odd_hi=self%pic%bc%is_wall(4))
      call filter_matched_box_axis(input=fb, output=fa, axis=3_I4P, w=p(-radius:radius), first=-radius, &
                                   periodic=self%pic%bc%is_periodic(3), &
                                   odd_lo=self%pic%bc%is_wall(5), odd_hi=self%pic%bc%is_wall(6))
   elseif (self%pic%factorized_filters) then
      fa = q(self%nv,1:self%ni,1:self%nj,1:self%nk,b)
      call filter_matched_passes(self=self, kernel='P', fa=fa, fb=fb, axis=1_I4P)
      call filter_matched_passes(self=self, kernel='P', fa=fa, fb=fb, axis=2_I4P)
      call filter_matched_passes(self=self, kernel='P', fa=fa, fb=fb, axis=3_I4P)
   else
      call filter_matched_box_axis(input=q(self%nv,1:self%ni,1:self%nj,1:self%nk,b), output=fa, axis=1_I4P, &
                                   w=p(-radius:radius), first=-radius, periodic=self%pic%bc%is_periodic(1))
      call filter_matched_box_axis(input=fa, output=fb, axis=2_I4P, w=p(-radius:radius), first=-radius, &
                                   periodic=self%pic%bc%is_periodic(2))
      call filter_matched_box_axis(input=fb, output=fa, axis=3_I4P, w=p(-radius:radius), first=-radius, &
                                   periodic=self%pic%bc%is_periodic(3))
   endif
   q(self%nv,1:self%ni,1:self%nj,1:self%nk,b) = fa
   endsubroutine deposit_matched_charge_box

   subroutine remove_at_planes_with_correction(self)
   !< EXPERIMENTAL (outflow R1s): remove the particles absorbed at the planes of the PML faces (end of a step, after the
   !< end-of-step deposit) and take away the field of their charge: the static equilibrium of the CFS scheme whose
   !< stretched divergence is rho_removed, solved in slabs by prism_pic_removal_slab_object (the same object as the FNL backend),
   !< D -= D_c and the auxiliary fields of the layers -= their static part, c D(D_c). The removed charge is the end-of-step
   !< charge minus that of the particles left (deposited again). Then their magnetic field (correct_magnetic, [PIC]
   !< wall_removal_magnetic). Uniform grid, one realm.
   class(prism_cpu_object), intent(inout) :: self
   real(R8P), pointer                     :: rho_old(:,:,:,:), bo(:,:,:,:,:)
   real(R8P), allocatable                 :: q_rem(:,:)
   integer(I4P)                           :: removed, removed_all, nb, b, i, j, k
   real(R8P)                              :: inv_eps_scale, inv_mu_scale, rloc, rmax
   real(R8P)                              :: t_start, t_deposit, t_solve, t_end

   t_start = MPI_WTIME()
   if (self%pic%bc%removal_magnetic) call stash_removed
   call self%pic%remove_at_planes(q_pic=self%q_pic, removed=removed)
   call MPI_ALLREDUCE(removed, removed_all, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   if (removed_all == 0_I4P) return
   if (.not.self%removal%active) call build_removal_solver(self=self)
   nb = self%adam%field%blocks_number
   rho_old => self%removal%rho_old ; bo => self%removal%bo
   ! the end-of-step charge before the removal (the deposit of all the particles, still in q)
   do k=1, self%nk
      do j=1, self%nj
         do i=1, self%ni
            do b=1, nb
               rho_old(b,i,j,k) = self%q(self%nv,i,j,k,b)
            enddo
         enddo
      enddo
   enddo
   self%removal%removed = self%removal%removed + removed_all
   call self%pic%particle_cartesian_grid_index(field=self%adam%field, grid=self%adam%grid, q_pic=self%q_pic)
   call deposit_pic_modified_charge(self=self, q=self%q)
   t_deposit = MPI_WTIME()
   ! the removed charge on the blocks
   rloc = 0._R8P
   do k=1, self%nk
      do j=1, self%nj
         do i=1, self%ni
            do b=1, nb
               rho_old(b,i,j,k) = rho_old(b,i,j,k) - self%q(self%nv,i,j,k,b)
               rloc = max(rloc, abs(rho_old(b,i,j,k)))
            enddo
         enddo
      enddo
   enddo
   call MPI_ALLREDUCE(rloc, rmax, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)
   call select_pml_field_scales(self=self, inv_eps_scale=inv_eps_scale, inv_mu_scale=inv_mu_scale)
   call correct_static_field(self=self, t_solve=t_solve)
   if (self%pic%bc%removal_magnetic) call correct_magnetic
   t_end = MPI_WTIME()
   if (mpih%myrank == 0) call mpih%print_message('PIC removed at the PML planes: '//trim(str(removed_all,.true.))// &
                                                 ' particles, max|rho| '//trim(str(rmax))//', in all '// &
                                                 trim(str(self%removal%removed,.true.))//'; time s: total '// &
                                                 trim(str(t_end-t_start))//' (removal + charge deposit '// &
                                                 trim(str(t_deposit-t_start))//', solve '//trim(str(t_solve))// &
                                                 ' of which exchanges '//trim(str(self%removal%t_comm))//')')
   contains
      subroutine stash_removed
      !< Keep the particles about to be removed (their velocities give the magnetic part).
      integer(I4P) :: n, m

      m = 0_I4P
      do n=1, self%pic%particle_number
         if (self%pic%bc%removed_at_plane(self%q_pic(:,n))) m = m + 1_I4P
      enddo
      allocate(q_rem(size(self%q_pic, dim=1),m))
      m = 0_I4P
      do n=1, self%pic%particle_number
         if (.not.self%pic%bc%removed_at_plane(self%q_pic(:,n))) cycle
         m = m + 1_I4P
         q_rem(:,m) = self%q_pic(:,n)
      enddo
      endsubroutine stash_removed

      subroutine correct_magnetic
      !< The magnetic field of the removed particles at first order in v/c, right after their static field (its potential phi
      !< is still in bo). Two forms with the same result, the one with fewer solves is taken: m <= 3 particles,
      !< B_c = mu (v_m x D_c + sum_p<m (v_p - v_m) x D_c,p), m - 1 solves on the charge of one particle; more, three solves on
      !< their current, one per component. The deposit of the end-of-step charge runs on the removed particles alone, their
      !< charge weighted; the charge slot is put back. The auxiliary fields fed by B stay: they decay into the static D
      !< already taken away (without them a spurious charge would stay in the layers).
      real(R8P), allocatable :: q_all(:,:), rho_keep(:,:,:,:), charge(:), v(:,:)
      integer(I4P)           :: np_all, m, d, solves, first, b, i, j, k
      real(R8P)              :: t, w(3)
      logical                :: single

      m = size(q_rem, dim=2)
      single = removed_all <= 3_I4P ; solves = merge(removed_all - 1_I4P, 3_I4P, single)
      if (single) then
         first = 0_I4P
         call MPI_EXSCAN(m, first, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, mpih%error)
         if (mpih%myrank == 0) first = 0_I4P
         allocate(v(3,removed_all)) ; v = 0._R8P
         v(:,first+1:first+m) = q_rem(4:6,:)
         call MPI_ALLREDUCE(MPI_IN_PLACE, v, 3*removed_all, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
         call subtract_magnetic(w=v(:,removed_all)/inv_mu_scale)
      endif
      if (solves == 0_I4P) return
      rho_keep = self%q(self%nv,:,:,:,:)
      charge = q_rem(7,:)
      np_all = self%pic%particle_number
      call move_alloc(from=self%q_pic, to=q_all)
      allocate(self%q_pic(size(q_rem, dim=1),max(1_I4P,m))) ; self%q_pic = 0._R8P
      self%q_pic(:,1:m) = q_rem
      self%pic%particle_number = m
      call self%pic%particle_cartesian_grid_index(field=self%adam%field, grid=self%adam%grid, q_pic=self%q_pic)
      do d=1, solves
         if (single) then
            self%q_pic(7,1:m) = 0._R8P
            if (d > first .and. d <= first + m) self%q_pic(7,d-first) = charge(d-first)
            w = v(:,d) - v(:,removed_all)
         else
            self%q_pic(7,1:m) = charge * q_rem(3+d,:)
            w = 0._R8P ; w(d) = 1._R8P
         endif
         call deposit_pic_modified_charge(self=self, q=self%q)
         do k=1, self%nk
            do j=1, self%nj
               do i=1, self%ni
                  do b=1, nb
                     rho_old(b,i,j,k) = self%q(self%nv,i,j,k,b)
                  enddo
               enddo
            enddo
         enddo
         call self%removal%solve(t_solve=t, first_only=.true.)
         t_solve = t_solve + t
         call subtract_magnetic(w=w/inv_mu_scale)
      enddo
      call move_alloc(from=q_all, to=self%q_pic)
      self%pic%particle_number = np_all
      call self%pic%particle_cartesian_grid_index(field=self%adam%field, grid=self%adam%grid, q_pic=self%q_pic)
      self%q(self%nv,:,:,:,:) = rho_keep
      endsubroutine correct_magnetic

      subroutine subtract_magnetic(w)
      !< B -= curl_s (w phi) = w x D_c, D_c,d = -h_d D_d phi, phi the potential of the last solve.
      real(R8P), intent(in) :: w(3) !< Velocity (or unit vector) times mu.
      real(R8P)             :: a(3)
      integer(I4P)          :: b, i, j, k

      associate(hx=>self%removal%host%ax(1)%h, hy=>self%removal%host%ax(2)%h, hz=>self%removal%host%ax(3)%h, &
                off=>self%removal%off)
      do b=1, nb
         do k=1, self%nk
            do j=1, self%nj
               do i=1, self%ni
                  a = [hx(off(b,1)+i) * bo(b,i,j,k,1), hy(off(b,2)+j) * bo(b,i,j,k,2), hz(off(b,3)+k) * bo(b,i,j,k,3)]
                  self%q(VAR_BX,i,j,k,b) = self%q(VAR_BX,i,j,k,b) + (w(2) * a(3) - w(3) * a(2))
                  self%q(VAR_BY,i,j,k,b) = self%q(VAR_BY,i,j,k,b) + (w(3) * a(1) - w(1) * a(3))
                  self%q(VAR_BZ,i,j,k,b) = self%q(VAR_BZ,i,j,k,b) + (w(1) * a(2) - w(2) * a(1))
               enddo
            enddo
         enddo
      enddo
      endassociate
      endsubroutine subtract_magnetic
   endsubroutine remove_at_planes_with_correction

   subroutine correct_static_field(self, t_solve)
   !< The static field D_c of the charge in removal%rho_old, at the equilibrium of the CFS layers, taken away: D -= D_c and the
   !< auxiliary fields fed by D -= c D(D_c). The removal at the planes gives the charge removed, the start of a run
   !< (start_layers_static) minus the whole charge.
   class(prism_cpu_object), intent(inout) :: self    !< The equation.
   real(R8P),               intent(out)   :: t_solve !< Seconds of the solve.
   real(R8P), pointer                     :: bo(:,:,:,:,:)
   integer(I4P)                           :: nb, b, i, j, k
   real(R8P)                              :: inv_eps_scale, inv_mu_scale

   nb = self%adam%field%blocks_number
   bo => self%removal%bo
   call self%removal%solve(t_solve=t_solve)
   call select_pml_field_scales(self=self, inv_eps_scale=inv_eps_scale, inv_mu_scale=inv_mu_scale)
   associate(hx=>self%removal%host%ax(1)%h, hy=>self%removal%host%ax(2)%h, hz=>self%removal%host%ax(3)%h, &
             off=>self%removal%off)
   ! D -= D_c, D_c,d = -h_d D_d phi
   do b=1, nb
      do k=1, self%nk
         do j=1, self%nj
            do i=1, self%ni
               self%q(VAR_DX,i,j,k,b) = self%q(VAR_DX,i,j,k,b) + hx(off(b,1)+i) * bo(b,i,j,k,1)
               self%q(VAR_DY,i,j,k,b) = self%q(VAR_DY,i,j,k,b) + hy(off(b,2)+j) * bo(b,i,j,k,2)
               self%q(VAR_DZ,i,j,k,b) = self%q(VAR_DZ,i,j,k,b) + hz(off(b,3)+k) * bo(b,i,j,k,3)
            enddo
         enddo
      enddo
   enddo
   endassociate
   ! the auxiliary fields fed by D (q_face 1, 2 of each face) -= c D_n(D_c,t) (their static part)
   call correct_x_faces(blocks=self%pml%blocks_x_m, face=PML_FACE_X_M, qf=self%pml%q_pml_x_m)
   call correct_x_faces(blocks=self%pml%blocks_x_p, face=PML_FACE_X_P, qf=self%pml%q_pml_x_p)
   call correct_y_faces(blocks=self%pml%blocks_y_m, face=PML_FACE_Y_M, qf=self%pml%q_pml_y_m)
   call correct_y_faces(blocks=self%pml%blocks_y_p, face=PML_FACE_Y_P, qf=self%pml%q_pml_y_p)
   call correct_z_faces(blocks=self%pml%blocks_z_m, face=PML_FACE_Z_M, qf=self%pml%q_pml_z_m)
   call correct_z_faces(blocks=self%pml%blocks_z_p, face=PML_FACE_Z_P, qf=self%pml%q_pml_z_p)
   contains
      subroutine correct_x_faces(blocks, face, qf)
      integer(I4P), allocatable, intent(in)    :: blocks(:)
      integer(I4P),              intent(in)    :: face
      real(R8P),    allocatable, intent(inout) :: qf(:,:,:,:,:)
      integer(I4P)                             :: lid, li, b, i, j, k, i0

      if (.not.allocated(blocks)) return
      associate(c1=>self%removal%host%ax(1)%c, h2=>self%removal%host%ax(2)%h, h3=>self%removal%host%ax(3)%h, &
                off=>self%removal%off)
      do lid=1, size(blocks)
         b = blocks(lid)
         i0 = self%pml%ni_pml(1,b,face)
         do k=1, self%nk
            do j=1, self%nj
               do li=1, self%pml%ni_pml(2,b,face) - i0 + 1_I4P
                  i = i0 + li - 1_I4P
                  qf(1,li,j,k,lid) = qf(1,li,j,k,lid) + c1(off(b,1)+i) * h2(off(b,2)+j) * bo(b,i,j,k,4) * inv_eps_scale
                  qf(2,li,j,k,lid) = qf(2,li,j,k,lid) + c1(off(b,1)+i) * h3(off(b,3)+k) * bo(b,i,j,k,5) * inv_eps_scale
               enddo
            enddo
         enddo
      enddo
      endassociate
      endsubroutine correct_x_faces

      subroutine correct_y_faces(blocks, face, qf)
      integer(I4P), allocatable, intent(in)    :: blocks(:)
      integer(I4P),              intent(in)    :: face
      real(R8P),    allocatable, intent(inout) :: qf(:,:,:,:,:)
      integer(I4P)                             :: lid, lj, b, i, j, k, j0

      if (.not.allocated(blocks)) return
      associate(c2=>self%removal%host%ax(2)%c, h1=>self%removal%host%ax(1)%h, h3=>self%removal%host%ax(3)%h, &
                off=>self%removal%off)
      do lid=1, size(blocks)
         b = blocks(lid)
         j0 = self%pml%nj_pml(1,b,face)
         do k=1, self%nk
            do lj=1, self%pml%nj_pml(2,b,face) - j0 + 1_I4P
               j = j0 + lj - 1_I4P
               do i=1, self%ni
                  qf(1,i,lj,k,lid) = qf(1,i,lj,k,lid) + c2(off(b,2)+j) * h1(off(b,1)+i) * bo(b,i,j,k,4) * inv_eps_scale
                  qf(2,i,lj,k,lid) = qf(2,i,lj,k,lid) + c2(off(b,2)+j) * h3(off(b,3)+k) * bo(b,i,j,k,6) * inv_eps_scale
               enddo
            enddo
         enddo
      enddo
      endassociate
      endsubroutine correct_y_faces

      subroutine correct_z_faces(blocks, face, qf)
      integer(I4P), allocatable, intent(in)    :: blocks(:)
      integer(I4P),              intent(in)    :: face
      real(R8P),    allocatable, intent(inout) :: qf(:,:,:,:,:)
      integer(I4P)                             :: lid, lk, b, i, j, k, k0

      if (.not.allocated(blocks)) return
      associate(c3=>self%removal%host%ax(3)%c, h1=>self%removal%host%ax(1)%h, h2=>self%removal%host%ax(2)%h, &
                off=>self%removal%off)
      do lid=1, size(blocks)
         b = blocks(lid)
         k0 = self%pml%nk_pml(1,b,face)
         do lk=1, self%pml%nk_pml(2,b,face) - k0 + 1_I4P
            k = k0 + lk - 1_I4P
            do j=1, self%nj
               do i=1, self%ni
                  qf(1,i,j,lk,lid) = qf(1,i,j,lk,lid) + c3(off(b,3)+k) * h1(off(b,1)+i) * bo(b,i,j,k,5) * inv_eps_scale
                  qf(2,i,j,lk,lid) = qf(2,i,j,lk,lid) + c3(off(b,3)+k) * h2(off(b,2)+j) * bo(b,i,j,k,6) * inv_eps_scale
               enddo
            enddo
         enddo
      enddo
      endassociate
      endsubroutine correct_z_faces
   endsubroutine correct_static_field

   subroutine start_layers_static(self)
   !< [PIC] pml_static_t0: the t0 fields of the plasma and the auxiliary fields of the CFS layers in the state the layers
   !< hold with them (the solver of the removal at the planes): the static equilibrium of the charge, then, with the t0
   !< magnetic solve on, the part of first order in v/c, the magnetic field of the current and the answer of the layers to
   !< fields that change in time (prism_pic_removal_slab_object). The plain t0 solves are not at rest there.
   class(prism_cpu_object), intent(inout) :: self !< The equation.
   real(R8P), pointer                     :: rho_old(:,:,:,:)
   integer(I4P)                           :: b, i, j, k, d
   real(R8P)                              :: t_solve, rmax, inv_eps_scale, inv_mu_scale

   if (.not.self%removal%active) call build_removal_solver(self=self)
   rho_old => self%removal%rho_old
   rmax = 0._R8P
   do k=1, self%nk
      do j=1, self%nj
         do i=1, self%ni
            do b=1, self%adam%field%blocks_number
               rho_old(b,i,j,k) = -self%q(self%nv,i,j,k,b)
               rmax = max(rmax, abs(rho_old(b,i,j,k)))
            enddo
         enddo
      enddo
   enddo
   call MPI_ALLREDUCE(MPI_IN_PLACE, rmax, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)
   call correct_static_field(self=self, t_solve=t_solve)
   if (mpih%myrank == 0) call mpih%print_message('PIC: t0 field at the static equilibrium of the PML layers, max|rho| '// &
                                                 trim(str(rmax))//', solve '//trim(str(t_solve))//' s')
   if (.not.(self%pic%magnetic_field_elliptic_initialization .and. self%has_current_density())) return
   t_solve = 0._R8P
   call select_pml_field_scales(self=self, inv_eps_scale=inv_eps_scale, inv_mu_scale=inv_mu_scale)
   call self%removal%start_open
   do d=1, 3
      do k=1, self%nk
         do j=1, self%nj
            do i=1, self%ni
               do b=1, self%adam%field%blocks_number
                  rho_old(b,i,j,k) = self%q(self%physics%var_Jx+d-1,i,j,k,b)
               enddo
            enddo
         enddo
      enddo
      call self%removal%start_current(axis=d, mu=1._R8P/inv_mu_scale, t_solve=t_solve)
   enddo
   call self%removal%start_magnetic
   call add_start(var=VAR_BX, aux=2_I4P, scale=inv_mu_scale)
   call self%removal%start_electric(t_solve=t_solve)
   call add_start(var=VAR_DX, aux=0_I4P, scale=inv_eps_scale)
   call self%removal%start_close
   if (mpih%myrank == 0) call mpih%print_message('PIC: t0 magnetic field and first order in v/c of the PML layers, solves '// &
                                                 trim(str(t_solve))//' s')
   contains
      subroutine add_start(var, aux, scale)
      !< q(var:var+2) += sw(1:3) and the auxiliary fields aux+1, aux+2 of every face += scale sw(4:9).
      integer(I4P), intent(in) :: var   !< First component of the field.
      integer(I4P), intent(in) :: aux   !< Auxiliary fields before those of the field (0: fed by D, 2: by B).
      real(R8P),    intent(in) :: scale !< D to E, B to H.
      integer(I4P)             :: b, i, j, k

      do b=1, self%adam%field%blocks_number
         do k=1, self%nk
            do j=1, self%nj
               do i=1, self%ni
                  self%q(var:var+2,i,j,k,b) = self%q(var:var+2,i,j,k,b) + self%removal%sw(b,i,j,k,1:3)
               enddo
            enddo
         enddo
      enddo
      call face(axis=1_I4P, blocks=self%pml%blocks_x_m, range=self%pml%ni_pml(:,:,PML_FACE_X_M), aux=aux, scale=scale, &
                qf=self%pml%q_pml_x_m)
      call face(axis=1_I4P, blocks=self%pml%blocks_x_p, range=self%pml%ni_pml(:,:,PML_FACE_X_P), aux=aux, scale=scale, &
                qf=self%pml%q_pml_x_p)
      call face(axis=2_I4P, blocks=self%pml%blocks_y_m, range=self%pml%nj_pml(:,:,PML_FACE_Y_M), aux=aux, scale=scale, &
                qf=self%pml%q_pml_y_m)
      call face(axis=2_I4P, blocks=self%pml%blocks_y_p, range=self%pml%nj_pml(:,:,PML_FACE_Y_P), aux=aux, scale=scale, &
                qf=self%pml%q_pml_y_p)
      call face(axis=3_I4P, blocks=self%pml%blocks_z_m, range=self%pml%nk_pml(:,:,PML_FACE_Z_M), aux=aux, scale=scale, &
                qf=self%pml%q_pml_z_m)
      call face(axis=3_I4P, blocks=self%pml%blocks_z_p, range=self%pml%nk_pml(:,:,PML_FACE_Z_P), aux=aux, scale=scale, &
                qf=self%pml%q_pml_z_p)
      endsubroutine add_start

      subroutine face(axis, blocks, range, aux, scale, qf)
      !< The auxiliary fields of one face (the cells of the layer in the blocks that hold it).
      integer(I4P),              intent(in)    :: axis
      integer(I4P), allocatable, intent(in)    :: blocks(:)
      integer(I4P),              intent(in)    :: range(:,:) !< First and last cell of the layer in the blocks [2,nb].
      integer(I4P),              intent(in)    :: aux        !< Auxiliary fields before those of the field.
      real(R8P),                 intent(in)    :: scale      !< D to E, B to H.
      real(R8P),    allocatable, intent(inout) :: qf(:,:,:,:,:)
      integer(I4P)                             :: lid, b, i, j, k, l(3), m(3)

      if (.not.allocated(blocks)) return
      do lid=1, size(blocks)
         b = blocks(lid)
         m = [self%ni, self%nj, self%nk]
         m(axis) = range(2,b) - range(1,b) + 1_I4P
         do k=1, m(3)
            do j=1, m(2)
               do i=1, m(1)
                  l = [i, j, k]
                  l(axis) = l(axis) + range(1,b) - 1_I4P
                  qf(aux+1:aux+2,i,j,k,lid) = qf(aux+1:aux+2,i,j,k,lid) + &
                                              scale * self%removal%sw(b,l(1),l(2),l(3),2*axis+2:2*axis+3)
               enddo
            enddo
         enddo
      enddo
      endsubroutine face
   endsubroutine start_layers_static

   subroutine build_removal_solver(self)
   !< EXPERIMENTAL (outflow R1s): the static stretching of the CFS layers along each axis, h = alpha/(kappa alpha + gamma),
   !< c = gamma/(kappa (kappa alpha + gamma)) (1 and 0 out of the layers), the rate h' = gamma/(kappa alpha + gamma)^2 of h
   !< with the frequency, and the separable solver in slabs.
   class(prism_cpu_object), intent(inout) :: self
   real(R8P),    allocatable :: hh(:,:), cc(:,:), hp(:,:)
   integer(I4P), allocatable :: off(:,:)
   integer(I4P)              :: n(3), b, i, ig, d, f, w, span_cells
   real(R8P)                 :: ds(3), gam, alp, kap, dist

   ds = self%adam%field%dxyz(:,1)
   n = nint((self%adam%grid%domain_emax - self%adam%grid%domain_emin) / ds)
   if (trim(self%pml%pml_type) /= 'CFS') call mpih%error_stop(msg=': [PIC] wall_absorb = plane needs a CFS PML')
   do b=1, self%adam%field%blocks_number
      if (any(abs(self%adam%field%dxyz(:,b) - ds) > 1.e-9_R8P*ds)) &
         call mpih%error_stop(msg=': [PIC] wall_absorb = plane needs a uniform grid')
   enddo
   allocate(hh(maxval(n),3), cc(maxval(n),3), hp(maxval(n),3)) ; hh = 1._R8P ; cc = 0._R8P ; hp = 0._R8P
   do f=1, 6
      if (.not.(self%pml%enabled .and. self%pml%layer(f))) cycle
      d = (f + 1_I4P) / 2_I4P
      w = ceiling(self%pml%width / ds(d) - 1.e-9_R8P, I4P)
      span_cells = w - 1_I4P
      do i=1, w
         dist = real(i - 1_I4P, R8P) * ds(d)
         call compute_pml_coefficients(self=self, center_distance=dist, span=real(span_cells, R8P)*ds(d), gamma=gam, &
                                       alpha=alp, kappa=kap)
         ig = merge(i, n(d) + 1_I4P - i, mod(f, 2_I4P) == 1_I4P)
         hh(ig,d) = alp / (kap*alp + gam)
         cc(ig,d) = gam / (kap*(kap*alp + gam))
         hp(ig,d) = gam / (kap*alp + gam)**2
      enddo
   enddo
   allocate(off(self%adam%field%blocks_number,3))
   do b=1, self%adam%field%blocks_number
      off(b,:) = nint((self%adam%field%emin(:,b) - self%adam%grid%domain_emin) / ds)
   enddo
   call self%removal%initialize(n=n, ds=ds, periodic=self%pic%bc%is_periodic, h=hh, c=cc, hp=hp, &
                                half_stencil=self%fdv_half_stencils(1), nb=self%adam%field%blocks_number, ni=self%ni, &
                                nj=self%nj, nk=self%nk, off=off)
   if (mpih%myrank == 0) call mpih%print_message('PIC removal at the PML planes: static solver built, cells '// &
                                                 trim(str(n(1),.true.))//' x '//trim(str(n(2),.true.))//' x '// &
                                                 trim(str(n(3),.true.)))
   endsubroutine build_removal_solver

   subroutine deposit_pic_modified_charge(self, q)
   !< Deposit the unfiltered particle shape, then apply P_c=Q A in all directions.
   implicit none
   class(prism_cpu_object), intent(inout) :: self
   real(R8P),               intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:)
   real(R8P), allocatable                 :: a(:,:,:), z(:,:,:), q_shift(:,:)
   real(R8P)                              :: p(-7:7), qw(0:9), shift(3)
   integer(I4P)                           :: radius,qfirst,nq,b,part,rx,ry,rz,margin
   logical                                :: old_filter

   ! built particle by particle and folded (deposit_matched_charge_box) with the box current; the block deposit below
   ! (the tail cleanup's, equal to roundoff) otherwise
   if (.not.self%pic%esirkepov_tail_cleanup) then
      call deposit_matched_charge_box(self=self, q=q)
      return
   endif
   call modified_kernels(self=self,p=p,qw=qw,radius=radius,qfirst=qfirst,nq=nq)
   margin = radius
   do part=1,self%pic%particle_number
      b = self%pic%neighbour_list(1,part)
      call particle_weighting_radius(self=self,b=b,rx=rx,ry=ry,rz=rz)
      ! the faces without particle closure only (an absorbing face takes the odd image below)
      if ((self%pic%neighbour_list(2,part)-rx <= margin .and. .not.self%pic%bc%is_absorbing(1)) .or. &
          (self%ni-self%pic%neighbour_list(2,part)-rx <= margin .and. .not.self%pic%bc%is_absorbing(2)) .or. &
          (self%pic%neighbour_list(3,part)-ry <= margin .and. .not.self%pic%bc%is_absorbing(3)) .or. &
          (self%nj-self%pic%neighbour_list(3,part)-ry <= margin .and. .not.self%pic%bc%is_absorbing(4)) .or. &
          (self%pic%neighbour_list(4,part)-rz <= margin .and. .not.self%pic%bc%is_absorbing(5)) .or. &
          (self%nk-self%pic%neighbour_list(4,part)-rz <= margin .and. .not.self%pic%bc%is_absorbing(6))) &
         call mpih%error_stop(msg=': '//self%pic%conserving_solver_name()//' P filter support reaches a boundary')
   enddo
   old_filter = self%pic%filter_deposition
   self%pic%filter_deposition = .false.
   shift = modified_position_shift(self)
   if (any(shift /= 0._R8P)) then
      ! odd filters: base shape on the dual nodes, deposited as the particles at x-dx/2; then restore the real lookup
      allocate(q_shift, source=self%q_pic)
      do part=1,self%pic%particle_number
         q_shift(1:3,part) = self%q_pic(1:3,part) - shift
      enddo
      call self%pic%particle_cartesian_grid_index(field=self%adam%field,grid=self%adam%grid,q_pic=q_shift)
      call self%pic%particle_weighting(field=self%adam%field,grid=self%adam%grid,q=q,q_pic=q_shift,nv=self%nv)
      call self%pic%particle_cartesian_grid_index(field=self%adam%field,grid=self%adam%grid,q_pic=self%q_pic)
      deallocate(q_shift)
   else
      call self%pic%particle_weighting(field=self%adam%field,grid=self%adam%grid,q=q,q_pic=self%q_pic,nv=self%nv)
   endif
   self%pic%filter_deposition = old_filter
   allocate(a(self%ni,self%nj,self%nk),z(self%ni,self%nj,self%nk))
   do b=1,self%blocks_number
      ! the interior part of the base shapes (a shape beyond an absorbing face left its outer part in the ghosts, dropped
      ! here), filtered with the odd image across the absorbing faces
      a = q(self%nv,1:self%ni,1:self%nj,1:self%nk,b)
      call filter_modified_axis(input=a,output=z,axis=1_I4P,p=p,radius=radius, &
                                odd_lo=self%pic%bc%is_absorbing(1),odd_hi=self%pic%bc%is_absorbing(2))
      call filter_modified_axis(input=z,output=a,axis=2_I4P,p=p,radius=radius, &
                                odd_lo=self%pic%bc%is_absorbing(3),odd_hi=self%pic%bc%is_absorbing(4))
      call filter_modified_axis(input=a,output=z,axis=3_I4P,p=p,radius=radius, &
                                odd_lo=self%pic%bc%is_absorbing(5),odd_hi=self%pic%bc%is_absorbing(6))
      q(self%nv,:,:,:,b) = 0._R8P
      q(self%nv,1:self%ni,1:self%nj,1:self%nk,b) = z
   enddo
   endsubroutine deposit_pic_modified_charge

   subroutine initialize_pic_conserving_current_time_zero(self)
   !< Deposit the current at t=0 with the same operators as the PIC evolution (matched current, or Esirkepov decomposition
   !< and line solves), applied to the instantaneous motion: the dt -> 0 limit of the chord q -+ dt/2 v, i.e. the first
   !< order of the decomposition in dt v (exact derivative of the shape; `linear` of deposit_matched_current and
   !< compute_pic_esirkepov_displacement). The t0 current feeds the t0 magnetic solve: a finite chord across a point where
   !< the shape's second derivative jumps (a TSC face) would put an O(dt) error in it, and in B, that the evolution does
   !< not remove (the gyration of a particle starting on a face converged at first order in dt). Shapes without a
   !< derivative (NGP, the filtered B-splines of a non-matched solver) keep the finite chord.
   implicit none
   class(prism_cpu_object), intent(inout) :: self
   real(R8P), allocatable                 :: q_minus(:,:), q_plus(:,:), q_plus_history(:,:,:)
   real(R8P), allocatable                 :: h_dir(:,:,:,:,:)
   real(R8P), allocatable                 :: j_box(:,:,:,:,:)
   logical                                :: lin !< The instantaneous current (else the finite chord).

   call check_conserving_single_block(self=self)
   ! The solvers divide the charge change by the first CFL step (the finite chord spans it).
   call self%compute_dt
   if (self%time%it_max <= 0_I4P) self%time%dt = min(self%time%dt, self%time%time_max)
   if (self%time%dt <= 0._R8P) call mpih%error_stop(msg=': nonpositive initial PIC timestep')
   select case(trim(self%pic%particle_weighting_model))
   case('Gaussian')
      lin = .true.
   case('CIC', 'TSC', 'cubic', 'quartic', 'quintic', 'sextic')
      lin = self%pic%matched_current() .or. (.not.self%pic%filter_deposition)
   case default
      lin = .false.
   endselect
   allocate(q_minus, mold=self%q_pic)
   allocate(q_plus, mold=self%q_pic)
   allocate(h_dir(1:3,1-self%ngc:self%ni+self%ngc,1-self%ngc:self%nj+self%ngc, &
                      1-self%ngc:self%nk+self%ngc,1:self%blocks_number))
   q_minus = self%q_pic
   q_plus = self%q_pic
   if (.not.lin) then
      q_minus(1:3,:) = self%q_pic(1:3,:) - 0.5_R8P*self%time%dt*self%q_pic(4:6,:)
      q_plus(1:3,:) = self%q_pic(1:3,:) + 0.5_R8P*self%time%dt*self%q_pic(4:6,:)
   endif

   if (self%pic%matched_current() .and. (.not.self%pic%esirkepov_tail_cleanup)) then
      ! matched current particle by particle on the trajectory boxes (deposit_matched_current), as the evolution
      allocate(j_box(1:3,1:self%ni,1:self%nj,1:self%nk,1:self%blocks_number))
      call deposit_matched_current(self=self, q_ref=q_minus, q_to=q_plus, jc=j_box, linear=lin)
      call store_matched_current(self=self, q=self%q, jc=j_box)
      return
   endif
   call compute_pic_esirkepov_displacement(self=self, q_ref=q_minus, q_to=q_plus, h_dir=h_dir, linear=lin)

   if (self%pic%esirkepov_tail_cleanup) then
      if (.not.self%pic%matched_current()) &
         call mpih%error_stop(msg=': esirkepov_tail_cleanup requires totorica or an esirkepov_Q<N> solver')
      allocate(q_plus_history(1:PIC_VARIABLES,1:self%pic%particle_number,1:1))
      q_plus_history(:,:,1) = q_plus
      call solve_modified_current_with_cleanup(self=self, q=self%q, q_ref=q_minus, &
                                               q_to_history=q_plus_history, active_stage=0_I4P, mixed_source=h_dir, &
                                               linear=lin)
   else
      call solve_pic_charge_conserving_current_dispatch(self=self, q=self%q, hq=h_dir)
   endif
   ! plasma on coil cells is registered by compute_coils_current_time_zero, once initialize_coils has built J_vec
   endsubroutine initialize_pic_conserving_current_time_zero

   subroutine check_conserving_single_block(self)
   !< The CPU charge-conserving current is single-block by design (line solves and P/Q filters per block); the multi-block
   !< version is FNL-only (prism_fnl_pic_conserving_object, virtual-block solves).
   implicit none
   class(prism_cpu_object), intent(in) :: self

   if (self%adam%field%blocks_number > 1_I4P .or. mpih%procs_number > 1_I4P) &
      call mpih%error_stop(msg=': charge-conserving PIC current is single-block, single-rank on the CPU backend '// &
                               '(multi-block and multi-rank are supported by the FNL backend only)')
   ! periodic particle closure: the matched currents built on the trajectory boxes only (line solves are not periodic)
   if (any(self%pic%bc%is_periodic)) then
      if (.not.self%pic%matched_current()) &
         call mpih%error_stop(msg=': '//self%pic%conserving_solver_name()//' does not support periodic faces yet '// &
                                  '(totorica and esirkepov_Q<N> do)')
      if (self%pic%esirkepov_tail_cleanup) &
         call mpih%error_stop(msg=': esirkepov_tail_cleanup does not support periodic faces (and the matched current '// &
                                  'built on the trajectory boxes has no tails: disable it)')
   endif
   endsubroutine check_conserving_single_block

   subroutine modified_current_line(self, source, dir, b, n, qw, qfirst, nq, sol)
   !< F^E is the face prefix sum of the directional Esirkepov charge change. source(1:n) is the line, source(0) and
   !< source(n+1) the boundary slots of an absorbing low/high face (compute_pic_esirkepov_displacement: the normal charge
   !< change of the shape part beyond the face, zero otherwise): the flux entering the low face is -dx source(0)/dt, the
   !< flux leaving the high face dx source(n+1)/dt (the line sum of the untruncated shape vanishes). Across an absorbing
   !< face Q reads the even mirror of the face fluxes (f <-> -f, f <-> 2n-f).
   implicit none
   class(prism_cpu_object), intent(inout) :: self
   real(R8P),               intent(in)    :: source(0:), qw(0:9)
   integer(I4P),            intent(in)    :: dir,b,n,qfirst,nq
   real(R8P),               intent(out)   :: sol(1:)
   real(R8P)                              :: flux(0:n), dxt
   integer(I4P)                           :: i,t,f,last
   logical                                :: elo, ehi

   dxt = self%adam%field%dxyz(dir,b)/self%time%dt
   flux(0) = 0._R8P ; if (source(0) /= 0._R8P) flux(0) = -dxt*source(0)
   do i=1,n
      flux(i) = flux(i-1) - self%adam%field%dxyz(dir,b)*source(i)/self%time%dt
   enddo
   self%current_solver_residual_max = max(self%current_solver_residual_max, abs(flux(n) - dxt*source(n+1)))
   ! Exact closure: the line sum of the source vanishes analytically, so the face flux past the last nonzero source cell
   ! is the flux leaving the high face (zero without an absorbing face, or with no shape beyond it). Its roundoff
   ! residual (recorded as the current solver residual) would otherwise run to the domain boundary as a constant spurious
   ! current.
   last = 0
   do i=n,1,-1
      if (source(i) /= 0._R8P) then
         last = i
         exit
      endif
   enddo
   if (last > 0) flux(last:n) = dxt*source(n+1)
   elo = self%pic%bc%is_absorbing(2*dir-1) ; ehi = self%pic%bc%is_absorbing(2*dir)
   sol = 0._R8P
   do i=1,n
      do t=0,nq-1
         f = i+qfirst+t
         if (f < 0 .and. elo) f = -f
         if (f > n .and. ehi) f = 2*n - f
         if (f<0 .or. f>n) cycle
         sol(i) = sol(i) + qw(t)*flux(f)
      enddo
   enddo
   endsubroutine modified_current_line

   subroutine solve_pic_charge_conserving_current_modified(self, q, hq)
   !< J_d=Q_d P_transverse F_d^E; no inverse reconstruction or line solve.
   implicit none
   class(prism_cpu_object), intent(inout) :: self
   real(R8P),               intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:)
   real(R8P),               intent(in)    :: hq(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:)
   real(R8P), allocatable                 :: a(:,:,:), z(:,:,:)
   real(R8P)                              :: p(-7:7), qw(0:9)
   integer(I4P)                           :: radius,qfirst,nq,b,dir,axis,i,j,k,lb(3),ub(3)

   call modified_kernels(self=self,p=p,qw=qw,radius=radius,qfirst=qfirst,nq=nq)
   q(self%physics%var_Jx:self%physics%var_Jz,:,:,:,:) = 0._R8P
   do b=1,self%blocks_number
      do dir=1,3
         ! the line cells plus the two boundary slots (ghosts 0 and n+1) of the absorbing faces along dir
         lb = 1 ; ub = [self%ni, self%nj, self%nk] ; lb(dir) = 0 ; ub(dir) = ub(dir) + 1
         if (allocated(a)) deallocate(a, z)
         allocate(a(lb(1):ub(1),lb(2):ub(2),lb(3):ub(3)), z(lb(1):ub(1),lb(2):ub(2),lb(3):ub(3)))
         a = hq(dir,lb(1):ub(1),lb(2):ub(2),lb(3):ub(3),b)
         do axis=1,3
            if (axis==dir) cycle
            call filter_modified_axis(input=a,output=z,axis=axis,p=p,radius=radius, &
                                      odd_lo=self%pic%bc%is_absorbing(2*axis-1),odd_hi=self%pic%bc%is_absorbing(2*axis))
            a = z
         enddo
         select case(dir)
         case(1)
            do k=1,self%nk
               do j=1,self%nj
                  call modified_current_line(self,a(:,j,k),dir,b,self%ni,qw,qfirst,nq, &
                                             q(self%physics%var_Jx,1:self%ni,j,k,b))
               enddo
            enddo
         case(2)
            do k=1,self%nk
               do i=1,self%ni
                  call modified_current_line(self,a(i,:,k),dir,b,self%nj,qw,qfirst,nq, &
                                             q(self%physics%var_Jy,i,1:self%nj,k,b))
               enddo
            enddo
         case(3)
            do j=1,self%nj
               do i=1,self%ni
                  call modified_current_line(self,a(i,j,:),dir,b,self%nk,qw,qfirst,nq, &
                                             q(self%physics%var_Jz,i,j,1:self%nk,b))
               enddo
            enddo
         endselect
      enddo
   enddo
   call impose_odd_current_ghosts(self=self,q=q)
   endsubroutine solve_pic_charge_conserving_current_modified

   subroutine solve_modified_current_with_cleanup(self, q, q_ref, q_to_history, active_stage, mixed_source, linear)
   !< Reconstruct one particle's SSP source at a time, clean its matched current, then accumulate.
   !< linear = .true. (the t0 current, active_stage 0): each particle's source is the instantaneous one at q_ref
   !< (compute_pic_esirkepov_displacement linear).
   implicit none
   class(prism_cpu_object), intent(inout) :: self
   real(R8P), intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:)
   real(R8P), intent(in) :: q_ref(1:,1:), q_to_history(1:,1:,1:)
   integer(I4P), intent(in) :: active_stage
   real(R8P), optional, intent(in) :: mixed_source(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:)
   logical,   optional, intent(in) :: linear
   real(R8P), allocatable :: source(:,:,:,:,:), source_stage(:,:,:,:,:,:), q_particle(:,:,:,:,:)
   real(R8P) :: shift(3)
   type(box) :: bx_h !< Box of the sources (the whole array).
   integer(I4P) :: particle, t, stage_count, slot_count, b, bt, i, j, k, rx, ry, rz
   integer(I4P) :: support_lo(3), support_hi(3), cell(3)

   stage_count = max(1_I4P,active_stage)
   slot_count = stage_count
   if (self%pic%particle_number == 1_I4P .and. present(mixed_source)) slot_count = 1_I4P
   if (.not.(self%pic%particle_number == 1_I4P .and. present(mixed_source))) &
      allocate(source(1:3,1-self%ngc:self%ni+self%ngc,1-self%ngc:self%nj+self%ngc, &
                      1-self%ngc:self%nk+self%ngc,1:self%nb))
   allocate(source_stage(1:3,1-self%ngc:self%ni+self%ngc,1-self%ngc:self%nj+self%ngc, &
                         1-self%ngc:self%nk+self%ngc,1:self%nb,1:slot_count))
   allocate(q_particle(1:self%nv,1-self%ngc:self%ni+self%ngc,1-self%ngc:self%nj+self%ngc, &
                       1-self%ngc:self%nk+self%ngc,1:self%nb))
   q(self%physics%var_Jx:self%physics%var_Jz,:,:,:,:) = 0._R8P
   bx_h = box_interior(lb=[1_I4P, 1_I4P-self%ngc, 1_I4P-self%ngc, 1_I4P-self%ngc, 1_I4P],                       &
                       ub=[3_I4P, self%ni+self%ngc, self%nj+self%ngc, self%nk+self%ngc, self%nb], ngc=0_I4P, &
                       components=.true.)

   do particle=1,self%pic%particle_number
      if (self%pic%particle_number == 1_I4P .and. present(mixed_source)) then
         source_stage(:,:,:,:,:,slot_count) = mixed_source
      else
         do t=1,stage_count
            call compute_pic_esirkepov_displacement(self=self,q_ref=q_ref,q_to=q_to_history(:,:,t), &
                                                    h_dir=source,particle=particle,linear=linear)
            if (active_stage == 0_I4P) then
               source_stage(:,:,:,:,:,t) = source
            else
               ! the particle's stage source, SELAH's stage current of its look-ahead sources (#134 D5)
               call self%ts%st%stage_current(t, bx_h, source, source_stage(:,:,:,:,:,1:t-1), source_stage(:,:,:,:,:,t))
            endif
         enddo
      endif

      ! base-shape cells, as compute_pic_esirkepov_displacement (dual nodes for the odd filters)
      shift = modified_position_shift(self)
      call find_pic_position_cell(self=self,q_pos=q_ref(1:3,particle)-shift,b=b,i=i,j=j,k=k)
      call particle_weighting_radius(self=self,b=b,rx=rx,ry=ry,rz=rz)
      support_lo = [i-rx,j-ry,k-rz]
      support_hi = [i+rx,j+ry,k+rz]
      do t=1,stage_count
         call find_pic_position_cell(self=self,q_pos=q_to_history(1:3,particle,t)-shift,b=bt,i=i,j=j,k=k)
         if (bt /= b) call mpih%error_stop(msg=': particle crossed a block in current cleanup')
         cell = [i,j,k]
         support_lo = min(support_lo,cell-[rx,ry,rz])
         support_hi = max(support_hi,cell+[rx,ry,rz])
      enddo
      ! the box and the source must come from the same trajectory end points (FNL twin: check_source_support)
      call check_source_support(source=source_stage(:,:,:,:,:,slot_count), b=b, particle=particle, &
                                lo=support_lo, hi=support_hi)

      q_particle = 0._R8P
      call solve_pic_charge_conserving_current_modified(self=self,q=q_particle, &
                                                        hq=source_stage(:,:,:,:,:,slot_count))
      call cleanup_modified_particle_current(self=self,q_particle=q_particle,particle=particle,block=b, &
                                             shape_lo=support_lo,shape_hi=support_hi)
      call impose_odd_current_ghosts(self=self,q=q_particle)
      q(self%physics%var_Jx:self%physics%var_Jz,:,:,:,:) = &
         q(self%physics%var_Jx:self%physics%var_Jz,:,:,:,:) + &
         q_particle(self%physics%var_Jx:self%physics%var_Jz,:,:,:,:)
   enddo
   contains
      subroutine check_source_support(source, b, particle, lo, hi)
      !< Stop if the particle source has nonzero cells outside the support box of its trajectory end points; a mismatch
      !< would otherwise surface as a misleading tail error.
      real(R8P),    intent(in) :: source(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:)
      integer(I4P), intent(in) :: b, particle, lo(3), hi(3)
      integer(I4P)             :: e(3), f(3), i, j, k

      e = huge(1_I4P) ; f = -huge(1_I4P)
      do k=1,self%nk
         do j=1,self%nj
            do i=1,self%ni
               if (any(source(:,i,j,k,b) /= 0._R8P)) then
                  e = min(e,[i,j,k]) ; f = max(f,[i,j,k])
               endif
            enddo
         enddo
      enddo
      if (e(1) > f(1)) return ! empty source
      if (any(e < lo) .or. any(f > hi)) then
         write(*,'(a)') 'ERROR: particle source outside the support box of its trajectory end points'
         write(*,'(a,i0)') 'particle = ',particle
         write(*,'(a,3(1x,i0))') 'source_lo = ',e
         write(*,'(a,3(1x,i0))') 'source_hi = ',f
         write(*,'(a,3(1x,i0))') 'box_lo    = ',lo
         write(*,'(a,3(1x,i0))') 'box_hi    = ',hi
         call mpih%error_stop(msg=': particle source outside its trajectory support box in Esirkepov current cleanup')
      endif
      endsubroutine check_source_support
   endsubroutine solve_modified_current_with_cleanup

   subroutine cleanup_modified_particle_current(self, q_particle, particle, block, shape_lo, shape_hi)
   !< Zero only sub-threshold leakage outside the exact P/Q-expanded source support.
   implicit none
   class(prism_cpu_object), intent(in) :: self
   real(R8P), intent(inout) :: q_particle(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:)
   integer(I4P), intent(in) :: particle, block, shape_lo(3), shape_hi(3)
   real(R8P), parameter :: tau_tail = 1.e-11_R8P
   real(R8P) :: pk(-7:7), qw(0:9), j_ref, j_max(3), ratio, value
   integer(I4P) :: radius, qfirst, nq, p_min, p_max, q_min, q_max
   integer(I4P) :: lo(3,3), hi(3,3), n(3), dir, axis, s, t, b, i, j, k, ivar
   logical :: inside

   call modified_kernels(self=self,p=pk,qw=qw,radius=radius,qfirst=qfirst,nq=nq)
   p_min = huge(1_I4P) ; p_max = -huge(1_I4P)
   do s=-radius,radius
      if (pk(s) == 0._R8P) cycle
      p_min = min(p_min,s) ; p_max = max(p_max,s)
   enddo
   q_min = huge(1_I4P) ; q_max = -huge(1_I4P)
   do t=0,nq-1
      if (qw(t) == 0._R8P) cycle
      q_min = min(q_min,qfirst+t) ; q_max = max(q_max,qfirst+t)
   enddo
   n = [self%ni,self%nj,self%nk]
   do dir=1,3
      lo(:,dir) = shape_lo-p_max
      hi(:,dir) = shape_hi-p_min
      lo(dir,dir) = shape_lo(dir)-q_max
      hi(dir,dir) = shape_hi(dir)-1_I4P-q_min
   enddo

   j_max = 0._R8P
   do dir=1,3
      ivar = self%physics%var_Jx+dir-1
      j_max(dir) = maxval(abs(q_particle(ivar, &
         max(1_I4P,lo(1,dir)):min(n(1),hi(1,dir)), &
         max(1_I4P,lo(2,dir)):min(n(2),hi(2,dir)), &
         max(1_I4P,lo(3,dir)):min(n(3),hi(3,dir)),block)))
   enddo
   j_ref = maxval(j_max)
   do dir=1,3
      ivar = self%physics%var_Jx+dir-1
      do b=1,self%blocks_number
         do k=1,self%nk
            do j=1,self%nj
               do i=1,self%ni
                  inside = b == block .and. i >= lo(1,dir) .and. i <= hi(1,dir) .and. &
                           j >= lo(2,dir) .and. j <= hi(2,dir) .and. &
                           k >= lo(3,dir) .and. k <= hi(3,dir)
                  if (inside) cycle
                  value = q_particle(ivar,i,j,k,b)
                  if (j_ref == 0._R8P) then
                     if (value /= 0._R8P) then
                        write(*,'(a)') 'ERROR: nonzero particle current outside support with J_ref=0'
                        call report_particle_tail_error(particle,dir,b,i,j,k,value,j_ref, &
                                                        huge(1._R8P),lo(:,dir),hi(:,dir))
                     endif
                  elseif (abs(value) < tau_tail*j_ref) then
                     q_particle(ivar,i,j,k,b) = 0._R8P
                  else
                     ratio = abs(value)/j_ref
                     call report_particle_tail_error(particle,dir,b,i,j,k,value,j_ref,ratio,lo(:,dir),hi(:,dir))
                  endif
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine cleanup_modified_particle_current

   subroutine report_particle_tail_error(particle,component,block,i,j,k,value,j_ref,ratio,lo,hi)
   implicit none
   integer(I4P), intent(in) :: particle, component, block, i, j, k, lo(3), hi(3)
   real(R8P), intent(in) :: value, j_ref, ratio

   write(*,'(a)') 'ERROR: non-negligible current outside theoretical particle support'
   write(*,'(a,i0)') 'particle = ',particle
   write(*,'(a,i0)') 'component = ',component
   write(*,'(a,i0)') 'block = ',block
   write(*,'(a,3(1x,i0))') 'i,j,k = ',i,j,k
   write(*,'(a,es24.16e3)') 'J_value = ',value
   write(*,'(a,es24.16e3)') 'J_ref = ',j_ref
   write(*,'(a,es24.16e3)') 'ratio = ',ratio
   write(*,'(a,3(1x,i0))') 'support_lo = ',lo
   write(*,'(a,3(1x,i0))') 'support_hi = ',hi
   call mpih%error_stop(msg=': particle current outside theoretical support exceeds tail threshold')
   endsubroutine report_particle_tail_error

   subroutine build_esirkepov_face_line(self, source, dir, b, n, flux)
   implicit none
   class(prism_cpu_object), intent(inout) :: self
   real(R8P),               intent(in)    :: source(1:)
   integer(I4P),            intent(in)    :: dir, b, n
   real(R8P),               intent(out)   :: flux(0:)
   integer(I4P)                           :: i

   flux(0:n) = 0._R8P
   do i=1,n
      flux(i) = flux(i-1) - self%adam%field%dxyz(dir,b)*source(i)/self%time%dt
   enddo
   self%current_solver_residual_max = max(self%current_solver_residual_max, abs(flux(n)))
   endsubroutine build_esirkepov_face_line

   subroutine update_esirkepov_face_residual(self, n, sol, flux)
   !< Check the reconstructed flux on both boundary faces and every interior face.
   implicit none
   class(prism_cpu_object), intent(inout) :: self
   integer(I4P),            intent(in)    :: n
   real(R8P),               intent(in)    :: sol(1:), flux(0:)
   integer(I4P)                           :: face, m, col
   real(R8P)                              :: reconstructed, sgn, coeff

   do face=0,n
      reconstructed = 0._R8P
      do m=1,self%fdv_half_stencils(1)
         coeff = FV_FACE(m,self%fdv_half_stencils(1))
         call odd_mirror_index(idx=face+m, n=n, col=col, sgn=sgn)
         reconstructed = reconstructed + coeff*sgn*sol(col)
         call odd_mirror_index(idx=face+1-m, n=n, col=col, sgn=sgn)
         reconstructed = reconstructed + coeff*sgn*sol(col)
      enddo
      self%current_solver_residual_max = max(self%current_solver_residual_max, abs(reconstructed-flux(face)))
   enddo
   endsubroutine update_esirkepov_face_residual

   subroutine find_pic_position_cell(self, q_pos, b, i, j, k)
   !< Locate one PIC position on the local Cartesian block grid.
   implicit none
   class(prism_cpu_object), intent(in)  :: self
   real(R8P),               intent(in)  :: q_pos(1:)
   integer(I4P),            intent(out) :: b, i, j, k
   integer(I4P)                         :: bb

   do bb=1, self%blocks_number
      i = ceiling((q_pos(1) - self%adam%field%emin(1,bb)) / self%adam%field%dxyz(1,bb))
      j = ceiling((q_pos(2) - self%adam%field%emin(2,bb)) / self%adam%field%dxyz(2,bb))
      k = ceiling((q_pos(3) - self%adam%field%emin(3,bb)) / self%adam%field%dxyz(3,bb))
      if (i >= 1_I4P .and. i <= self%ni .and. j >= 1_I4P .and. j <= self%nj .and. &
          k >= 1_I4P .and. k <= self%nk) then
         b = bb
         return
      endif
   enddo
   ! beyond an absorbing face (single block): the cell beyond the face, within the ghosts
   if (self%pic%bc%any_wall() .and. self%blocks_number == 1_I4P) then
      if (axis_ok(i, self%ni, 1_I4P) .and. axis_ok(j, self%nj, 2_I4P) .and. axis_ok(k, self%nk, 3_I4P)) then
         b = 1_I4P
         return
      endif
   endif
   call mpih%error_stop(msg=': PIC particle outside local grid in Esirkepov current')
   contains
      pure function axis_ok(c, n, d) result(ok)
      !< The cell is interior, or beyond an absorbing face of axis d within the ghosts.
      integer(I4P), intent(in) :: c, n, d
      logical                  :: ok

      ok = (c >= 1_I4P .and. c <= n) .or. &
           (c <  1_I4P .and. c >= 1_I4P-self%ngc .and. self%pic%bc%is_wall(2*d-1)) .or. &
           (c >  n     .and. c <= n+self%ngc     .and. self%pic%bc%is_wall(2*d))
      endfunction axis_ok
   endsubroutine find_pic_position_cell

   subroutine particle_weighting_radius(self, b, rx, ry, rz)
   !< Integer support radius for the configured particle shape.
   implicit none
   class(prism_cpu_object), intent(in)  :: self
   integer(I4P),            intent(in)  :: b
   integer(I4P),            intent(out) :: rx, ry, rz

   select case(trim(self%pic%particle_weighting_model))
   case('NGP')
      rx = 0_I4P ; ry = 0_I4P ; rz = 0_I4P
   case('CIC', 'TSC')
      rx = 1_I4P ; ry = 1_I4P ; rz = 1_I4P
   case('cubic', 'quartic')
      rx = 2_I4P ; ry = 2_I4P ; rz = 2_I4P
   case('quintic', 'sextic')
      rx = 3_I4P ; ry = 3_I4P ; rz = 3_I4P
   case('Gaussian')
      rx = self%pic%gaussian_support_cells
      ry = self%pic%gaussian_support_cells
      rz = self%pic%gaussian_support_cells
   case default
      call mpih%error_stop(msg=': unsupported particle weighting in Esirkepov current')
   endselect
   endsubroutine particle_weighting_radius

   subroutine particle_shape_weight_1d(self, model, x, xc, dx, w, cutoff_limit)
   !< One-dimensional particle shape used by the PIC charge deposition.
   implicit none
   class(prism_cpu_object), intent(in)           :: self
   character(*),            intent(in)           :: model
   real(R8P),               intent(in)           :: x, xc, dx
   real(R8P),               intent(out)          :: w
   real(R8P), optional,     intent(in)           :: cutoff_limit
   real(R8P)                                     :: r, ar, sigma, limit

   w = 0._R8P
   select case(trim(model))
   case('NGP')
      if (abs((x - xc) / dx) <= 0.5_R8P) w = 1._R8P
   case('CIC')
      ar = abs((x - xc) / dx)
      if (ar <= 1._R8P) w = 1._R8P - ar
   case('TSC')
      ar = abs((x - xc) / dx)
      if (ar <= 0.5_R8P) then
         w = 0.75_R8P - ar**2
      elseif (ar <= 1.5_R8P) then
         w = 0.5_R8P * (1.5_R8P - ar)**2
      endif
   case('cubic')
      ar = abs((x - xc) / dx)
      if (ar <= 1._R8P) then
         w = 2._R8P/3._R8P - ar**2 + 0.5_R8P*ar**3
      elseif (ar <= 2._R8P) then
         w = (2._R8P - ar)**3 / 6._R8P
      endif
   case('quartic')
      ar = abs((x - xc) / dx)
      if (ar <= 0.5_R8P) then
         w = 0.25_R8P*ar**4 - 5._R8P/8._R8P*ar**2 + 115._R8P/192._R8P
      elseif (ar <= 1.5_R8P) then
         w = -ar**4/6._R8P + 5._R8P*ar**3/6._R8P - 5._R8P*ar**2/4._R8P + 5._R8P*ar/24._R8P + 55._R8P/96._R8P
      elseif (ar <= 2.5_R8P) then
         w = (2.5_R8P - ar)**4 / 24._R8P
      endif
   case('quintic')
      ar = abs((x - xc) / dx)
      if (ar <= 1._R8P) then
         w = -ar**5/12._R8P + ar**4/4._R8P - ar**2/2._R8P + 11._R8P/20._R8P
      elseif (ar <= 2._R8P) then
         w = ar**5/24._R8P - 3._R8P*ar**4/8._R8P + 5._R8P*ar**3/4._R8P - 7._R8P*ar**2/4._R8P + &
             5._R8P*ar/8._R8P + 17._R8P/40._R8P
      elseif (ar <= 3._R8P) then
         w = (3._R8P - ar)**5 / 120._R8P
      endif
   case('sextic')
      w = bspline_weight(order=6_I4P, r=(x - xc)/dx)
   case('Gaussian')
      sigma = self%pic%sigma
      limit = self%pic%cutoff_sigma
      if (present(cutoff_limit)) limit = cutoff_limit
      r = (x - xc) / sigma
      if (abs(r) <= limit) w = exp(-0.5_R8P*r*r)
   case default
      call mpih%error_stop(msg=': unsupported particle shape in Esirkepov current')
   endselect
   endsubroutine particle_shape_weight_1d

   subroutine build_centered_reconstruction_matrix(self, n, a)
   !< Build face-reconstruction matrix R such that FD_D1 J = (R_{i+1/2}-R_{i-1/2})/dx.
   implicit none
   class(prism_cpu_object), intent(in)    :: self
   integer(I4P),            intent(in)    :: n
   real(R8P),               intent(inout) :: a(0:,1:)
   integer(I4P)                           :: face, m, col
   real(R8P)                              :: coeff, sgn

   a(0:n,1:n) = 0._R8P
   do face=0, n
      do m=1, self%fdv_half_stencils(1)
         coeff = FV_FACE(m,self%fdv_half_stencils(1))
         call odd_mirror_index(idx=face+m, n=n, col=col, sgn=sgn)
         a(face,col) = a(face,col) + coeff * sgn
         call odd_mirror_index(idx=face+1-m, n=n, col=col, sgn=sgn)
         a(face,col) = a(face,col) + coeff * sgn
      enddo
   enddo
   endsubroutine build_centered_reconstruction_matrix

   subroutine factorize_matrix_pivot(a, pivot, n)
   implicit none
   real(R8P),    intent(inout) :: a(1:,1:)
   integer(I4P), intent(out)   :: pivot(1:)
   integer(I4P), intent(in)    :: n
   integer(I4P)                :: i, j, k, p
   real(R8P)                   :: pivot_abs, factor, tmp

   do k=1, n-1
      p = k
      pivot_abs = abs(a(k,k))
      do i=k+1, n
         if (abs(a(i,k)) > pivot_abs) then
            p = i
            pivot_abs = abs(a(i,k))
         endif
      enddo
      if (pivot_abs <= 100._R8P*tiny(1._R8P)) call mpih%error_stop(msg=': singular PIC current derivative line solve')
      pivot(k) = p
      if (p /= k) then
         do j=1, n
            tmp = a(k,j) ; a(k,j) = a(p,j) ; a(p,j) = tmp
         enddo
      endif
      do i=k+1, n
         factor = a(i,k) / a(k,k)
         a(i,k) = factor
         do j=k+1, n
            a(i,j) = a(i,j) - factor * a(k,j)
         enddo
      enddo
   enddo
   if (abs(a(n,n)) <= 100._R8P*tiny(1._R8P)) call mpih%error_stop(msg=': singular PIC current derivative line solve')
   pivot(n) = n
   endsubroutine factorize_matrix_pivot

   subroutine solve_factored_matrix_pivot(a, pivot, rhs, sol, n)
   implicit none
   real(R8P),    intent(in)  :: a(1:,1:)
   integer(I4P), intent(in)  :: pivot(1:)
   real(R8P),    intent(in)  :: rhs(1:)
   real(R8P),    intent(out) :: sol(1:)
   integer(I4P), intent(in)  :: n
   integer(I4P)              :: i, j, p
   real(R8P)                 :: tmp

   sol(1:n) = rhs(1:n)
   do i=1, n-1
      p = pivot(i)
      if (p /= i) then
         tmp = sol(i) ; sol(i) = sol(p) ; sol(p) = tmp
      endif
   enddo
   do i=2, n
      tmp = sol(i)
      do j=1, i-1
         tmp = tmp - a(i,j) * sol(j)
      enddo
      sol(i) = tmp
   enddo
   do i=n, 1, -1
      tmp = sol(i)
      do j=i+1, n
         tmp = tmp - a(i,j) * sol(j)
      enddo
      sol(i) = tmp / a(i,i)
   enddo
   endsubroutine solve_factored_matrix_pivot

   subroutine odd_mirror_index(idx, n, col, sgn)
   implicit none
   integer(I4P), intent(in)  :: idx, n
   integer(I4P), intent(out) :: col
   real(R8P),    intent(out) :: sgn

   if (idx < 1_I4P) then
      col = 1_I4P - idx
      sgn = -1._R8P
   elseif (idx > n) then
      col = 2_I4P*n + 1_I4P - idx
      sgn = -1._R8P
   else
      col = idx
      sgn = 1._R8P
   endif
   if (col < 1_I4P .or. col > n) call mpih%error_stop(msg=': centered derivative line solve needs more interior cells')
   endsubroutine odd_mirror_index

   subroutine impose_zero_current_ghosts(self, q)
   !< Zero the normal current in the physical boundary ghosts (rows of local_map_bc_crown). The ghosts of block interfaces
   !< and of periodic faces keep the exchanged current.
   implicit none
   class(prism_cpu_object), intent(in)    :: self
   real(R8P),               intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:)
   integer(I4P)                           :: crown, c, b, i, j, k

   if (.not.allocated(self%adam%maps%local_map_bc_crown)) return
   associate(map=>self%adam%maps%local_map_bc_crown)
   do crown=1, self%ngc
      do c=1, size(map, dim=1)
         b = int(map(c,1,crown), I4P)
         if (b <= 0_I4P) cycle
         i = int(map(c,2,crown), I4P) ; j = int(map(c,3,crown), I4P) ; k = int(map(c,4,crown), I4P)
         if (i < 1_I4P .or. i > self%ni) q(self%physics%var_Jx,i,j,k,b) = 0._R8P
         if (j < 1_I4P .or. j > self%nj) q(self%physics%var_Jy,i,j,k,b) = 0._R8P
         if (k < 1_I4P .or. k > self%nk) q(self%physics%var_Jz,i,j,k,b) = 0._R8P
      enddo
   enddo
   endassociate
   endsubroutine impose_zero_current_ghosts

   subroutine impose_odd_current_ghosts(self, q)
   !< Zero normal face flux: J outside the face is the odd mirror of J inside. Along a periodic axis the ghosts are the
   !< periodic images instead (single block: the opposite interior of the same block). Across an absorbing or reflecting
   !< PEC face the normal current is the even mirror (as the PEC field ghosts see it).
   implicit none
   class(prism_cpu_object), intent(in)    :: self
   real(R8P),               intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:)
   integer(I4P)                           :: g, b, v
   real(R8P)                              :: slo(3), shi(3) !< Mirror signs of the normal current at the low/high face.

   do v=1, 3
      slo(v) = merge(1._R8P, -1._R8P, self%pic%bc%is_wall(2*v-1))
      shi(v) = merge(1._R8P, -1._R8P, self%pic%bc%is_wall(2*v))
   enddo

   if (self%ngc > min(self%ni,self%nj,self%nk)) &
      call mpih%error_stop(msg=': esirkepov needs at least ngc interior cells per direction')
   do b=1,self%blocks_number
      do g=1,self%ngc
         if (self%pic%bc%is_periodic(1)) then
            do v=self%physics%var_Jx, self%physics%var_Jz
               q(v,1-g,:,:,b) = q(v,self%ni+1-g,:,:,b)
               q(v,self%ni+g,:,:,b) = q(v,g,:,:,b)
            enddo
         else
            q(self%physics%var_Jx,1-g,:,:,b) = slo(1)*q(self%physics%var_Jx,g,:,:,b)
            q(self%physics%var_Jx,self%ni+g,:,:,b) = shi(1)*q(self%physics%var_Jx,self%ni+1-g,:,:,b)
         endif
         if (self%pic%bc%is_periodic(2)) then
            do v=self%physics%var_Jx, self%physics%var_Jz
               q(v,:,1-g,:,b) = q(v,:,self%nj+1-g,:,b)
               q(v,:,self%nj+g,:,b) = q(v,:,g,:,b)
            enddo
         else
            q(self%physics%var_Jy,:,1-g,:,b) = slo(2)*q(self%physics%var_Jy,:,g,:,b)
            q(self%physics%var_Jy,:,self%nj+g,:,b) = shi(2)*q(self%physics%var_Jy,:,self%nj+1-g,:,b)
         endif
         if (self%pic%bc%is_periodic(3)) then
            do v=self%physics%var_Jx, self%physics%var_Jz
               q(v,:,:,1-g,b) = q(v,:,:,self%nk+1-g,b)
               q(v,:,:,self%nk+g,b) = q(v,:,:,g,b)
            enddo
         else
            q(self%physics%var_Jz,:,:,1-g,b) = slo(3)*q(self%physics%var_Jz,:,:,g,b)
            q(self%physics%var_Jz,:,:,self%nk+g,b) = shi(3)*q(self%physics%var_Jz,:,:,self%nk+1-g,b)
         endif
      enddo
   enddo
   endsubroutine impose_odd_current_ghosts


   subroutine integrate_rk_yoshida(self)
   !< Integrate equation, time operator, Yoshida RK scheme: SELAH's yoshida-4 splitting (#132 phase 4), its 7 flows
   !< alternating the partitions B (VAR_BX:VAR_BZ, first) and D (VAR_DX:VAR_DZ), a residual per flow on q, the flow's
   !< partition advanced by its fraction of the step (the interior cells; not masked, as before).
   class(prism_cpu_object), intent(inout) :: self !< The equation.
   integer(I4P)                           :: s    !< Counter.

   call self%compute_coils_current(q=self%q)
   call self%ts%begin_step(field=self%adam%field, q=self%q)
   do s=1, self%ts%stages()
      call self%ts%begin_stage(k=s, field=self%adam%field, dt=self%time%dt, q=self%q)
      call self%compute_residuals(q=self%q, dq=self%dq, s=s) ! the coils at the flow's time (#134 L2)
      if (s==1) call self%save_residuals
      call self%ts%set_rhs(field=self%adam%field, dq=self%dq)
      call self%ts%end_stage(k=s, field=self%adam%field, dt=self%time%dt, q=self%q)
   enddo
   call self%ts%finish_step(field=self%adam%field, dt=self%time%dt, q=self%q)
   call self%apply_fwl_flows
   call self%compute_coils_current(q=self%q)
   endsubroutine integrate_rk_yoshida

   subroutine ts_begin_step(self)
   !< Open the stepper's step on q; the solid cells are masked with immersed solids.
   class(prism_cpu_object), intent(inout) :: self !< The equation.

   if (self%ib%solids_number>0) then
      call self%ts%begin_step(field=self%adam%field, q=self%q, phi=self%ib%phi)
   else
      call self%ts%begin_step(field=self%adam%field, q=self%q)
   endif
   endsubroutine ts_begin_step

   subroutine ts_begin_stage(self, s)
   !< Open stage `s` of the stepper: its state; the solid cells are masked with immersed solids.
   class(prism_cpu_object), intent(inout) :: self !< The equation.
   integer(I4P),            intent(in)    :: s    !< Stage.

   if (self%ib%solids_number>0) then
      call self%ts%begin_stage(k=s, field=self%adam%field, dt=self%time%dt, q=self%q, phi=self%ib%phi)
   else
      call self%ts%begin_stage(k=s, field=self%adam%field, dt=self%time%dt, q=self%q)
   endif
   endsubroutine ts_begin_stage

   subroutine ts_end_stage(self, s)
   !< Close stage `s` of the stepper (the two-register forms advance q here); masked with immersed solids.
   class(prism_cpu_object), intent(inout) :: self !< The equation.
   integer(I4P),            intent(in)    :: s    !< Stage.

   if (self%ib%solids_number>0) then
      call self%ts%end_stage(k=s, field=self%adam%field, dt=self%time%dt, q=self%q, phi=self%ib%phi)
   else
      call self%ts%end_stage(k=s, field=self%adam%field, dt=self%time%dt, q=self%q)
   endif
   endsubroutine ts_end_stage

   subroutine ts_finish_step(self, with_dq)
   !< Close the stepper's step: the Butcher form advances q, with the step residual in dq when asked (as the former
   !< update_q, whose callers asked for it on the unmasked SSP path only).
   class(prism_cpu_object), intent(inout) :: self    !< The equation.
   logical,                 intent(in)    :: with_dq !< Compute the step residual into dq.

   if (self%ib%solids_number>0) then
      if (with_dq) then
         call self%ts%finish_step(field=self%adam%field, dt=self%time%dt, q=self%q, dq=self%dq, phi=self%ib%phi)
      else
         call self%ts%finish_step(field=self%adam%field, dt=self%time%dt, q=self%q, phi=self%ib%phi)
      endif
   else
      if (with_dq) then
         call self%ts%finish_step(field=self%adam%field, dt=self%time%dt, q=self%q, dq=self%dq)
      else
         call self%ts%finish_step(field=self%adam%field, dt=self%time%dt, q=self%q)
      endif
   endif
   endsubroutine ts_finish_step

   subroutine copy_stage_state(self, q)
   !< Copy the stepper's stage state, ghosts included, into `q` (the PIC stage scratch, as `q_rk(:,...,s)` was).
   class(prism_cpu_object), intent(in)    :: self         !< The equation.
   real(R8P),               intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Copy.
   real(R8P), pointer                     :: u(:,:,:,:,:) !< Stage state.

   u => self%ts%stage_state()
   q = u
   endsubroutine copy_stage_state

   ! non TBP
   subroutine compute_dxyz_min(blocks_number, dxyz, dxyz_min)
   !< Compute minimum dxyz space step.
   integer(I4P), intent(in)  :: blocks_number !< Number of blocks.
   real(R8P),    intent(in)  :: dxyz(:,:)     !< XYZ space steps.
   real(R8P),    intent(out) :: dxyz_min      !< Minimum space step.
   integer(I4P)              :: b             !< Counter.

   dxyz_min = huge(0._R8P)
   !$omp parallel do shared(dxyz) reduction(min:dxyz_min)
   do b=1, blocks_number
      dxyz_min = min(dxyz_min, dxyz(1,b), dxyz(2,b), dxyz(3,b))
   enddo
   dxyz_min = dxyz_min * 0.5_R8P
   endsubroutine compute_dxyz_min

   subroutine compute_fluxes_convective_weno(dir,blocks_number,ni,nj,nk,ngc,nv_c,weno_s,weno_eps,weno_sigma,evmax,erw,elw,chi,&
                                             q,fluxes)
   !< Compute convective fluxes along direction `dir`, WENO scheme for space operator.
   !<
   !< Host dispatcher (issue #139, S5, decision D3: the dispatch structure of FLUME's kernels): the kernel of the WENO
   !< half-width `weno_s`, compiled with S a named constant (`_s1` ... `_s5`), whose one body
   !< (`adam_prism_cpu_weno_fluxes_body.INC`) holds the face loops with the flux decomposition and the reconstruction by
   !< SETH's WENO-JS kernel of that width, renamed `weno_width`, with SETH's descaler.
   integer(I4P), intent(in)    :: dir                                !< Direction, 1=X, 2=Y, 3=Z.
   integer(I4P), intent(in)    :: blocks_number                      !< Number of blocks.
   integer(I4P), intent(in)    :: ni                                 !< Grid cells number in I direction.
   integer(I4P), intent(in)    :: nj                                 !< Grid cells number in J direction.
   integer(I4P), intent(in)    :: nk                                 !< Grid cells number in K direction.
   integer(I4P), intent(in)    :: ngc                                !< Ghost cells number.
   integer(I4P), intent(in)    :: nv_c                               !< Number of conservative varibales.
   integer(I4P), intent(in)    :: weno_s                             !< Weno stencils number/dimension.
   real(R8P),    intent(in)    :: weno_eps                           !< Regulariser of the WENO smoothness indicators.
   real(R8P),    intent(in)    :: weno_sigma                         !< WENO descaler switch (0 Jiang-Shu, 1 scale-invariant).
   real(R8P),    intent(in)    :: evmax                              !< Maximum waves speed estimation.
   real(R8P),    intent(in)    :: erw(1:,1:,1:)                      !< Right eigenvectors for WENO reconstruction.
   real(R8P),    intent(in)    :: elw(1:,1:,1:)                      !< Left  eigenvectors for WENO reconstruction.
   real(R8P),    intent(in)    :: chi                                !< Speed parameter for divergence cleaning.
   real(R8P),    intent(in)    :: q(1:,1-ngc:,1-ngc:,1-ngc:,1:)      !< Field variables.
   real(R8P),    intent(inout) :: fluxes(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Fluxes.

   select case(weno_s)
   case(1) ; call compute_fluxes_convective_weno_s1(dir, blocks_number, ni, nj, nk, ngc, nv_c, weno_eps, weno_sigma, evmax, &
                                                erw, elw, chi, q, fluxes)
   case(2) ; call compute_fluxes_convective_weno_s2(dir, blocks_number, ni, nj, nk, ngc, nv_c, weno_eps, weno_sigma, evmax, &
                                                erw, elw, chi, q, fluxes)
   case(3) ; call compute_fluxes_convective_weno_s3(dir, blocks_number, ni, nj, nk, ngc, nv_c, weno_eps, weno_sigma, evmax, &
                                                erw, elw, chi, q, fluxes)
   case(4) ; call compute_fluxes_convective_weno_s4(dir, blocks_number, ni, nj, nk, ngc, nv_c, weno_eps, weno_sigma, evmax, &
                                                erw, elw, chi, q, fluxes)
   case(5) ; call compute_fluxes_convective_weno_s5(dir, blocks_number, ni, nj, nk, ngc, nv_c, weno_eps, weno_sigma, evmax, &
                                                erw, elw, chi, q, fluxes)
   case default ; error stop 'compute_fluxes_convective_weno: the WENO half-width S must be 1 to 5'
   endselect
   endsubroutine compute_fluxes_convective_weno

   subroutine compute_fluxes_convective_weno_s1(dir, blocks_number, ni, nj, nk, ngc, nv_c, weno_eps, weno_sigma, evmax, erw, &
                                                elw, chi, q, fluxes)
   !< `compute_fluxes_convective_weno` for WENO-1: the stencil half-width S = 1 is a compile-time constant.
   use :: seth, only : weno_width => seth_weno1_js
   integer(I4P), parameter :: S = 1_I4P !< WENO stencil half-width.
#include "adam_prism_cpu_weno_fluxes_body.INC"
   endsubroutine compute_fluxes_convective_weno_s1

   subroutine compute_fluxes_convective_weno_s2(dir, blocks_number, ni, nj, nk, ngc, nv_c, weno_eps, weno_sigma, evmax, erw, &
                                                elw, chi, q, fluxes)
   !< `compute_fluxes_convective_weno` for WENO-3: the stencil half-width S = 2 is a compile-time constant.
   use :: seth, only : weno_width => seth_weno3_js
   integer(I4P), parameter :: S = 2_I4P !< WENO stencil half-width.
#include "adam_prism_cpu_weno_fluxes_body.INC"
   endsubroutine compute_fluxes_convective_weno_s2

   subroutine compute_fluxes_convective_weno_s3(dir, blocks_number, ni, nj, nk, ngc, nv_c, weno_eps, weno_sigma, evmax, erw, &
                                                elw, chi, q, fluxes)
   !< `compute_fluxes_convective_weno` for WENO-5: the stencil half-width S = 3 is a compile-time constant.
   use :: seth, only : weno_width => seth_weno5_js
   integer(I4P), parameter :: S = 3_I4P !< WENO stencil half-width.
#include "adam_prism_cpu_weno_fluxes_body.INC"
   endsubroutine compute_fluxes_convective_weno_s3

   subroutine compute_fluxes_convective_weno_s4(dir, blocks_number, ni, nj, nk, ngc, nv_c, weno_eps, weno_sigma, evmax, erw, &
                                                elw, chi, q, fluxes)
   !< `compute_fluxes_convective_weno` for WENO-7: the stencil half-width S = 4 is a compile-time constant.
   use :: seth, only : weno_width => seth_weno7_js
   integer(I4P), parameter :: S = 4_I4P !< WENO stencil half-width.
#include "adam_prism_cpu_weno_fluxes_body.INC"
   endsubroutine compute_fluxes_convective_weno_s4

   subroutine compute_fluxes_convective_weno_s5(dir, blocks_number, ni, nj, nk, ngc, nv_c, weno_eps, weno_sigma, evmax, erw, &
                                                elw, chi, q, fluxes)
   !< `compute_fluxes_convective_weno` for WENO-9: the stencil half-width S = 5 is a compile-time constant.
   use :: seth, only : weno_width => seth_weno9_js
   integer(I4P), parameter :: S = 5_I4P !< WENO stencil half-width.
#include "adam_prism_cpu_weno_fluxes_body.INC"
   endsubroutine compute_fluxes_convective_weno_s5

   subroutine compute_fluxes_difference(blocks_number, ni, nj, nk, ngc, nv_c, var_Jx, var_Jy, var_Jz, &
                                       phi_ivar, psi_ivar, rho_ivar, use_rho, chi_wave2, alpha, &
                                       dx, dy, dz, flx, fly, flz, q, dq)
   !< Compute fluxes difference.
   integer(I4P), intent(in)    :: blocks_number                   !< Number of blocks.
   integer(I4P), intent(in)    :: ni                              !< Grid cells number in I direction.
   integer(I4P), intent(in)    :: nj                              !< Grid cells number in J direction.
   integer(I4P), intent(in)    :: nk                              !< Grid cells number in K direction.
   integer(I4P), intent(in)    :: ngc                             !< Ghost cells number.
   integer(I4P), intent(in)    :: nv_c                            !< Number of conservative varibales in q.
   integer(I4P), intent(in)    :: var_Jx, var_Jy, var_Jz          !< Current variable indices.
   integer(I4P), intent(in)    :: phi_ivar, psi_ivar, rho_ivar
   logical,      intent(in)    :: use_rho
   real(R8P),    intent(in)    :: chi_wave2, alpha
   real(R8P),    intent(in)    :: dx(1:), dy(1:), dz(1:)          !< Space steps.
   real(R8P),    intent(in)    :: flx(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< X direction fluxes.
   real(R8P),    intent(in)    :: fly(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Y direction fluxes.
   real(R8P),    intent(in)    :: flz(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Z direction fluxes.
   real(R8P),    intent(in)    :: q(1:,1-ngc:,1-ngc:,1-ngc:,1:)   !< Fields.
   real(R8P),    intent(inout) :: dq(1:,1-ngc:,1-ngc:,1-ngc:,1:)  !< Fluxes differences.
   integer(I4P)                :: b, i, j, k, v                   !< Counter.

   do b=1,blocks_number
   do k=1,nk
   do j=1,nj
   do i=1,ni
      do v=1, nv_c
         dq(v,i,j,k,b) = - (flx(v,i,j,k,b) - flx(v,i-1,j,k,b)) / dx(b) &
                         - (fly(v,i,j,k,b) - fly(v,i,j-1,k,b)) / dy(b) &
                         - (flz(v,i,j,k,b) - flz(v,i,j,k-1,b)) / dz(b)
      enddo
      ! J sources
      dq(VAR_DX,i,j,k,b) = dq(VAR_DX,i,j,k,b) - q(var_Jx,i,j,k,b)
      dq(VAR_DY,i,j,k,b) = dq(VAR_DY,i,j,k,b) - q(var_Jy,i,j,k,b)
      dq(VAR_DZ,i,j,k,b) = dq(VAR_DZ,i,j,k,b) - q(var_Jz,i,j,k,b)
      if (phi_ivar > 0_I4P) then
         if (use_rho) dq(phi_ivar,i,j,k,b) = dq(phi_ivar,i,j,k,b) + chi_wave2 * q(rho_ivar,i,j,k,b)
         dq(phi_ivar,i,j,k,b) = dq(phi_ivar,i,j,k,b) - alpha * q(phi_ivar,i,j,k,b)
      endif
      if (psi_ivar > 0_I4P) dq(psi_ivar,i,j,k,b) = dq(psi_ivar,i,j,k,b) - alpha * q(psi_ivar,i,j,k,b)
   enddo
   enddo
   enddo
   enddo
   endsubroutine compute_fluxes_difference

   subroutine compute_field_mean_value(self, q, n_x, n_y, n_z, n_b, mean_value)
   !< Compute mean value of the field in a certain region of the domain.
   class(prism_cpu_object), intent(in)  :: self                                      !< The object
   real(R8P), intent(in)                :: q(1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Field variables.
   integer(I4P), intent(in)             :: n_x(2), n_y(2), n_z(2), n_b(2)
                                                                                     !< Number of cells in each direction and number
                                                                                     !< of blocks
   real(R8P), intent(out)               :: mean_value                                !< Mean value of the field out of the fWLayer
   integer(I4P)                         :: i, j, k, b                                !< Counter.

   mean_value = 0._R8P
   do b=n_b(1), n_b(2)
      do k=n_z(1), n_z(2)
         do j=n_y(1), n_y(2)
            do i=n_x(1), n_x(2)
               mean_value = mean_value + q(i,j,k,b)
            enddo
         enddo
      enddo
   enddo
   mean_value = mean_value / real((n_x(2)-n_x(1)+1)*(n_y(2)-n_y(1)+1)*(n_z(2)-n_z(1)+1)*(n_b(2)-n_b(1)+1), R8P)
   endsubroutine compute_field_mean_value

   function dotproduct(a, b) result(dot)
   !< Compute the scalar (dot) product.
   real(R8P), intent(in) :: a(3) !< Left hand side.
   real(R8P), intent(in) :: b(3) !< Left hand side.
   real(R8P)             :: dot  !< Dot product.

   dot = (a(1) * b(1)) + (a(2) * b(2)) + (a(3) * b(3))
   endfunction dotproduct

   function crossproduct(a, b) result(cross)
   real(R8P), intent(in) :: a(3)     !< Left hand side.
   real(R8P), intent(in) :: b(3)     !< Left hand side.
   real(R8P)             :: cross(3) !< Cross product.

   cross(1) = (a(2) * b(3)) - (a(3) * b(2))
   cross(2) = (a(3) * b(1)) - (a(1) * b(3))
   cross(3) = (a(1) * b(2)) - (a(2) * b(1))
   endfunction crossproduct
   ! The cube operators of the FD residual: GIDEON's directional operators on the lines through the cube centre (#159)
   pure subroutine cube_curl_fd(s, dxyz, q, curl)
   !< Curl at the centre of the cube `q(1:3,-s:s,-s:s,-s:s)` by `gideon_fd_curl_c` on the six off-axis lines through it,
   !< gathered into contiguous stencils: GIDEON's dummies are explicit-shape, so a strided line of `q` passed directly
   !< would be copied into a temporary at every call (#159, trap 4).
   integer(I4P), intent(in)  :: s                                   !< Half stencil, order 2s.
   real(R8P),    intent(in)  :: dxyz(3)                             !< Space steps.
   real(R8P),    intent(in)  :: q(1:,-s:,-s:,-s:)                   !< Vector field over the cube.
   real(R8P),    intent(out) :: curl(3)                             !< Curl at the centre.
   real(R8P)                 :: vy_x(-GIDEON_S_MAX:GIDEON_S_MAX)    !< v_y along x.
   real(R8P)                 :: vz_x(-GIDEON_S_MAX:GIDEON_S_MAX)    !< v_z along x.
   real(R8P)                 :: vx_y(-GIDEON_S_MAX:GIDEON_S_MAX)    !< v_x along y.
   real(R8P)                 :: vz_y(-GIDEON_S_MAX:GIDEON_S_MAX)    !< v_z along y.
   real(R8P)                 :: vx_z(-GIDEON_S_MAX:GIDEON_S_MAX)    !< v_x along z.
   real(R8P)                 :: vy_z(-GIDEON_S_MAX:GIDEON_S_MAX)    !< v_y along z.

   vy_x(-s:s) = q(2,-s:s,0,0) ; vz_x(-s:s) = q(3,-s:s,0,0)
   vx_y(-s:s) = q(1,0,-s:s,0) ; vz_y(-s:s) = q(3,0,-s:s,0)
   vx_z(-s:s) = q(1,0,0,-s:s) ; vy_z(-s:s) = q(2,0,0,-s:s)
   call gideon_fd_curl_c(order=2*s, vy_x=vy_x(-s:s), vz_x=vz_x(-s:s), vx_y=vx_y(-s:s), vz_y=vz_y(-s:s), vx_z=vx_z(-s:s), &
                         vy_z=vy_z(-s:s), dxyz=dxyz, c=curl)
   endsubroutine cube_curl_fd

   pure subroutine cube_divergence_fd(s, dxyz, q, divergence)
   !< Divergence at the centre of the cube `q(1:3,-s:s,-s:s,-s:s)` by `gideon_fd_divergence_c` on the three axis lines
   !< through it, gathered into contiguous stencils (see `cube_curl_fd`).
   integer(I4P), intent(in)  :: s                                   !< Half stencil, order 2s.
   real(R8P),    intent(in)  :: dxyz(3)                             !< Space steps.
   real(R8P),    intent(in)  :: q(1:,-s:,-s:,-s:)                   !< Vector field over the cube.
   real(R8P),    intent(out) :: divergence                          !< Divergence at the centre.
   real(R8P)                 :: vx_x(-GIDEON_S_MAX:GIDEON_S_MAX)    !< v_x along x.
   real(R8P)                 :: vy_y(-GIDEON_S_MAX:GIDEON_S_MAX)    !< v_y along y.
   real(R8P)                 :: vz_z(-GIDEON_S_MAX:GIDEON_S_MAX)    !< v_z along z.

   vx_x(-s:s) = q(1,-s:s,0,0) ; vy_y(-s:s) = q(2,0,-s:s,0) ; vz_z(-s:s) = q(3,0,0,-s:s)
   call gideon_fd_divergence_c(order=2*s, vx_x=vx_x(-s:s), vy_y=vy_y(-s:s), vz_z=vz_z(-s:s), dxyz=dxyz, div=divergence)
   endsubroutine cube_divergence_fd

   pure subroutine cube_gradient_fd(s, dxyz, q, gradient)
   !< Gradient at the centre of the scalar cube `q(-s:s,-s:s,-s:s)` by `gideon_fd_gradient_c` on the three axis lines
   !< through it, gathered into contiguous stencils (see `cube_curl_fd`).
   integer(I4P), intent(in)  :: s                                   !< Half stencil, order 2s.
   real(R8P),    intent(in)  :: dxyz(3)                             !< Space steps.
   real(R8P),    intent(in)  :: q(-s:,-s:,-s:)                      !< Scalar field over the cube.
   real(R8P),    intent(out) :: gradient(3)                         !< Gradient at the centre.
   real(R8P)                 :: qx(-GIDEON_S_MAX:GIDEON_S_MAX)      !< q along x.
   real(R8P)                 :: qy(-GIDEON_S_MAX:GIDEON_S_MAX)      !< q along y.
   real(R8P)                 :: qz(-GIDEON_S_MAX:GIDEON_S_MAX)      !< q along z.

   qx(-s:s) = q(-s:s,0,0) ; qy(-s:s) = q(0,-s:s,0) ; qz(-s:s) = q(0,0,-s:s)
   call gideon_fd_gradient_c(order=2*s, qx=qx(-s:s), qy=qy(-s:s), qz=qz(-s:s), dxyz=dxyz, g=gradient)
   endsubroutine cube_gradient_fd
endmodule adam_prism_cpu_object
