!< ADAM, PRISM (Plasma Research usIng Simulation Methods) equations system class definition, GPU (FNL) backend.

#include "fundal.H"

module adam_prism_fnl_object
!< ADAM, PRISM (Plasma Research usIng Simulation Methods) equations system class definition, GPU (FNL) backend.

! ADAM classes, libraries, parameters
use :: adam_common_library
! PRISM modules
use :: adam_prism_common_library
! PRISM FNL modules
use :: adam_prism_fnl_library
#ifdef _CUFFT
#endif
! third party modules
use :: adam_ini_library, only : ini_check, ini_get
use :: adam_prism_pic_bc_object, only : pic_periodic_axes
use :: adam_prism_fnl_pic_removal_object, only : prism_fnl_pic_removal_object
use :: adam_stepper_object, only : LAYOUT_V_LAST, stepper_butcher_stages, stepper_stored_fields
use :: finer, only : file_ini
use :: fundal, save_memory_status_gpu=>save_memory_status
use :: gideon, only : FD_D1, GIDEON_S_MAX, gideon_fd_curl_c, gideon_fd_d1_c, gideon_fd_divergence_c, gideon_fd_face_c, &
                      gideon_fd_gradient_c, gideon_fv_face_c
use :: penf,   save_memory_status_cpu=>save_memory_status
use :: selah,  only : box, box_interior, OPERATOR_FLOW
! sdk modules
use :: mpi

implicit none
private
public :: prism_fnl_object

integer(I4P), parameter :: FV_FLUX_VARIANT_MAXWELL          = 0_I4P !< Plain dimensional Maxwell fluxes.
integer(I4P), parameter :: FV_FLUX_VARIANT_MAXWELL_ADIM     = 1_I4P !< Plain adimensional Maxwell fluxes.
integer(I4P), parameter :: FV_FLUX_VARIANT_MAXWELL_DIV_D    = 2_I4P !< Dimensional hyperbolic fluxes with D cleaning.
integer(I4P), parameter :: FV_FLUX_VARIANT_MAXWELL_DIV_B    = 3_I4P !< Dimensional hyperbolic fluxes with B cleaning.
integer(I4P), parameter :: FV_FLUX_VARIANT_MAXWELL_DIV_D_B  = 4_I4P !< Dimensional hyperbolic fluxes with D/B cleaning.
integer(I4P), parameter :: FV_FLUX_VARIANT_MAXWELL_ADIM_DIV_D   = 5_I4P !< Adimensional hyperbolic fluxes with D cleaning.
integer(I4P), parameter :: FV_FLUX_VARIANT_MAXWELL_ADIM_DIV_B   = 6_I4P !< Adimensional hyperbolic fluxes with B cleaning.
integer(I4P), parameter :: FV_FLUX_VARIANT_MAXWELL_ADIM_DIV_D_B = 7_I4P !< Adimensional hyperbolic fluxes with D/B cleaning.
integer(I4P), parameter :: FD_RESIDUAL_VARIANT_PLAIN   = 0_I4P !< Centered-FD Maxwell residual without hyperbolic cleaning.
integer(I4P), parameter :: FD_RESIDUAL_VARIANT_PHI     = 1_I4P !< Centered-FD Maxwell residual with phi cleaning only.
integer(I4P), parameter :: FD_RESIDUAL_VARIANT_PSI     = 2_I4P !< Centered-FD Maxwell residual with psi cleaning only.
integer(I4P), parameter :: FD_RESIDUAL_VARIANT_PHI_PSI = 3_I4P !< Centered-FD Maxwell residual with phi/psi cleaning.
integer(I4P), parameter :: PML_FACE_X_M = 1_I4P
integer(I4P), parameter :: PML_FACE_X_P = 2_I4P
integer(I4P), parameter :: PML_FACE_Y_M = 3_I4P
integer(I4P), parameter :: PML_FACE_Y_P = 4_I4P
integer(I4P), parameter :: PML_FACE_Z_M = 5_I4P
integer(I4P), parameter :: PML_FACE_Z_P = 6_I4P
character(len=14), parameter :: PML_TYPE_CLASSIC_DIRECT = 'CLASSIC_DIRECT'
real(R8P),    parameter :: GRMS_3DB_RATIO = 10.0_R8P**(-3.0_R8P/20.0_R8P)

type, extends(prism_common_object) :: prism_fnl_object
   !< PRISM equations system class definition, GPU (FNL) backend.
   type(field_fnl_object)         :: field_fnl   !< GPU field handler.
   type(ib_fnl_object)            :: ib_fnl      !< GPU immersed boundary.
   type(prism_fnl_coil_object)    :: coil_fnl    !< GPU coil source.
   type(prism_fnl_pic_object)     :: pic_fnl     !< GPU PIC support state.
   type(prism_fnl_pic_conserving_object) :: conserving_fnl !< GPU charge-conserving PIC current.
   type(prism_fnl_plasma_frequencies_object) :: plasma_freq_fnl !< GPU plasma frequencies (PIC time-step limit).
   type(prism_fnl_pml_object)     :: pml_fnl     !< GPU PML compact metadata/state.
   type(prism_fnl_pic_removal_object) :: removal_fnl !< EXPERIMENTAL: removal at the PML planes (outflow R1s).
   type(prism_fnl_probes_object)  :: probes_fnl  !< GPU field probes.
   ! device data
   real(R8P), pointer :: q_gpu(:,:,:,:,:)=>null()           !< Field cell centered variables.
   real(R8P), pointer :: dq_gpu(:,:,:,:,:)=>null()          !< Residuals right hand side.
   real(R8P), pointer :: ext_gather_gpu(:,:,:,:,:)=>null()  !< Field copy the external fields are added to for a gather
                                                            !< (gather_with_external_fields), when the conserving
                                                            !< current has no gather_gpu of its own.
   real(R8P), pointer :: flxyz_c_gpu(:,:,:,:,:,:,:)=>null() !< Fluxes at cell center with +/- decomposition for all directions.
   real(R8P), pointer :: flx_f_gpu(:,:,:,:,:)=>null()       !< Fluxes along x at cell face.
   real(R8P), pointer :: fly_f_gpu(:,:,:,:,:)=>null()       !< Fluxes along y at cell face.
   real(R8P), pointer :: flz_f_gpu(:,:,:,:,:)=>null()       !< Fluxes along z at cell face.
   ! no device curl/divergence fields (issue #112 C): the step never computes them on the device, the saved ones are
   ! recomputed on the host from q (compute_auxiliary_fields) and the divergence history is reduced from q_gpu
   real(R8P), pointer :: j_vec_tv_gpu(:,:,:,:)=>null()     !< Cell total variation of the coil j_vec (AMR_TV marker only).
   ! host-device data, transposing buffers
   integer(I4P)           :: db5(2,5)              !< Device data bounds (rank 5): bb(1,:)=lower, bb(2,:)=upper.
   integer(I4P)           :: hb5(2,5)              !< Host buffer data bounds (rank 5): bb(1,:)=lower, bb(2,:)=upper.
   real(R8P), allocatable :: buf_5D_R8P(:,:,:,:,:) !< Buffer (host memory, device shape), rank 5, R8P.
   integer(I4P)           :: db6(2,6)              !< Device data bounds (rank 6): bb(1,:)=lower, bb(2,:)=upper.
   integer(I4P)           :: hb6(2,6)              !< Host buffer data bounds (rank 6): bb(1,:)=lower, bb(2,:)=upper.
   real(R8P), allocatable :: buf_6D_R8P(:,:,:,:,:,:) !< Buffer (host memory, device shape), rank 6, R8P.
   integer(I4P)          :: fv_flux_variant    = FV_FLUX_VARIANT_MAXWELL !< FV Maxwell-flux variant selector.
   logical               :: fv_add_phi_damping = .false.                  !< Apply phi damping in FV residuals.
   logical               :: fv_add_psi_damping = .false.                  !< Apply psi damping in FV residuals.
   integer(I4P)          :: fv_ivar_phi        = 0_I4P                    !< Phi slot index in FV residuals.
   integer(I4P)          :: fv_ivar_psi        = 0_I4P                    !< Psi slot index in FV residuals.
   integer(I4P)          :: fd_residual_variant = FD_RESIDUAL_VARIANT_PLAIN !< Centered-FD residual selector.
   integer(I4P)          :: fd_ivar_phi         = 0_I4P                     !< Phi slot index in FD residuals.
   integer(I4P)          :: fd_ivar_psi         = 0_I4P                     !< Psi slot index in FD residuals.
   real(R8P)             :: fd_inv_mu_scale     = 1._R8P / MU0              !< Dimensional/adimensional scaling on curl(B).
   real(R8P)             :: fd_inv_eps_scale    = 1._R8P / EPS0             !< Dimensional/adimensional scaling on curl(D).
   real(R8P)             :: fd_chi_wave         = 0._R8P                    !< Hyperbolic transport speed for phi/psi equations.
   real(R8P)             :: fd_alpha_damp       = 0._R8P                    !< GLM damping rate for phi/psi equations.
   !< Pointer (abstract) TBP.
   procedure(compute_curl_interface_dev),       pass(self),pointer :: compute_curl_dev       =>null()!< Compute curl.
   procedure(compute_derivative1_interface_dev),pass(self),pointer :: compute_derivative1_dev=>null()!< Compute derivative1.
   procedure(compute_derivative2_interface_dev),pass(self),pointer :: compute_derivative2_dev=>null()!< Compute derivative2.
   procedure(compute_derivative4_interface_dev),pass(self),pointer :: compute_derivative4_dev=>null()!< Compute derivative4.
   procedure(compute_divergence_interface_dev), pass(self),pointer :: compute_divergence_dev =>null()!< Compute divergence.
   procedure(compute_gradient_interface_dev),   pass(self),pointer :: compute_gradient_dev   =>null()!< Compute gradient.
   procedure(compute_laplacian_interface_dev),  pass(self),pointer :: compute_laplacian_dev  =>null()!< Compute laplacian.
   procedure(compute_residuals_interface_dev),  pass(self),pointer :: compute_residuals_dev  =>null()!< Compute residuals.
   procedure(integrate_interface_dev),          pass(self),pointer :: integrate_dev          =>null()!< Integrate, time operator.
   real(R8P), pointer :: charge_conservation_acc_gpu(:,:,:,:)=>null()  !< PIC charge-continuity residual accumulator.
   real(R8P), pointer :: charge_conservation_divj_gpu(:,:,:,:)=>null() !< PIC temporary div(J) for charge diagnostic.
   real(R8P)             :: charge_conservation_error_max = 0._R8P          !< Max PIC charge-continuity residual.
   logical               :: charge_conservation_ready = .false.             !< True when current step PIC diagnostic is ready.
   logical               :: charge_conservation_step = .false.              !< True when this PIC step feeds the history.
   logical               :: stage_ghosts_fresh = .false. !< update_ghost skips the exchange (boundary conditions and coil
                                                       !< re-stamp kept): the caller refreshed the ghosts and changed only
                                                       !< pointwise sources since. Set around one call, then cleared.
   contains
      procedure, pass(self) :: save_charge_conservation_diagnostic       !< Save PIC charge-continuity diagnostic.
      procedure, pass(self) :: finalize_charge_conservation_diagnostic   !< Finalize PIC charge-continuity diagnostic.
      procedure, pass(self) :: accumulate_charge_conservation_current    !< Accumulate weighted PIC stage div(J).
      procedure, pass(self) :: initialize_charge_conservation_diagnostic !< Initialize PIC charge-continuity diagnostic.
      ! auxiliary methods
      procedure, pass(self) :: allocate_gpu     !< Allocate GPU data.
      procedure, pass(self) :: amr_update       !< Override: the common AMR update, then the device PML twins.
      procedure, pass(self) :: rebalance        !< Override: the common rebalance (issue #123), then the device PML twins.
      procedure, pass(self) :: copy_cpu_gpu     !< Copy data from CPU to GPU.
      procedure, pass(self) :: copy_gpu_cpu     !< Copy data from GPU to CPU.
      procedure, pass(self) :: destroy          !< Free device data owned by this realm.
      procedure, pass(self) :: initialize_prism !< Initialize PRISM equation.
      procedure, pass(self) :: initialize_pml_fnl !< (Re)build the device PML twins from the host PML.
      ! IO methods
      procedure, pass(self) :: load_restart_files   !< Load restart files.
      procedure, pass(self) :: save_residuals       !< Save residuals history.
      procedure, pass(self) :: save_simulation_data !< Save all simulation data.
      ! IC/BC/sources
      procedure, pass(self) :: apply_fwl_correction    !< Apply fWLayer correction (if present)
      procedure, pass(self) :: apply_fwl_flows         !< The post-step flows (the fWLayer relaxation, #134 D9).
      procedure, pass(self) :: compute_coils_current   !< Compute current coils sources.
      procedure, pass(self) :: register_pic_deposition_on_coils_dev !< Keep the plasma current a deposit put on coil cells.
      procedure, pass(self) :: mark_by_j_vec_total_variation !< Override: device TV marker (common default error_stops).
      procedure, pass(self) :: set_boundary_conditions !< Set boundary conditions of equation.
      procedure, pass(self) :: set_initial_conditions  !< Set initial conditions of equation.
      procedure, pass(self) :: fold_deposited_ghosts_dev !< Fold PIC deposits spilled into ghosts, locally and across ranks.
      procedure, pass(self) :: gather_pic_fields_dev   !< Gather E, B at the particles (coherent matched gathers included).
      procedure, pass(self) :: gather_with_external_fields !< Gather from a copy of the field plus the external fields.
      procedure, pass(self) :: migrate_particles       !< Migrate particles between ranks (end of a time step).
      procedure, pass(self) :: sync_particle_number    !< Align the device helpers to the local particle count.
      procedure, pass(self) :: update_ghost            !< Update ghost cells and set boundary conditions.
      ! numerical methods, FDV operators
      procedure, pass(self) :: compute_curl_fd_dev        !< Compute curl of vector field by finite difference.
      procedure, pass(self) :: compute_curl_fv_dev        !< Compute curl of vector field by finite volume.
      procedure, pass(self) :: compute_derivative1_fd_dev !< Compute derivative1 of scalar fields, finite difference schemes.
      procedure, pass(self) :: compute_derivative1_fv_dev !< Compute derivative1 of scalar fields, finite volume schemes.
      procedure, pass(self) :: compute_derivative2_fd_dev !< Compute derivative2 of scalar fields, finite difference schemes.
      procedure, pass(self) :: compute_derivative2_fv_dev !< Compute derivative2 of scalar fields, finite volume schemes.
      procedure, pass(self) :: compute_derivative4_fd_dev !< Compute derivative4 of scalar fields, finite difference schemes.
      procedure, pass(self) :: compute_divergence_fd_dev  !< Compute divergence of vector field by finite difference.
      procedure, pass(self) :: compute_divergence_fv_dev  !< Compute divergence of vector field by finite volume.
      procedure, pass(self) :: compute_gradient_fd_dev    !< Compute gradient of scalar field, finite difference schemes.
      procedure, pass(self) :: compute_gradient_fv_dev    !< Compute gradient of scalar field, finite volume schemes.
      procedure, pass(self) :: compute_laplacian_fd_dev   !< Compute laplacian of scalar field, finite difference schemes.
      procedure, pass(self) :: compute_laplacian_fv_dev   !< Compute laplacian of scalar field, finite volume schemes.
      ! numerical methods, space operators
      procedure, pass(self) :: apply_pml_fd_centered_ade_dev !< Add ADE-PML terms to FD-centered residuals.
      procedure, pass(self) :: compute_residuals_fd_centered_dev !< Compute residuals, centered finite difference schemes.
      ! procedure, pass(self) :: compute_residuals_fv_centered !< Compute residuals, centered finite volume schemes.
      ! procedure, pass(self) :: compute_residuals_weno        !< Compute residuals, WENO schemes.
      ! numerical methods, time operators
      procedure, pass(self) :: integrate_rk_ls_dev      !< RK classical low storage schemes.
      procedure, pass(self) :: integrate_rk_ssp_dev     !< SSP RK schemes.
      ! forest orchestrator contract methods overridings
      procedure, pass(self) :: initialize_app_forest             !< Template hook: the PRISM backend.
      procedure, pass(self) :: restart_state_forest              !< Template hook: the state from the restart files.
      procedure, pass(self) :: set_initial_state_forest          !< Template hook: the initial conditions.
      procedure, pass(self) :: post_initial_state_forest         !< Template hook: ghosts, t0 diagnostics, history files.
      procedure, pass(self) :: compute_local_dt_forest           !< Invoked by forest%compute_global_dt during the min reduction.
      procedure, pass(self) :: advance_one_step_forest           !< Invoked by forest%evolve_one_step per realm per timestep.
      procedure, pass(self) :: stages_per_step_forest            !< Number of integrator stages this realm exposes per step.
      procedure, pass(self) :: open_step_forest                  !< Per-step prologue (multi-realm path).
      procedure, pass(self) :: begin_stage_forest                !< Begin one integrator stage on this realm (multi-realm path).
      procedure, pass(self) :: end_stage_forest                  !< End the stage: residuals + assignment (multi-realm path).
      procedure, pass(self) :: close_step_forest                 !< Per-step epilogue (multi-realm path).
      procedure, pass(self) :: post_step_forest                  !< Invoked by forest%post_step per realm per timestep.
      procedure, pass(self) :: is_done_forest                    !< Invoked by forest%is_done during the termination reduction.
      procedure, pass(self) :: finalize_forest                   !< Invoked by forest%finalize per realm at shutdown.
      procedure, pass(self) :: finalize_mpi_forest               !< Process-global MPI finalize (mpih).
      procedure, pass(self) :: initialize_process_context        !< Process-global MPI init and device binding, once.
      ! inter-realm seam ghost-fill contract (agnostic-dummy redesign)
      procedure, pass(self) :: fill_seam_from_peer_forest !< OpenACC device-direct copy of peer's GPU interior into self's GPU
      procedure, pass(self) :: seam_ghosts_to_state_fnl   !< Copy the end_of_step seam ghosts into the stage state (#132).
         !< ghosts.
      procedure, pass(self) :: pack_seam_cells_forest     !< Pack own cells of the cross-rank seam send rows.
      procedure, pass(self) :: unpack_seam_cells_forest   !< Unpack the cross-rank seam receive rows into own ghosts.
      procedure, pass(self) :: after_topology_build_forest   !< Refresh device-resident seam maps from freshly-built host maps.
      procedure, pass(self) :: apply_reflux_to_stage_forest  !< Apply Berger-Colella reflux to self's RK stage buffer (FNL no-op).
      ! numerical methods, miscellanea
      procedure, pass(self) :: compute_dt             !< Compute time step.
      procedure, pass(self) :: compute_plasma_frequencies !< Plasma frequencies limiting the next PIC step.
      procedure, pass(self) :: locate_particles_end_of_step !< Particle-cell map of the final positions (#129 R7).
      procedure, pass(self) :: compute_energy       	!< Compute energy.
      procedure, pass(self) :: compute_energy_error 	!< Compute energy error.
      procedure, pass(self) :: compute_grms           !< Compute Grms of the rotating magnetic-field amplitude.
      procedure, pass(self) :: compute_magnetic_field_at_center_domain !< Compute B at the domain center.
      procedure, pass(self) :: sample_probes !< Override: sample the probes on the device.
      procedure, pass(self) :: sync_probes   !< Override: copy the probe stencils to the device.
		procedure, pass(self) :: compute_max_divergence !< Compute divergence of D, B and J fields for diagnostics.
      procedure, pass(self) :: compute_max_divergence_outside_absorbing_layers !< Host twin of the CPU t0 diagnostic.
      procedure, pass(self) :: simulate             	!< Perform the simulation.
endtype prism_fnl_object

interface
   subroutine compute_curl_interface_dev(self, ivar, q_gpu, curl_gpu)
   !< Compute curl of vector fields, div(q(ivar:ivar+2).
   import :: prism_fnl_object, I4P, R8P
   class(prism_fnl_object), intent(in)    :: self                                                !< The equation.
   integer(I4P),            intent(in)    :: ivar                                                !< Start index of variable of q.
   real(R8P),               intent(in)    :: q_gpu(   1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Field variables.
   real(R8P),               intent(inout) :: curl_gpu(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Curl.
   endsubroutine compute_curl_interface_dev

   subroutine compute_derivative1_interface_dev(self, dir, ivar, q_gpu, dq_ds_gpu)
   !< Compute derivative1 of scalar fields, dq(ivar)/ds.
   import :: prism_fnl_object, I4P, R8P
   class(prism_fnl_object), intent(in)    :: self                                              !< The equation.
   integer(I4P),            intent(in)    :: dir                                               !< Direction, 1=X, 2=Y, 3=Z.
   integer(I4P),            intent(in)    :: ivar                                              !< Start index of variable of q.
   real(R8P),               intent(in)    :: q_gpu(1:, 1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Field variables.
   real(R8P),               intent(inout) :: dq_ds_gpu(1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Derivative1, dq/ds.
   endsubroutine compute_derivative1_interface_dev

   subroutine compute_derivative2_interface_dev(self, dir, ivar, q_gpu, d2q_ds2_gpu)
   !< Compute derivative2 of scalar fields, d2q(ivar)/ds2.
   import :: prism_fnl_object, I4P, R8P
   class(prism_fnl_object), intent(in)    :: self                                                !< The equation.
   integer(I4P),            intent(in)    :: dir                                                 !< Direction, 1=X, 2=Y, 3=Z.
   integer(I4P),            intent(in)    :: ivar                                                !< Start index of variable of q.
   real(R8P),               intent(in)    :: q_gpu(1:,   1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Field variables.
   real(R8P),               intent(inout) :: d2q_ds2_gpu(1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Derivative2, d2q/ds2.
   endsubroutine compute_derivative2_interface_dev

   subroutine compute_derivative4_interface_dev(self, dir, ivar, q_gpu, d4q_ds4_gpu)
   !< Compute derivative4 of scalar fields, d4q(ivar)/ds4.
   import :: prism_fnl_object, I4P, R8P
   class(prism_fnl_object), intent(in)    :: self                                                !< The equation.
   integer(I4P),            intent(in)    :: dir                                                 !< Direction, 1=X, 2=Y, 3=Z.
   integer(I4P),            intent(in)    :: ivar                                                !< Start index of variable of q.
   real(R8P),               intent(in)    :: q_gpu(1:,   1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Field variables.
   real(R8P),               intent(inout) :: d4q_ds4_gpu(1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Derivative4, d4q/ds4.
   endsubroutine compute_derivative4_interface_dev

   subroutine compute_divergence_interface_dev(self, ivar, ovar, q_gpu, divergence_gpu, maxdiv)
   !< Compute divergence of vector fields, div(q(ivar:ivar+2).
   import :: prism_fnl_object, I4P, R8P
   class(prism_fnl_object), intent(in)             :: self               !< The equation.
   integer(I4P),            intent(in)             :: ivar               !< Start index of field of q.
   integer(I4P),            intent(in)             :: ovar               !< Output index in divergence.
   real(R8P),               intent(in)             :: q_gpu(1:,         &
                                                            1-self%ngc:,&
                                                            1-self%ngc:,&
                                                            1-self%ngc:,&
                                                            1:)          !< Field variables.
   real(R8P),               intent(inout)          :: divergence_gpu(1:,         &
                                                                     1-self%ngc:,&
                                                                     1-self%ngc:,&
                                                                     1-self%ngc:,&
                                                                     1:) !< Divergence.
   real(R8P),               intent(out), optional  :: maxdiv             !< Maximum divergence for diagnostics.
   endsubroutine compute_divergence_interface_dev

   subroutine compute_gradient_interface_dev(self, ivar, q_gpu, gradient_gpu)
   !< Compute gradient of scalar variable q(ivar).
   import :: prism_fnl_object, I4P, R8P
   class(prism_fnl_object), intent(in)    :: self                                                    !< The equation.
   integer(I4P),            intent(in)    :: ivar                                                    !< Index of scalar var of q.
   real(R8P),               intent(in)    :: q_gpu(       1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Field variables.
   real(R8P),               intent(inout) :: gradient_gpu(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Gradient.
   endsubroutine compute_gradient_interface_dev

   subroutine compute_laplacian_interface_dev(self, ivar, q_gpu, laplacian_gpu)
   !< Compute laplacian of scalar variable q(ivar).
   import :: prism_fnl_object, I4P, R8P
   class(prism_fnl_object), intent(in)    :: self                                                  !< The equation.
   integer(I4P),            intent(in)    :: ivar                                                  !< Index of scalar variable of q.
   real(R8P),               intent(in)    :: q_gpu(     1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Field variables.
   real(R8P),               intent(inout) :: laplacian_gpu(1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Laplacian.
   endsubroutine compute_laplacian_interface_dev

   subroutine compute_residuals_interface_dev(self, q_gpu, dq_gpu, s, flux_register)
   !< Compute residuals of equation, space operator.
   !<
   !< Inter-realm seam ghost cells are filled by the forest's Phase 2 seam
   !< exchange BEFORE this routine fires, so the stencil reads valid halo
   !< data without any peer-realm access. The `realm(:)` optional that
   !< used to thread through this signature has been retired by the
   !< agnostic-dummy seam redesign.
   !<
   !< `flux_register` (issue #23 R3): the forest's flux register for FV seam
   !< reflux, threaded from end_stage_forest; consumed by the fv_centered
   !< implementation at the realm's final RK substage, ignored elsewhere.
   import :: prism_fnl_object, R8P, I4P, flux_register_object
   class(prism_fnl_object), intent(inout)             :: self       !< The equation.
   real(R8P),               intent(inout)             :: q_gpu(1:,         &
                                                               1-self%ngc:,&
                                                               1-self%ngc:,&
                                                               1-self%ngc:,&
                                                               1:)  !< Conservative variables.
   real(R8P),               intent(inout)             :: dq_gpu(1:,         &
                                                                1-self%ngc:,&
                                                                1-self%ngc:,&
                                                                1-self%ngc:,&
                                                                1:) !< Residuals.
   integer(I4P),            intent(in),    optional   :: s          !< Stage counter.
   class(flux_register_object), intent(inout), optional :: flux_register !< Forest's flux register for FV seam reflux.
   endsubroutine compute_residuals_interface_dev

   subroutine integrate_interface_dev(self)
   !< Integrate equation, time operator.
   import :: prism_fnl_object, R8P
   class(prism_fnl_object), intent(inout) :: self !< The equation.
   endsubroutine integrate_interface_dev
endinterface

contains
   subroutine destroy(self)
   !< Free device data owned by this PRISM FNL realm.
   class(prism_fnl_object), intent(inout) :: self !< The equation.

   call self%pml_fnl%destroy()
   call self%probes_fnl%destroy()
   call self%conserving_fnl%destroy()
   call self%plasma_freq_fnl%destroy()
   call self%pic_st%destroy
   call self%pic_fnl%destroy()
   call self%coil_fnl%destroy()
   call self%ib_fnl%destroy()
   call self%field_fnl%destroy()
   call free_prism_core_gpu(self)
   nullify(self%compute_curl_dev)
   nullify(self%compute_derivative1_dev)
   nullify(self%compute_derivative2_dev)
   nullify(self%compute_derivative4_dev)
   nullify(self%compute_divergence_dev)
   nullify(self%compute_gradient_dev)
   nullify(self%compute_laplacian_dev)
   nullify(self%compute_residuals_dev)
   nullify(self%integrate_dev)
   endsubroutine destroy

   subroutine free_prism_core_gpu(self)
   !< Free raw device buffers allocated directly by prism_fnl_object%allocate_gpu.
   implicit none
   class(prism_fnl_object), intent(inout) :: self !< The equation.

   if (associated(self%q_gpu)) then
      call dev_free(self%q_gpu, mydev)
      nullify(self%q_gpu)
   endif
   if (associated(self%dq_gpu)) then
      call dev_free(self%dq_gpu, mydev)
      nullify(self%dq_gpu)
   endif
   if (associated(self%ext_gather_gpu)) then
      call dev_free(self%ext_gather_gpu, mydev)
      nullify(self%ext_gather_gpu)
   endif
   if (associated(self%flxyz_c_gpu)) then
      call dev_free(self%flxyz_c_gpu, mydev)
      nullify(self%flxyz_c_gpu)
   endif
   if (associated(self%flx_f_gpu)) then
      call dev_free(self%flx_f_gpu, mydev)
      nullify(self%flx_f_gpu)
   endif
   if (associated(self%fly_f_gpu)) then
      call dev_free(self%fly_f_gpu, mydev)
      nullify(self%fly_f_gpu)
   endif
   if (associated(self%flz_f_gpu)) then
      call dev_free(self%flz_f_gpu, mydev)
      nullify(self%flz_f_gpu)
   endif
   if (associated(self%j_vec_tv_gpu)) then
      call dev_free(self%j_vec_tv_gpu, mydev)
      nullify(self%j_vec_tv_gpu)
   endif
   if (associated(self%charge_conservation_acc_gpu)) then
      call dev_free(self%charge_conservation_acc_gpu, mydev)
      nullify(self%charge_conservation_acc_gpu)
   endif
   if (associated(self%charge_conservation_divj_gpu)) then
      call dev_free(self%charge_conservation_divj_gpu, mydev)
      nullify(self%charge_conservation_divj_gpu)
   endif
   if (allocated(self%buf_5D_R8P)) deallocate(self%buf_5D_R8P)
   if (allocated(self%buf_6D_R8P)) deallocate(self%buf_6D_R8P)
   self%db5 = 0_I4P
   self%hb5 = 0_I4P
   self%db6 = 0_I4P
   self%hb6 = 0_I4P
   endsubroutine free_prism_core_gpu

   ! auxiliary methods
   subroutine estimate_backend_memory_fnl(physics, file_parameters, rk_scheme, extra_fields, reserved_memory)
   !< Device memory of the PIC that the block fields of compute_fields_number do not count, estimated from the input before
   !< the grid exists (issue #112), so that the blocks budget leaves it free. Set as prism_common_object%estimate_backend_memory
   !< before the common initialize.
   !<
   !< `extra_fields`: the correction to the block fields of compute_fields_number on the device, which may be negative:
   !< -2 nv for `curl` and `divergence`, host arrays only in FNL (issue #112 C), +1 for `j_vec_tv_gpu` with an AMR_TV
   !< marker; plus, under PIC, the fields on the block slots, from the functions their objects allocate by (issue #130,
   !< 8-bis): `plasma_frequencies_block_fields` (`wp2_gpu`) and `conserving_layout%slot_fields` (`gq_gpu`, 6, coherent
   !< gather; `gather_gpu`, nv, with external fields; without the conserving current `ext_gather_gpu`, nv, with external
   !< fields). `reserved_memory`: the particle arrays, sized on the particle
   !< capacity of a rank, `[PIC].(particle_capacity_factor)` (`q_pic_gpu`, `pic_fields_gpu`, `neighbour_list_gpu`, the
   !< time scheme stages, the migration buffers, the conserving histories), and the virtual block of the conserving
   !< current, the whole domain at the finest uniform level. The bytes are those the objects allocate, from the functions
   !< they allocate by (issue #130): `pic_fnl_device_bytes`, the SELAH registers of the particles' companion and
   !< `conserving_layout%device_bytes`. PML storage and the runtime context are left to the `[amr].(memory_fraction)`
   !< headroom.
   type(prism_physics_object), intent(in) :: physics         !< Physics (initialized).
   type(file_ini),          intent(inout) :: file_parameters !< Simulation parameters ini file handler.
   character(*),            intent(in)    :: rk_scheme       !< Runge-Kutta scheme (parsed by `ts`).
   integer(I4P),            intent(out)   :: extra_fields    !< Correction to the block-sized fields per block.
   real(R8P),               intent(out)   :: reserved_memory !< Memory of the allocations not block-sized (GB).
   type(grid_object)                      :: grid            !< Grid read from the input (domain and block cells only).
   type(prism_pic_object)                 :: pic             !< PIC read from the input.
   type(prism_external_fields_object)     :: external_fields !< External fields read from the input.
   type(amr_object)                       :: amr             !< AMR markers read from the input.
   type(prism_coil_object)                :: coil            !< Coils counted from the input.
   type(prism_bc_object)                  :: bc              !< Field BCs read from the input (particle closure).
   type(conserving_layout)                :: layout          !< Conserving current arrays.
   integer(I4P)                           :: nrk             !< Runge-Kutta stages.
   integer(I4P)                           :: ratio           !< AMR ratio.
   integer(I4P)                           :: levels          !< Initial uniform refinement levels.
   integer(I4P)                           :: n(3)            !< Virtual block cells (whole domain, finest level).
   integer(I4P)                           :: ngc             !< Ghost cells.
   logical                                :: conserving      !< Conserving current.
   integer(I8P)                           :: particles_bytes !< Device bytes of the particle arrays.
   integer(I8P)                           :: companion_bytes !< Device bytes of the particles' SELAH registers.
   integer(I8P)                           :: virtual_bytes   !< Device bytes of the conserving current.

   reserved_memory = 0._R8P
   ! compute_fields_number counts curl and divergence (nv each) for both backends: FNL keeps them on the host only, and
   ! allocates one field of cell total variation for the coil AMR marker (issue #112 C)
   call amr%load_from_file(file_parameters=file_parameters)
   extra_fields = -2_I4P*physics%nv
   if (has_tv_marker(amr)) extra_fields = extra_fields + 1_I4P
   ! the device holds the J_vec of the coils in Maxwell only: not the 3 fields of each split DC coil
   call coil%load_coils_number(file_parameters=file_parameters)
   extra_fields = extra_fields - 3_I4P*coil%external_coils_number
   if (.not.is_pic_model(physics%physical_model)) then
      call mpih%print_message('prism_fnl_object estimate_backend_memory: '//trim(str(extra_fields))// &
                                  ' block fields with respect to compute_fields_number')
      return
   endif
   if (is_adim_model(physics%physical_model)) then
      call grid%initialize(file_parameters=file_parameters, L0=physics%L0)
   else
      call grid%initialize(file_parameters=file_parameters)
   endif
   ! plasma_freq_fnl%wp2_gpu: two interior fields on the block slots
   extra_fields = extra_fields + plasma_frequencies_block_fields(ni=grid%ni, nj=grid%nj, nk=grid%nk, ngc=grid%ngc)
   call pic%load_from_file(file_parameters=file_parameters)
   call pic%set_particle_number(emin=grid%domain_emin, emax=grid%domain_emax, physics=physics)
   nrk = max(1_I4P, stepper_butcher_stages(scheme=rk_scheme)) ! the field stages (the conserving current's history)
   conserving = trim(pic%current_weighting_model) == CONSERVING_CURRENT_WEIGHTING_MODEL

   ! the particle arrays of pic_fnl, at the capacity of a rank
   ! (#112 A5: with the conserving current the migration packs into its stage target, no buffer of its own)
   particles_bytes = pic_fnl_device_bytes(capacity=pic%particle_capacity, ranks=mpih%procs_number, &
                                          migration_scratch=trim(pic%current_weighting_model) ==  &
                                                            CONSERVING_CURRENT_WEIGHTING_MODEL)
   ! the particles' SELAH companion: its registers, as many as SELAH allocates for the scheme (#134 D5)
   companion_bytes = 0_I8P
   if (pic%scheme_time == NUM_SCHEME_TIME_PIC_RUNGE_KUTTA) &
      companion_bytes = 8_I8P*int(pic%particle_capacity, I8P)*int(PIC_VARIABLES_NUMBER, I8P)* &
                        int(max(1_I4P, stepper_stored_fields(scheme=rk_scheme)), I8P)
   virtual_bytes = 0_I8P

   if (conserving) then
      ! virtual block: the whole domain at the finest uniform level, on every rank
      call ini_get(file_parameters, 'amr', 'ratio', ratio, default=8_I4P)
      call ini_get(file_parameters, 'amr', 'iu_ref_levels', levels, default=0_I4P)
      levels = max(0_I4P, levels)
      n = [grid%ni, grid%nj, grid%nk]
      n(1) = n(1)*2**levels
      call ini_check()
      if (ratio >= 4_I4P) n(2) = n(2)*2**levels
      if (ratio >= 8_I4P) n(3) = n(3)*2**levels
      ngc = grid%ngc
      ! the particle closure from the field BCs, by the rule of pic%bc
      call bc%load_from_file(file_parameters=file_parameters)
      call external_fields%load_from_file(file_parameters=file_parameters)
      layout = conserving_layout_from(pic=pic, periodic=pic_periodic_axes(bc%bc_type), n=n, ngc=ngc, nrk=nrk, &
                                      ranks=mpih%procs_number, nv=physics%nv,                         &
                                      external=external_fields%ef_type /= EF_TYPE_NONE)
      virtual_bytes = layout%device_bytes()
      extra_fields = extra_fields + layout%slot_fields() ! gq_gpu, gather_gpu on the block slots
      extra_fields = extra_fields + layout%block_current_fields() ! per-block stage currents (#112 M3 F3)
   else
      ! the gather with external fields works on a copy of the field (gather_with_external_fields, ext_gather_gpu)
      call external_fields%load_from_file(file_parameters=file_parameters)
      if (external_fields%ef_type /= EF_TYPE_NONE) extra_fields = extra_fields + physics%nv
   endif
   reserved_memory = real(particles_bytes + companion_bytes + virtual_bytes, R8P)/1e9_R8P
   call mpih%print_message('prism_fnl_object estimate_backend_memory: '//trim(str(pic%particle_capacity, .true.))// &
                               ' particles (capacity): particles '//trim(str(real(particles_bytes, R8P)/1e9_R8P))// &
                               ' GB, companion '//trim(str(real(companion_bytes, R8P)/1e9_R8P))//' GB, conserving '// &
                               trim(str(real(virtual_bytes, R8P)/1e9_R8P))//' GB, total '//trim(str(reserved_memory))// &
                               ' GB reserved, '//trim(str(extra_fields))//' block fields with respect to '// &
                               'compute_fields_number')
   endsubroutine estimate_backend_memory_fnl

   pure function has_tv_marker(amr) result(has)
   !< True if an AMR marker is the coil total variation (AMR_TV, mark_by_j_vec_total_variation), the only user of
   !< `j_vec_tv_gpu`.
   type(amr_object), intent(in) :: amr !< AMR markers.
   logical                      :: has !< An AMR_TV marker is configured.

   has = .false.
   if (amr%markers_number <= 0_I4P .or. .not.allocated(amr%markers)) return
   has = any(amr%markers(1:amr%markers_number)%mode == AMR_TV)
   endfunction has_tv_marker

   subroutine allocate_gpu(self)
   !< Allocate GPU data.
   implicit none
   class(prism_fnl_object), intent(inout) :: self !< The equation.
   integer(I4P)                           :: ierr !< Error status.
   integer(I4P)                           :: nc   !< Number of coils.
   integer(I4P)                           :: nv_coil !< Number of coil vector components.

   call mpih%print_message('prism_fnl_object%allocate_gpu start')
   call free_prism_core_gpu(self)
   associate(nv=>self%nv, nb=>self%nb, ngc=>self%ngc, ni=>self%ni, nj=>self%nj, nk=>self%nk)
   call dev_alloc(fptr_dev=self%q_gpu, &
                  ubounds=[nb,ni+ngc,nj+ngc,nk+ngc,nv], lbounds=[1,1-ngc,1-ngc,1-ngc,1], init_value=0._R8P, ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate q_gpu in prism_fnl_object%allocate_gpu')
   call dev_alloc(fptr_dev=self%dq_gpu, &
                  ubounds=[nb,ni+ngc,nj+ngc,nk+ngc,nv], lbounds=[1,1-ngc,1-ngc,1-ngc,1], init_value=0._R8P, ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate dq_gpu in prism_fnl_object%allocate_gpu')
   ! the FV fluxes only with the FV scheme, the only one that uses them (WENO is not ported): with centered FD they were
   ! 12 nv of the 21 nv block fields, never touched (issue #112); compute_fields_number counts the same
   if (self%numerics%scheme_space == NUM_SCHEME_SPACE_FV_CENTERED) then
      call dev_alloc(fptr_dev=self%flxyz_c_gpu, &
                     ubounds=[nb,3,3,ni+ngc,nj+ngc,nk+ngc,nv], lbounds=[1,1,1,1-ngc,1-ngc,1-ngc,1], init_value=0._R8P, &
                     ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate flxyz_c_gpu in prism_fnl_object%allocate_gpu')
      call dev_alloc(fptr_dev=self%flx_f_gpu, &
                     ubounds=[nb,ni,nj,nk,nv], lbounds=[1,0,1,1,1], init_value=0._R8P, ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate flx_f_gpu in prism_fnl_object%allocate_gpu')
      call dev_alloc(fptr_dev=self%fly_f_gpu, &
                     ubounds=[nb,ni,nj,nk,nv], lbounds=[1,1,0,1,1], init_value=0._R8P, ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate fly_f_gpu in prism_fnl_object%allocate_gpu')
      call dev_alloc(fptr_dev=self%flz_f_gpu, &
                     ubounds=[nb,ni,nj,nk,nv], lbounds=[1,1,1,0,1], init_value=0._R8P, ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate flz_f_gpu in prism_fnl_object%allocate_gpu')
   endif
   ! the cell total variation of the coil AMR marker, one field, only when that marker is configured; counted in the blocks
   ! budget by estimate_backend_memory_fnl
   if (has_tv_marker(self%amr)) then
      call dev_alloc(fptr_dev=self%j_vec_tv_gpu, &
                     ubounds=[nb,ni+ngc,nj+ngc,nk+ngc], lbounds=[1,1-ngc,1-ngc,1-ngc], init_value=0._R8P, ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate j_vec_tv_gpu in prism_fnl_object%allocate_gpu')
   endif
   if (is_pic_model(self%physics%physical_model) .and. self%pic%charge_conservation_save > 0_I4P) then
      call dev_alloc(fptr_dev=self%charge_conservation_acc_gpu, &
                     ubounds=[nb,ni+ngc,nj+ngc,nk+ngc], lbounds=[1,1-ngc,1-ngc,1-ngc], init_value=0._R8P, ierr=ierr)
      if (ierr /= 0_I4P) &
         call mpih%error_stop(msg=': failed to allocate charge_conservation_acc_gpu in allocate_gpu')
      call dev_alloc(fptr_dev=self%charge_conservation_divj_gpu, &
                     ubounds=[nb,ni+ngc,nj+ngc,nk+ngc], lbounds=[1,1-ngc,1-ngc,1-ngc], init_value=0._R8P, ierr=ierr)
      if (ierr /= 0_I4P) &
         call mpih%error_stop(msg=': failed to allocate charge_conservation_divj_gpu in allocate_gpu')
   endif
   ! buffer for transposed copy
   call allocate_variable(var=self%buf_5D_R8P,       &
                          ulb=reshape([1,nb,         &
                                       1-ngc,ni+ngc, &
                                       1-ngc,nj+ngc, &
                                       1-ngc,nk+ngc, &
                                       1,nv],[2,5]), &
                          msg=mpih%myrankstr//'prism_fnl_object%allocate_common(buf_5D_R8P_hh) ', verbose=.true.)
   self%db5(1,:) = [1 ,1-ngc ,1-ngc ,1-ngc ,1 ] ! lower device bounds, rank 5D
   self%db5(2,:) = [nb,ni+ngc,nj+ngc,nk+ngc,nv] ! upper device bounds, rank 5D
   self%hb5(1,:) = [1 ,1-ngc ,1-ngc ,1-ngc ,1 ] ! lower host   bounds, rank 5D
   self%hb5(2,:) = [nv,ni+ngc,nj+ngc,nk+ngc,nb] ! upper host   bounds, rank 5D
   nc = self%coil%maxwell_coils_number ! the device holds the coils in Maxwell only (not the split DC ones)
   if (nc > 0_I4P) then
      nv_coil = int(size(self%coil%j_vec, dim=1), I4P)
      call allocate_variable(var=self%buf_6D_R8P,       &
                             ulb=reshape([1,nb,         &
                                          1-ngc,ni+ngc, &
                                          1-ngc,nj+ngc, &
                                          1-ngc,nk+ngc, &
                                          1,nv_coil,    &
                                          1,nc],[2,6]), &
                             msg=mpih%myrankstr//'prism_fnl_object%allocate_common(buf_6D_R8P_hh) ', verbose=.true.)
      self%db6(1,:) = [1 ,1-ngc ,1-ngc ,1-ngc ,1      ,1 ] ! lower device bounds, rank 6D
      self%db6(2,:) = [nb,ni+ngc,nj+ngc,nk+ngc,nv_coil,nc] ! upper device bounds, rank 6D
      self%hb6(1,:) = [1      ,1-ngc ,1-ngc ,1-ngc ,1 ,1 ] ! lower host   bounds, rank 6D
      self%hb6(2,:) = [nv_coil,ni+ngc,nj+ngc,nk+ngc,nb,nc] ! upper host   bounds, rank 6D
   endif
   endassociate
   call mpih%print_message('prism_fnl_object%allocate_gpu finish')
   endsubroutine allocate_gpu

   subroutine copy_cpu_gpu(self, verbose)
   !< Copy data from CPU to GPU.
   class(prism_fnl_object), intent(inout)        :: self    !< The equation.
   logical,                 intent(in), optional :: verbose !< Trigger verbose output.

   call dev_memcpy_to_device(bb=self%db5,ij=[1,5],tb=self%hb5,dst=self%q_gpu         ,src=self%q         ,buf=self%buf_5D_R8P)
   ! call dev_assign_to_device(src=self%q         ,dst=self%q_gpu            ,ij=[1,5])
   if (is_pic_model(self%physics%physical_model)) &
      call self%pic_fnl%copy_cpu_gpu(pic=self%pic, q_pic=self%q_pic, pic_fields=self%pic_fields, &
                                     verbose=verbose)
   if (allocated(self%buf_6D_R8P)) then
      call self%coil_fnl%copy_cpu_gpu(coil=self%coil, grid=self%adam%grid, blocks_number=self%blocks_number, &
                                      buf6D=self%buf_6D_R8P, db6=self%db6, hb6=self%hb6)
   else
      call self%coil_fnl%copy_cpu_gpu(coil=self%coil, grid=self%adam%grid, blocks_number=self%blocks_number)
   endif
   ! the host plasma slots (the t0 deposit) are on the device now: on FNL the device owns them from here on
   call self%coil%invalidate_support
   call self%field_fnl%copy_cpu_gpu(field=self%adam%field, maps=self%adam%maps, verbose=verbose)
   endsubroutine copy_cpu_gpu

   subroutine copy_gpu_cpu(self, compute_copy_q_aux, copy_phi, verbose)
   !< Copy data from GPU to CPU.
   class(prism_fnl_object), intent(inout)        :: self               !< The equation.
   logical,                 intent(in), optional :: compute_copy_q_aux !< Flag to compute auxiliary variables.
   logical,                 intent(in), optional :: copy_phi           !< Copy also phi.
   logical,                 intent(in), optional :: verbose            !< Trigger verbose output.

   call dev_memcpy_from_device(bb=self%db5,ij=[1,5],tb=self%hb5,dst=self%q         ,src=self%q_gpu         ,buf=self%buf_5D_R8P)
   call dev_memcpy_from_device(bb=self%db5,ij=[1,5],tb=self%hb5,dst=self%dq        ,src=self%dq_gpu        ,buf=self%buf_5D_R8P)
   ! curl and divergence have no device copy (issue #112 C). The former device arrays were never written (but for the
   ! coil marker's total variation, row 4), so their copy left zeros here, and compute_auxiliary_fields then recomputes
   ! curl(1:9) and divergence(1:3) from q when they are saved. Zeroing the blocks held keeps the saved files as they were
   ! (the host divergence is also a work buffer of the t0 elliptic solves, whose leftovers must not reach the output).
   self%curl(:,:,:,:,1:self%blocks_number) = 0._R8P
   self%divergence(:,:,:,:,1:self%blocks_number) = 0._R8P
   if (associated(self%j_vec_tv_gpu)) call copy_j_vec_tv
   ! call dev_assign_from_device(src=self%q_gpu         ,dst=self%q         ,ij=[1,5])
   if (is_pic_model(self%physics%physical_model)) &
      call self%pic_fnl%copy_gpu_cpu(pic=self%pic, q_pic=self%q_pic, pic_fields=self%pic_fields, &
                                     verbose=verbose)
   if (allocated(self%buf_6D_R8P)) then
      call self%coil_fnl%copy_gpu_cpu(coil=self%coil, grid=self%adam%grid, buf6D=self%buf_6D_R8P, db6=self%db6, hb6=self%hb6)
   else
      call self%coil_fnl%copy_gpu_cpu(coil=self%coil, grid=self%adam%grid)
   endif
   contains
      subroutine copy_j_vec_tv
      !< The coil marker's cell total variation into the host divergence row 4 (`totvar`), as the former copy did.
      real(R8P), allocatable :: tv(:,:,:,:) !< Host copy, device layout [nb,i,j,k].
      integer(I4P)           :: b           !< Counter.

      allocate(tv(lbound(self%j_vec_tv_gpu,1):ubound(self%j_vec_tv_gpu,1), &
                  lbound(self%j_vec_tv_gpu,2):ubound(self%j_vec_tv_gpu,2), &
                  lbound(self%j_vec_tv_gpu,3):ubound(self%j_vec_tv_gpu,3), &
                  lbound(self%j_vec_tv_gpu,4):ubound(self%j_vec_tv_gpu,4)))
      call dev_memcpy_from_device(dst=tv, src=self%j_vec_tv_gpu)
      do b=1, self%blocks_number
         self%divergence(4,:,:,:,b) = tv(b,:,:,:)
      enddo
      endsubroutine copy_j_vec_tv
   endsubroutine copy_gpu_cpu

   subroutine initialize_prism(self, filename, realms_number)
   !< Initialize PRISM equation.
   class(prism_fnl_object), intent(inout), target :: self                !< The equation.
   character(*),            intent(in)            :: filename            !< Input file name.
   integer(I4P),            intent(in), optional  :: realms_number
                                                                         !< Forest realm count; divides the per-device budget
                                                                         !< (default 1).
   real(R8P)                                      :: memory_avail_       !< Per-realm device budget (GB) after the forest split.
   integer(I4P)                                   :: realms_number_      !< Local realm count (>=1).

   realms_number_ = 1_I4P ; if (present(realms_number)) realms_number_ = max(realms_number, 1_I4P)
   call mpih%print_message('prism_fnl_object%initialize start')
   ! TOTAL device memory, not free: the capacity budget must be a machine
   ! property, else nb varies with whatever was resident at init and the grid
   ! size becomes irreproducible. dev_memory_avail (free) is still the right
   ! value for the j_vec_gpu OOM diagnostic in prism_fnl_coil_object.
   ! Split among the realms and among the ranks bound to the same device (#96).
   ! Bytes -> GB via 1e9 to match compute_blocks_number's memory_avail*1e9.
   memory_avail_ = real(dev_memory_total, R8P)/1e9_R8P / real(realms_number_ * mpih%device%sharers, R8P)
   self%estimate_backend_memory => estimate_backend_memory_fnl
   ! the time integrator is SELAH's (stepper_object, #132 phase 4), on the (b, i, j, k, v) device fields
   self%selah_layout = LAYOUT_V_LAST
   ! the partitions of the Yoshida splitting (B, D), so that the stepper initializes and the backend's own refusal of
   ! Yoshida (not ported to FNL) is the one that stops the run
   self%selah_partitions = reshape([VAR_BX, VAR_BZ, VAR_DX, VAR_DZ], [2, 2])
   call self%prism_common_object%initialize(filename=filename, memory_avail=memory_avail_, verbose=.true.)
   if (is_pic_model(self%physics%physical_model)) then
      ! CPU-parity validation (prism_cpu_object%initialize)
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
      ! P^T of the coherent matched gathers runs on the virtual block of the conserving current
      if (self%pic%matched_gather() .and. trim(self%pic%current_weighting_model) /= CONSERVING_CURRENT_WEIGHTING_MODEL) &
         call mpih%error_stop(msg=': the coherent gather '//trim(self%pic%field_weighting_model)//' requires '// &
                                  'current_weighting_model = conserving on the FNL backend')
   endif
   call check_pml_configuration()
   ! set pointer (abstract) TBP, before any device allocation: a scheme refused here must not first fail to allocate
   ! (an FNL Yoshida run under-budgets its stages and died in allocate_gpu, issue #55)
   if (self%physics%physical_model == EM_PHYSICAL_MODEL .or. self%physics%physical_model == ADIM_EM_PHYSICAL_MODEL) then
      select case(self%numerics%scheme_time)
      ! the time integrators are SELAH's (szaghi/adam#134); those ADAM never made functional moved to SELAH (szaghi/SELAH#3)
      case(NUM_SCHEME_TIME_BLANES_MOAN)
         call mpih%error_stop(msg=': Blanes-Moan time integration is not available in ADAM (moved to SELAH, '// &
                                      'szaghi/SELAH#3)')
      case(NUM_SCHEME_TIME_CFM)
         call mpih%error_stop(msg=': Commutator-Free Magnus time integration is not available in ADAM (moved to '// &
                                      'SELAH, szaghi/SELAH#3)')
      case(NUM_SCHEME_TIME_LEAPFROG)
         call mpih%error_stop(msg=': leapfrog time integration is not available in ADAM (moved to SELAH, '// &
                                      'szaghi/SELAH#3)')
      case(NUM_SCHEME_TIME_RUNGE_KUTTA)
         ! the stepper's form picks the integrator (#134 D4)
         if (self%ts%is_two_register()) then
            self%integrate_dev => integrate_rk_ls_dev
         elseif (self%ts%is_butcher()) then
            self%integrate_dev => integrate_rk_ssp_dev
         elseif (self%ts%is_splitting()) then
            ! SELAH's Yoshida splitting runs on the CPU backend only (issue #55)
            call mpih%error_stop(msg=': Yoshida Runge-Kutta time integration not ported to FNL backend')
         endif
      endselect
   elseif (is_pic_model(self%physics%physical_model)) then
      select case(self%numerics%scheme_time)
      case(NUM_SCHEME_TIME_LEAPFROG)
         call mpih%error_stop(msg=': PIC leapfrog time integration is not available in ADAM (moved to SELAH, '// &
                                      'szaghi/SELAH#4)')
      case(NUM_SCHEME_TIME_RUNGE_KUTTA)
         select case(self%pic%scheme_time)
         case(NUM_SCHEME_TIME_PIC_LEAPFROG)
            call mpih%error_stop(msg=': PIC leapfrog time integration is not available in ADAM (moved to SELAH, '// &
                                         'szaghi/SELAH#4)')
         case(NUM_SCHEME_TIME_PIC_RUNGE_KUTTA)
            ! the particles are a SELAH companion of the field stepper (#134 D5): the Butcher form
            if (self%ts%is_butcher()) then
               if (trim(self%pic%current_weighting_model) == CONSERVING_CURRENT_WEIGHTING_MODEL) then
                  self%integrate_dev => integrate_rk_ssp_pic_charge_conserving
               else
                  self%integrate_dev => integrate_rk_ssp_pic
               endif
            else
               call mpih%error_stop(msg=': PIC needs a Runge-Kutta scheme of the Butcher form (runge-kutta-ssp-*)')
            endif
         case default
            call mpih%error_stop(msg=': PIC time integration combination not ported to FNL backend')
         endselect
      case default
         call mpih%error_stop(msg=': PIC time integration combination not ported to FNL backend')
      endselect
   endif

#ifdef _CUFFT
   ! ELISHA's spectral solver on cuFFT for the t0 elliptic solves (issues #84 E3b, #136); without cuFFT (the AMD build)
   ! the adapter sets up the host solver (FFTW)
   call self%elliptic%use_device_backend(spectral_only=.true.)
#endif
   call self%field_fnl%initialize(grid=self%adam%grid, field=self%adam%field, maps=self%adam%maps, verbose=.true.)
   call self%ib_fnl%initialize(grid=self%adam%grid, field=self%adam%field, ib=self%ib)
   call self%initialize_pml_fnl
   call self%allocate_gpu
   if (allocated(self%buf_6D_R8P)) then
      call self%coil_fnl%initialize(coil=self%coil, field=self%adam%field, grid=self%adam%grid, &
                                    buf6D=self%buf_6D_R8P, db6=self%db6, hb6=self%hb6)
   else
      call self%coil_fnl%initialize(coil=self%coil, field=self%adam%field, grid=self%adam%grid)
   endif
   if (is_pic_model(self%physics%physical_model)) then
      ! (#112 A5: with the conserving current the migration packs into conserving_fnl%q_next_gpu, free between steps)
      call self%pic_fnl%initialize(pic=self%pic, q_pic=self%q_pic, pic_fields=self%pic_fields,                      &
                                   migration_scratch=trim(self%pic%current_weighting_model) == &
                                                     CONSERVING_CURRENT_WEIGHTING_MODEL)
      ! the particles as a SELAH companion of the field stepper on the device array q_pic_gpu(capacity, 8) (#134 D5)
      call self%pic_st%destroy
      if (self%pic%scheme_time == NUM_SCHEME_TIME_PIC_RUNGE_KUTTA .and. self%ts%is_butcher()) then
         if (self%pic%particle_capacity < 1_I4P) &
            call mpih%error_stop(msg=': a PIC model with no particles (the particle problem gives none): use the EM model')
         call self%pic_st%initialize_companion(self%ts%st, lb=[1_I4P, 1_I4P],                         &
                                               ub=[self%pic%particle_capacity, PIC_VARIABLES_NUMBER], &
                                               components=.false.)
      endif
      if (trim(self%pic%current_weighting_model) == CONSERVING_CURRENT_WEIGHTING_MODEL) then
         call self%conserving_fnl%initialize(pic=self%pic, grid=self%adam%grid, field=self%adam%field, nb=self%nb, &
                                             nv=self%nv, nrk=self%ts%stages(), &
                                             fdv_order=self%fdv_order, hs=self%fdv_half_stencils(1), &
                                             external=self%external_fields%ef_type /= EF_TYPE_NONE)
         if (self%conserving_fnl%layout%external_gather) call self%conserving_fnl%allocate_gather
         call self%conserving_fnl%initialize_coherent_gather(pic=self%pic)
      endif
   endif

   self%fv_flux_variant    = FV_FLUX_VARIANT_MAXWELL
   self%fv_add_phi_damping = .false.
   self%fv_add_psi_damping = .false.
   self%fv_ivar_phi        = 0_I4P
   self%fv_ivar_psi        = 0_I4P
   select case(self%physics%physical_model)
   case(ADIM_EM_PHYSICAL_MODEL, ADIM_PIC_PHYSICAL_MODEL)
      select case(self%numerics%div_corr_var)
      case(DIV_CORR_VAR_HYPER)
         if (self%numerics%constrained_transport_D .and. .not.self%numerics%constrained_transport_B) then
            self%fv_flux_variant    = FV_FLUX_VARIANT_MAXWELL_ADIM_DIV_D
            self%fv_add_phi_damping = .true.
            self%fv_ivar_phi        = self%nv_c
         elseif (.not.self%numerics%constrained_transport_D .and. self%numerics%constrained_transport_B) then
            self%fv_flux_variant    = FV_FLUX_VARIANT_MAXWELL_ADIM_DIV_B
            self%fv_add_psi_damping = .true.
            self%fv_ivar_psi        = self%nv_c
         elseif (self%numerics%constrained_transport_D .and. self%numerics%constrained_transport_B) then
            self%fv_flux_variant    = FV_FLUX_VARIANT_MAXWELL_ADIM_DIV_D_B
            self%fv_add_phi_damping = .true.
            self%fv_add_psi_damping = .true.
            self%fv_ivar_phi        = self%nv_c - 1_I4P
            self%fv_ivar_psi        = self%nv_c
         else
            self%fv_flux_variant = FV_FLUX_VARIANT_MAXWELL_ADIM
         endif
      case default
         self%fv_flux_variant = FV_FLUX_VARIANT_MAXWELL_ADIM
      endselect
   case default
      select case(self%numerics%div_corr_var)
      case(DIV_CORR_VAR_HYPER)
         if (self%numerics%constrained_transport_D .and. .not.self%numerics%constrained_transport_B) then
            self%fv_flux_variant    = FV_FLUX_VARIANT_MAXWELL_DIV_D
            self%fv_add_phi_damping = .true.
            self%fv_ivar_phi        = self%nv_c
         elseif (.not.self%numerics%constrained_transport_D .and. self%numerics%constrained_transport_B) then
            self%fv_flux_variant    = FV_FLUX_VARIANT_MAXWELL_DIV_B
            self%fv_add_psi_damping = .true.
            self%fv_ivar_psi        = self%nv_c
         elseif (self%numerics%constrained_transport_D .and. self%numerics%constrained_transport_B) then
            self%fv_flux_variant    = FV_FLUX_VARIANT_MAXWELL_DIV_D_B
            self%fv_add_phi_damping = .true.
            self%fv_add_psi_damping = .true.
            self%fv_ivar_phi        = self%nv_c - 1_I4P
            self%fv_ivar_psi        = self%nv_c
         else
            self%fv_flux_variant = FV_FLUX_VARIANT_MAXWELL
         endif
      case default
         self%fv_flux_variant = FV_FLUX_VARIANT_MAXWELL
      endselect
   endselect

   self%fd_residual_variant = FD_RESIDUAL_VARIANT_PLAIN
   self%fd_ivar_phi         = 0_I4P
   self%fd_ivar_psi         = 0_I4P
   select case(self%physics%physical_model)
   case(ADIM_EM_PHYSICAL_MODEL, ADIM_PIC_PHYSICAL_MODEL)
      self%fd_inv_mu_scale  = 1._R8P
      self%fd_inv_eps_scale = 1._R8P
      self%fd_chi_wave      = self%physics%chi
      self%fd_alpha_damp    = self%physics%alpha
   case default
      self%fd_inv_mu_scale  = 1._R8P / MU0
      self%fd_inv_eps_scale = 1._R8P / EPS0
      self%fd_chi_wave      = self%physics%chi * C0
      self%fd_alpha_damp    = self%physics%alpha
   endselect
   if (self%fv_add_phi_damping .and. self%fv_add_psi_damping) then
      self%fd_residual_variant = FD_RESIDUAL_VARIANT_PHI_PSI
      self%fd_ivar_phi         = self%fv_ivar_phi
      self%fd_ivar_psi         = self%fv_ivar_psi
   elseif (self%fv_add_phi_damping) then
      self%fd_residual_variant = FD_RESIDUAL_VARIANT_PHI
      self%fd_ivar_phi         = self%fv_ivar_phi
   elseif (self%fv_add_psi_damping) then
      self%fd_residual_variant = FD_RESIDUAL_VARIANT_PSI
      self%fd_ivar_psi         = self%fv_ivar_psi
   endif

   select case(self%numerics%scheme_space)
   case(NUM_SCHEME_SPACE_WENO)
      self%compute_curl_dev        => compute_curl_fv_dev
      self%compute_derivative1_dev => compute_derivative1_fv_dev
      self%compute_derivative2_dev => compute_derivative2_fv_dev
      self%compute_divergence_dev  => compute_divergence_fv_dev
      self%compute_gradient_dev    => compute_gradient_fv_dev
      self%compute_laplacian_dev   => compute_laplacian_fv_dev
      ! self%compute_residuals_dev   => compute_residuals_weno_dev
      ! issue #23 R1: the WENO residual path is not ported to FNL — refuse cleanly at
      ! initialization instead of leaving a null procedure pointer (segfault at step 1).
      call mpih%error_stop(msg=': scheme_space "weno" residual path is not ported to FNL — '// &
                                   'run this case on the CPU backend')
   case(NUM_SCHEME_SPACE_FD_CENTERED)
      self%compute_curl_dev        => compute_curl_fd_dev
      self%compute_derivative1_dev => compute_derivative1_fd_dev
      self%compute_derivative2_dev => compute_derivative2_fd_dev
      self%compute_divergence_dev  => compute_divergence_fd_dev
      self%compute_gradient_dev    => compute_gradient_fd_dev
      self%compute_laplacian_dev   => compute_laplacian_fd_dev
      self%compute_residuals_dev   => compute_residuals_fd_centered_dev
   case(NUM_SCHEME_SPACE_FV_CENTERED)
      self%compute_curl_dev        => compute_curl_fv_dev
      self%compute_derivative1_dev => compute_derivative1_fv_dev
      self%compute_derivative2_dev => compute_derivative2_fv_dev
      self%compute_divergence_dev  => compute_divergence_fv_dev
      self%compute_gradient_dev    => compute_gradient_fv_dev
      self%compute_laplacian_dev   => compute_laplacian_fv_dev
      self%compute_residuals_dev   => compute_residuals_fv_centered_dev
   endselect

   call external_fields_initialize_dev(external_fields=self%external_fields)

   call mpih%print_message('prism_fnl_object%initialize finish')
   contains
      subroutine check_pml_configuration()
      if (.not. self%pml%enabled) return
      if (self%numerics%scheme_space /= NUM_SCHEME_SPACE_FD_CENTERED) &
         call mpih%error_stop(msg=': FNL PML is currently available only with scheme_space = FD_centered')
      if (self%numerics%scheme_time /= NUM_SCHEME_TIME_RUNGE_KUTTA) &
         call mpih%error_stop(msg=': FNL PML is currently available only with scheme_time = Runge_Kutta')
      if (.not.self%ts%is_butcher()) & ! the PML fields advance in step with the field's stages
         call mpih%error_stop(msg=': FNL PML is currently available only with SSP RK schemes')
      if (trim(self%numerics%div_corr_var) == DIV_CORR_VAR_HYPER) &
         call mpih%error_stop(msg=': FNL PML is currently available only without divergence correction')
      if (self%numerics%constrained_transport_D .or. self%numerics%constrained_transport_B) &
         call mpih%error_stop(msg=': FNL PML is currently available only without constrained transport')
      endsubroutine check_pml_configuration
   endsubroutine initialize_prism

   subroutine initialize_pml_fnl(self)
   !< (Re)build the device PML twins (compact face storage) from the host PML and the faces' SELAH companions on the
   !< device arrays (#134 D5): at initialization and whenever the host PML is rebuilt on a new block set (issue #95,
   !< P5.1). Both initializers destroy their state first.
   class(prism_fnl_object), intent(inout) :: self    !< The equation.
   integer(I4P)                           :: shapes(5,6) !< Shapes of the device face arrays.
   logical                                :: active(6)   !< The face has a layer.

   call self%pml_fnl%initialize(pml=self%pml, grid=self%adam%grid, field=self%adam%field)
   call self%pml_st%destroy
   if (self%pml_fnl%enabled .and. trim(self%pml_fnl%pml_type) /= PML_TYPE_CLASSIC_DIRECT) then
      shapes = 1_I4P ; active = .false.
      call face(PML_FACE_X_M, self%pml_fnl%q_pml_x_m_gpu) ; call face(PML_FACE_X_P, self%pml_fnl%q_pml_x_p_gpu)
      call face(PML_FACE_Y_M, self%pml_fnl%q_pml_y_m_gpu) ; call face(PML_FACE_Y_P, self%pml_fnl%q_pml_y_p_gpu)
      call face(PML_FACE_Z_M, self%pml_fnl%q_pml_z_m_gpu) ; call face(PML_FACE_Z_P, self%pml_fnl%q_pml_z_p_gpu)
      call self%pml_st%initialize(ts=self%ts, shapes=shapes, active=active, exact_decay=self%pml%exact_decay)
   endif
   contains
      subroutine face(f, q)
      !< Shape and activity of face f.
      integer(I4P),       intent(in) :: f            !< Face.
      real(R8P), pointer, intent(in) :: q(:,:,:,:,:) !< Device face array.

      active(f) = associated(q)
      if (active(f)) shapes(:,f) = shape(q, kind=I4P)
      endsubroutine face
   endsubroutine initialize_pml_fnl

   subroutine amr_update(self)
   !< Do AMR update: the common host update (which rebuilds the per-block face data on a changed grid), then the device
   !< PML twins from the rebuilt host PML (issue #95, P5.1). The device fields and maps follow in initialize_forest.
   class(prism_fnl_object), intent(inout) :: self !< The equation.

   call self%prism_common_object%amr_update
   call self%initialize_pml_fnl
   endsubroutine amr_update

   subroutine rebalance(self)
   !< Balance the static grid's blocks by count (issue #123): the common host rebalance (which rebuilds the per-block face data),
   !< then the device PML twins from the rebuilt host PML, as amr_update does. The device fields and maps follow in
   !< initialize_forest.
   class(prism_fnl_object), intent(inout) :: self !< The equation.

   call self%prism_common_object%rebalance
   call self%initialize_pml_fnl
   endsubroutine rebalance

   ! IO methods
   subroutine load_restart_files(self, t, time)
   !< Save restart files.
   class(prism_fnl_object), intent(inout) :: self !< The equation.
   integer(I4P),            intent(out)   :: t    !< Time iteration.
   real(R8P),               intent(out)   :: time !< Time.

   call self%prism_common_object%load_restart_files(t=t, time=time)
   call self%initialize_pml_fnl ! the common load rebuilt the host PML on the restart blocks (issue #95, P5.1)
   if (is_pic_model(self%physics%physical_model)) call self%sync_particle_number
   call self%copy_cpu_gpu
   endsubroutine load_restart_files

   subroutine save_residuals(self)
   !< Save residuals history.
   class(prism_fnl_object), intent(inout) :: self !< The equation.
   integer(I4P)                           :: v    !< Counter.

   if (self%time%is_to_save(cadence=self%io%residuals_save)) then
      call compute_normL2_residuals_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, nv=self%nv, &
                                        blocks_number=self%blocks_number, dq_gpu=self%dq_gpu, norm=self%adam%field%residuals)
      ! one reduction for every variable (issue #112 A4)
      call MPI_ALLREDUCE(MPI_IN_PLACE, self%adam%field%residuals, self%nv, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
      do v=1, self%nv
         self%adam%field%residuals(v) = sqrt(self%adam%field%residuals(v))/sqrt(real(self%ni*self%nj*self%nk, R8P))
      enddo
      if (mpih%myrank==0) call self%io%save_residuals(it=self%time%it, time=self%time%time, &
                                                          blocks_number=self%blocks_number,     &
                                                          residuals=self%adam%field%residuals)
   endif
   endsubroutine save_residuals

   subroutine save_simulation_data(self)
   !< Save all simulation data.
   class(prism_fnl_object), intent(inout) :: self !< The equation.
   integer(I4P)                           :: iu, ios
   real(R8P), allocatable                 :: pic_fields_dev(:,:)
   real(R8P), allocatable                 :: pic_fields_host(:,:)
   real(R8P), allocatable                 :: q_view(:,:,:,:,:)
   integer(I4P), allocatable              :: neighbour_list_dev(:,:)
   integer(I4P), allocatable              :: neighbour_list_host(:,:)

   if ((self%time%is_to_save(cadence=self%io%it_save)).or.      &
       (self%time%is_to_save(cadence=self%io%restart_save)).or. &
       (self%slices%is_to_save(it=self%time%it,it_max=self%time%it_max,time=self%time%time,time_max=self%time%time_max))) then
      call self%update_ghost(q_gpu=self%q_gpu)
      call self%copy_gpu_cpu
      call self%compute_auxiliary_fields
      ! slices first (host data): they refresh the ghost cells of the auxiliary fields, which the XH5F output then carries
      call self%save_slices

      if (self%time%is_to_save(cadence=self%io%it_save)) call self%save_xh5f(with_ghost=.true.)
      ! not on the iteration just restarted from: its restart files are those just read (issue #129, R6); the PML state
      ! lives on the device, the restart files are written from the host (R3)
      if (self%time%is_on_cadence(self%io%restart_save) .and. self%time%it /= self%restarted_at) then
         call self%pml_fnl%copy_gpu_cpu(pml=self%pml)
         call self%save_restart_files
      endif
   endif
   ! the light particle snapshot: the particles alone from the device (not the fields)
   if (is_pic_model(self%physics%physical_model) .and. self%pic%snapshot_save > 0_I4P) then
      if (self%time%is_to_save(cadence=self%pic%snapshot_save)) then
         call self%pic_fnl%copy_gpu_cpu(pic=self%pic, q_pic=self%q_pic, pic_fields=self%pic_fields)
         call self%save_pic_snapshot
      endif
   endif
   if (self%pic%problem_type == SINGLE_PARTICLE_TYPE_PROBLEM .and. &
       (.not. self%single_particle_output_written .or. self%time%time /= self%single_particle_output_last_time)) then
      ! the step leaves the ghosts of q as the last stage refilled them: refresh them, the gather reads interface/wall ghosts
      call self%update_ghost(q_gpu=self%q_gpu)
      call self%pic_fnl%particle_cartesian_grid_index_dev(field_fnl=self%field_fnl, field=self%adam%field, &
                                                          grid=self%adam%grid, q_pic_gpu=self%pic_fnl%q_pic_gpu)
      call self%gather_with_external_fields(q_gpu=self%q_gpu, q_pic_gpu=self%pic_fnl%q_pic_gpu, dt=0._R8P, &
                                            time=self%time%time)
      call self%pic_fnl%copy_gpu_cpu(pic=self%pic, q_pic=self%q_pic, pic_fields=self%pic_fields)
      ! host twin of the coherent matched gathers: single block, single rank only
      if (self%time%it == 0_I4P .and. self%pic%particle_number > 0_I4P .and. &
          .not.(self%pic%matched_gather() .and. (self%adam%field%blocks_number > 1_I4P .or. mpih%procs_number > 1_I4P))) then
         allocate(pic_fields_dev, source=self%pic_fields)
         allocate(neighbour_list_dev, source=self%pic%neighbour_list)
         allocate(pic_fields_host, mold=self%pic_fields)
         allocate(neighbour_list_host, mold=self%pic%neighbour_list)

         call dev_memcpy_from_device(bb=self%db5, ij=[1,5], tb=self%hb5, dst=self%q, src=self%q_gpu, buf=self%buf_5D_R8P)
         pic_fields_host = 0._R8P
         call self%pic%particle_cartesian_grid_index(field=self%adam%field, grid=self%adam%grid, q_pic=self%q_pic)
         neighbour_list_host = self%pic%neighbour_list
         if (self%external_fields%ef_type /= EF_TYPE_NONE) then
            allocate(q_view, mold=self%q)
            q_view = self%q
            call self%external_fields%add_external_fields(field=self%adam%field, grid=self%adam%grid, &
                                                          time=self%time%time, dt=0._R8P, q=q_view)
            call self%pic%field_weighting(field=self%adam%field, grid=self%adam%grid, q=q_view, q_pic=self%q_pic, &
                                          pic_fields=pic_fields_host, nv=self%nv)
         else
            call self%pic%field_weighting(field=self%adam%field, grid=self%adam%grid, q=self%q, q_pic=self%q_pic, &
                                          pic_fields=pic_fields_host, nv=self%nv)
         endif

         open(newunit=iu, file='pic_gather_compare_t0.dat', status='replace', action='write', form='formatted', iostat=ios)
         if (ios /= 0_I4P) then
            write(*,'(a,i0)') 'save_simulation_data: errore open(pic_gather_compare_t0.dat), iostat=', ios
            error stop
         endif
         write(iu,'(a)') '# Temporary FNL/common PIC gather comparison at t=0'
         write(iu,'(a,1x,es24.16,1x,i0)') '# time_it', self%time%time, self%time%it
         write(iu,'(a,3(1x,es24.16))') '# particle_position', self%q_pic(1,1), self%q_pic(2,1), self%q_pic(3,1)
         write(iu,'(a,4(1x,i0))') '# neighbour_device', neighbour_list_dev(1,1), neighbour_list_dev(2,1), &
                                   neighbour_list_dev(3,1), neighbour_list_dev(4,1)
         write(iu,'(a,4(1x,i0))') '# neighbour_host', neighbour_list_host(1,1), neighbour_list_host(2,1), &
                                   neighbour_list_host(3,1), neighbour_list_host(4,1)
         write(iu,'(a,6(1x,es24.16))') '# pic_fields_device', pic_fields_dev(1:6,1)
         write(iu,'(a,6(1x,es24.16))') '# pic_fields_host', pic_fields_host(1:6,1)
         write(iu,'(a,3(1x,es24.16))') '# q_times_D_device', self%q_pic(7,1)*pic_fields_dev(1,1), &
                                        self%q_pic(7,1)*pic_fields_dev(2,1), self%q_pic(7,1)*pic_fields_dev(3,1)
         write(iu,'(a,3(1x,es24.16))') '# q_times_D_host', self%q_pic(7,1)*pic_fields_host(1,1), &
                                        self%q_pic(7,1)*pic_fields_host(2,1), self%q_pic(7,1)*pic_fields_host(3,1)
         write(iu,'(a,6(1x,es24.16))') '# device_minus_host', pic_fields_dev(1:6,1) - pic_fields_host(1:6,1)
         close(iu)

         self%pic_fields = pic_fields_dev
         self%pic%neighbour_list = neighbour_list_dev
      endif
      call write_single_particle_output(filename='single_particle_output.dat', time=self%time%time, q_pic=self%q_pic, &
                                        pic_fields=self%pic_fields, particle_number=self%pic%particle_number, &
                                         absorbed=self%pic%bc%absorbed_number)
      self%single_particle_output_last_time = self%time%time
      self%single_particle_output_written = .true.
   endif
   endsubroutine save_simulation_data

   ! IC/BC/sources
   subroutine apply_fwl_correction(self, q_gpu, r)
   !< Apply correction if a fWL is present: the returning combination times f**r (r = h/tau over a flow sub-step h; 1 for
   !< the t0 projection of the initial data).
   class(prism_fnl_object), intent(inout) :: self                                !< The equation.
   real(R8P),               intent(inout) :: q_gpu(1:,         &
                                                   1-self%ngc:,&
                                                   1-self%ngc:,&
                                                   1-self%ngc:,&
                                                   1:)                           !< Conservative variables.
   real(R8P),               intent(in)    :: r                                   !< Exponent (fWLayer%flow_exponent).
   integer(I4P)                           :: face, b                           !< Counter.

   associate(layer=>self%fWLayer%layer, C=>self%fWLayer%C, ni_fWL=>self%fWLayer%ni_fWL, &
            nj_fWL=>self%fWLayer%nj_fWL, nk_fWL=>self%fWLayer%nk_fWL, n=>self%fWLayer%n, &
            s2=>self%fWLayer%s2, alfa_D=>self%fWLayer%alfa_D, beta_D=>self%fWLayer%beta_D, &
            alfa_B=>self%fWLayer%alfa_B, beta_B=>self%fWLayer%beta_B, profile_extent=>self%fWLayer%profile_extent, &
            profile_cells=>self%fWLayer%profile_cells, dxyz_gpu=>self%field_fnl%dxyz_gpu, x_cell_gpu=>self%field_fnl%x_cell_gpu, &
            y_cell_gpu=>self%field_fnl%y_cell_gpu, z_cell_gpu=>self%field_fnl%z_cell_gpu)
   if (allocated(self%fWLayer%C)) then
      do face=1, 6
         if (.not. layer(face)) cycle
         do b=1, self%blocks_number
            if (C(b,face) <= 0_I4P) cycle
            call apply_fwl_correction_dev_kernel(block_idx=b, ngc=self%ngc, ni=self%ni, nj=self%nj, nk=self%nk, &
                                                 ni1=ni_fWL(1,b,face), ni2=ni_fWL(2,b,face), &
                                                 nj1=nj_fWL(1,b,face), nj2=nj_fWL(2,b,face), &
                                                 nk1=nk_fWL(1,b,face), nk2=nk_fWL(2,b,face), &
                                                 face=face,                                    &
                                                 n=n(face), s2=s2(face), alfa_D=alfa_D(face), beta_D=beta_D(face), &
                                                 alfa_B=alfa_B(face), beta_B=beta_B(face),    &
                                                 domain_emin_n=self%adam%grid%domain_emin(n(face)),                  &
                                                 domain_emax_n=self%adam%grid%domain_emax(n(face)),                  &
                                                 profile_extent=profile_extent(face), profile_cells=profile_cells(face), &
                                                 db_coupling=self%fWLayer%db_coupling, &
                                                 bd_coupling=self%fWLayer%bd_coupling, r=r, &
                                                 x_cell_gpu=x_cell_gpu, y_cell_gpu=y_cell_gpu, z_cell_gpu=z_cell_gpu, &
                                                 dxyz_gpu=dxyz_gpu, q_gpu=q_gpu)
         enddo
      enddo
   endif
   endassociate
   endsubroutine apply_fwl_correction

   subroutine apply_fwl_flows(self)
   !< The post-step flows composed with the field step by SELAH (lie, the field first: one flow of the whole dt): the
   !< fWLayer relaxation, the returning combination times f**(h/tau) over the flow sub-step h (#134 D9).
   class(prism_fnl_object), intent(inout) :: self !< The equation.
   real(R8P)                              :: h    !< Step of a flow.
   integer(I4P)                           :: m    !< Substep.

   if (.not. self%fWLayer%is_active()) return
   call self%fWLayer%check_tau(dt=self%time%dt)
   do m=1, self%flows%substeps()
      if (self%flows%substep_operator(m) /= OPERATOR_FLOW) cycle
      h = self%flows%substep_fraction(m) * self%time%dt
      call self%apply_fwl_correction(q_gpu=self%q_gpu, r=self%fWLayer%flow_exponent(h))
   enddo
   endsubroutine apply_fwl_flows

   subroutine compute_coils_current(self, q_gpu, gamm)
   !< Compute current coils sources.
   class(prism_fnl_object), intent(in)           :: self            !< The equation.
   real(R8P),               intent(inout)        :: q_gpu(1:,         &
                                                          1-self%ngc:,&
                                                          1-self%ngc:,&
                                                          1-self%ngc:,&
                                                          1:)       !< Conservative variables.
   real(R8P),               intent(in), optional :: gamm            !< RK coefficient.
   real(R8P)                                     :: time_s          !< Local time.
   real(R8P)                                     :: current_density !< Current density.
   real(R8P)                                     :: g               !< Starting polynomial transitory of coils.
   real(R8P)                                     :: s               !< Non dimensional time, clamp.
   integer(I4P)                                  :: coil_id         !< Uniq coild ID.
   integer(I4P)                                  :: i,j,k,b         !< Counter.
   real(R8P)                                     :: phi_rad         !< Phase in rads.
   real(R8P)                                     :: omega           !< Frequency.
   real(R8P)                                     :: theta           !< Phase.
   real(R8P)                                     :: f_abs           !< Absolute frequency.
   integer(I4P)                                  :: w_ac            !< Switch AC/DC, =1 AC, =0 DC (branchless).
   integer(I4P)                                  :: n               !< Coils number counter.
   real(R8P), parameter                          :: f_tol=1.e-30_R8P!< Tolerance on frequency for branchless switch AC/DC.

   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, ngc=>self%ngc, blocks_number=>self%blocks_number,    &
             time=>self%time%time, dt=>self%time%dt, td=>self%coil%td,                                                  &
             A=>self%coil%coil_amplitude, f=>self%coil%f, phase=>self%coil%phase,                                       &
             var_Jx=>self%physics%var_Jx, var_Jy=>self%physics%var_Jy, var_Jz=>self%physics%var_Jz)
   time_s = time ; if (present(gamm)) time_s = time + dt*gamm
   ! the split DC coils are outside Maxwell (a static field): only the coils in Maxwell are on the device
   if (self%coil%maxwell_coils_number >= 1_I4P) then
      ! Azzero termini sorgenti (NB: col PIC potresti voler accumulare in un buffer)
      call nullify_j_vec_vars_kernel(ni            = ni           ,&
                                     nj            = nj           ,&
                                     nk            = nk           ,&
                                     ngc           = ngc          ,&
                                     blocks_number = blocks_number,&
                                     coils_number  = self%coil%maxwell_coils_number,&
                                     var_jx        = var_jx       ,&
                                     var_jy        = var_jy       ,&
                                     var_jz        = var_jz       ,&
                                     j_vec_gpu     = self%coil_fnl%j_vec_gpu,&
                                     q_gpu         = q_gpu)
      ! the plasma current the last deposit into this state put on the support (none without overlap): a stage time
      ! means a stage state, else the committed q
      call self%coil_fnl%restore_plasma_dev(ngc=ngc, q_gpu=q_gpu, slot=merge(COIL_SLOT_STAGE, COIL_SLOT_COMMITTED, &
                                            present(gamm)), var_jx=var_Jx, var_jy=var_Jy, var_jz=var_Jz)

      ! Envelope C^2: clamp(s) in [0,1], g(0)=0, g(1)=1, g'(0)=g'(1)=0, g''(0)=g''(1)=0
      s = 1._R8P ; if (td > 0._R8P) s = time_s / td ; s = max(0._R8P, min(1._R8P, s))
      g = 10._R8P*s**3 - 15._R8P*s**4 + 6._R8P*s**5

      do n=1, self%coil%total_coils_number
         coil_id = n
         if (self%coil%maxwell_slot(coil_id) == 0_I4P) cycle ! a split DC coil

         phi_rad = phase(coil_id) * PI / 180._R8P
         omega   = 2._R8P * PI * f(coil_id)

         ! Se f ~ 0 -> DC (w_ac=0). Se f != 0 -> AC (w_ac=1). Branchless.
         f_abs = abs(f(coil_id))
         w_ac  = nint( (sign(1._R8P, f_abs - f_tol) + 1._R8P) * 0.5_R8P )

         ! Theta: DC -> theta = phi ; AC -> theta = omega*(t-td) + phi
         theta = w_ac * omega * (time_s - td) + phi_rad

         ! Unica formula: DC e AC
         current_density = A(coil_id) * g * cos(theta)

         call apply_j_vec_kernel(ni              = ni                     ,&
                                 nj              = nj                     ,&
                                 nk              = nk                     ,&
                                 ngc             = ngc                    ,&
                                 blocks_number   = blocks_number          ,&
                                 current_density = current_density        ,&
                                 n               = self%coil%maxwell_slot(coil_id),&
                                 var_jx          = var_jx                 ,&
                                 var_jy          = var_jy                 ,&
                                 var_jz          = var_jz                 ,&
                                 j_vec_gpu       = self%coil_fnl%j_vec_gpu,&
                                 q_gpu           = q_gpu)
      enddo
   endif
   endassociate
   contains
      subroutine nullify_j_vec_vars_kernel(ni,nj,nk,ngc,blocks_number,coils_number,var_jx,var_jy,var_jz,j_vec_gpu,q_gpu)
      !< Nullify J_Vec vars in q only on the support of the analytic coil current.
      integer(I4P), intent(in)    :: ni,nj,nk,ngc,blocks_number,coils_number        !< Grids dimensions / coil count.
      integer(I4P), intent(in)    :: var_jx,var_jy,var_jz                            !< Indexes of J_vec variables.
      real(R8P),    intent(in)    :: j_vec_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:,1:)       !< Analytic coil support.
      real(R8P),    intent(inout) :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)               !< Field cell centered variables.
      integer(I4P)                :: i,j,k,b,n                                       !< Counter.
      logical                     :: has_coil                                         !< Coil support flag.

      ! FULL ghost-inclusive extent (issue #26 G2): the CPU stamp covers 1-ngc..n+ngc;
      ! the former interior-only loops left the q J-row ghosts UNSTAMPED (stale exchange
      ! content) -- the divergence stencils near every block border read wrong J, the
      ! dominant term of the FNL div(J) untruthfulness (2.35E+01 vs 3.2E-05).
      !$acc parallel loop independent gang vector collapse(4) &
      !$acc DEVICEVAR(q_gpu,j_vec_gpu)                        &
      !$acc firstprivate(ni,nj,nk,ngc,blocks_number,coils_number,var_jx,var_jy,var_jz)
      !$omp OMPLOOP collapse(4) &
      !$omp DEVICEPTR(q_gpu,j_vec_gpu) &
      !$omp firstprivate(ni,nj,nk,ngc,blocks_number,coils_number,var_jx,var_jy,var_jz)
      do k=1-ngc, nk+ngc
      do j=1-ngc, nj+ngc
      do i=1-ngc, ni+ngc
      do b=1, blocks_number
         has_coil = .false.
         !$acc loop seq
         do n=1, coils_number
            has_coil = has_coil .or. any(j_vec_gpu(b,i,j,k,1:3,n) /= 0._R8P)
         enddo
         if (has_coil) then
            q_gpu(b,i,j,k,var_Jx) = 0._R8P
            q_gpu(b,i,j,k,var_Jy) = 0._R8P
            q_gpu(b,i,j,k,var_Jz) = 0._R8P
         endif
      enddo
      enddo
      enddo
      enddo
      endsubroutine nullify_j_vec_vars_kernel

      subroutine apply_j_vec_kernel(ni,nj,nk,ngc,blocks_number,current_density,n,var_jx,var_jy,var_jz,j_vec_gpu,q_gpu)
      !< Apply J_Vec to q, device kernel.
      integer(I4P), intent(in)    :: ni,nj,nk,ngc,blocks_number               !< Grids dimensions.
      real(R8P),    intent(in)    :: current_density                          !< Current density.
      integer(I4P), intent(in)    :: n                                        !< Current coil index.
      integer(I4P), intent(in)    :: var_jx,var_jy,var_jz                     !< Indexes of J_vec variables.
      real(R8P),    intent(in)    :: j_vec_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:,1:) !< Field cell centered variables.
      real(R8P),    intent(inout) :: q_gpu(    1:,1-ngc:,1-ngc:,1-ngc:,1:)    !< Field cell centered variables.
      integer(I4P)                :: i,j,k,b                                  !< Counter.

      ! FULL ghost-inclusive extent (issue #26 G2): twin of the nullify kernel above;
      ! j_vec_gpu carries ghost cells by allocation and matches the CPU J_vec content
      ! to round-off, so the analytic stamp is valid over the whole slab.
      !$acc parallel loop independent gang vector collapse(4) &
      !$acc DEVICEVAR(q_gpu,j_vec_gpu)                        &
      !$acc firstprivate(ni,nj,nk,ngc,blocks_number,current_density,n,var_jx,var_jy,var_jz)
      !$omp OMPLOOP collapse(4) &
      !$omp DEVICEPTR(q_gpu,j_vec_gpu) &
      !$omp firstprivate(ni,nj,nk,ngc,blocks_number,current_density,n,var_jx,var_jy,var_jz)
      do k=1-ngc, nk+ngc
      do j=1-ngc, nj+ngc
      do i=1-ngc, ni+ngc
      do b=1, blocks_number
         q_gpu(b,i,j,k,var_Jx) = q_gpu(b,i,j,k,var_Jx) + current_density * j_vec_gpu(b,i,j,k,1,n)
         q_gpu(b,i,j,k,var_Jy) = q_gpu(b,i,j,k,var_Jy) + current_density * j_vec_gpu(b,i,j,k,2,n)
         q_gpu(b,i,j,k,var_Jz) = q_gpu(b,i,j,k,var_Jz) + current_density * j_vec_gpu(b,i,j,k,3,n)
      enddo
      enddo
      enddo
      enddo
      endsubroutine apply_j_vec_kernel
   endsubroutine compute_coils_current

   subroutine register_pic_deposition_on_coils_dev(self, q_gpu, stage, check_current, check_charge, context, active_set)
   !< Device twin of prism_common_object%register_pic_deposition_on_coils: right after a PIC deposit into q_gpu, plasma
   !< current or charge on the coil support is no longer an error. The current is kept (committed or stage slot) and summed
   !< with the coil current by every later coil stamp of that state; the first occurrence is warned and repeated at the
   !< end of the run (report_plasma_on_coils). Collective (with coils): the overlap is reduced over the ranks and, when
   !< found, the ghosts of q_gpu are refreshed before the support (ghost cells included) is kept. Without overlap q_gpu
   !< is untouched.
   !<
   !< `active_set` (issue #112 A4): the deposit is the per-block path's of this step, exactly zero outside its active
   !< slots; when no active slot holds coil support cells (conserving_fnl%coil_overlap_possible, the same on every rank)
   !< there is no overlap anywhere, and neither the detection nor its reduction run.
   class(prism_fnl_object), intent(inout)        :: self          !< The equation.
   real(R8P),               intent(inout)        :: q_gpu(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Deposited field.
   logical,                 intent(in)           :: stage         !< q_gpu is a stage state (else the committed one).
   logical,                 intent(in), optional :: check_current !< The J rows hold a fresh deposit.
   logical,                 intent(in), optional :: check_charge  !< The charge row holds a fresh deposit.
   character(*),            intent(in), optional :: context       !< Call-site label.
   logical,                 intent(in), optional :: active_set    !< Deposit of the per-block path of this step.
   logical                                       :: do_current    !< Check current overlap.
   logical                                       :: do_charge     !< Check charge overlap.
   logical                                       :: overlap(2)    !< Plasma current, charge on the support.
   logical                                       :: skip_check    !< No active slot holds support cells.
   character(len=:), allocatable                 :: context_      !< Context label, local copy.
   integer(I4P)                                  :: ierr          !< MPI error.

   if (self%coil%total_coils_number <= 0_I4P) return
   do_current = .false. ; if (present(check_current)) do_current = check_current
   do_charge  = .false. ; if (present(check_charge )) do_charge  = check_charge
   if ((.not. do_current) .and. (.not. do_charge)) return
   context_ = 'PIC deposition' ; if (present(context)) context_ = trim(context)
   overlap = .false.
   skip_check = .false.
   if (present(active_set)) then
      if (active_set) skip_check = .not.self%conserving_fnl%coil_overlap_possible()
   endif
   if (.not.skip_check) then
      call self%coil_fnl%detect_plasma_dev(ngc=self%ngc, q_gpu=q_gpu, var_jx=self%physics%var_Jx,                &
                                           var_jy=self%physics%var_Jy, var_jz=self%physics%var_Jz,              &
                                           check_current=do_current, check_charge=do_charge,                    &
                                           overlap_current=overlap(1), overlap_charge=overlap(2))
      call MPI_ALLREDUCE(MPI_IN_PLACE, overlap, 2, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, ierr)
   endif
   if (do_current) then
      if (overlap(1)) then
         call self%field_fnl%update_ghost_local_gpu(q_gpu=q_gpu)
         call self%field_fnl%update_ghost_mpi_gpu(comm_map_send_ptr_ghost=self%adam%maps%comm_map_send_ptr_ghost, &
                                                  comm_map_recv_ptr_ghost=self%adam%maps%comm_map_recv_ptr_ghost, &
                                                  q_gpu=q_gpu)
      endif
      call self%coil_fnl%capture_plasma_dev(ngc=self%ngc, q_gpu=q_gpu, slot=merge(COIL_SLOT_STAGE, COIL_SLOT_COMMITTED, &
                                            stage), var_jx=self%physics%var_Jx, var_jy=self%physics%var_Jy,            &
                                            var_jz=self%physics%var_Jz, active=overlap(1))
   endif
   if (any(overlap)) call self%coil%record_overlap(it=self%time%it, context=context_)
   endsubroutine register_pic_deposition_on_coils_dev

   subroutine mark_by_j_vec_total_variation(self, tv_tol, delta_type, delta_fine, delta_coarse, threshold, do_init)
   !< Mark blocks to be refined/derefined by the value of total variation of j_vec, FNL (device) backend.
   !<
   !< Device twin of prism_cpu_object%mark_by_j_vec_total_variation. The TV reduction runs on the device, where
   !< `j_vec_gpu` lives: routing it through the host implementation would cost a full transposed D2H of the
   !< largest array in the run to produce one scalar per block. Only `tv(1:blocks_number)` crosses back, and the
   !< refinement decision stays on the host because the tree/AMR state is host-side anyway.
   !<
   !< Contiguity discipline (GIDEON's explicit-shape windows, #159): the device operators take PRE-GATHERED contiguous
   !< 1D stencils, they never slice inside an `acc routine seq`. Hence the nine `qs*` buffers below, mirroring
   !< compute_curl_fd_dev_kernel. `dxyz_b` is a private copy for the same reason as issue #26 G1.b: the strided
   !< section dxyz_gpu(b,1:3) materializes a compiler temporary that is NOT privatized and threads race on it.
   !<
   !< Two deliberate divergences from the host original, both behaviour-preserving today:
   !< 1. The host reduces via realm_object%compute_block_total_variation, which is parameterised on `ivar` and
   !<    reads components (ivar, ivar+1, ivar+2). The only call site passes ivar=1, so the kernel below gathers
   !<    components 1..3 of j_vec directly rather than carrying an offset through nine stencil gathers. Restore
   !<    the parameter here if a caller ever needs a vector field that does not start at component 1.
   !< 2. `tot_var_field` is stamped into `j_vec_tv_gpu` (one field, allocated only with an AMR_TV marker, issue #112
   !<    C), which copy_gpu_cpu copies into the host divergence row 4 (`totvar`), the row the host marker fills.
   !<
   !< `j_vec_gpu` ghosts are valid without any exchange: set_*_coil_* writes J_vec over the full ghosted extent
   !< (1-ngc:n+ngc) with explicit face-slab ghost reconstruction, and set_initial_conditions pushes it to device
   !< via copy_cpu_gpu immediately before every amr_update in the IC/AMR loop.
   class(prism_fnl_object), intent(inout)        :: self                     !< The equation.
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
   real(R8P), allocatable                        :: tv(:)                    !< Per-block total variation, host copy.
   real(R8P), pointer                            :: tv_gpu(:)=>null()        !< Per-block total variation, device scratch.
   integer(I4P)                                  :: b                        !< Counter.
   integer(I4P)                                  :: ierr                     !< Device allocation error status.
   real(R8P)                                     :: dc(1:self%blocks_number) !< Delta criterion.

   do_init_   = .true.  ; if (present(do_init  )) do_init_   = do_init
   threshold_ = 2.2_R8P ; if (present(threshold)) threshold_ = threshold
   if (do_init_) self%adam%field%refinements_needed = [(TO_BE_DEREFINED,b=1,self%blocks_number)]
   associate (ni=>self%ni, nj=>self%nj, nk=>self%nk, ngc=>self%ngc,                      &
              blocks_number=>self%blocks_number, hs=>self%fdv_half_stencils(1),          &
              dxyz=>self%adam%field%dxyz, dxyz_gpu=>self%field_fnl%dxyz_gpu)
      select case(delta_type)
      case(AMR_DELTA_T_X) ; dc(1:blocks_number) = dxyz(1,1:blocks_number)
      case(AMR_DELTA_T_Y) ; dc(1:blocks_number) = dxyz(2,1:blocks_number)
      case(AMR_DELTA_T_Z) ; dc(1:blocks_number) = dxyz(3,1:blocks_number)
      case(AMR_DELTA_T_MAX)
         do b=1, blocks_number
            dc(b) = maxval(dxyz(:,b))
         enddo
      endselect
      ! CPU-parity preamble: the host marker refreshes ghosts (whose trailing compute_coils_current stamps the
      ! J rows of q) before reducing. initialize_coils is deliberately NOT called here: it recomputes the HOST
      ! j_vec only, and the device copy is already current (see the header note).
      call self%update_ghost(q_gpu=self%q_gpu)
      allocate(tv(1:blocks_number))
      call dev_alloc(fptr_dev=tv_gpu, lbounds=[1], ubounds=[blocks_number], init_value=-huge(1._R8P), ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate tv_gpu in '// &
                                                      'prism_fnl_object%mark_by_j_vec_total_variation')
      ! Coil 1 only, replicating the host marker's `do c=1, 1!self%coil%total_coils_number`. Reducing over every
      ! coil here would silently diverge from the CPU backend; widening it is a deliberate change for both.
      if (.not.associated(self%j_vec_tv_gpu)) call mpih%error_stop(msg=': j_vec_tv_gpu not allocated in '// &
         'prism_fnl_object%mark_by_j_vec_total_variation: allocate_gpu allocates it only with an AMR_TV marker')
      call mark_by_j_vec_total_variation_kernel(ni=ni, nj=nj, nk=nk, blocks_number=blocks_number, s1=hs,       &
                                                icoil=1_I4P, dxyz_gpu=dxyz_gpu, j_vec_gpu=self%coil_fnl%j_vec_gpu, &
                                                j_vec_tv_gpu=self%j_vec_tv_gpu, tv_gpu=tv_gpu)
      call dev_memcpy_from_device(src=tv_gpu, dst=tv)
      do b=1, blocks_number
         max_total_variation = tv(b)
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
      call dev_free(tv_gpu, mydev)
      nullify(tv_gpu)
      deallocate(tv)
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

      subroutine mark_by_j_vec_total_variation_kernel(ni, nj, nk, blocks_number, s1, icoil, dxyz_gpu, j_vec_gpu, &
                                                      j_vec_tv_gpu, tv_gpu)
      !< Reduce the per-block max total variation of j_vec on device, and stamp the TV field into `j_vec_tv_gpu`, which
      !< copy_gpu_cpu brings to the host `totvar` divergence row (index 4), the row the host marker fills via its
      !< `tot_var_field` argument and which io saves as a named output field.
      integer(I4P), intent(in)    :: ni, nj, nk              !< Grid sizes.
      integer(I4P), intent(in)    :: blocks_number           !< Blocks number.
      integer(I4P), intent(in)    :: s1                      !< FDV half stencil length.
      integer(I4P), intent(in)    :: icoil                   !< Coil index to reduce.
      real(R8P),    intent(in)    :: dxyz_gpu(1:,1:)         !< Delta cells GPU [nb,3].
      real(R8P),    intent(in)    :: j_vec_gpu(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:,1:) !< Coil current versors.
      real(R8P),    intent(inout) :: j_vec_tv_gpu(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:) !< Cell total variation.
      real(R8P),    intent(inout) :: tv_gpu(1:)              !< Per-block total variation.
      integer(I4P)                :: i,j,k,b,s               !< Counters.
      real(R8P)                   :: qs1x(1-s1:1+s1)         !< X stencil of j_vec component 1.
      real(R8P)                   :: qs1y(1-s1:1+s1)         !< Y stencil of j_vec component 1.
      real(R8P)                   :: qs1z(1-s1:1+s1)         !< Z stencil of j_vec component 1.
      real(R8P)                   :: qs2x(1-s1:1+s1)         !< X stencil of j_vec component 2.
      real(R8P)                   :: qs2y(1-s1:1+s1)         !< Y stencil of j_vec component 2.
      real(R8P)                   :: qs2z(1-s1:1+s1)         !< Z stencil of j_vec component 2.
      real(R8P)                   :: qs3x(1-s1:1+s1)         !< X stencil of j_vec component 3.
      real(R8P)                   :: qs3y(1-s1:1+s1)         !< Y stencil of j_vec component 3.
      real(R8P)                   :: qs3z(1-s1:1+s1)         !< Z stencil of j_vec component 3.
      real(R8P)                   :: gradient(3,3)           !< Gradient of the three j_vec components.
      real(R8P)                   :: dxyz_b(3)               !< Per-block deltas, PRIVATE copy (issue #26 G1.b).
      real(R8P)                   :: tv                      !< Total variation buffer.

      !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(dxyz_gpu,j_vec_gpu,j_vec_tv_gpu,tv_gpu) &
      !$acc& firstprivate(ni,nj,nk,blocks_number,icoil,s1)                                                        &
      !$acc& private(qs1x,qs1y,qs1z,qs2x,qs2y,qs2z,qs3x,qs3y,qs3z,gradient,dxyz_b,tv)
      !$omp OMPLOOP collapse(4) DEVICEPTR(dxyz_gpu,j_vec_gpu,j_vec_tv_gpu,tv_gpu) &
      !$omp& firstprivate(ni,nj,nk,blocks_number,icoil,s1) &
      !$omp& private(qs1x,qs1y,qs1z,qs2x,qs2y,qs2z,qs3x,qs3y,qs3z,gradient,dxyz_b,tv)
      do k=1,nk
      do j=1,nj
      do i=1,ni
      do b=1,blocks_number
         dxyz_b(1) = dxyz_gpu(b,1) ; dxyz_b(2) = dxyz_gpu(b,2) ; dxyz_b(3) = dxyz_gpu(b,3)
         !$acc loop seq
         do s=1-s1, 1+s1
            qs1x(s) = j_vec_gpu(b,i+s-1,j    ,k    ,1,icoil)
            qs1y(s) = j_vec_gpu(b,i    ,j+s-1,k    ,1,icoil)
            qs1z(s) = j_vec_gpu(b,i    ,j    ,k+s-1,1,icoil)
            qs2x(s) = j_vec_gpu(b,i+s-1,j    ,k    ,2,icoil)
            qs2y(s) = j_vec_gpu(b,i    ,j+s-1,k    ,2,icoil)
            qs2z(s) = j_vec_gpu(b,i    ,j    ,k+s-1,2,icoil)
            qs3x(s) = j_vec_gpu(b,i+s-1,j    ,k    ,3,icoil)
            qs3y(s) = j_vec_gpu(b,i    ,j+s-1,k    ,3,icoil)
            qs3z(s) = j_vec_gpu(b,i    ,j    ,k+s-1,3,icoil)
         enddo
         call gideon_fd_gradient_c(order=2*s1, qx=qs1x(1-s1:1+s1), qy=qs1y(1-s1:1+s1), qz=qs1z(1-s1:1+s1), dxyz=dxyz_b, &
                                   g=gradient(:,1))
         call gideon_fd_gradient_c(order=2*s1, qx=qs2x(1-s1:1+s1), qy=qs2y(1-s1:1+s1), qz=qs2z(1-s1:1+s1), dxyz=dxyz_b, &
                                   g=gradient(:,2))
         call gideon_fd_gradient_c(order=2*s1, qx=qs3x(1-s1:1+s1), qy=qs3y(1-s1:1+s1), qz=qs3z(1-s1:1+s1), dxyz=dxyz_b, &
                                   g=gradient(:,3))
         tv = sqrt(gradient(1,1)*gradient(1,1) + gradient(2,1)*gradient(2,1) + gradient(3,1)*gradient(3,1) + &
                   gradient(1,2)*gradient(1,2) + gradient(2,2)*gradient(2,2) + gradient(3,2)*gradient(3,2) + &
                   gradient(1,3)*gradient(1,3) + gradient(2,3)*gradient(2,3) + gradient(3,3)*gradient(3,3))
         j_vec_tv_gpu(b,i,j,k) = tv
         !$acc atomic update
         !$omp atomic update
         tv_gpu(b) = max(tv_gpu(b), tv)
      enddo
      enddo
      enddo
      enddo
      endsubroutine mark_by_j_vec_total_variation_kernel
   endsubroutine mark_by_j_vec_total_variation

   subroutine set_boundary_conditions(self, q_gpu)
   !< Set boundary conditions of equation.
   implicit none
   class(prism_fnl_object), intent(in)    :: self                  !< The equation.
   real(R8P),               intent(inout) :: q_gpu(1:,         &
                                                   1-self%ngc:,&
                                                   1-self%ngc:,&
                                                   1-self%ngc:,1:) !< Conservative variables.
   integer(I4P)                           :: crown                 !< Crown counter.
   integer(I4P) :: ivar_phi_D, ivar_phi_B
   real(R8P)                              :: sm_admittance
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
   if (associated(self%field_fnl%maps%local_map_bc_crown_gpu)) then
      do crown=1, self%ngc
         call set_boundary_conditions_kernel(ni                     = self%ni                                   ,&
                                             nj                     = self%nj                                   ,&
                                             nk                     = self%nk                                   ,&
                                             ngc                    = self%ngc                                  ,&
                                             nv                     = self%nv                                   ,&
                                             nv_c                   = self%physics%nv_c                         ,&
                                             nv_cl                  = self%physics%nv_cl                        ,&
                                             ivar_phi_D            = ivar_phi_D, &
                                             ivar_phi_B            = ivar_phi_B, &
                                             has_pic_current       = merge(1_I4P,0_I4P, &
                                                                          is_pic_model(self%physics%physical_model)), &
                                             var_Jx                = self%physics%var_Jx, &
                                             var_Jy                = self%physics%var_Jy, &
                                             var_Jz                = self%physics%var_Jz, &
                                             sm_admittance          = sm_admittance                             ,&
                                             crown                  = crown                                     ,&
                                             local_map_bc_crown_gpu = self%field_fnl%maps%local_map_bc_crown_gpu,&
                                             q_gpu                  = q_gpu)
      enddo
      call enforce_silver_muller_normal_bc_fnl(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, nv=self%nv, &
                                               hs=self%fdv_half_stencils(1), has_rho=merge(1_I4P, 0_I4P,      &
                                               is_pic_model(self%physics%physical_model)),             &
                                               var_rho=merge(self%nv, 0_I4P,                                  &
                                               is_pic_model(self%physics%physical_model)),             &
                                               local_map_bc_crown_gpu=self%field_fnl%maps%local_map_bc_crown_gpu, &
                                               dxyz_gpu=self%field_fnl%dxyz_gpu, q_gpu=q_gpu)
   endif
   contains
      subroutine set_boundary_conditions_kernel(ni, nj, nk, ngc, nv, nv_c, nv_cl, sm_admittance, crown, &
                                                ivar_phi_D, ivar_phi_B, has_pic_current, var_Jx, var_Jy, var_Jz, &
                                                local_map_bc_crown_gpu, q_gpu)
      !< Set boundary conditions of equation, kernel device.
      implicit none
      integer(I4P), intent(in)    :: ni,nj,nk,ngc                      !< Grid dimensions.
      integer(I4P), intent(in)    :: nv                                !< Number of conservative variables.
      integer(I4P), intent(in)    :: nv_c                              !< Number of physical conservative variables.
      integer(I4P), intent(in)    :: nv_cl                             !< Number of cleaning variables.
      integer(I4P), intent(in) :: ivar_phi_D, ivar_phi_B, has_pic_current, var_Jx, var_Jy, var_Jz
      real(R8P),    intent(in)    :: sm_admittance
      integer(I4P), intent(in)    :: crown                             !< Crown counter.
      integer(I8P), intent(in)    :: local_map_bc_crown_gpu(:,:,:)     !< Local map for face BC ghost cells, "crown" order.
      real(R8P),    intent(inout) :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Conservative variables.
      integer(I4P)                :: b, c, i, j, k, v                  !< Counter.
      integer(I4P)                :: idelta                            !< IJK i delta step for extrapolation.
      integer(I4P)                :: jdelta                            !< IJK j delta step for extrapolation.
      integer(I4P)                :: kdelta                            !< IJK k delta step for extrapolation.
      integer(I4P)                :: bc_type                           !< Boundary condition type.
      integer(I4P)                :: fec                               !< Boundary fec (1 to 26).
      integer(I4P)                :: fec_1_6                           !< Boundary fec (1 to 6).
      integer(I4P)                :: iref, jref, kref                  !< Interior reference indexes for face BCs.
      integer(I4P)                :: alfa_D, beta_D, gamma_D           !< Tangential/normal D components.
      integer(I4P)                :: alfa_B, beta_B, gamma_B           !< Tangential/normal B components.
      real(R8P)                   :: s1                                !< Face orientation sign.
      !$acc parallel loop independent gang vector &
      !$acc& DEVICEVAR(local_map_bc_crown_gpu, q_gpu) firstprivate(ni,nj,nk,nv,nv_c,nv_cl,crown,sm_admittance) &
      !$acc& firstprivate(ivar_phi_D,ivar_phi_B,has_pic_current,var_Jx,var_Jy,var_Jz)
      !$omp OMPLOOP &
      !$omp& DEVICEPTR(local_map_bc_crown_gpu, q_gpu) firstprivate(ni,nj,nk,nv,nv_c,nv_cl,crown,sm_admittance) &
      !$omp& firstprivate(ivar_phi_D,ivar_phi_B,has_pic_current,var_Jx,var_Jy,var_Jz)
      do c=1, size(local_map_bc_crown_gpu, dim=1)
         b = local_map_bc_crown_gpu(c, 1 ,crown)
         if (b>0) then
            i       = local_map_bc_crown_gpu(c, 2 ,crown)
            j       = local_map_bc_crown_gpu(c, 3 ,crown)
            k       = local_map_bc_crown_gpu(c, 4 ,crown)
            idelta  = local_map_bc_crown_gpu(c, 5 ,crown)
            jdelta  = local_map_bc_crown_gpu(c, 6 ,crown)
            kdelta  = local_map_bc_crown_gpu(c, 7 ,crown)
            bc_type = local_map_bc_crown_gpu(c, 8 ,crown)
            fec     = local_map_bc_crown_gpu(c, 9 ,crown)
            if (fec > 6_I4P) cycle
            fec_1_6 = fec_1_6_array(fec)
            if (bc_type == BC_EXTRAPOLATION) then
               do v=1, nv
                  q_gpu(b,i,j,k,v) = q_gpu(b,i-idelta,j-jdelta,k-kdelta,v)
               enddo
            elseif (bc_type == BC_NEUMANN) then
               call compute_face_mirror_indexes(face=fec_1_6, ni=ni, nj=nj, nk=nk, i_gc=i, j_gc=j, k_gc=k, &
                                                idelta=idelta, jdelta=jdelta, kdelta=kdelta,               &
                                                i_d=iref, j_d=jref, k_d=kref)
               do v=1, nv
                  q_gpu(b,i,j,k,v) = q_gpu(b,iref,jref,kref,v)
               enddo
            elseif (bc_type == BC_SILVER_MULLER) then
               ! With outward normal n, the Silver-Muller conditions are
               ! B_t = (n x E_d) / c, B_n = B_n,d, E_t = c (B_d x n), E_n = E_n,d.
               call compute_face_mirror_indexes(face=fec_1_6, ni=ni, nj=nj, nk=nk, i_gc=i, j_gc=j, k_gc=k, &
                                                idelta=idelta, jdelta=jdelta, kdelta=kdelta,               &
                                                i_d=iref, j_d=jref, k_d=kref)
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
               q_gpu(b,i,j,k,alfa_D ) =  s1*sm_admittance*q_gpu(b,iref,jref,kref,beta_B)
               q_gpu(b,i,j,k,beta_D ) = -s1*sm_admittance*q_gpu(b,iref,jref,kref,alfa_B)
               q_gpu(b,i,j,k,gamma_D) =       q_gpu(b,iref,jref,kref,gamma_D)
               q_gpu(b,i,j,k,alfa_B ) = -s1*q_gpu(b,iref,jref,kref,beta_D)/sm_admittance
               q_gpu(b,i,j,k,beta_B ) =  s1*q_gpu(b,iref,jref,kref,alfa_D)/sm_admittance
               q_gpu(b,i,j,k,gamma_B) =       q_gpu(b,iref,jref,kref,gamma_B)
               do v=nv_c-nv_cl+1, nv
                  q_gpu(b,i,j,k,v) = q_gpu(b,iref,jref,kref,v)
               enddo
            elseif (bc_type == BC_PEC) then
               call compute_face_mirror_indexes(face=fec_1_6, ni=ni, nj=nj, nk=nk, i_gc=i, j_gc=j, k_gc=k, &
                                                idelta=idelta, jdelta=jdelta, kdelta=kdelta,               &
                                                i_d=iref, j_d=jref, k_d=kref)
               do v=1, nv
                  q_gpu(b,i,j,k,v) = q_gpu(b,iref,jref,kref,v)
               enddo
               select case(fec_1_6)
               case(1, 2)
                  q_gpu(b,i,j,k,VAR_DX) =  q_gpu(b,iref,jref,kref,VAR_DX)
                  q_gpu(b,i,j,k,VAR_DY) = -q_gpu(b,iref,jref,kref,VAR_DY)
                  q_gpu(b,i,j,k,VAR_DZ) = -q_gpu(b,iref,jref,kref,VAR_DZ)
                  q_gpu(b,i,j,k,VAR_BX) = -q_gpu(b,iref,jref,kref,VAR_BX)
                  q_gpu(b,i,j,k,VAR_BY) =  q_gpu(b,iref,jref,kref,VAR_BY)
                  q_gpu(b,i,j,k,VAR_BZ) =  q_gpu(b,iref,jref,kref,VAR_BZ)
               case(3, 4)
                  q_gpu(b,i,j,k,VAR_DX) = -q_gpu(b,iref,jref,kref,VAR_DX)
                  q_gpu(b,i,j,k,VAR_DY) =  q_gpu(b,iref,jref,kref,VAR_DY)
                  q_gpu(b,i,j,k,VAR_DZ) = -q_gpu(b,iref,jref,kref,VAR_DZ)
                  q_gpu(b,i,j,k,VAR_BX) =  q_gpu(b,iref,jref,kref,VAR_BX)
                  q_gpu(b,i,j,k,VAR_BY) = -q_gpu(b,iref,jref,kref,VAR_BY)
                  q_gpu(b,i,j,k,VAR_BZ) =  q_gpu(b,iref,jref,kref,VAR_BZ)
               case(5, 6)
                  q_gpu(b,i,j,k,VAR_DX) = -q_gpu(b,iref,jref,kref,VAR_DX)
                  q_gpu(b,i,j,k,VAR_DY) = -q_gpu(b,iref,jref,kref,VAR_DY)
                  q_gpu(b,i,j,k,VAR_DZ) =  q_gpu(b,iref,jref,kref,VAR_DZ)
                  q_gpu(b,i,j,k,VAR_BX) =  q_gpu(b,iref,jref,kref,VAR_BX)
                  q_gpu(b,i,j,k,VAR_BY) =  q_gpu(b,iref,jref,kref,VAR_BY)
                  q_gpu(b,i,j,k,VAR_BZ) = -q_gpu(b,iref,jref,kref,VAR_BZ)
               endselect
               if (ivar_phi_D > 0_I4P) q_gpu(b,i,j,k,ivar_phi_D) = -q_gpu(b,iref,jref,kref,ivar_phi_D)
               if (ivar_phi_B > 0_I4P) q_gpu(b,i,j,k,ivar_phi_B) = q_gpu(b,iref,jref,kref,ivar_phi_B)
            elseif (bc_type == BC_DIRICHLET) then
               do v=1, nv
                  q_gpu(b,i,j,k,v) = 0._R8P
               enddo
            endif
            ! periodic faces (library BC_PERIODIC) are not boundary rows: the ghost exchange fills them
            if (has_pic_current /= 0_I4P) then
               q_gpu(b,i,j,k,var_Jx) = 0._R8P
               q_gpu(b,i,j,k,var_Jy) = 0._R8P
               q_gpu(b,i,j,k,var_Jz) = 0._R8P
               q_gpu(b,i,j,k,nv) = 0._R8P
            endif
         endif
      enddo
      endsubroutine set_boundary_conditions_kernel

      subroutine compute_face_mirror_indexes(face, ni, nj, nk, i_gc, j_gc, k_gc, idelta, jdelta, kdelta, i_d, j_d, k_d)
      !$acc routine seq
      !$omp declare target
      !< Return the donor indexes mirrored across the selected boundary face.
      implicit none
      integer(I4P), intent(in)  :: face                       !< Boundary face index in [1, 6].
      integer(I4P), intent(in)  :: ni, nj, nk                !< Interior grid extents.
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
      endselect
      endsubroutine compute_face_mirror_indexes

      subroutine enforce_silver_muller_normal_bc_fnl(ni, nj, nk, ngc, nv, hs, has_rho, var_rho, local_map_bc_crown_gpu, dxyz_gpu, &
           q_gpu)
      implicit none
      integer(I4P), intent(in)    :: ni, nj, nk, ngc, nv, hs, has_rho, var_rho
      integer(I8P), intent(in)    :: local_map_bc_crown_gpu(:,:,:)
      real(R8P),    intent(in)    :: dxyz_gpu(1:,1:)
      real(R8P),    intent(inout) :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
      integer(I4P), parameter     :: sm_face_sweeps = 2_I4P
      integer(I4P)                :: c, face_stage, sweep

      if (hs <= 0_I4P) return
      if (ngc < hs) call mpih%error_stop(msg='Silver_Muller requires ngc >= fdv_half_stencils(1)')

      do sweep=1, sm_face_sweeps
         do face_stage=1, 6
            !$acc parallel loop independent gang vector &
            !$acc& DEVICEVAR(local_map_bc_crown_gpu, dxyz_gpu, q_gpu) &
            !$acc& firstprivate(ni, nj, nk, ngc, nv, hs, has_rho, var_rho, face_stage)
            !$omp OMPLOOP DEVICEPTR(local_map_bc_crown_gpu, dxyz_gpu, q_gpu) &
            !$omp& firstprivate(ni, nj, nk, ngc, nv, hs, has_rho, var_rho, face_stage)
            do c=1, size(local_map_bc_crown_gpu, dim=1)
               call enforce_silver_muller_normal_line_kernel(c=c, ni=ni, nj=nj, nk=nk, ngc=ngc, nv=nv, hs=hs, &
                                                             has_rho=has_rho, var_rho=var_rho,                &
                                                             local_map_bc_crown_gpu=local_map_bc_crown_gpu,   &
                                                             dxyz_gpu=dxyz_gpu, face_filter=face_stage, q_gpu=q_gpu)
            enddo
         enddo
         do face_stage=6, 1, -1
            !$acc parallel loop independent gang vector &
            !$acc& DEVICEVAR(local_map_bc_crown_gpu, dxyz_gpu, q_gpu) &
            !$acc& firstprivate(ni, nj, nk, ngc, nv, hs, has_rho, var_rho, face_stage)
            !$omp OMPLOOP DEVICEPTR(local_map_bc_crown_gpu, dxyz_gpu, q_gpu) &
            !$omp& firstprivate(ni, nj, nk, ngc, nv, hs, has_rho, var_rho, face_stage)
            do c=1, size(local_map_bc_crown_gpu, dim=1)
               call enforce_silver_muller_normal_line_kernel(c=c, ni=ni, nj=nj, nk=nk, ngc=ngc, nv=nv, hs=hs, &
                                                             has_rho=has_rho, var_rho=var_rho,                &
                                                             local_map_bc_crown_gpu=local_map_bc_crown_gpu,   &
                                                             dxyz_gpu=dxyz_gpu, face_filter=face_stage, q_gpu=q_gpu)
            enddo
         enddo
      enddo
      endsubroutine enforce_silver_muller_normal_bc_fnl

      subroutine enforce_silver_muller_normal_line_kernel(c, ni, nj, nk, ngc, nv, hs, has_rho, var_rho, local_map_bc_crown_gpu, &
           dxyz_gpu, face_filter, q_gpu)
      !$acc routine seq
      !$omp declare target
      implicit none
      integer(I4P), intent(in)    :: c, ni, nj, nk, ngc, nv, hs, has_rho, var_rho, face_filter
      integer(I8P), intent(in)    :: local_map_bc_crown_gpu(:,:,:)
      real(R8P),    intent(in)    :: dxyz_gpu(1:,1:)
      real(R8P),    intent(inout) :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
      integer(I4P)                :: b, i, j, k, face
      real(R8P)                   :: dxyz(3)

      b = local_map_bc_crown_gpu(c, 1, 1)
      if (b <= 0_I4P) return
      if (local_map_bc_crown_gpu(c, 8, 1) /= BC_SILVER_MULLER) return
      if (local_map_bc_crown_gpu(c, 9, 1) > 6_I4P) return

      i = local_map_bc_crown_gpu(c, 2, 1)
      j = local_map_bc_crown_gpu(c, 3, 1)
      k = local_map_bc_crown_gpu(c, 4, 1)
      face = local_map_bc_crown_gpu(c, 9, 1)
      if (face /= face_filter) return
      if (.not. is_face_line_seed_fnl(face=face, i=i, j=j, k=k, ni=ni, nj=nj, nk=nk)) return

      dxyz = dxyz_gpu(b, 1:3)
      call solve_silver_muller_normal_line_fnl(q_gpu=q_gpu, ngc=ngc, ni=ni, nj=nj, nk=nk, b=b, face=face, &
                                               i_seed=i, j_seed=j, k_seed=k, hs=hs, dxyz=dxyz,             &
                                               has_rho=has_rho, var_rho=var_rho)
      endsubroutine enforce_silver_muller_normal_line_kernel

      logical function is_face_line_seed_fnl(face, i, j, k, ni, nj, nk)
      !$acc routine seq
      !$omp declare target
      integer(I4P), intent(in) :: face, i, j, k, ni, nj, nk

      is_face_line_seed_fnl = .false.
      select case(face)
      case(1)
         is_face_line_seed_fnl = i == 0_I4P      .and. j >= 1_I4P .and. j <= nj .and. k >= 1_I4P .and. k <= nk
      case(2)
         is_face_line_seed_fnl = i == ni + 1_I4P .and. j >= 1_I4P .and. j <= nj .and. k >= 1_I4P .and. k <= nk
      case(3)
         is_face_line_seed_fnl = j == 0_I4P      .and. i >= 1_I4P .and. i <= ni .and. k >= 1_I4P .and. k <= nk
      case(4)
         is_face_line_seed_fnl = j == nj + 1_I4P .and. i >= 1_I4P .and. i <= ni .and. k >= 1_I4P .and. k <= nk
      case(5)
         is_face_line_seed_fnl = k == 0_I4P      .and. i >= 1_I4P .and. i <= ni .and. j >= 1_I4P .and. j <= nj
      case(6)
         is_face_line_seed_fnl = k == nk + 1_I4P .and. i >= 1_I4P .and. i <= ni .and. j >= 1_I4P .and. j <= nj
      endselect
      endfunction is_face_line_seed_fnl

      subroutine solve_silver_muller_normal_line_fnl(q_gpu, ngc, ni, nj, nk, b, face, i_seed, j_seed, k_seed, hs, dxyz, has_rho, &
           var_rho)
      !$acc routine seq
      !$omp declare target
      implicit none
      integer(I4P), intent(in)    :: ngc, ni, nj, nk, b, face, i_seed, j_seed, k_seed, hs, has_rho, var_rho
      real(R8P),    intent(in)    :: dxyz(3)
      real(R8P),    intent(inout) :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
      integer(I4P)                :: dir_t1, dir_t2
      integer(I4P)                :: var_d_t1, var_d_t2, var_d_n
      integer(I4P)                :: var_b_t1, var_b_t2, var_b_n

      call silver_muller_face_metadata_fnl(face=face, dir_t1=dir_t1, dir_t2=dir_t2,               &
                                           var_d_t1=var_d_t1, var_d_t2=var_d_t2, var_d_n=var_d_n, &
                                           var_b_t1=var_b_t1, var_b_t2=var_b_t2, var_b_n=var_b_n)

      call solve_silver_muller_normal_field_fnl(q_gpu=q_gpu, ngc=ngc, ni=ni, nj=nj, nk=nk, b=b, face=face,      &
                                                i_seed=i_seed, j_seed=j_seed, k_seed=k_seed, hs=hs, dxyz=dxyz,  &
                                                dir_t1=dir_t1, dir_t2=dir_t2, var_t1=var_d_t1, var_t2=var_d_t2, &
                                                var_n=var_d_n, has_target=has_rho, target_var=var_rho)

      call solve_silver_muller_normal_field_fnl(q_gpu=q_gpu, ngc=ngc, ni=ni, nj=nj, nk=nk, b=b, face=face,      &
                                                i_seed=i_seed, j_seed=j_seed, k_seed=k_seed, hs=hs, dxyz=dxyz,  &
                                                dir_t1=dir_t1, dir_t2=dir_t2, var_t1=var_b_t1, var_t2=var_b_t2, &
                                                var_n=var_b_n, has_target=0_I4P, target_var=0_I4P)
      endsubroutine solve_silver_muller_normal_line_fnl

      subroutine silver_muller_face_metadata_fnl(face, dir_t1, dir_t2, var_d_t1, var_d_t2, var_d_n, var_b_t1, var_b_t2, var_b_n)
      !$acc routine seq
      !$omp declare target
      implicit none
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
         dir_t1 = 0_I4P ; dir_t2 = 0_I4P
         var_d_t1 = 0_I4P ; var_d_t2 = 0_I4P ; var_d_n = 0_I4P
         var_b_t1 = 0_I4P ; var_b_t2 = 0_I4P ; var_b_n = 0_I4P
      endselect
      endsubroutine silver_muller_face_metadata_fnl

      subroutine solve_silver_muller_normal_field_fnl(q_gpu, ngc, ni, nj, nk, b, face, i_seed, j_seed, k_seed, hs, dxyz, &
                                                      dir_t1, dir_t2, var_t1, var_t2, var_n, has_target, target_var)
      !$acc routine seq
      !$omp declare target
      implicit none
      integer(I4P), intent(in)    :: ngc, ni, nj, nk, b, face, i_seed, j_seed, k_seed, hs
      integer(I4P), intent(in)    :: dir_t1, dir_t2, var_t1, var_t2, var_n, has_target, target_var
      real(R8P),    intent(in)    :: dxyz(3)
      real(R8P),    intent(inout) :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
      real(R8P)                   :: unknown(GIDEON_S_MAX)
      real(R8P)                   :: rhs, coeff, target
      integer(I4P)                :: eq, u, u_new, m, dir_n
      integer(I4P)                :: ic, jc, kc

      unknown = 0._R8P
      dir_n = face_normal_direction_fnl(face)

      do eq=hs, 1, -1
         call interior_cell_from_face_fnl(face=face, eq=eq, ni=ni, nj=nj, nk=nk, i_seed=i_seed, j_seed=j_seed, k_seed=k_seed, &
                                          ic=ic, jc=jc, kc=kc)

         if (has_target /= 0_I4P) then
            target = q_gpu(b, ic, jc, kc, target_var)
         else
            target = 0._R8P
         endif

         rhs = target
         rhs = rhs - tangential_divergence_at_cell_fnl(q_gpu=q_gpu, ngc=ngc, b=b, i=ic, j=jc, k=kc, hs=hs, dxyz=dxyz,           &
                                                       dir_t1=dir_t1, dir_t2=dir_t2, var_t1=var_t1, var_t2=var_t2)
         rhs = rhs - normal_known_contribution_fnl(q_gpu=q_gpu, ngc=ngc, ni=ni, nj=nj, nk=nk, b=b, face=face, i=ic, j=jc, k=kc, &
                                                   hs=hs, dxyz=dxyz, var_n=var_n)

         u_new = hs - eq + 1_I4P
         do u=1, u_new-1
            m = eq + u - 1_I4P
            coeff = silver_muller_unknown_coefficient_fnl(face=face, m=m, hs=hs, ds=dxyz(dir_n))
            rhs = rhs - coeff * unknown(u)
         enddo

         coeff = silver_muller_unknown_coefficient_fnl(face=face, m=hs, hs=hs, ds=dxyz(dir_n))
         unknown(u_new) = rhs / coeff
      enddo

      do u=1, hs
         call ghost_cell_from_face_fnl(face=face, ghost_layer=u, ni=ni, nj=nj, nk=nk, i_seed=i_seed, j_seed=j_seed, k_seed=k_seed, &
                                       ic=ic, jc=jc, kc=kc)
         q_gpu(b, ic, jc, kc, var_n) = unknown(u)
      enddo
      endsubroutine solve_silver_muller_normal_field_fnl

      integer(I4P) function face_normal_direction_fnl(face)
      !$acc routine seq
      !$omp declare target
      integer(I4P), intent(in) :: face
      select case(face)
      case(1, 2)
         face_normal_direction_fnl = 1_I4P
      case(3, 4)
         face_normal_direction_fnl = 2_I4P
      case(5, 6)
         face_normal_direction_fnl = 3_I4P
      case default
         face_normal_direction_fnl = 0_I4P
      endselect
      endfunction face_normal_direction_fnl

      real(R8P) function silver_muller_unknown_coefficient_fnl(face, m, hs, ds)
      !$acc routine seq
      !$omp declare target
      integer(I4P), intent(in) :: face, m, hs
      real(R8P),    intent(in) :: ds
      silver_muller_unknown_coefficient_fnl = FD_D1(m, hs) / ds
      if (face == 1_I4P .or. face == 3_I4P .or. face == 5_I4P) then
         silver_muller_unknown_coefficient_fnl = -silver_muller_unknown_coefficient_fnl
      endif
      endfunction silver_muller_unknown_coefficient_fnl

      subroutine interior_cell_from_face_fnl(face, eq, ni, nj, nk, i_seed, j_seed, k_seed, ic, jc, kc)
      !$acc routine seq
      !$omp declare target
      implicit none
      integer(I4P), intent(in)  :: face, eq, ni, nj, nk, i_seed, j_seed, k_seed
      integer(I4P), intent(out) :: ic, jc, kc
      select case(face)
      case(1)
         ic = eq ; jc = j_seed ; kc = k_seed
      case(2)
         ic = ni - eq + 1_I4P ; jc = j_seed ; kc = k_seed
      case(3)
         ic = i_seed ; jc = eq ; kc = k_seed
      case(4)
         ic = i_seed ; jc = nj - eq + 1_I4P ; kc = k_seed
      case(5)
         ic = i_seed ; jc = j_seed ; kc = eq
      case(6)
         ic = i_seed ; jc = j_seed ; kc = nk - eq + 1_I4P
      case default
         ic = 0_I4P ; jc = 0_I4P ; kc = 0_I4P
      endselect
      endsubroutine interior_cell_from_face_fnl

      subroutine ghost_cell_from_face_fnl(face, ghost_layer, ni, nj, nk, i_seed, j_seed, k_seed, ic, jc, kc)
      !$acc routine seq
      !$omp declare target
      implicit none
      integer(I4P), intent(in)  :: face, ghost_layer, ni, nj, nk, i_seed, j_seed, k_seed
      integer(I4P), intent(out) :: ic, jc, kc
      select case(face)
      case(1)
         ic = 1_I4P - ghost_layer ; jc = j_seed ; kc = k_seed
      case(2)
         ic = ni + ghost_layer    ; jc = j_seed ; kc = k_seed
      case(3)
         ic = i_seed ; jc = 1_I4P - ghost_layer ; kc = k_seed
      case(4)
         ic = i_seed ; jc = nj + ghost_layer    ; kc = k_seed
      case(5)
         ic = i_seed ; jc = j_seed ; kc = 1_I4P - ghost_layer
      case(6)
         ic = i_seed ; jc = j_seed ; kc = nk + ghost_layer
      case default
         ic = 0_I4P ; jc = 0_I4P ; kc = 0_I4P
      endselect
      endsubroutine ghost_cell_from_face_fnl

      real(R8P) function tangential_divergence_at_cell_fnl(q_gpu, ngc, b, i, j, k, hs, dxyz, dir_t1, dir_t2, var_t1, var_t2)
      !$acc routine seq
      !$omp declare target
      integer(I4P), intent(in) :: ngc, b, i, j, k, hs, dir_t1, dir_t2, var_t1, var_t2
      real(R8P),    intent(in) :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
      real(R8P),    intent(in) :: dxyz(3)
      integer(I4P)             :: m
      tangential_divergence_at_cell_fnl = 0._R8P
      do m=1, hs
         tangential_divergence_at_cell_fnl = tangential_divergence_at_cell_fnl + FD_D1(m, hs) * &
            (component_along_direction_fnl(q_gpu, ngc, b, var_t1, dir_t1, i, j, k,  m) - &
             component_along_direction_fnl(q_gpu, ngc, b, var_t1, dir_t1, i, j, k, -m)) / dxyz(dir_t1)
         tangential_divergence_at_cell_fnl = tangential_divergence_at_cell_fnl + FD_D1(m, hs) * &
            (component_along_direction_fnl(q_gpu, ngc, b, var_t2, dir_t2, i, j, k,  m) - &
             component_along_direction_fnl(q_gpu, ngc, b, var_t2, dir_t2, i, j, k, -m)) / dxyz(dir_t2)
      enddo
      endfunction tangential_divergence_at_cell_fnl

      real(R8P) function normal_known_contribution_fnl(q_gpu, ngc, ni, nj, nk, b, face, i, j, k, hs, dxyz, var_n)
      !$acc routine seq
      !$omp declare target
      integer(I4P), intent(in) :: ngc, ni, nj, nk, b, face, i, j, k, hs, var_n
      real(R8P),    intent(in) :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
      real(R8P),    intent(in) :: dxyz(3)
      integer(I4P)             :: dir_n, m, depth

      dir_n = face_normal_direction_fnl(face)
      depth = normal_depth_from_cell_fnl(face=face, i=i, j=j, k=k, ni=ni, nj=nj, nk=nk)
      normal_known_contribution_fnl = 0._R8P

      select case(face)
      case(1, 3, 5)
         do m=1, hs
            normal_known_contribution_fnl = normal_known_contribution_fnl + FD_D1(m, hs) * &
               component_along_direction_fnl(q_gpu, ngc, b, var_n, dir_n, i, j, k,  m) / dxyz(dir_n)
         enddo
         do m=1, depth-1
            normal_known_contribution_fnl = normal_known_contribution_fnl - FD_D1(m, hs) * &
               component_along_direction_fnl(q_gpu, ngc, b, var_n, dir_n, i, j, k, -m) / dxyz(dir_n)
         enddo
      case(2, 4, 6)
         do m=1, depth-1
            normal_known_contribution_fnl = normal_known_contribution_fnl + FD_D1(m, hs) * &
               component_along_direction_fnl(q_gpu, ngc, b, var_n, dir_n, i, j, k,  m) / dxyz(dir_n)
         enddo
         do m=1, hs
            normal_known_contribution_fnl = normal_known_contribution_fnl - FD_D1(m, hs) * &
               component_along_direction_fnl(q_gpu, ngc, b, var_n, dir_n, i, j, k, -m) / dxyz(dir_n)
         enddo
      endselect
      endfunction normal_known_contribution_fnl

      integer(I4P) function normal_depth_from_cell_fnl(face, i, j, k, ni, nj, nk)
      !$acc routine seq
      !$omp declare target
      integer(I4P), intent(in) :: face, i, j, k, ni, nj, nk
      select case(face)
      case(1)
         normal_depth_from_cell_fnl = i
      case(2)
         normal_depth_from_cell_fnl = ni - i + 1_I4P
      case(3)
         normal_depth_from_cell_fnl = j
      case(4)
         normal_depth_from_cell_fnl = nj - j + 1_I4P
      case(5)
         normal_depth_from_cell_fnl = k
      case(6)
         normal_depth_from_cell_fnl = nk - k + 1_I4P
      case default
         normal_depth_from_cell_fnl = 0_I4P
      endselect
      endfunction normal_depth_from_cell_fnl

      real(R8P) function component_along_direction_fnl(q_gpu, ngc, b, var, dir, i, j, k, offset)
      !$acc routine seq
      !$omp declare target
      integer(I4P), intent(in) :: ngc, b, var, dir, i, j, k, offset
      real(R8P),    intent(in) :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
      select case(dir)
      case(1)
         component_along_direction_fnl = q_gpu(b, i + offset, j, k, var)
      case(2)
         component_along_direction_fnl = q_gpu(b, i, j + offset, k, var)
      case(3)
         component_along_direction_fnl = q_gpu(b, i, j, k + offset, var)
      case default
         component_along_direction_fnl = 0._R8P
      endselect
      endfunction component_along_direction_fnl
   endsubroutine set_boundary_conditions

   subroutine set_initial_conditions(self, is_restart)
   !< Set initial conditions of field.
   class(prism_fnl_object), intent(inout) :: self       !< The equation.
   logical,                 intent(in)    :: is_restart !< Branching sentinel for restart/non restart path.
   logical                                :: t0_solved  !< A t0 elliptic solve corrected the field.
   logical                                :: static_t0  !< The t0 D is the static equilibrium of the CFS layers.

   if (.not.is_restart) call self%ic%set_initial_conditions(physics=self%physics, field=self%adam%field, grid=self%adam%grid, &
                                                            q=self%q)
   if (.not.is_restart) call self%initialize_pic_time_zero()
   if (.not.is_restart .and. is_pic_model(self%physics%physical_model)) call self%sync_particle_number
   if (.not.is_restart .and. is_pic_model(self%physics%physical_model)) then
      if (trim(self%pic%current_weighting_model) == CONSERVING_CURRENT_WEIGHTING_MODEL) &
         call initialize_pic_conserving_current_time_zero(self=self)
   endif

   call self%initialize_coils
   call self%build_external_coils ! the split DC coils leave J_vec before the first stamp (at a restart too)
   if (self%coil%external_coils_number > 0_I4P) call fill_external_ghosts
   call self%coil_fnl%push_external(coil=self%coil)
   t0_solved = .false.
   static_t0 = .false. ; if (.not.is_restart) static_t0 = self%static_t0_applies()
   if (.not.is_restart) then
      call self%compute_coils_current_time_zero()
      ! PIC: each t0 elliptic solve can be switched off ([PIC] *_field_elliptic_initialization), the field then stays
      ! the IC one
      if (is_pic_model(self%physics%physical_model)) then
         if (self%pic%electric_field_elliptic_initialization .and. .not.static_t0) then
            call self%impose_pic_fields_time_zero(ivar=VAR_DX)
            t0_solved = .true.
         endif
      endif
      ! (the static start of the layers sets the magnetic field of the current too)
      if (.not.static_t0 .and. &
          (.not.is_pic_model(self%physics%physical_model) .or. self%pic%magnetic_field_elliptic_initialization)) then
         if (self%has_current_density()) then
            call self%impose_pic_fields_time_zero(ivar=VAR_BX)
            t0_solved = .true.
         endif
      endif
   endif

   call self%copy_cpu_gpu
   if (static_t0) then
      call start_layers_static
      t0_solved = .true.
   endif
   ! the t0 solves correct the interior cells only: refresh the ghosts as a stage does (exchange and boundary conditions;
   ! no coil re-stamp, the coil current is stamped already), before the t0 gather and diagnostics read them
   if (t0_solved) then
      call self%field_fnl%update_ghost_local_gpu(q_gpu=self%q_gpu)
      call self%field_fnl%update_ghost_mpi_gpu(comm_map_send_ptr_ghost=self%adam%maps%comm_map_send_ptr_ghost, &
                                               comm_map_recv_ptr_ghost=self%adam%maps%comm_map_recv_ptr_ghost, &
                                               q_gpu=self%q_gpu)
      call self%set_boundary_conditions(q_gpu=self%q_gpu)
   endif

   if (.not.is_restart) then
      call self%apply_fWL_correction(q_gpu=self%q_gpu, r=1._R8P) ! the t0 projection of the initial data, factor f
      if (is_pic_model(self%physics%physical_model)) then
         call dev_memcpy_from_device(bb=self%db5,ij=[1,5],tb=self%hb5,dst=self%q,src=self%q_gpu,buf=self%buf_5D_R8P)
         if (self%pic%matched_gather()) then
            ! coherent matched gather: P^T needs the virtual block (multi-block, multi-rank), so the t=0 gather runs on
            ! the device (the host twin is single-block, single-rank)
            call self%pic_fnl%copy_cpu_gpu(pic=self%pic, q_pic=self%q_pic, pic_fields=self%pic_fields)
            call self%pic_fnl%particle_cartesian_grid_index_dev(field_fnl=self%field_fnl, field=self%adam%field, &
                                                                grid=self%adam%grid, q_pic_gpu=self%pic_fnl%q_pic_gpu)
            if (self%external_fields%ef_type /= EF_TYPE_NONE) then
               call self%conserving_fnl%copy_field(src=self%q_gpu, dst=self%conserving_fnl%gather_gpu)
               call add_external_fields_dev(external_fields=self%external_fields, field_gpu=self%field_fnl, &
                                            dt=0._R8P, time=0._R8P, q_gpu=self%conserving_fnl%gather_gpu)
               call self%gather_pic_fields_dev(q_gpu=self%conserving_fnl%gather_gpu, q_pic_gpu=self%pic_fnl%q_pic_gpu)
            else
               call self%gather_pic_fields_dev(q_gpu=self%q_gpu, q_pic_gpu=self%pic_fnl%q_pic_gpu)
            endif
            call self%pic_fnl%copy_gpu_cpu(pic=self%pic, q_pic=self%q_pic, pic_fields=self%pic_fields)
            if (self%pic%problem_type == SINGLE_PARTICLE_TYPE_PROBLEM) call self%save_pic_self_force_diagnostic_time_zero()
         else
            call self%weight_pic_fields_time_zero()
            call self%pic_fnl%copy_cpu_gpu(pic=self%pic, q_pic=self%q_pic, pic_fields=self%pic_fields)
         endif
      endif
   endif
   contains
      subroutine start_layers_static
      !< [PIC] pml_static_t0: the t0 fields of the plasma and the auxiliary fields of the CFS layers in the state the layers
      !< hold with them (the solver of the removal at the planes): the static equilibrium of the charge, then, with the t0
      !< magnetic solve on, the part of first order in v/c (as the CPU). On the device, where the auxiliary fields are.
      real(R8P) :: inv_eps_scale, mu, t_solve, rho_max

      if (.not.self%removal_fnl%active) call build_removal_solver_dev(self)
      select case (self%physics%physical_model)
      case (ADIM_EM_PHYSICAL_MODEL, ADIM_PIC_PHYSICAL_MODEL)
         inv_eps_scale = 1._R8P ; mu = 1._R8P
      case default
         inv_eps_scale = 1._R8P / EPS0 ; mu = MU0
      endselect
      call self%removal_fnl%static_start(q_gpu=self%q_gpu, ngc=self%ngc, nv=self%nv, ni=self%ni, nj=self%nj, nk=self%nk, &
                                         pml_fnl=self%pml_fnl, inv_eps_scale=inv_eps_scale, t_solve=t_solve, &
                                         rho_max=rho_max)
      if (mpih%myrank == 0) call mpih%print_message('PIC: t0 field at the static equilibrium of the PML layers (FNL), '// &
                                                    'max|rho| '//trim(str(rho_max))//', solve '//trim(str(t_solve))//' s')
      if (.not.(self%pic%magnetic_field_elliptic_initialization .and. self%has_current_density())) return
      call self%removal_fnl%moving_start(q_gpu=self%q_gpu, ngc=self%ngc, ni=self%ni, nj=self%nj, nk=self%nk, &
                                         var_J=self%physics%var_Jx, pml_fnl=self%pml_fnl, inv_eps_scale=inv_eps_scale, mu=mu, &
                                         t_solve=t_solve)
      if (mpih%myrank == 0) call mpih%print_message('PIC: t0 magnetic field and first order in v/c of the PML layers (FNL), '// &
                                                    'solves '//trim(str(t_solve))//' s')
      endsubroutine start_layers_static

      subroutine fill_external_ghosts
      !< The ghost cells of the split DC coils field, as a stage fills those of B: exchange and boundary conditions on the
      !< device (they are linear in the field, so the ghosts of the total field are those of the evolved one plus these),
      !< in dq_gpu, free at initialization. The output interpolates the cells to the nodes with them.
      real(R8P), allocatable :: work(:,:,:,:,:) !< State-shaped work array (host).

      allocate(work, mold=self%q)
      work = 0._R8P
      work(VAR_BX:VAR_BZ,:,:,:,:) = self%coil%b_external
      call dev_memcpy_to_device(bb=self%db5,ij=[1,5],tb=self%hb5,dst=self%dq_gpu,src=work,buf=self%buf_5D_R8P)
      call self%field_fnl%update_ghost_local_gpu(q_gpu=self%dq_gpu)
      call self%field_fnl%update_ghost_mpi_gpu(comm_map_send_ptr_ghost=self%adam%maps%comm_map_send_ptr_ghost, &
                                               comm_map_recv_ptr_ghost=self%adam%maps%comm_map_recv_ptr_ghost, &
                                               q_gpu=self%dq_gpu)
      call self%set_boundary_conditions(q_gpu=self%dq_gpu)
      call dev_memcpy_from_device(bb=self%db5,ij=[1,5],tb=self%hb5,dst=work,src=self%dq_gpu,buf=self%buf_5D_R8P)
      self%coil%b_external = work(VAR_BX:VAR_BZ,:,:,:,:)
      work = 0._R8P ! dq_gpu back to zero
      call dev_memcpy_to_device(bb=self%db5,ij=[1,5],tb=self%hb5,dst=self%dq_gpu,src=work,buf=self%buf_5D_R8P)
      endsubroutine fill_external_ghosts
   endsubroutine set_initial_conditions

   subroutine update_ghost(self, q_gpu, step, s)
   !< Update ghost cells (intra-realm only).
   !<
   !< Inter-realm seam ghost cells are filled by the forest's Phase 2 seam
   !< exchange (between assemble and evaluate) via
   !< `fill_seam_from_peer_forest`, NOT here. The legacy
   !< `realm(:)` optional dummy and the
   !< `exchange_inter_realm_halos_forest` call have been retired by the
   !< agnostic-dummy seam redesign.
   class(prism_fnl_object), intent(inout)                   :: self            !< The equation.
   real(R8P),               intent(inout)                   :: q_gpu(1:,         &
                                                                     1-self%ngc:,&
                                                                     1-self%ngc:,&
                                                                     1-self%ngc:,&
                                                                     1:)       !< Conservative variables.
   integer(I4P),            intent(in),    optional         :: step            !< Step to be performed in async comp.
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
      if (do_local_update) call self%field_fnl%update_ghost_local_gpu(q_gpu=q_gpu)
                           call self%field_fnl%update_ghost_mpi_gpu(comm_map_send_ptr_ghost=self%adam%maps%comm_map_send_ptr_ghost, &
                                                                    comm_map_recv_ptr_ghost=self%adam%maps%comm_map_recv_ptr_ghost, &
                                                                    q_gpu=q_gpu, step=step)
   endif
   if (do_set_bc) call self%set_boundary_conditions(q_gpu=q_gpu)
   ! Trailing coil re-stamp, CPU-parity (issue #26 G2): the CPU update_ghost ends with an
   ! unconditional compute_coils_current, so q's J rows are analytic-fresh over the FULL
   ! extent (interiors + ghosts) after every ghost refresh -- the ghost machinery never
   ! has the last word on J. The call was dropped on FNL in the fWL resequencing (the `s`
   ! dummy survived as "API symmetry"); its absence left the committed q with a
   ! one-dt-lagged J interior and stale J ghosts. With a stage, the coils are stamped at its time, every form
   ! (SELAH's stage_time: the tableau's c, the two-register form's c; #134 L2).
   if (present(s)) then
      call self%compute_coils_current(q_gpu=q_gpu, gamm=self%ts%stage_time(s))
   else
      call self%compute_coils_current(q_gpu=q_gpu)
   endif
   endsubroutine update_ghost

   ! numerical methods, FDV operators
   subroutine compute_curl_fd_dev(self, ivar, q_gpu, curl_gpu)
   !< Compute curl of vector fields, div(q(ivar:ivar+2), using finite difference schemes.
   class(prism_fnl_object), intent(in)    :: self                                                !< The equation.
   integer(I4P),            intent(in)    :: ivar                                                !< Start index of variable of q.
   real(R8P),               intent(in)    :: q_gpu(   1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Field variables.
   real(R8P),               intent(inout) :: curl_gpu(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Curl.

   call  compute_curl_fd_dev_kernel(ni            = self%ni                  ,&
                                    nj            = self%nj                  ,&
                                    nk            = self%nk                  ,&
                                    ngc           = self%ngc                 ,&
                                    blocks_number = self%blocks_number       ,&
                                    ivar          = ivar                     ,&
                                    s1            = self%fdv_half_stencils(1),&
                                    dxyz_gpu      = self%field_fnl%dxyz_gpu  ,&
                                    q_gpu         = q_gpu                    ,&
                                    curl_gpu      = curl_gpu)
   contains
      subroutine compute_curl_fd_dev_kernel(ni,nj,nk,ngc,blocks_number, &
                                            ivar,s1,dxyz_gpu,q_gpu,curl_gpu)
      !< Compute curl, space operator, centered finite difference schemes, kernel device.
      integer(I4P), intent(in)    :: ni,nj,nk,ngc,blocks_number                          !< Grids dimensions.
      integer(I4P), intent(in)    :: ivar                                                !< Start index of variable of q.
      integer(I4P), intent(in)    :: s1                                                  !< Half FDV stencil length.
      real(R8P),    intent(in)    :: dxyz_gpu(1:,1:)                                     !< Delta cells GPU [nb,3].
      real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)                   !< Field cell centered variables.
      real(R8P),    intent(inout) :: curl_gpu(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Curl.
      integer(I4P)                :: i,j,k,b,s                                           !< Counter
      ! rank 1D stencil for computations on device that contiguos memory is mandatory
      real(R8P) :: qsx_y(1-s1:1+s1) !< Y component of vector field over the x stencil.
      real(R8P) :: qsx_z(1-s1:1+s1) !< Z component of vector field over the x stencil.
      real(R8P) :: qsy_x(1-s1:1+s1) !< X component of vector field over the y stencil.
      real(R8P) :: qsy_z(1-s1:1+s1) !< Z component of vector field over the y stencil.
      real(R8P) :: qsz_x(1-s1:1+s1) !< X component of vector field over the z stencil.
      real(R8P) :: qsz_y(1-s1:1+s1) !< Y component of vector field over the z stencil.
      real(R8P) :: dxyz_b(3)        !< Per-block deltas, PRIVATE copy (no strided-section temp: issue #26 G1.b).
      real(R8P) :: curl_(3)         !< Curl, PRIVATE result buffer (no strided-section OUT temp: issue #26 G1.b).

      !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(dxyz_gpu,q_gpu,curl_gpu) &
      !$acc& firstprivate(ni,nj,nk,blocks_number,ivar,s1)                                        &
      !$acc& private(qsx_y,qsx_z,qsy_x,qsy_z,qsz_x,qsz_y,dxyz_b,curl_)
      !$omp OMPLOOP collapse(4) DEVICEPTR(dxyz_gpu,q_gpu,curl_gpu) &
      !$omp& firstprivate(ni,nj,nk,blocks_number,ivar,s1) &
      !$omp& private(qsx_y,qsx_z,qsy_x,qsy_z,qsz_x,qsz_y,dxyz_b,curl_)
      do k=1,nk
      do j=1,nj
      do i=1,ni
      do b=1,blocks_number
         ! hoist per-block deltas into a PRIVATE vector and return the curl through a PRIVATE
         ! buffer (issue #26 G1.b, rule from #22 F1-bis): both the strided IN section
         ! dxyz_gpu(b,1:3) and the strided OUT section curl_gpu(b,i,j,k,ivar:) materialize
         ! compiler temporaries that are NOT privatized -- threads race on them; benign on
         ! uniform grids, live at 2:1 level mixes. This kernel runs on mixed-level AMR
         ! topologies (curl field saves, coil diagnostics).
         dxyz_b(1) = dxyz_gpu(b,1) ; dxyz_b(2) = dxyz_gpu(b,2) ; dxyz_b(3) = dxyz_gpu(b,3)
         !$acc loop seq
         do s=1-s1, 1+s1
            qsx_y(s) = q_gpu(b,i+s-1,j    ,k    ,ivar+1)
            qsx_z(s) = q_gpu(b,i+s-1,j    ,k    ,ivar+2)
            qsy_x(s) = q_gpu(b,i    ,j+s-1,k    ,ivar+0)
            qsy_z(s) = q_gpu(b,i    ,j+s-1,k    ,ivar+2)
            qsz_x(s) = q_gpu(b,i    ,j    ,k+s-1,ivar+0)
            qsz_y(s) = q_gpu(b,i    ,j    ,k+s-1,ivar+1)
         enddo
         call gideon_fd_curl_c(order=2*s1, vy_x=qsx_y(1-s1:1+s1), vz_x=qsx_z(1-s1:1+s1), vx_y=qsy_x(1-s1:1+s1), &
                               vz_y=qsy_z(1-s1:1+s1), vx_z=qsz_x(1-s1:1+s1), vy_z=qsz_y(1-s1:1+s1), dxyz=dxyz_b, &
                               c=curl_)
         curl_gpu(b,i,j,k,ivar+0) = curl_(1)
         curl_gpu(b,i,j,k,ivar+1) = curl_(2)
         curl_gpu(b,i,j,k,ivar+2) = curl_(3)
      enddo
      enddo
      enddo
      enddo
      endsubroutine compute_curl_fd_dev_kernel
   endsubroutine compute_curl_fd_dev

   subroutine compute_curl_fv_dev(self, ivar, q_gpu, curl_gpu)
   !< Compute curl of vector fields, div(q(ivar:ivar+2), using finite volume schemes.
   class(prism_fnl_object), intent(in)    :: self                                                !< The equation.
   integer(I4P),            intent(in)    :: ivar                                                !< Start index of variable of q.
   real(R8P),               intent(in)    :: q_gpu(   1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Field variables.
   real(R8P),               intent(inout) :: curl_gpu(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Curl.
   integer(I4P)                           :: i,j,k,b                                             !< Counter.

   associate(ni=>self%ni,nj=>self%nj,nk=>self%nk,ngc=>self%ngc,blocks_number=>self%blocks_number,dxyz_gpu=>self%field_fnl%dxyz_gpu,&
             hs=>self%fdv_half_stencils(1))

   endassociate
   endsubroutine compute_curl_fv_dev

   subroutine compute_derivative1_fd_dev(self, dir, ivar, q_gpu, dq_ds_gpu)
   !< Compute derivative1 of scalar fields, dq(ivar)/ds, using finite difference schemes.
   class(prism_fnl_object), intent(in)    :: self                                              !< The equation.
   integer(I4P),            intent(in)    :: dir                                               !< Direction, 1=X, 2=Y, 3=Z.
   integer(I4P),            intent(in)    :: ivar                                              !< Start index of variable of q.
   real(R8P),               intent(in)    :: q_gpu(1:, 1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Field variables.
   real(R8P),               intent(inout) :: dq_ds_gpu(1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Derivative1, dq/ds.
   integer(I4P)                           :: i,j,k,b                                           !< Counter.
   integer(I4P)                           :: is,js,ks                                          !< Stencils.

   associate(ni=>self%ni,nj=>self%nj,nk=>self%nk,ngc=>self%ngc,blocks_number=>self%blocks_number,dxyz_gpu=>self%field_fnl%dxyz_gpu,&
             hs=>self%fdv_half_stencils(1))

   endassociate
   endsubroutine compute_derivative1_fd_dev

   subroutine compute_derivative1_fv_dev(self, dir, ivar, q_gpu, dq_ds_gpu)
   !< Compute derivative1 of scalar fields, dq(ivar)/ds, using finite volume schemes.
   class(prism_fnl_object), intent(in)    :: self                                              !< The equation.
   integer(I4P),            intent(in)    :: dir                                               !< Direction, 1=X, 2=Y, 3=Z.
   integer(I4P),            intent(in)    :: ivar                                              !< Start index of variable of q.
   real(R8P),               intent(in)    :: q_gpu(1:, 1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Field variables.
   real(R8P),               intent(inout) :: dq_ds_gpu(1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Derivative1, dq/ds.
   integer(I4P)                           :: i,j,k,b                                           !< Counter.
   integer(I4P)                           :: is,js,ks                                          !< Stencils.

   associate(ni=>self%ni,nj=>self%nj,nk=>self%nk,ngc=>self%ngc,blocks_number=>self%blocks_number,dxyz_gpu=>self%field_fnl%dxyz_gpu,&
             hs=>self%fdv_half_stencils(1))

   endassociate
   endsubroutine compute_derivative1_fv_dev

   subroutine compute_derivative2_fd_dev(self, dir, ivar, q_gpu, d2q_ds2_gpu)
   !< Compute derivative2 of scalar fields, d2q(ivar)/ds2, using finite difference schemes.
   class(prism_fnl_object), intent(in)    :: self                                                !< The equation.
   integer(I4P),            intent(in)    :: dir                                                 !< Direction, 1=X, 2=Y, 3=Z.
   integer(I4P),            intent(in)    :: ivar                                                !< Start index of variable of q.
   real(R8P),               intent(in)    :: q_gpu(1:, 1-self%ngc:,1-self%ngc:,1-self%ngc:,1:)   !< Field variables.
   real(R8P),               intent(inout) :: d2q_ds2_gpu(1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Derivative2, d2q/ds2.
   integer(I4P)                           :: i,j,k,b                                             !< Counter.
   integer(I4P)                           :: is,js,ks                                            !< Stencils.

   associate(ni=>self%ni,nj=>self%nj,nk=>self%nk,ngc=>self%ngc,blocks_number=>self%blocks_number,dxyz_gpu=>self%field_fnl%dxyz_gpu,&
             hs=>self%fdv_half_stencils(1))

   endassociate
   endsubroutine compute_derivative2_fd_dev

   subroutine compute_derivative2_fv_dev(self, dir, ivar, q_gpu, d2q_ds2_gpu)
   !< Compute derivative2 of scalar fields, d2q(ivar)/ds2, using finite volume schemes.
   class(prism_fnl_object), intent(in)    :: self                                                !< The equation.
   integer(I4P),            intent(in)    :: dir                                                 !< Direction, 1=X, 2=Y, 3=Z.
   integer(I4P),            intent(in)    :: ivar                                                !< Start index of variable of q.
   real(R8P),               intent(in)    :: q_gpu(1:, 1-self%ngc:,1-self%ngc:,1-self%ngc:,1:)   !< Field variables.
   real(R8P),               intent(inout) :: d2q_ds2_gpu(1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Derivative2, d2q/ds2.
   integer(I4P)                           :: i,j,k,b                                             !< Counter.
   integer(I4P)                           :: is,js,ks                                            !< Stencils.

   associate(ni=>self%ni,nj=>self%nj,nk=>self%nk,ngc=>self%ngc,blocks_number=>self%blocks_number,dxyz_gpu=>self%field_fnl%dxyz_gpu,&
             hs=>self%fdv_half_stencils(1))

   endassociate
   endsubroutine compute_derivative2_fv_dev

   subroutine compute_derivative4_fd_dev(self, dir, ivar, q_gpu, d4q_ds4_gpu)
   !< Compute derivative4 of scalar fields, d4q(ivar)/ds4, using finite difference schemes.
   class(prism_fnl_object), intent(in)    :: self                                                !< The equation.
   integer(I4P),            intent(in)    :: dir                                                 !< Direction, 1=X, 2=Y, 3=Z.
   integer(I4P),            intent(in)    :: ivar                                                !< Start index of variable of q.
   real(R8P),               intent(in)    :: q_gpu(1:, 1-self%ngc:,1-self%ngc:,1-self%ngc:,1:)   !< Field variables.
   real(R8P),               intent(inout) :: d4q_ds4_gpu(1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Derivative4, d4q/ds4.
   integer(I4P)                           :: i,j,k,b                                             !< Counter.
   integer(I4P)                           :: is,js,ks                                            !< Stencils.

   associate(ni=>self%ni,nj=>self%nj,nk=>self%nk,ngc=>self%ngc,blocks_number=>self%blocks_number,dxyz_gpu=>self%field_fnl%dxyz_gpu,&
             hs=>self%fdv_half_stencils(1))

   endassociate
   endsubroutine compute_derivative4_fd_dev

   subroutine compute_divergence_fd_dev(self, ivar, ovar, q_gpu, divergence_gpu, maxdiv)
   !< Compute divergence of vector fields, div(q(ivar:ivar+2), using finite difference schemes.
   !< Directly computes divergence from transposed GPU layout (b,i,j,k,v).
   class(prism_fnl_object), intent(in)            :: self                                                      !< The equation.
   integer(I4P),            intent(in)            :: ivar
                                                                                                               !< Start index of
                                                                                                               !< field of q.
   integer(I4P),            intent(in)            :: ovar
                                                                                                               !< Output index in
                                                                                                               !< div.
   real(R8P),               intent(in)            :: q_gpu(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:)          !< Field variables.
   real(R8P),               intent(inout)         :: divergence_gpu(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Divergence.
   real(R8P),               intent(out), optional :: maxdiv
                                                                                                               !< Max divergence,
                                                                                                               !< for checking.

   call  compute_divergence_fd_dev_kernel(ni             = self%ni                  ,&
                                          nj             = self%nj                  ,&
                                          nk             = self%nk                  ,&
                                          ngc            = self%ngc                 ,&
                                          blocks_number  = self%blocks_number       ,&
                                          ivar           = ivar                     ,&
                                          ovar           = ovar                     ,&
                                          s1             = self%fdv_half_stencils(1),&
                                          dxyz_gpu       = self%field_fnl%dxyz_gpu       ,&
                                          q_gpu          = q_gpu                    ,&
                                          divergence_gpu = divergence_gpu           ,&
                                          maxdiv         = maxdiv)
   contains
      subroutine compute_divergence_fd_dev_kernel(ni,nj,nk,ngc,blocks_number, &
                                                  ivar,ovar,s1,dxyz_gpu,q_gpu,divergence_gpu,maxdiv)
      !< Compute divergence, centered finite difference schemes, kernel device.
      integer(I4P), intent(in)              :: ni,nj,nk,ngc,blocks_number                                !< Grids dimensions.
      integer(I4P), intent(in)              :: ivar
                                                                                                         !< Start index of variable
                                                                                                         !< of q.
      integer(I4P), intent(in)              :: ovar                                                      !< Output index in div.
      integer(I4P), intent(in)              :: s1                                                        !< Half FDV stencil length.
      real(R8P),    intent(in)              :: dxyz_gpu(1:,1:)                                           !< Delta cells GPU [nb,3].
      real(R8P),    intent(in)              :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
                                                                                                         !< Field cell centered
                                                                                                         !< variables.
      real(R8P),    intent(inout)           :: divergence_gpu(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Divergence.
      real(R8P),    intent(out), optional   :: maxdiv
                                                                                                         !< Max divergence, for
                                                                                                         !< checking.
      integer(I4P)                          :: i,j,k,b,s                                                 !< Counter
      ! rank 1D stencil for computations on device that contiguos memory is mandatory
      real(R8P) :: qsx(1-s1:1+s1) !< X component of vector field over the x stencil.
      real(R8P) :: qsy(1-s1:1+s1) !< Y component of vector field over the y stencil.
      real(R8P) :: qsz(1-s1:1+s1) !< Z component of vector field over the z stencil.
      real(R8P) :: dxyz_b(3)      !< Per-block deltas, PRIVATE copy (no strided-section temp: issue #26 G1.b).
      real(R8P) :: maxdiv_

      maxdiv_ = -huge(1._R8P)
      !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(dxyz_gpu,q_gpu,divergence_gpu) &
      !$acc& firstprivate(ivar,ovar,s1)                                                                &
      !$acc& private(qsx,qsy,qsz,dxyz_b) reduction(max: maxdiv_)
      !$omp OMPLOOP collapse(4) DEVICEPTR(dxyz_gpu,q_gpu,divergence_gpu) &
      !$omp& firstprivate(ivar,ovar,s1) &
      !$omp& private(qsx,qsy,qsz,dxyz_b) reduction(max: maxdiv_)
      do k=1,nk
      do j=1,nj
      do i=1,ni
      do b=1,blocks_number
         ! hoist per-block deltas into a PRIVATE vector (issue #26 G1.b, rule from #22 F1-bis):
         ! passing the strided section dxyz_gpu(b,1:3) materializes a compiler temporary that
         ! is NOT privatized -- threads race on it; benign on uniform grids (equal values),
         ! live at 2:1 level mixes. This kernel runs on mixed-level AMR topologies (div(J)
         ! diagnostics, divergence field saves).
         dxyz_b(1) = dxyz_gpu(b,1) ; dxyz_b(2) = dxyz_gpu(b,2) ; dxyz_b(3) = dxyz_gpu(b,3)
         !$acc loop seq
         do s=1-s1, 1+s1
            qsx(s) = q_gpu(b,i+s-1,j    ,k    ,ivar+0)
            qsy(s) = q_gpu(b,i    ,j+s-1,k    ,ivar+1)
            qsz(s) = q_gpu(b,i    ,j    ,k+s-1,ivar+2)
         enddo
         call gideon_fd_divergence_c(order=2*s1, vx_x=qsx(1-s1:1+s1), vy_y=qsy(1-s1:1+s1), vz_z=qsz(1-s1:1+s1), &
                                     dxyz=dxyz_b, div=divergence_gpu(b,i,j,k,ovar))
         maxdiv_ = max(maxdiv_, abs(divergence_gpu(b,i,j,k,ovar)))
      enddo
      enddo
      enddo
      enddo
      if (present(maxdiv)) maxdiv = maxdiv_
      endsubroutine compute_divergence_fd_dev_kernel
   endsubroutine compute_divergence_fd_dev

   subroutine compute_divergence_fv_dev(self, ivar, ovar, q_gpu, divergence_gpu, maxdiv)
   !< Compute divergence of vector fields, div(q(ivar:ivar+2), using finite volume schemes.
   !< Directly computes divergence from transposed GPU layout (b,i,j,k,v).
   class(prism_fnl_object), intent(in)            :: self                                                      !< The equation.
   integer(I4P),            intent(in)            :: ivar
                                                                                                               !< Start index of
                                                                                                               !< field of q.
   integer(I4P),            intent(in)            :: ovar
                                                                                                               !< Output index in
                                                                                                               !< divergence.
   real(R8P),               intent(in)            :: q_gpu(1:,      1-self%ngc:,1-self%ngc:,1-self%ngc:,1:)    !< Field variables.
   real(R8P),               intent(inout)         :: divergence_gpu(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Divergence.
   real(R8P),               intent(out), optional :: maxdiv
                                                                                                               !< Max divergence,
                                                                                                               !< for checking.
   integer(I4P)                                   :: i,j,k,b,m                                                 !< Counter.
   real(R8P)                                      :: div_x, div_y, div_z
                                                                                                               !< Partial
                                                                                                               !< derivatives.
   real(R8P)                                      :: q_line(1-4:1+4)
                                                                                                               !< 1D stencil for
                                                                                                               !< reconstruction.
   real(R8P)                                      :: ql, qr
                                                                                                               !< Left/right
                                                                                                               !< reconstructions.

   associate(ni=>self%ni,nj=>self%nj,nk=>self%nk,ngc=>self%ngc,blocks_number=>self%blocks_number,dxyz_gpu=>self%field_fnl%dxyz_gpu,&
             hs=>self%fdv_half_stencils(1))

   endassociate
   endsubroutine compute_divergence_fv_dev

   subroutine compute_gradient_fd_dev(self, ivar, q_gpu, gradient_gpu)
   !< Compute gradient of scalar variable q(ivar), finite difference schemes.
   class(prism_fnl_object), intent(in)    :: self                                                    !< The equation.
   integer(I4P),            intent(in)    :: ivar                                                    !< Index of scalar var of q.
   real(R8P),               intent(in)    :: q_gpu(       1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Field variables.
   real(R8P),               intent(inout) :: gradient_gpu(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Gradient.
   integer(I4P)                           :: i, j, k, b                                              !< Counter.

   associate(ni=>self%ni,nj=>self%nj,nk=>self%nk,ngc=>self%ngc,blocks_number=>self%blocks_number,dxyz_gpu=>self%field_fnl%dxyz_gpu,&
             hs=>self%fdv_half_stencils(1))

   endassociate
   endsubroutine compute_gradient_fd_dev

   subroutine compute_gradient_fv_dev(self, ivar, q_gpu, gradient_gpu)
   !< Compute gradient of scalar variable q(ivar), finite volume schemes.
   class(prism_fnl_object), intent(in)    :: self                                                    !< The equation.
   integer(I4P),            intent(in)    :: ivar                                                    !< Index of scalar var of q.
   real(R8P),               intent(in)    :: q_gpu(       1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Field variables.
   real(R8P),               intent(inout) :: gradient_gpu(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Gradient.
   integer(I4P)                           :: i, j, k, b                                              !< Counter.

   associate(ni=>self%ni,nj=>self%nj,nk=>self%nk,ngc=>self%ngc,blocks_number=>self%blocks_number,dxyz_gpu=>self%field_fnl%dxyz_gpu,&
             hs=>self%fdv_half_stencils(1))

   endassociate
   endsubroutine compute_gradient_fv_dev

   subroutine compute_laplacian_fd_dev(self, ivar, q_gpu, laplacian_gpu)
   !< Compute laplacian of scalar variable q(ivar), finite difference schemes.
   class(prism_fnl_object), intent(in)    :: self                                                  !< The equation.
   integer(I4P),            intent(in)    :: ivar                                                  !< Index of scalar variable of q.
   real(R8P),               intent(in)    :: q_gpu(     1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Field variables.
   real(R8P),               intent(inout) :: laplacian_gpu(1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Gradient.
   integer(I4P)                           :: i, j, k, b                                            !< Counter.

   associate(ni=>self%ni,nj=>self%nj,nk=>self%nk,ngc=>self%ngc,blocks_number=>self%blocks_number,dxyz_gpu=>self%field_fnl%dxyz_gpu,&
             hs=>self%fdv_half_stencils(2))

   endassociate
   endsubroutine compute_laplacian_fd_dev

   subroutine compute_laplacian_fv_dev(self, ivar, q_gpu, laplacian_gpu)
   !< Compute laplacian of scalar variable q(ivar), finite volume schemes.
   class(prism_fnl_object), intent(in)    :: self                                                  !< The equation.
   integer(I4P),            intent(in)    :: ivar                                                  !< Index of scalar variable of q.
   real(R8P),               intent(in)    :: q_gpu(     1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Field variables.
   real(R8P),               intent(inout) :: laplacian_gpu(1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Gradient.
   integer(I4P)                           :: i, j, k, b                                            !< Counter.

   associate(ni=>self%ni,nj=>self%nj,nk=>self%nk,ngc=>self%ngc,blocks_number=>self%blocks_number,dxyz_gpu=>self%field_fnl%dxyz_gpu,&
             hs=>self%fdv_half_stencils(2))

   endassociate
   endsubroutine compute_laplacian_fv_dev

   ! numerical methods, space operators
   subroutine compute_residuals_fd_centered_dev(self, q_gpu, dq_gpu, s, flux_register)
   !< Compute residuals of equation, space operator, centered finite difference schemes.
   class(prism_fnl_object), intent(inout)                :: self       !< The equation.
   real(R8P),               intent(inout)                :: q_gpu(1:,         &
                                                                  1-self%ngc:,&
                                                                  1-self%ngc:,&
                                                                  1-self%ngc:,&
                                                                  1:)  !< Conservative variables.
   real(R8P),               intent(inout)                :: dq_gpu(1:,         &
                                                                   1-self%ngc:,&
                                                                   1-self%ngc:,&
                                                                   1-self%ngc:,&
                                                                   1:) !< Residuals.
   integer(I4P),            intent(in),    optional      :: s          !< Stage counter.
   class(flux_register_object), intent(inout), optional  :: flux_register !< Forest's flux register (interface parity; the
                                                                          !< FD path does not accumulate seam fluxes).

   if (present(flux_register)) continue ! FV-only machinery; accepted for interface conformance
   ! A rank that owns no block of this realm calls the ghost update too, as on the CPU. Until #156 L1 the update was
   ! collective (two MPI_Barrier in update_ghost_mpi_gpu) and skipping it hung the others (issue #52); it no longer is,
   ! and the call stays: it posts nothing and returns.
   if (present(s)) then
      call self%update_ghost(q_gpu=q_gpu, s=s)
   else
      call self%update_ghost(q_gpu=q_gpu)
   endif
   if (self%blocks_number > 0) then
      !call self%apply_fwl_correction(q_gpu=q_gpu)
      select case(self%fd_residual_variant)
      case(FD_RESIDUAL_VARIANT_PLAIN)
         call fd_centered_plain_dev_kernel(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                       &
                                           blocks_number=self%blocks_number,                                       &
                                           var_jx=self%physics%var_jx, var_jy=self%physics%var_jy,                 &
                                           var_jz=self%physics%var_jz, s1=self%fdv_half_stencils(1),               &
                                           inv_mu_scale=self%fd_inv_mu_scale, inv_eps_scale=self%fd_inv_eps_scale, &
                                           dxyz_gpu=self%field_fnl%dxyz_gpu, q_gpu=q_gpu, dq_gpu=dq_gpu)
      case(FD_RESIDUAL_VARIANT_PHI)
         call fd_centered_phi_dev_kernel(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                           &
                                         blocks_number=self%blocks_number,                                           &
                                         var_jx=self%physics%var_jx, var_jy=self%physics%var_jy,                     &
                                         var_jz=self%physics%var_jz, s1=self%fdv_half_stencils(1),                   &
                                         inv_mu_scale=self%fd_inv_mu_scale, inv_eps_scale=self%fd_inv_eps_scale,     &
                                         chi_wave=self%fd_chi_wave, alpha=self%fd_alpha_damp, &
                                         ivar_phi=self%fd_ivar_phi, rho_ivar=self%nv, &
                                         use_rho=merge(1_I4P, 0_I4P, is_pic_model(self%physics%physical_model)), &
                                         dxyz_gpu=self%field_fnl%dxyz_gpu, q_gpu=q_gpu, dq_gpu=dq_gpu)
      case(FD_RESIDUAL_VARIANT_PSI)
         call fd_centered_psi_dev_kernel(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                           &
                                         blocks_number=self%blocks_number,                                           &
                                         var_jx=self%physics%var_jx, var_jy=self%physics%var_jy,                     &
                                         var_jz=self%physics%var_jz, s1=self%fdv_half_stencils(1),                   &
                                         inv_mu_scale=self%fd_inv_mu_scale, inv_eps_scale=self%fd_inv_eps_scale,     &
                                         chi_wave=self%fd_chi_wave, alpha=self%fd_alpha_damp, &
                                         ivar_psi=self%fd_ivar_psi, dxyz_gpu=self%field_fnl%dxyz_gpu, q_gpu=q_gpu, dq_gpu=dq_gpu)
      case(FD_RESIDUAL_VARIANT_PHI_PSI)
         call fd_centered_phi_psi_dev_kernel(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                           &
                                             blocks_number=self%blocks_number,                                           &
                                             var_jx=self%physics%var_jx, var_jy=self%physics%var_jy,                     &
                                             var_jz=self%physics%var_jz, s1=self%fdv_half_stencils(1),                   &
                                             inv_mu_scale=self%fd_inv_mu_scale, inv_eps_scale=self%fd_inv_eps_scale,     &
                                             chi_wave=self%fd_chi_wave, alpha=self%fd_alpha_damp, &
                                             ivar_phi=self%fd_ivar_phi, ivar_psi=self%fd_ivar_psi, &
                                             rho_ivar=self%nv, &
                                             use_rho=merge(1_I4P, 0_I4P, is_pic_model(self%physics%physical_model)), &
                                             dxyz_gpu=self%field_fnl%dxyz_gpu, q_gpu=q_gpu, dq_gpu=dq_gpu)
      case default
         call mpih%error_stop(msg=': unknown FD residual variant in FNL backend')
      end select
      if (self%pml_fnl%enabled) call self%apply_pml_fd_centered_ade_dev(q_gpu=q_gpu, dq_gpu=dq_gpu, s=s)
   endif
   contains
      subroutine compute_residuals_fd_centered_dev_kernel(ni, nj, nk, ngc, blocks_number,             &
                                                          var_Jx, var_Jy, var_Jz, nv_c, chi, alpha, s1, &
                                                          dxyz_gpu, q_gpu, dq_gpu)
      !< Compute residuals of equation, space operator, centered finite difference schemes, kernel device.
      integer(I4P), intent(in)    :: ni,nj,nk,ngc,blocks_number         !< Grids dimensions.
      integer(I4P), intent(in)    :: var_jx,var_jy,var_jz               !< Indexes of J_vec variables.
      integer(I4P), intent(in)    :: nv_c                               !< Number of conservative variables.
      real(R8P),    intent(in)    :: chi                                !< Hyperbolic correction speed.
      real(R8P),    intent(in)    :: alpha                              !< Optional GLM damping rate for phi/psi.
      integer(I4P), intent(in)    :: s1                                 !< Half FDV stencil length.
      real(R8P),    intent(in)    :: dxyz_gpu(1:,1:)                    !< Delta cells GPU [nb,3].
      real(R8P),    intent(in)    :: q_gpu( 1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Field cell centered variables.
      real(R8P),    intent(inout) :: dq_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Residuals.
      integer(I4P)                :: i,j,k,b,s                          !< Counter
      real(R8P)                   :: curlD(3), curlB(3)                 !< Residuals components.
      real(R8P)                   :: divergenceD, divergenceB           !< Divergence for hyperbolic correction.
      real(R8P)   			   	 :: gradphi(3), gradpsi(3) 	         !< Gradient for hyperbolic correction.
      real(R8P)   			   	 :: dxyz_b(3) 	                     !< Per-block deltas, PRIVATE copy (no strided-section temp).
      ! rank 1D stencil for curl computations on device that contiguos memory is mandatory
      real(R8P) :: qsx_y(1-GIDEON_S_MAX:1+GIDEON_S_MAX) !< Y component of vector field over the x stencil.
      real(R8P) :: qsx_z(1-GIDEON_S_MAX:1+GIDEON_S_MAX) !< Z component of vector field over the x stencil.
      real(R8P) :: qsy_x(1-GIDEON_S_MAX:1+GIDEON_S_MAX) !< X component of vector field over the y stencil.
      real(R8P) :: qsy_z(1-GIDEON_S_MAX:1+GIDEON_S_MAX) !< Z component of vector field over the y stencil.
      real(R8P) :: qsz_x(1-GIDEON_S_MAX:1+GIDEON_S_MAX) !< X component of vector field over the z stencil.
      real(R8P) :: qsz_y(1-GIDEON_S_MAX:1+GIDEON_S_MAX) !< Y component of vector field over the z stencil.
      ! rank 1D stencil for divergence computations on device that contiguos memory is mandatory
      real(R8P) :: qsx_x(1-GIDEON_S_MAX:1+GIDEON_S_MAX) !< X component of vector field over the x stencil.
      real(R8P) :: qsy_y(1-GIDEON_S_MAX:1+GIDEON_S_MAX) !< Y component of vector field over the y stencil.
      real(R8P) :: qsz_z(1-GIDEON_S_MAX:1+GIDEON_S_MAX) !< Z component of vector field over the z stencil.

      if (self%physics%physical_model == EM_PHYSICAL_MODEL .or.  is_pic_model(self%physics%physical_model)) then
		   if (self%numerics%div_corr_var == DIV_CORR_VAR_HYPER .and. &
            self%numerics%constrained_transport_D .and. &
		      .not.self%numerics%constrained_transport_B) then
            ! RHS:
            ! dD/dt = curl(B/MU0) - grad(phi) - J
            ! dB/dt = -curl(D/EPS0)
            ! dphi/dt = -ch^2*div(D)
            !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(dxyz_gpu,q_gpu,dq_gpu) &
            !$acc& firstprivate(var_jx,var_jy,var_jz,nv_c,chi,alpha,s1)                              &
            !$acc& private(curlD,curlB,qsx_y,qsx_z,qsy_x,qsy_z,qsz_x,qsz_y,                          &
            !$acc&         qsx_x,qsy_y,qsz_z,divergenceD,gradphi,dxyz_b)
            !$omp OMPLOOP collapse(4) DEVICEPTR(dxyz_gpu,q_gpu,dq_gpu) &
            !$omp& firstprivate(var_jx,var_jy,var_jz,nv_c,chi,alpha,s1) &
            !$omp& private(curlD,curlB,qsx_y,qsx_z,qsy_x,qsy_z,qsz_x,qsz_y, &
            !$omp&         qsx_x,qsy_y,qsz_z,divergenceD,gradphi,dxyz_b)
            do k=1,nk
            do j=1,nj
            do i=1,ni
            do b=1,blocks_number
               ! per-block deltas -> PRIVATE copy (issue #26 G1.c; rationale at the plain-EM branch of this kernel)
               dxyz_b(1) = dxyz_gpu(b,1) ; dxyz_b(2) = dxyz_gpu(b,2) ; dxyz_b(3) = dxyz_gpu(b,3)
               !$acc loop seq
               do s=1-s1, 1+s1
                  qsx_y(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_DY)
                  qsx_z(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_DZ)
                  qsy_x(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_DX)
                  qsy_z(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_DZ)
                  qsz_x(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_DX)
                  qsz_y(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_DY)
               enddo
               call gideon_fd_curl_c(order=2*s1, vy_x=qsx_y(1-s1:1+s1), vz_x=qsx_z(1-s1:1+s1), vx_y=qsy_x(1-s1:1+s1), &
                                     vz_y=qsy_z(1-s1:1+s1), vx_z=qsz_x(1-s1:1+s1), vy_z=qsz_y(1-s1:1+s1), dxyz=dxyz_b, &
                                     c=curlD)
               !$acc loop seq
               do s=1-s1, 1+s1
                  qsx_y(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_BY)
                  qsx_z(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_BZ)
                  qsy_x(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_BX)
                  qsy_z(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_BZ)
                  qsz_x(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_BX)
                  qsz_y(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_BY)
               enddo
               call gideon_fd_curl_c(order=2*s1, vy_x=qsx_y(1-s1:1+s1), vz_x=qsx_z(1-s1:1+s1), vx_y=qsy_x(1-s1:1+s1), &
                                     vz_y=qsy_z(1-s1:1+s1), vx_z=qsz_x(1-s1:1+s1), vy_z=qsz_y(1-s1:1+s1), dxyz=dxyz_b, &
                                     c=curlB)
               !$acc loop seq
               do s=1-s1, 1+s1
                  qsx_x(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_DX)
                  qsy_y(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_DY)
                  qsz_z(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_DZ)
               enddo
               call gideon_fd_divergence_c(order=2*s1, vx_x=qsx_x(1-s1:1+s1), vy_y=qsy_y(1-s1:1+s1), &
                                           vz_z=qsz_z(1-s1:1+s1), dxyz=dxyz_b, div=divergenceD)
               !$acc loop seq
               do s=1-s1,1+s1
                  qsx_x(s) = q_gpu(b,i+s-1,j    ,k    ,nv_c)
                  qsy_y(s) = q_gpu(b,i    ,j+s-1,k    ,nv_c)
                  qsz_z(s) = q_gpu(b,i    ,j    ,k+s-1,nv_c)
               enddo
               call gideon_fd_gradient_c(order=2*s1, qx=qsx_x(1-s1:1+s1), qy=qsy_y(1-s1:1+s1), qz=qsz_z(1-s1:1+s1), &
                                         dxyz=dxyz_b, g=gradphi)

               dq_gpu(b,i,j,k,VAR_DX) =  curlB(1)/MU0 - gradphi(1) - q_gpu(b,i,j,k,var_Jx)
               dq_gpu(b,i,j,k,VAR_DY) =  curlB(2)/MU0 - gradphi(2) - q_gpu(b,i,j,k,var_Jy)
               dq_gpu(b,i,j,k,VAR_DZ) =  curlB(3)/MU0 - gradphi(3) - q_gpu(b,i,j,k,var_Jz)
               dq_gpu(b,i,j,k,VAR_BX) = -curlD(1)/EPS0
               dq_gpu(b,i,j,k,VAR_BY) = -curlD(2)/EPS0
               dq_gpu(b,i,j,k,VAR_BZ) = -curlD(3)/EPS0
               dq_gpu(b,i,j,k,nv_c) = -(chi*C0)**2*divergenceD - alpha * q_gpu(b,i,j,k,nv_c)
            enddo
            enddo
            enddo
            enddo
		   elseif (self%numerics%div_corr_var == DIV_CORR_VAR_HYPER .and. &
                 .not.self%numerics%constrained_transport_D .and.       &
		           self%numerics%constrained_transport_B) then
            ! RHS:
            ! dD/dt = curl(B/MU0) - J
            ! dB/dt = -curl(D/EPS0) -grad(psi)
            ! dpsi/dt = -ch^2*div(B)
            !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(dxyz_gpu,q_gpu,dq_gpu) &
            !$acc& firstprivate(var_jx,var_jy,var_jz,nv_c,chi,alpha,s1)                              &
            !$acc& private(curlD,curlB,qsx_y,qsx_z,qsy_x,qsy_z,qsz_x,qsz_y,                          &
            !$acc&         qsx_x,qsy_y,qsz_z,divergenceB,gradpsi,dxyz_b)
            !$omp OMPLOOP collapse(4) DEVICEPTR(dxyz_gpu,q_gpu,dq_gpu) &
            !$omp& firstprivate(var_jx,var_jy,var_jz,nv_c,chi,alpha,s1) &
            !$omp& private(curlD,curlB,qsx_y,qsx_z,qsy_x,qsy_z,qsz_x,qsz_y, &
            !$omp&         qsx_x,qsy_y,qsz_z,divergenceB,gradpsi,dxyz_b)
            do k=1,nk
            do j=1,nj
            do i=1,ni
            do b=1,blocks_number
               ! per-block deltas -> PRIVATE copy (issue #26 G1.c; rationale at the plain-EM branch of this kernel)
               dxyz_b(1) = dxyz_gpu(b,1) ; dxyz_b(2) = dxyz_gpu(b,2) ; dxyz_b(3) = dxyz_gpu(b,3)
               !$acc loop seq
               do s=1-s1, 1+s1
                  qsx_y(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_DY)
                  qsx_z(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_DZ)
                  qsy_x(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_DX)
                  qsy_z(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_DZ)
                  qsz_x(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_DX)
                  qsz_y(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_DY)
               enddo
               call gideon_fd_curl_c(order=2*s1, vy_x=qsx_y(1-s1:1+s1), vz_x=qsx_z(1-s1:1+s1), vx_y=qsy_x(1-s1:1+s1), &
                                     vz_y=qsy_z(1-s1:1+s1), vx_z=qsz_x(1-s1:1+s1), vy_z=qsz_y(1-s1:1+s1), dxyz=dxyz_b, &
                                     c=curlD)
               !$acc loop seq
               do s=1-s1, 1+s1
                  qsx_y(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_BY)
                  qsx_z(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_BZ)
                  qsy_x(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_BX)
                  qsy_z(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_BZ)
                  qsz_x(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_BX)
                  qsz_y(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_BY)
               enddo
               call gideon_fd_curl_c(order=2*s1, vy_x=qsx_y(1-s1:1+s1), vz_x=qsx_z(1-s1:1+s1), vx_y=qsy_x(1-s1:1+s1), &
                                     vz_y=qsy_z(1-s1:1+s1), vx_z=qsz_x(1-s1:1+s1), vy_z=qsz_y(1-s1:1+s1), dxyz=dxyz_b, &
                                     c=curlB)
               !$acc loop seq
               do s=1-s1, 1+s1
                  qsx_x(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_BX)
                  qsy_y(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_BY)
                  qsz_z(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_BZ)
               enddo
               call gideon_fd_divergence_c(order=2*s1, vx_x=qsx_x(1-s1:1+s1), vy_y=qsy_y(1-s1:1+s1), &
                                           vz_z=qsz_z(1-s1:1+s1), dxyz=dxyz_b, div=divergenceB)
               !$acc loop seq
               do s=1-s1,1+s1
                  qsx_x(s) = q_gpu(b,i+s-1,j    ,k    ,nv_c)
                  qsy_y(s) = q_gpu(b,i    ,j+s-1,k    ,nv_c)
                  qsz_z(s) = q_gpu(b,i    ,j    ,k+s-1,nv_c)
               enddo
               call gideon_fd_gradient_c(order=2*s1, qx=qsx_x(1-s1:1+s1), qy=qsy_y(1-s1:1+s1), qz=qsz_z(1-s1:1+s1), &
                                         dxyz=dxyz_b, g=gradpsi)
               dq_gpu(b,i,j,k,VAR_DX) =  curlB(1)/MU0 - q_gpu(b,i,j,k,var_Jx)
               dq_gpu(b,i,j,k,VAR_DY) =  curlB(2)/MU0 - q_gpu(b,i,j,k,var_Jy)
               dq_gpu(b,i,j,k,VAR_DZ) =  curlB(3)/MU0 - q_gpu(b,i,j,k,var_Jz)
               dq_gpu(b,i,j,k,VAR_BX) = -curlD(1)/EPS0 - gradpsi(1)
               dq_gpu(b,i,j,k,VAR_BY) = -curlD(2)/EPS0 - gradpsi(2)
               dq_gpu(b,i,j,k,VAR_BZ) = -curlD(3)/EPS0 - gradpsi(3)
               dq_gpu(b,i,j,k,nv_c) = -(chi*C0)**2*divergenceB - alpha * q_gpu(b,i,j,k,nv_c)
            enddo
            enddo
            enddo
            enddo
		   elseif (self%numerics%div_corr_var == DIV_CORR_VAR_HYPER .and. &
                 self%numerics%constrained_transport_D            .and. &
		           self%numerics%constrained_transport_B) then
            ! RHS:
            ! dD/dt   = curl(B/MU0) - grad(phi) - J
            ! dB/dt   = -curl(D/EPS0) -grad(psi)
            ! dphi/dt = -ch^2*div(D)
            ! dpsi/dt = -ch^2*div(B)
            !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(dxyz_gpu,q_gpu,dq_gpu) &
            !$acc& firstprivate(var_jx,var_jy,var_jz,nv_c,chi,alpha,s1)                              &
            !$acc& private(curlD,curlB,qsx_y,qsx_z,qsy_x,qsy_z,qsz_x,qsz_y,                          &
            !$acc&         qsx_x,qsy_y,qsz_z,divergenceD,divergenceB,gradphi,gradpsi,dxyz_b)
            !$omp OMPLOOP collapse(4) DEVICEPTR(dxyz_gpu,q_gpu,dq_gpu) &
            !$omp& firstprivate(var_jx,var_jy,var_jz,nv_c,chi,alpha,s1) &
            !$omp& private(curlD,curlB,qsx_y,qsx_z,qsy_x,qsy_z,qsz_x,qsz_y, &
            !$omp&         qsx_x,qsy_y,qsz_z,divergenceD,divergenceB,gradphi,gradpsi,dxyz_b)
            do k=1,nk
            do j=1,nj
            do i=1,ni
            do b=1,blocks_number
               ! per-block deltas -> PRIVATE copy (issue #26 G1.c; rationale at the plain-EM branch of this kernel)
               dxyz_b(1) = dxyz_gpu(b,1) ; dxyz_b(2) = dxyz_gpu(b,2) ; dxyz_b(3) = dxyz_gpu(b,3)
               !$acc loop seq
               do s=1-s1, 1+s1
                  qsx_y(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_DY)
                  qsx_z(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_DZ)
                  qsy_x(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_DX)
                  qsy_z(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_DZ)
                  qsz_x(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_DX)
                  qsz_y(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_DY)
               enddo
               call gideon_fd_curl_c(order=2*s1, vy_x=qsx_y(1-s1:1+s1), vz_x=qsx_z(1-s1:1+s1), vx_y=qsy_x(1-s1:1+s1), &
                                     vz_y=qsy_z(1-s1:1+s1), vx_z=qsz_x(1-s1:1+s1), vy_z=qsz_y(1-s1:1+s1), dxyz=dxyz_b, &
                                     c=curlD)
               !$acc loop seq
               do s=1-s1, 1+s1
                  qsx_y(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_BY)
                  qsx_z(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_BZ)
                  qsy_x(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_BX)
                  qsy_z(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_BZ)
                  qsz_x(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_BX)
                  qsz_y(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_BY)
               enddo
               call gideon_fd_curl_c(order=2*s1, vy_x=qsx_y(1-s1:1+s1), vz_x=qsx_z(1-s1:1+s1), vx_y=qsy_x(1-s1:1+s1), &
                                     vz_y=qsy_z(1-s1:1+s1), vx_z=qsz_x(1-s1:1+s1), vy_z=qsz_y(1-s1:1+s1), dxyz=dxyz_b, &
                                     c=curlB)
               !$acc loop seq
               do s=1-s1, 1+s1
                  qsx_x(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_DX)
                  qsy_y(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_DY)
                  qsz_z(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_DZ)
               enddo
               call gideon_fd_divergence_c(order=2*s1, vx_x=qsx_x(1-s1:1+s1), vy_y=qsy_y(1-s1:1+s1), &
                                           vz_z=qsz_z(1-s1:1+s1), dxyz=dxyz_b, div=divergenceD)
               !$acc loop seq
               do s=1-s1,1+s1
                  qsx_x(s) = q_gpu(b,i+s-1,j    ,k    ,nv_c-1_I4P)
                  qsy_y(s) = q_gpu(b,i    ,j+s-1,k    ,nv_c-1_I4P)
                  qsz_z(s) = q_gpu(b,i    ,j    ,k+s-1,nv_c-1_I4P)
               enddo
               call gideon_fd_gradient_c(order=2*s1, qx=qsx_x(1-s1:1+s1), qy=qsy_y(1-s1:1+s1), qz=qsz_z(1-s1:1+s1), &
                                         dxyz=dxyz_b, g=gradphi)
               !$acc loop seq
               do s=1-s1, 1+s1
                  qsx_x(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_BX)
                  qsy_y(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_BY)
                  qsz_z(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_BZ)
               enddo
               call gideon_fd_divergence_c(order=2*s1, vx_x=qsx_x(1-s1:1+s1), vy_y=qsy_y(1-s1:1+s1), &
                                           vz_z=qsz_z(1-s1:1+s1), dxyz=dxyz_b, div=divergenceB)
               !$acc loop seq
               do s=1-s1,1+s1
                  qsx_x(s) = q_gpu(b,i+s-1,j    ,k    ,nv_c)
                  qsy_y(s) = q_gpu(b,i    ,j+s-1,k    ,nv_c)
                  qsz_z(s) = q_gpu(b,i    ,j    ,k+s-1,nv_c)
               enddo
               call gideon_fd_gradient_c(order=2*s1, qx=qsx_x(1-s1:1+s1), qy=qsy_y(1-s1:1+s1), qz=qsz_z(1-s1:1+s1), &
                                         dxyz=dxyz_b, g=gradpsi)
               dq_gpu(b,i,j,k,VAR_DX    ) =  curlB(1)/MU0  - gradphi(1) - q_gpu(b,i,j,k,var_Jx)
               dq_gpu(b,i,j,k,VAR_DY    ) =  curlB(2)/MU0  - gradphi(2) - q_gpu(b,i,j,k,var_Jy)
               dq_gpu(b,i,j,k,VAR_DZ    ) =  curlB(3)/MU0  - gradphi(3) - q_gpu(b,i,j,k,var_Jz)
               dq_gpu(b,i,j,k,VAR_BX    ) = -curlD(1)/EPS0 - gradpsi(1)
               dq_gpu(b,i,j,k,VAR_BY    ) = -curlD(2)/EPS0 - gradpsi(2)
               dq_gpu(b,i,j,k,VAR_BZ    ) = -curlD(3)/EPS0 - gradpsi(3)
               dq_gpu(b,i,j,k,nv_c-1_I4P) = -(chi*C0)**2*divergenceD - alpha * q_gpu(b,i,j,k,nv_c-1_I4P)
               dq_gpu(b,i,j,k,nv_c)       = -(chi*C0)**2*divergenceB - alpha * q_gpu(b,i,j,k,nv_c)
            enddo
            enddo
            enddo
            enddo
         else
            ! RHS:
            ! dD/dt = curl(B/MU0) - J
            ! dB/dt = -curl(D/EPS0)
            !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(dxyz_gpu,q_gpu,dq_gpu) &
            !$acc& firstprivate(var_jx,var_jy,var_jz,s1)                                             &
            !$acc& private(curlD,curlB,qsx_y,qsx_z,qsy_x,qsy_z,qsz_x,qsz_y,dxyz_b)
            !$omp OMPLOOP collapse(4) DEVICEPTR(dxyz_gpu,q_gpu,dq_gpu) &
            !$omp& firstprivate(var_jx,var_jy,var_jz,s1) &
            !$omp& private(curlD,curlB,qsx_y,qsx_z,qsy_x,qsy_z,qsz_x,qsz_y,dxyz_b)
            do k=1,nk
            do j=1,nj
            do i=1,ni
            do b=1,blocks_number
               ! hoist per-block deltas into a PRIVATE vector (issue #22 F1-bis): passing the
               ! strided section dxyz_gpu(b,1:3) materializes a compiler temporary that is NOT
               ! privatized -- threads race on it; benign on uniform grids (equal values),
               ! live at 2:1 level mixes.
               dxyz_b(1) = dxyz_gpu(b,1) ; dxyz_b(2) = dxyz_gpu(b,2) ; dxyz_b(3) = dxyz_gpu(b,3)
               !$acc loop seq
               do s=1-s1, 1+s1
                  qsx_y(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_DY)
                  qsx_z(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_DZ)
                  qsy_x(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_DX)
                  qsy_z(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_DZ)
                  qsz_x(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_DX)
                  qsz_y(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_DY)
               enddo
               call gideon_fd_curl_c(order=2*s1, vy_x=qsx_y(1-s1:1+s1), vz_x=qsx_z(1-s1:1+s1), vx_y=qsy_x(1-s1:1+s1), &
                                     vz_y=qsy_z(1-s1:1+s1), vx_z=qsz_x(1-s1:1+s1), vy_z=qsz_y(1-s1:1+s1), dxyz=dxyz_b, &
                                     c=curlD)
               !$acc loop seq
               do s=1-s1, 1+s1
                  qsx_y(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_BY)
                  qsx_z(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_BZ)
                  qsy_x(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_BX)
                  qsy_z(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_BZ)
                  qsz_x(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_BX)
                  qsz_y(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_BY)
               enddo
               call gideon_fd_curl_c(order=2*s1, vy_x=qsx_y(1-s1:1+s1), vz_x=qsx_z(1-s1:1+s1), vx_y=qsy_x(1-s1:1+s1), &
                                     vz_y=qsy_z(1-s1:1+s1), vx_z=qsz_x(1-s1:1+s1), vy_z=qsz_y(1-s1:1+s1), dxyz=dxyz_b, &
                                     c=curlB)
               dq_gpu(b,i,j,k,VAR_DX) =  curlB(1)/MU0 - q_gpu(b,i,j,k,var_Jx)
               dq_gpu(b,i,j,k,VAR_DY) =  curlB(2)/MU0 - q_gpu(b,i,j,k,var_Jy)
               dq_gpu(b,i,j,k,VAR_DZ) =  curlB(3)/MU0 - q_gpu(b,i,j,k,var_Jz)
               dq_gpu(b,i,j,k,VAR_BX) = -curlD(1)/EPS0
               dq_gpu(b,i,j,k,VAR_BY) = -curlD(2)/EPS0
               dq_gpu(b,i,j,k,VAR_BZ) = -curlD(3)/EPS0
            enddo
            enddo
            enddo
            enddo
         endif
      elseif (self%physics%physical_model == ADIM_EM_PHYSICAL_MODEL .or. &
              self%physics%physical_model == ADIM_PIC_PHYSICAL_MODEL) then
         	if (self%numerics%div_corr_var == DIV_CORR_VAR_HYPER .and. &
            self%numerics%constrained_transport_D .and. &
		      .not.self%numerics%constrained_transport_B) then
            ! RHS:
            ! dD/dt = curl(B) - grad(phi) - J
            ! dB/dt = -curl(D)
            ! dphi/dt = -ch^2*div(D)
            !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(dxyz_gpu,q_gpu,dq_gpu) &
            !$acc& firstprivate(var_jx,var_jy,var_jz,nv_c,chi,alpha,s1)                              &
            !$acc& private(curlD,curlB,qsx_y,qsx_z,qsy_x,qsy_z,qsz_x,qsz_y,                          &
            !$acc&         qsx_x,qsy_y,qsz_z,divergenceD,gradphi,dxyz_b)
            !$omp OMPLOOP collapse(4) DEVICEPTR(dxyz_gpu,q_gpu,dq_gpu) &
            !$omp& firstprivate(var_jx,var_jy,var_jz,nv_c,chi,alpha,s1) &
            !$omp& private(curlD,curlB,qsx_y,qsx_z,qsy_x,qsy_z,qsz_x,qsz_y, &
            !$omp&         qsx_x,qsy_y,qsz_z,divergenceD,gradphi,dxyz_b)
            do k=1,nk
            do j=1,nj
            do i=1,ni
            do b=1,blocks_number
               ! per-block deltas -> PRIVATE copy (issue #26 G1.c; rationale at the plain-EM branch of this kernel)
               dxyz_b(1) = dxyz_gpu(b,1) ; dxyz_b(2) = dxyz_gpu(b,2) ; dxyz_b(3) = dxyz_gpu(b,3)
               !$acc loop seq
               do s=1-s1, 1+s1
                  qsx_y(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_DY)
                  qsx_z(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_DZ)
                  qsy_x(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_DX)
                  qsy_z(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_DZ)
                  qsz_x(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_DX)
                  qsz_y(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_DY)
               enddo
               call gideon_fd_curl_c(order=2*s1, vy_x=qsx_y(1-s1:1+s1), vz_x=qsx_z(1-s1:1+s1), vx_y=qsy_x(1-s1:1+s1), &
                                     vz_y=qsy_z(1-s1:1+s1), vx_z=qsz_x(1-s1:1+s1), vy_z=qsz_y(1-s1:1+s1), dxyz=dxyz_b, &
                                     c=curlD)
               !$acc loop seq
               do s=1-s1, 1+s1
                  qsx_y(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_BY)
                  qsx_z(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_BZ)
                  qsy_x(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_BX)
                  qsy_z(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_BZ)
                  qsz_x(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_BX)
                  qsz_y(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_BY)
               enddo
               call gideon_fd_curl_c(order=2*s1, vy_x=qsx_y(1-s1:1+s1), vz_x=qsx_z(1-s1:1+s1), vx_y=qsy_x(1-s1:1+s1), &
                                     vz_y=qsy_z(1-s1:1+s1), vx_z=qsz_x(1-s1:1+s1), vy_z=qsz_y(1-s1:1+s1), dxyz=dxyz_b, &
                                     c=curlB)
               !$acc loop seq
               do s=1-s1, 1+s1
                  qsx_x(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_DX)
                  qsy_y(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_DY)
                  qsz_z(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_DZ)
               enddo
               call gideon_fd_divergence_c(order=2*s1, vx_x=qsx_x(1-s1:1+s1), vy_y=qsy_y(1-s1:1+s1), &
                                           vz_z=qsz_z(1-s1:1+s1), dxyz=dxyz_b, div=divergenceD)
               !$acc loop seq
               do s=1-s1,1+s1
                  qsx_x(s) = q_gpu(b,i+s-1,j    ,k    ,nv_c)
                  qsy_y(s) = q_gpu(b,i    ,j+s-1,k    ,nv_c)
                  qsz_z(s) = q_gpu(b,i    ,j    ,k+s-1,nv_c)
               enddo
               call gideon_fd_gradient_c(order=2*s1, qx=qsx_x(1-s1:1+s1), qy=qsy_y(1-s1:1+s1), qz=qsz_z(1-s1:1+s1), &
                                         dxyz=dxyz_b, g=gradphi)

               dq_gpu(b,i,j,k,VAR_DX) =  curlB(1) - gradphi(1) - q_gpu(b,i,j,k,var_Jx)
               dq_gpu(b,i,j,k,VAR_DY) =  curlB(2) - gradphi(2) - q_gpu(b,i,j,k,var_Jy)
               dq_gpu(b,i,j,k,VAR_DZ) =  curlB(3) - gradphi(3) - q_gpu(b,i,j,k,var_Jz)
               dq_gpu(b,i,j,k,VAR_BX) = -curlD(1)
               dq_gpu(b,i,j,k,VAR_BY) = -curlD(2)
               dq_gpu(b,i,j,k,VAR_BZ) = -curlD(3)
               dq_gpu(b,i,j,k,nv_c) = -(chi)**2*divergenceD - alpha * q_gpu(b,i,j,k,nv_c)
            enddo
            enddo
            enddo
            enddo
		   elseif (self%numerics%div_corr_var == DIV_CORR_VAR_HYPER .and. &
                 .not.self%numerics%constrained_transport_D .and.       &
		           self%numerics%constrained_transport_B) then
            ! RHS:
            ! dD/dt = curl(B) - J
            ! dB/dt = -curl(D) -grad(psi)
            ! dpsi/dt = -ch^2*div(B)
            !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(dxyz_gpu,q_gpu,dq_gpu) &
            !$acc& firstprivate(var_jx,var_jy,var_jz,nv_c,chi,alpha,s1)                              &
            !$acc& private(curlD,curlB,qsx_y,qsx_z,qsy_x,qsy_z,qsz_x,qsz_y,                          &
            !$acc&         qsx_x,qsy_y,qsz_z,divergenceB,gradpsi,dxyz_b)
            !$omp OMPLOOP collapse(4) DEVICEPTR(dxyz_gpu,q_gpu,dq_gpu) &
            !$omp& firstprivate(var_jx,var_jy,var_jz,nv_c,chi,alpha,s1) &
            !$omp& private(curlD,curlB,qsx_y,qsx_z,qsy_x,qsy_z,qsz_x,qsz_y, &
            !$omp&         qsx_x,qsy_y,qsz_z,divergenceB,gradpsi,dxyz_b)
            do k=1,nk
            do j=1,nj
            do i=1,ni
            do b=1,blocks_number
               ! per-block deltas -> PRIVATE copy (issue #26 G1.c; rationale at the plain-EM branch of this kernel)
               dxyz_b(1) = dxyz_gpu(b,1) ; dxyz_b(2) = dxyz_gpu(b,2) ; dxyz_b(3) = dxyz_gpu(b,3)
               !$acc loop seq
               do s=1-s1, 1+s1
                  qsx_y(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_DY)
                  qsx_z(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_DZ)
                  qsy_x(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_DX)
                  qsy_z(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_DZ)
                  qsz_x(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_DX)
                  qsz_y(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_DY)
               enddo
               call gideon_fd_curl_c(order=2*s1, vy_x=qsx_y(1-s1:1+s1), vz_x=qsx_z(1-s1:1+s1), vx_y=qsy_x(1-s1:1+s1), &
                                     vz_y=qsy_z(1-s1:1+s1), vx_z=qsz_x(1-s1:1+s1), vy_z=qsz_y(1-s1:1+s1), dxyz=dxyz_b, &
                                     c=curlD)
               !$acc loop seq
               do s=1-s1, 1+s1
                  qsx_y(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_BY)
                  qsx_z(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_BZ)
                  qsy_x(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_BX)
                  qsy_z(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_BZ)
                  qsz_x(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_BX)
                  qsz_y(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_BY)
               enddo
               call gideon_fd_curl_c(order=2*s1, vy_x=qsx_y(1-s1:1+s1), vz_x=qsx_z(1-s1:1+s1), vx_y=qsy_x(1-s1:1+s1), &
                                     vz_y=qsy_z(1-s1:1+s1), vx_z=qsz_x(1-s1:1+s1), vy_z=qsz_y(1-s1:1+s1), dxyz=dxyz_b, &
                                     c=curlB)
               !$acc loop seq
               do s=1-s1, 1+s1
                  qsx_x(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_BX)
                  qsy_y(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_BY)
                  qsz_z(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_BZ)
               enddo
               call gideon_fd_divergence_c(order=2*s1, vx_x=qsx_x(1-s1:1+s1), vy_y=qsy_y(1-s1:1+s1), &
                                           vz_z=qsz_z(1-s1:1+s1), dxyz=dxyz_b, div=divergenceB)
               !$acc loop seq
               do s=1-s1,1+s1
                  qsx_x(s) = q_gpu(b,i+s-1,j    ,k    ,nv_c)
                  qsy_y(s) = q_gpu(b,i    ,j+s-1,k    ,nv_c)
                  qsz_z(s) = q_gpu(b,i    ,j    ,k+s-1,nv_c)
               enddo
               call gideon_fd_gradient_c(order=2*s1, qx=qsx_x(1-s1:1+s1), qy=qsy_y(1-s1:1+s1), qz=qsz_z(1-s1:1+s1), &
                                         dxyz=dxyz_b, g=gradpsi)
               dq_gpu(b,i,j,k,VAR_DX) =  curlB(1) - q_gpu(b,i,j,k,var_Jx)
               dq_gpu(b,i,j,k,VAR_DY) =  curlB(2) - q_gpu(b,i,j,k,var_Jy)
               dq_gpu(b,i,j,k,VAR_DZ) =  curlB(3) - q_gpu(b,i,j,k,var_Jz)
               dq_gpu(b,i,j,k,VAR_BX) = -curlD(1) - gradpsi(1)
               dq_gpu(b,i,j,k,VAR_BY) = -curlD(2) - gradpsi(2)
               dq_gpu(b,i,j,k,VAR_BZ) = -curlD(3) - gradpsi(3)
               dq_gpu(b,i,j,k,nv_c) = -(chi)**2*divergenceB - alpha * q_gpu(b,i,j,k,nv_c)
            enddo
            enddo
            enddo
            enddo
		   elseif (self%numerics%div_corr_var == DIV_CORR_VAR_HYPER .and. &
                 self%numerics%constrained_transport_D            .and. &
		           self%numerics%constrained_transport_B) then
            ! RHS:
            ! dD/dt   = curl(B) - grad(phi) - J
            ! dB/dt   = -curl(D) -grad(psi)
            ! dphi/dt = -ch^2*div(D)
            ! dpsi/dt = -ch^2*div(B)
            !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(dxyz_gpu,q_gpu,dq_gpu) &
            !$acc& firstprivate(var_jx,var_jy,var_jz,nv_c,chi,alpha,s1)                              &
            !$acc& private(curlD,curlB,qsx_y,qsx_z,qsy_x,qsy_z,qsz_x,qsz_y,                          &
            !$acc&         qsx_x,qsy_y,qsz_z,divergenceD,divergenceB,gradphi,gradpsi,dxyz_b)
            !$omp OMPLOOP collapse(4) DEVICEPTR(dxyz_gpu,q_gpu,dq_gpu) &
            !$omp& firstprivate(var_jx,var_jy,var_jz,nv_c,chi,alpha,s1) &
            !$omp& private(curlD,curlB,qsx_y,qsx_z,qsy_x,qsy_z,qsz_x,qsz_y, &
            !$omp&         qsx_x,qsy_y,qsz_z,divergenceD,divergenceB,gradphi,gradpsi,dxyz_b)
            do k=1,nk
            do j=1,nj
            do i=1,ni
            do b=1,blocks_number
               ! per-block deltas -> PRIVATE copy (issue #26 G1.c; rationale at the plain-EM branch of this kernel)
               dxyz_b(1) = dxyz_gpu(b,1) ; dxyz_b(2) = dxyz_gpu(b,2) ; dxyz_b(3) = dxyz_gpu(b,3)
               !$acc loop seq
               do s=1-s1, 1+s1
                  qsx_y(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_DY)
                  qsx_z(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_DZ)
                  qsy_x(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_DX)
                  qsy_z(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_DZ)
                  qsz_x(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_DX)
                  qsz_y(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_DY)
               enddo
               call gideon_fd_curl_c(order=2*s1, vy_x=qsx_y(1-s1:1+s1), vz_x=qsx_z(1-s1:1+s1), vx_y=qsy_x(1-s1:1+s1), &
                                     vz_y=qsy_z(1-s1:1+s1), vx_z=qsz_x(1-s1:1+s1), vy_z=qsz_y(1-s1:1+s1), dxyz=dxyz_b, &
                                     c=curlD)
               !$acc loop seq
               do s=1-s1, 1+s1
                  qsx_y(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_BY)
                  qsx_z(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_BZ)
                  qsy_x(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_BX)
                  qsy_z(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_BZ)
                  qsz_x(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_BX)
                  qsz_y(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_BY)
               enddo
               call gideon_fd_curl_c(order=2*s1, vy_x=qsx_y(1-s1:1+s1), vz_x=qsx_z(1-s1:1+s1), vx_y=qsy_x(1-s1:1+s1), &
                                     vz_y=qsy_z(1-s1:1+s1), vx_z=qsz_x(1-s1:1+s1), vy_z=qsz_y(1-s1:1+s1), dxyz=dxyz_b, &
                                     c=curlB)
               !$acc loop seq
               do s=1-s1, 1+s1
                  qsx_x(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_DX)
                  qsy_y(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_DY)
                  qsz_z(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_DZ)
               enddo
               call gideon_fd_divergence_c(order=2*s1, vx_x=qsx_x(1-s1:1+s1), vy_y=qsy_y(1-s1:1+s1), &
                                           vz_z=qsz_z(1-s1:1+s1), dxyz=dxyz_b, div=divergenceD)
               !$acc loop seq
               do s=1-s1,1+s1
                  qsx_x(s) = q_gpu(b,i+s-1,j    ,k    ,nv_c-1_I4P)
                  qsy_y(s) = q_gpu(b,i    ,j+s-1,k    ,nv_c-1_I4P)
                  qsz_z(s) = q_gpu(b,i    ,j    ,k+s-1,nv_c-1_I4P)
               enddo
               call gideon_fd_gradient_c(order=2*s1, qx=qsx_x(1-s1:1+s1), qy=qsy_y(1-s1:1+s1), qz=qsz_z(1-s1:1+s1), &
                                         dxyz=dxyz_b, g=gradphi)
               !$acc loop seq
               do s=1-s1, 1+s1
                  qsx_x(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_BX)
                  qsy_y(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_BY)
                  qsz_z(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_BZ)
               enddo
               call gideon_fd_divergence_c(order=2*s1, vx_x=qsx_x(1-s1:1+s1), vy_y=qsy_y(1-s1:1+s1), &
                                           vz_z=qsz_z(1-s1:1+s1), dxyz=dxyz_b, div=divergenceB)
               !$acc loop seq
               do s=1-s1,1+s1
                  qsx_x(s) = q_gpu(b,i+s-1,j    ,k    ,nv_c)
                  qsy_y(s) = q_gpu(b,i    ,j+s-1,k    ,nv_c)
                  qsz_z(s) = q_gpu(b,i    ,j    ,k+s-1,nv_c)
               enddo
               call gideon_fd_gradient_c(order=2*s1, qx=qsx_x(1-s1:1+s1), qy=qsy_y(1-s1:1+s1), qz=qsz_z(1-s1:1+s1), &
                                         dxyz=dxyz_b, g=gradpsi)
               dq_gpu(b,i,j,k,VAR_DX    ) =  curlB(1) - gradphi(1) - q_gpu(b,i,j,k,var_Jx)
               dq_gpu(b,i,j,k,VAR_DY    ) =  curlB(2) - gradphi(2) - q_gpu(b,i,j,k,var_Jy)
               dq_gpu(b,i,j,k,VAR_DZ    ) =  curlB(3) - gradphi(3) - q_gpu(b,i,j,k,var_Jz)
               dq_gpu(b,i,j,k,VAR_BX    ) = -curlD(1) - gradpsi(1)
               dq_gpu(b,i,j,k,VAR_BY    ) = -curlD(2) - gradpsi(2)
               dq_gpu(b,i,j,k,VAR_BZ    ) = -curlD(3) - gradpsi(3)
               dq_gpu(b,i,j,k,nv_c-1_I4P) = -(chi)**2*divergenceD - alpha * q_gpu(b,i,j,k,nv_c-1_I4P)
               dq_gpu(b,i,j,k,nv_c)       = -(chi)**2*divergenceB - alpha * q_gpu(b,i,j,k,nv_c)
            enddo
            enddo
            enddo
            enddo
         else
            ! RHS:
            ! dD/dt = curl(B) - J
            ! dB/dt = -curl(D)
            !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(dxyz_gpu,q_gpu,dq_gpu) &
            !$acc& firstprivate(var_jx,var_jy,var_jz,s1)                                             &
            !$acc& private(curlD,curlB,qsx_y,qsx_z,qsy_x,qsy_z,qsz_x,qsz_y,dxyz_b)
            !$omp OMPLOOP collapse(4) DEVICEPTR(dxyz_gpu,q_gpu,dq_gpu) &
            !$omp& firstprivate(var_jx,var_jy,var_jz,s1) &
            !$omp& private(curlD,curlB,qsx_y,qsx_z,qsy_x,qsy_z,qsz_x,qsz_y,dxyz_b)
            do k=1,nk
            do j=1,nj
            do i=1,ni
            do b=1,blocks_number
               ! per-block deltas -> PRIVATE copy (issue #26 G1.c; rationale at the plain-EM branch of this kernel)
               dxyz_b(1) = dxyz_gpu(b,1) ; dxyz_b(2) = dxyz_gpu(b,2) ; dxyz_b(3) = dxyz_gpu(b,3)
               !$acc loop seq
               do s=1-s1, 1+s1
                  qsx_y(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_DY)
                  qsx_z(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_DZ)
                  qsy_x(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_DX)
                  qsy_z(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_DZ)
                  qsz_x(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_DX)
                  qsz_y(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_DY)
               enddo
               call gideon_fd_curl_c(order=2*s1, vy_x=qsx_y(1-s1:1+s1), vz_x=qsx_z(1-s1:1+s1), vx_y=qsy_x(1-s1:1+s1), &
                                     vz_y=qsy_z(1-s1:1+s1), vx_z=qsz_x(1-s1:1+s1), vy_z=qsz_y(1-s1:1+s1), dxyz=dxyz_b, &
                                     c=curlD)
               !$acc loop seq
               do s=1-s1, 1+s1
                  qsx_y(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_BY)
                  qsx_z(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_BZ)
                  qsy_x(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_BX)
                  qsy_z(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_BZ)
                  qsz_x(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_BX)
                  qsz_y(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_BY)
               enddo
               call gideon_fd_curl_c(order=2*s1, vy_x=qsx_y(1-s1:1+s1), vz_x=qsx_z(1-s1:1+s1), vx_y=qsy_x(1-s1:1+s1), &
                                     vz_y=qsy_z(1-s1:1+s1), vx_z=qsz_x(1-s1:1+s1), vy_z=qsz_y(1-s1:1+s1), dxyz=dxyz_b, &
                                     c=curlB)
               dq_gpu(b,i,j,k,VAR_DX) =  curlB(1) - q_gpu(b,i,j,k,var_Jx)
               dq_gpu(b,i,j,k,VAR_DY) =  curlB(2) - q_gpu(b,i,j,k,var_Jy)
               dq_gpu(b,i,j,k,VAR_DZ) =  curlB(3) - q_gpu(b,i,j,k,var_Jz)
               dq_gpu(b,i,j,k,VAR_BX) = -curlD(1)
               dq_gpu(b,i,j,k,VAR_BY) = -curlD(2)
               dq_gpu(b,i,j,k,VAR_BZ) = -curlD(3)
            enddo
            enddo
            enddo
            enddo
         endif
      endif
      endsubroutine compute_residuals_fd_centered_dev_kernel
   endsubroutine compute_residuals_fd_centered_dev

   subroutine apply_pml_fd_centered_ade_dev(self, q_gpu, dq_gpu, s)
   !< Add ADE-PML source terms to the FD-centered Maxwell residuals and build the device-side auxiliary RHSs.
   class(prism_fnl_object), intent(inout)        :: self
   real(R8P),               intent(in)           :: q_gpu(1:,         &
                                                          1-self%ngc:,&
                                                          1-self%ngc:,&
                                                          1-self%ngc:,&
                                                          1:)
   real(R8P),               intent(inout)        :: dq_gpu(1:,         &
                                                           1-self%ngc:,&
                                                           1-self%ngc:,&
                                                           1-self%ngc:,&
                                                           1:)
   integer(I4P),            intent(in), optional :: s
   integer(I4P)                                  :: ni
   integer(I4P)                                  :: nj
   integer(I4P)                                  :: nk
   integer(I4P)                                  :: s1
   real(R8P)                                     :: inv_eps_scale
   real(R8P)                                     :: inv_mu_scale
   real(R8P), pointer                            :: dxyz_gpu(:,:)
   real(R8P), pointer                            :: qf(:,:,:,:,:)  !< Stage state of a face (companion).
   real(R8P), pointer                            :: dqf(:,:,:,:,:) !< Residual register of a face (companion).
   real(R8P), pointer                            :: lam(:,:,:,:,:) !< Decay rate of a face (written with the exact decay).
   logical                                       :: exact          !< Exact decay: the residual is the source alone.

   if (.not. self%pml_fnl%enabled) return
   ni = self%ni
   nj = self%nj
   nk = self%nk
   s1 = self%fdv_half_stencils(1)
   dxyz_gpu => self%field_fnl%dxyz_gpu

   select case (self%physics%physical_model)
   case (ADIM_EM_PHYSICAL_MODEL, ADIM_PIC_PHYSICAL_MODEL)
      inv_eps_scale = 1._R8P
      inv_mu_scale  = 1._R8P
   case default
      inv_eps_scale = 1._R8P / EPS0
      inv_mu_scale  = 1._R8P / MU0
   endselect

   if (trim(self%pml_fnl%pml_type) == PML_TYPE_CLASSIC_DIRECT) then
      if (associated(self%pml_fnl%gamma_x_m_gpu)) call apply_x_face_direct_damping_dev(blocks_gpu=self%pml_fnl%blocks_x_m_gpu, &
                                                start_gpu=self%pml_fnl%start_x_m_gpu, cells_gpu=self%pml_fnl%cells_x_m_gpu,     &
                                                gamma_gpu=self%pml_fnl%gamma_x_m_gpu)
      if (associated(self%pml_fnl%gamma_x_p_gpu)) call apply_x_face_direct_damping_dev(blocks_gpu=self%pml_fnl%blocks_x_p_gpu, &
                                                start_gpu=self%pml_fnl%start_x_p_gpu, cells_gpu=self%pml_fnl%cells_x_p_gpu,     &
                                                gamma_gpu=self%pml_fnl%gamma_x_p_gpu)
      if (associated(self%pml_fnl%gamma_y_m_gpu)) call apply_y_face_direct_damping_dev(blocks_gpu=self%pml_fnl%blocks_y_m_gpu, &
                                                start_gpu=self%pml_fnl%start_y_m_gpu, cells_gpu=self%pml_fnl%cells_y_m_gpu,     &
                                                gamma_gpu=self%pml_fnl%gamma_y_m_gpu)
      if (associated(self%pml_fnl%gamma_y_p_gpu)) call apply_y_face_direct_damping_dev(blocks_gpu=self%pml_fnl%blocks_y_p_gpu, &
                                                start_gpu=self%pml_fnl%start_y_p_gpu, cells_gpu=self%pml_fnl%cells_y_p_gpu,     &
                                                gamma_gpu=self%pml_fnl%gamma_y_p_gpu)
      if (associated(self%pml_fnl%gamma_z_m_gpu)) call apply_z_face_direct_damping_dev(blocks_gpu=self%pml_fnl%blocks_z_m_gpu, &
                                                start_gpu=self%pml_fnl%start_z_m_gpu, cells_gpu=self%pml_fnl%cells_z_m_gpu,     &
                                                gamma_gpu=self%pml_fnl%gamma_z_m_gpu)
      if (associated(self%pml_fnl%gamma_z_p_gpu)) call apply_z_face_direct_damping_dev(blocks_gpu=self%pml_fnl%blocks_z_p_gpu, &
                                                start_gpu=self%pml_fnl%start_z_p_gpu, cells_gpu=self%pml_fnl%cells_z_p_gpu,     &
                                                gamma_gpu=self%pml_fnl%gamma_z_p_gpu)
      return
   endif

   ! the auxiliary fields are SELAH companions of the field stepper (#134 D5): each face reads the stage state of its
   ! companion and writes its residual into the companion's register (zeroed: the kernels write the cells only)
   if (.not.present(s)) call mpih%error_stop(msg=': the ADE-PML residual is a stage residual (the auxiliary fields '// &
                                                 'advance with the field stages): no stage given')
   exact = self%pml_st%exact_decay
   if (self%pml_st%active(PML_FACE_X_M)) then
      call self%pml_st%zero_rhs(PML_FACE_X_M)
      qf => self%pml_st%stage_state(PML_FACE_X_M) ; dqf => self%pml_st%rhs_register(PML_FACE_X_M)
      lam => self%pml_st%decay(PML_FACE_X_M)%lam
      call apply_x_face_field_correction_dev(q_face_gpu=qf, blocks_gpu=self%pml_fnl%blocks_x_m_gpu,                   &
                                             start_gpu=self%pml_fnl%start_x_m_gpu, cells_gpu=self%pml_fnl%cells_x_m_gpu, &
                                             kappa_gpu=self%pml_fnl%kappa_x_m_gpu)
      call compute_x_face_pml_rhs_dev(q_face_gpu=qf, dq_face_gpu=dqf, blocks_gpu=self%pml_fnl%blocks_x_m_gpu,         &
                                      start_gpu=self%pml_fnl%start_x_m_gpu, cells_gpu=self%pml_fnl%cells_x_m_gpu,       &
                                      gamma_gpu=self%pml_fnl%gamma_x_m_gpu, alpha_gpu=self%pml_fnl%alpha_x_m_gpu,       &
                                      kappa_gpu=self%pml_fnl%kappa_x_m_gpu, lam_gpu=lam)
   endif
   if (self%pml_st%active(PML_FACE_X_P)) then
      call self%pml_st%zero_rhs(PML_FACE_X_P)
      qf => self%pml_st%stage_state(PML_FACE_X_P) ; dqf => self%pml_st%rhs_register(PML_FACE_X_P)
      lam => self%pml_st%decay(PML_FACE_X_P)%lam
      call apply_x_face_field_correction_dev(q_face_gpu=qf, blocks_gpu=self%pml_fnl%blocks_x_p_gpu,                   &
                                             start_gpu=self%pml_fnl%start_x_p_gpu, cells_gpu=self%pml_fnl%cells_x_p_gpu, &
                                             kappa_gpu=self%pml_fnl%kappa_x_p_gpu)
      call compute_x_face_pml_rhs_dev(q_face_gpu=qf, dq_face_gpu=dqf, blocks_gpu=self%pml_fnl%blocks_x_p_gpu,         &
                                      start_gpu=self%pml_fnl%start_x_p_gpu, cells_gpu=self%pml_fnl%cells_x_p_gpu,       &
                                      gamma_gpu=self%pml_fnl%gamma_x_p_gpu, alpha_gpu=self%pml_fnl%alpha_x_p_gpu,       &
                                      kappa_gpu=self%pml_fnl%kappa_x_p_gpu, lam_gpu=lam)
   endif
   if (self%pml_st%active(PML_FACE_Y_M)) then
      call self%pml_st%zero_rhs(PML_FACE_Y_M)
      qf => self%pml_st%stage_state(PML_FACE_Y_M) ; dqf => self%pml_st%rhs_register(PML_FACE_Y_M)
      lam => self%pml_st%decay(PML_FACE_Y_M)%lam
      call apply_y_face_field_correction_dev(q_face_gpu=qf, blocks_gpu=self%pml_fnl%blocks_y_m_gpu,                   &
                                             start_gpu=self%pml_fnl%start_y_m_gpu, cells_gpu=self%pml_fnl%cells_y_m_gpu, &
                                             kappa_gpu=self%pml_fnl%kappa_y_m_gpu)
      call compute_y_face_pml_rhs_dev(q_face_gpu=qf, dq_face_gpu=dqf, blocks_gpu=self%pml_fnl%blocks_y_m_gpu,         &
                                      start_gpu=self%pml_fnl%start_y_m_gpu, cells_gpu=self%pml_fnl%cells_y_m_gpu,       &
                                      gamma_gpu=self%pml_fnl%gamma_y_m_gpu, alpha_gpu=self%pml_fnl%alpha_y_m_gpu,       &
                                      kappa_gpu=self%pml_fnl%kappa_y_m_gpu, lam_gpu=lam)
   endif
   if (self%pml_st%active(PML_FACE_Y_P)) then
      call self%pml_st%zero_rhs(PML_FACE_Y_P)
      qf => self%pml_st%stage_state(PML_FACE_Y_P) ; dqf => self%pml_st%rhs_register(PML_FACE_Y_P)
      lam => self%pml_st%decay(PML_FACE_Y_P)%lam
      call apply_y_face_field_correction_dev(q_face_gpu=qf, blocks_gpu=self%pml_fnl%blocks_y_p_gpu,                   &
                                             start_gpu=self%pml_fnl%start_y_p_gpu, cells_gpu=self%pml_fnl%cells_y_p_gpu, &
                                             kappa_gpu=self%pml_fnl%kappa_y_p_gpu)
      call compute_y_face_pml_rhs_dev(q_face_gpu=qf, dq_face_gpu=dqf, blocks_gpu=self%pml_fnl%blocks_y_p_gpu,         &
                                      start_gpu=self%pml_fnl%start_y_p_gpu, cells_gpu=self%pml_fnl%cells_y_p_gpu,       &
                                      gamma_gpu=self%pml_fnl%gamma_y_p_gpu, alpha_gpu=self%pml_fnl%alpha_y_p_gpu,       &
                                      kappa_gpu=self%pml_fnl%kappa_y_p_gpu, lam_gpu=lam)
   endif
   if (self%pml_st%active(PML_FACE_Z_M)) then
      call self%pml_st%zero_rhs(PML_FACE_Z_M)
      qf => self%pml_st%stage_state(PML_FACE_Z_M) ; dqf => self%pml_st%rhs_register(PML_FACE_Z_M)
      lam => self%pml_st%decay(PML_FACE_Z_M)%lam
      call apply_z_face_field_correction_dev(q_face_gpu=qf, blocks_gpu=self%pml_fnl%blocks_z_m_gpu,                   &
                                             start_gpu=self%pml_fnl%start_z_m_gpu, cells_gpu=self%pml_fnl%cells_z_m_gpu, &
                                             kappa_gpu=self%pml_fnl%kappa_z_m_gpu)
      call compute_z_face_pml_rhs_dev(q_face_gpu=qf, dq_face_gpu=dqf, blocks_gpu=self%pml_fnl%blocks_z_m_gpu,         &
                                      start_gpu=self%pml_fnl%start_z_m_gpu, cells_gpu=self%pml_fnl%cells_z_m_gpu,       &
                                      gamma_gpu=self%pml_fnl%gamma_z_m_gpu, alpha_gpu=self%pml_fnl%alpha_z_m_gpu,       &
                                      kappa_gpu=self%pml_fnl%kappa_z_m_gpu, lam_gpu=lam)
   endif
   if (self%pml_st%active(PML_FACE_Z_P)) then
      call self%pml_st%zero_rhs(PML_FACE_Z_P)
      qf => self%pml_st%stage_state(PML_FACE_Z_P) ; dqf => self%pml_st%rhs_register(PML_FACE_Z_P)
      lam => self%pml_st%decay(PML_FACE_Z_P)%lam
      call apply_z_face_field_correction_dev(q_face_gpu=qf, blocks_gpu=self%pml_fnl%blocks_z_p_gpu,                   &
                                             start_gpu=self%pml_fnl%start_z_p_gpu, cells_gpu=self%pml_fnl%cells_z_p_gpu, &
                                             kappa_gpu=self%pml_fnl%kappa_z_p_gpu)
      call compute_z_face_pml_rhs_dev(q_face_gpu=qf, dq_face_gpu=dqf, blocks_gpu=self%pml_fnl%blocks_z_p_gpu,         &
                                      start_gpu=self%pml_fnl%start_z_p_gpu, cells_gpu=self%pml_fnl%cells_z_p_gpu,       &
                                      gamma_gpu=self%pml_fnl%gamma_z_p_gpu, alpha_gpu=self%pml_fnl%alpha_z_p_gpu,       &
                                      kappa_gpu=self%pml_fnl%kappa_z_p_gpu, lam_gpu=lam)
   endif

   contains
      subroutine apply_x_face_direct_damping_dev(blocks_gpu, start_gpu, cells_gpu, gamma_gpu)
      integer(I4P), intent(in) :: blocks_gpu(:), start_gpu(:), cells_gpu(:)
      real(R8P),    intent(in) :: gamma_gpu(:,:)
      integer(I4P)             :: b, cells, i, i0, j, k, lid, li
      real(R8P)                :: gamma

      !$acc parallel loop gang collapse(3) independent DEVICEVAR(q_gpu, dq_gpu, blocks_gpu, start_gpu, cells_gpu, gamma_gpu) &
      !$acc& private(b,cells,i,i0,gamma)
      !$omp OMPLOOP collapse(3) DEVICEPTR(q_gpu, dq_gpu, blocks_gpu, start_gpu, cells_gpu, gamma_gpu) private(b,cells,i,i0,gamma)
      do lid = 1, size(blocks_gpu)
         do k = 1, nk
            do j = 1, nj
               !$acc loop seq
               do li = 1, ubound(gamma_gpu, dim=2)
                  b = blocks_gpu(lid)
                  i0 = start_gpu(lid)
                  cells = cells_gpu(lid)
                  if (li <= cells) then
                     i = i0 + li - 1_I4P
                     gamma = gamma_gpu(lid,li)
                     dq_gpu(b,i,j,k,VAR_DY) = dq_gpu(b,i,j,k,VAR_DY) - gamma * q_gpu(b,i,j,k,VAR_DY)
                     dq_gpu(b,i,j,k,VAR_DZ) = dq_gpu(b,i,j,k,VAR_DZ) - gamma * q_gpu(b,i,j,k,VAR_DZ)
                     dq_gpu(b,i,j,k,VAR_BY) = dq_gpu(b,i,j,k,VAR_BY) - gamma * q_gpu(b,i,j,k,VAR_BY)
                     dq_gpu(b,i,j,k,VAR_BZ) = dq_gpu(b,i,j,k,VAR_BZ) - gamma * q_gpu(b,i,j,k,VAR_BZ)
                  endif
               enddo
            enddo
         enddo
      enddo
      endsubroutine apply_x_face_direct_damping_dev

      subroutine apply_y_face_direct_damping_dev(blocks_gpu, start_gpu, cells_gpu, gamma_gpu)
      integer(I4P), intent(in) :: blocks_gpu(:), start_gpu(:), cells_gpu(:)
      real(R8P),    intent(in) :: gamma_gpu(:,:)
      integer(I4P)             :: b, cells, i, j, j0, k, lid, lj
      real(R8P)                :: gamma

      !$acc parallel loop gang collapse(3) independent DEVICEVAR(q_gpu, dq_gpu, blocks_gpu, start_gpu, cells_gpu, gamma_gpu) &
      !$acc& private(b,cells,j,j0,gamma)
      !$omp OMPLOOP collapse(3) DEVICEPTR(q_gpu, dq_gpu, blocks_gpu, start_gpu, cells_gpu, gamma_gpu) private(b,cells,j,j0,gamma)
      do lid = 1, size(blocks_gpu)
         do k = 1, nk
            do i = 1, ni
               !$acc loop seq
               do lj = 1, ubound(gamma_gpu, dim=2)
                  b = blocks_gpu(lid)
                  j0 = start_gpu(lid)
                  cells = cells_gpu(lid)
                  if (lj <= cells) then
                     j = j0 + lj - 1_I4P
                     gamma = gamma_gpu(lid,lj)
                     dq_gpu(b,i,j,k,VAR_DX) = dq_gpu(b,i,j,k,VAR_DX) - gamma * q_gpu(b,i,j,k,VAR_DX)
                     dq_gpu(b,i,j,k,VAR_DZ) = dq_gpu(b,i,j,k,VAR_DZ) - gamma * q_gpu(b,i,j,k,VAR_DZ)
                     dq_gpu(b,i,j,k,VAR_BX) = dq_gpu(b,i,j,k,VAR_BX) - gamma * q_gpu(b,i,j,k,VAR_BX)
                     dq_gpu(b,i,j,k,VAR_BZ) = dq_gpu(b,i,j,k,VAR_BZ) - gamma * q_gpu(b,i,j,k,VAR_BZ)
                  endif
               enddo
            enddo
         enddo
      enddo
      endsubroutine apply_y_face_direct_damping_dev

      subroutine apply_z_face_direct_damping_dev(blocks_gpu, start_gpu, cells_gpu, gamma_gpu)
      integer(I4P), intent(in) :: blocks_gpu(:), start_gpu(:), cells_gpu(:)
      real(R8P),    intent(in) :: gamma_gpu(:,:)
      integer(I4P)             :: b, cells, i, j, k, k0, lid, lk
      real(R8P)                :: gamma

      !$acc parallel loop gang collapse(3) independent DEVICEVAR(q_gpu, dq_gpu, blocks_gpu, start_gpu, cells_gpu, gamma_gpu) &
      !$acc& private(b,cells,k,k0,gamma)
      !$omp OMPLOOP collapse(3) DEVICEPTR(q_gpu, dq_gpu, blocks_gpu, start_gpu, cells_gpu, gamma_gpu) private(b,cells,k,k0,gamma)
      do lid = 1, size(blocks_gpu)
         do j = 1, nj
            do i = 1, ni
               !$acc loop seq
               do lk = 1, ubound(gamma_gpu, dim=2)
                  b = blocks_gpu(lid)
                  k0 = start_gpu(lid)
                  cells = cells_gpu(lid)
                  if (lk <= cells) then
                     k = k0 + lk - 1_I4P
                     gamma = gamma_gpu(lid,lk)
                     dq_gpu(b,i,j,k,VAR_DX) = dq_gpu(b,i,j,k,VAR_DX) - gamma * q_gpu(b,i,j,k,VAR_DX)
                     dq_gpu(b,i,j,k,VAR_DY) = dq_gpu(b,i,j,k,VAR_DY) - gamma * q_gpu(b,i,j,k,VAR_DY)
                     dq_gpu(b,i,j,k,VAR_BX) = dq_gpu(b,i,j,k,VAR_BX) - gamma * q_gpu(b,i,j,k,VAR_BX)
                     dq_gpu(b,i,j,k,VAR_BY) = dq_gpu(b,i,j,k,VAR_BY) - gamma * q_gpu(b,i,j,k,VAR_BY)
                  endif
               enddo
            enddo
         enddo
      enddo
      endsubroutine apply_z_face_direct_damping_dev

      subroutine apply_x_face_field_correction_dev(q_face_gpu, blocks_gpu, start_gpu, cells_gpu, kappa_gpu)
      real(R8P),    intent(in)    :: q_face_gpu(:,:,:,:,:)
      integer(I4P), intent(in)    :: blocks_gpu(:), start_gpu(:), cells_gpu(:)
      real(R8P),    intent(in)    :: kappa_gpu(:,:)
      integer(I4P)                :: b, cells, i, i0, j, k, lid, li, ss
      real(R8P)                   :: d_field, dxyz
      real(R8P)                   :: kappa
      real(R8P)                   :: q_line(1-GIDEON_S_MAX:1+GIDEON_S_MAX)
      !$acc routine(gideon_fd_d1_c)
      !$omp declare target(gideon_fd_d1_c)

      !$acc parallel loop gang vector collapse(4) independent &
      !$acc& DEVICEVAR(q_gpu, dq_gpu, q_face_gpu, blocks_gpu, start_gpu, cells_gpu, kappa_gpu, dxyz_gpu) &
      !$acc& firstprivate(s1, inv_eps_scale, inv_mu_scale) private(b,cells,i,i0,li,d_field,dxyz,kappa,ss,q_line)
      !$omp OMPLOOP collapse(4) DEVICEPTR(q_gpu, dq_gpu, q_face_gpu, blocks_gpu, start_gpu, cells_gpu, kappa_gpu, dxyz_gpu) &
      !$omp& firstprivate(s1, inv_eps_scale, inv_mu_scale) private(b,cells,i,i0,li,d_field,dxyz,kappa,ss,q_line)
      do k = 1, nk
         do j = 1, nj
            do li = 1, ubound(q_face_gpu, dim=2)
               do lid = 1, size(blocks_gpu)
                  b = blocks_gpu(lid)
                  i0 = start_gpu(lid)
                  cells = cells_gpu(lid)
                  if (li <= cells) then
                     i = i0 + li - 1_I4P
                     dxyz = dxyz_gpu(b,1)
                     kappa = kappa_gpu(lid,li)
                     !$acc loop seq
                     do ss = 1 - s1, 1 + s1
                        q_line(ss) = q_gpu(b,i+ss-1_I4P,j,k,VAR_BZ)
                     enddo
                     call gideon_fd_d1_c(order=2*s1, q=q_line(1-s1:1+s1), ds=dxyz, d=d_field)
                     dq_gpu(b,i,j,k,VAR_DY) = dq_gpu(b,i,j,k,VAR_DY) + (1._R8P / kappa - 1._R8P) * (-d_field * inv_mu_scale) &
                          + q_face_gpu(lid,li,j,k,4)
                     !$acc loop seq
                     do ss = 1 - s1, 1 + s1
                        q_line(ss) = q_gpu(b,i+ss-1_I4P,j,k,VAR_BY)
                     enddo
                     call gideon_fd_d1_c(order=2*s1, q=q_line(1-s1:1+s1), ds=dxyz, d=d_field)
                     dq_gpu(b,i,j,k,VAR_DZ) = dq_gpu(b,i,j,k,VAR_DZ) + (1._R8P / kappa - 1._R8P) * (d_field * inv_mu_scale) &
                          - q_face_gpu(lid,li,j,k,3)
                     !$acc loop seq
                     do ss = 1 - s1, 1 + s1
                        q_line(ss) = q_gpu(b,i+ss-1_I4P,j,k,VAR_DZ)
                     enddo
                     call gideon_fd_d1_c(order=2*s1, q=q_line(1-s1:1+s1), ds=dxyz, d=d_field)
                     dq_gpu(b,i,j,k,VAR_BY) = dq_gpu(b,i,j,k,VAR_BY) + (1._R8P / kappa - 1._R8P) * (d_field * inv_eps_scale) &
                          - q_face_gpu(lid,li,j,k,2)
                     !$acc loop seq
                     do ss = 1 - s1, 1 + s1
                        q_line(ss) = q_gpu(b,i+ss-1_I4P,j,k,VAR_DY)
                     enddo
                     call gideon_fd_d1_c(order=2*s1, q=q_line(1-s1:1+s1), ds=dxyz, d=d_field)
                     dq_gpu(b,i,j,k,VAR_BZ) = dq_gpu(b,i,j,k,VAR_BZ) + (1._R8P / kappa - 1._R8P) * (-d_field * inv_eps_scale) &
                          + q_face_gpu(lid,li,j,k,1)
                  endif
               enddo
            enddo
         enddo
      enddo
      endsubroutine apply_x_face_field_correction_dev

      subroutine compute_x_face_pml_rhs_dev(q_face_gpu, dq_face_gpu, blocks_gpu, start_gpu, cells_gpu, gamma_gpu, alpha_gpu, &
           kappa_gpu, lam_gpu)
      real(R8P),    intent(in)    :: q_face_gpu(:,:,:,:,:)
      real(R8P),    intent(inout) :: dq_face_gpu(:,:,:,:,:)
      real(R8P),    intent(inout) :: lam_gpu(:,:,:,:,:) !< Decay rate (written with the exact decay).
      integer(I4P), intent(in)    :: blocks_gpu(:), start_gpu(:), cells_gpu(:)
      real(R8P),    intent(in)    :: gamma_gpu(:,:), alpha_gpu(:,:), kappa_gpu(:,:)
      integer(I4P)                :: b, cells, i, i0, j, k, lid, li, ss
      real(R8P)                   :: alpha, d_field, dxyz, gamma, kappa
      real(R8P)                   :: q_line(1-GIDEON_S_MAX:1+GIDEON_S_MAX)
      !$acc routine(gideon_fd_d1_c)
      !$omp declare target(gideon_fd_d1_c)

      !$acc parallel loop gang vector collapse(4) independent &
      !$acc& DEVICEVAR(q_gpu,q_face_gpu,dq_face_gpu,lam_gpu,blocks_gpu,start_gpu,cells_gpu,gamma_gpu,alpha_gpu,kappa_gpu,dxyz_gpu) &
      !$acc& firstprivate(s1, inv_eps_scale, inv_mu_scale, exact) private(b,cells,i,i0,li,d_field,dxyz,gamma,alpha,kappa,ss,q_line)
      !$omp OMPLOOP collapse(4) &
      !$omp& DEVICEPTR(q_gpu,q_face_gpu,dq_face_gpu,lam_gpu,blocks_gpu,start_gpu,cells_gpu,gamma_gpu,alpha_gpu,kappa_gpu,dxyz_gpu) &
      !$omp& firstprivate(s1, inv_eps_scale, inv_mu_scale, exact) private(b,cells,i,i0,li,d_field,dxyz,gamma,alpha,kappa,ss,q_line)
      do k = 1, nk
         do j = 1, nj
            do li = 1, ubound(q_face_gpu, dim=2)
               do lid = 1, size(blocks_gpu)
                  b = blocks_gpu(lid)
                  i0 = start_gpu(lid)
                  cells = cells_gpu(lid)
                  if (li <= cells) then
                     i = i0 + li - 1_I4P
                     dxyz = dxyz_gpu(b,1)
                     gamma = gamma_gpu(lid,li)
                     alpha = alpha_gpu(lid,li)
                     kappa = kappa_gpu(lid,li)
                     !$acc loop seq
                     do ss = 1 - s1, 1 + s1
                        q_line(ss) = q_gpu(b,i+ss-1_I4P,j,k,VAR_DY)
                     enddo
                     call gideon_fd_d1_c(order=2*s1, q=q_line(1-s1:1+s1), ds=dxyz, d=d_field)
                     if (exact) then ! the decay integrated by SELAH: the source alone, lambda for its decay=
                        lam_gpu(lid,li,j,k,1) = alpha + gamma / kappa
                        dq_face_gpu(lid,li,j,k,1) = gamma / kappa**2 * d_field * inv_eps_scale
                     else
                        dq_face_gpu(lid,li,j,k,1) = gamma / kappa**2 * d_field * inv_eps_scale - (alpha + gamma / kappa) &
                             * q_face_gpu(lid,li,j,k,1)
                     endif
                     !$acc loop seq
                     do ss = 1 - s1, 1 + s1
                        q_line(ss) = q_gpu(b,i+ss-1_I4P,j,k,VAR_DZ)
                     enddo
                     call gideon_fd_d1_c(order=2*s1, q=q_line(1-s1:1+s1), ds=dxyz, d=d_field)
                     if (exact) then ! the decay integrated by SELAH: the source alone, lambda for its decay=
                        lam_gpu(lid,li,j,k,2) = alpha + gamma / kappa
                        dq_face_gpu(lid,li,j,k,2) = gamma / kappa**2 * d_field * inv_eps_scale
                     else
                        dq_face_gpu(lid,li,j,k,2) = gamma / kappa**2 * d_field * inv_eps_scale - (alpha + gamma / kappa) &
                             * q_face_gpu(lid,li,j,k,2)
                     endif
                     !$acc loop seq
                     do ss = 1 - s1, 1 + s1
                        q_line(ss) = q_gpu(b,i+ss-1_I4P,j,k,VAR_BY)
                     enddo
                     call gideon_fd_d1_c(order=2*s1, q=q_line(1-s1:1+s1), ds=dxyz, d=d_field)
                     if (exact) then ! the decay integrated by SELAH: the source alone, lambda for its decay=
                        lam_gpu(lid,li,j,k,3) = alpha + gamma / kappa
                        dq_face_gpu(lid,li,j,k,3) = gamma / kappa**2 * d_field * inv_mu_scale
                     else
                        dq_face_gpu(lid,li,j,k,3) = gamma / kappa**2 * d_field * inv_mu_scale - (alpha + gamma / kappa) &
                             * q_face_gpu(lid,li,j,k,3)
                     endif
                     !$acc loop seq
                     do ss = 1 - s1, 1 + s1
                        q_line(ss) = q_gpu(b,i+ss-1_I4P,j,k,VAR_BZ)
                     enddo
                     call gideon_fd_d1_c(order=2*s1, q=q_line(1-s1:1+s1), ds=dxyz, d=d_field)
                     if (exact) then ! the decay integrated by SELAH: the source alone, lambda for its decay=
                        lam_gpu(lid,li,j,k,4) = alpha + gamma / kappa
                        dq_face_gpu(lid,li,j,k,4) = gamma / kappa**2 * d_field * inv_mu_scale
                     else
                        dq_face_gpu(lid,li,j,k,4) = gamma / kappa**2 * d_field * inv_mu_scale - (alpha + gamma / kappa) &
                             * q_face_gpu(lid,li,j,k,4)
                     endif
                  endif
               enddo
            enddo
         enddo
      enddo
      endsubroutine compute_x_face_pml_rhs_dev

      subroutine apply_y_face_field_correction_dev(q_face_gpu, blocks_gpu, start_gpu, cells_gpu, kappa_gpu)
      real(R8P),    intent(in)    :: q_face_gpu(:,:,:,:,:)
      integer(I4P), intent(in)    :: blocks_gpu(:), start_gpu(:), cells_gpu(:)
      real(R8P),    intent(in)    :: kappa_gpu(:,:)
      integer(I4P)                :: b, cells, i, j, j0, k, lid, lj, ss
      real(R8P)                   :: d_field, dxyz, kappa
      real(R8P)                   :: q_line(1-GIDEON_S_MAX:1+GIDEON_S_MAX)
      !$acc routine(gideon_fd_d1_c)
      !$omp declare target(gideon_fd_d1_c)

      !$acc parallel loop gang vector collapse(4) independent &
      !$acc& DEVICEVAR(q_gpu, dq_gpu, q_face_gpu, blocks_gpu, start_gpu, cells_gpu, kappa_gpu, dxyz_gpu) &
      !$acc& firstprivate(s1, inv_eps_scale, inv_mu_scale) private(b,cells,j,j0,lj,d_field,dxyz,kappa,ss,q_line)
      !$omp OMPLOOP collapse(4) DEVICEPTR(q_gpu, dq_gpu, q_face_gpu, blocks_gpu, start_gpu, cells_gpu, kappa_gpu, dxyz_gpu) &
      !$omp& firstprivate(s1, inv_eps_scale, inv_mu_scale) private(b,cells,j,j0,lj,d_field,dxyz,kappa,ss,q_line)
      do k = 1, nk
         do lj = 1, ubound(q_face_gpu, dim=3)
            do i = 1, ni
               do lid = 1, size(blocks_gpu)
                  b = blocks_gpu(lid)
                  j0 = start_gpu(lid)
                  cells = cells_gpu(lid)
                  if (lj <= cells) then
                     j = j0 + lj - 1_I4P
                     dxyz = dxyz_gpu(b,2)
                     kappa = kappa_gpu(lid,lj)
                     !$acc loop seq
                     do ss = 1 - s1, 1 + s1
                        q_line(ss) = q_gpu(b,i,j+ss-1_I4P,k,VAR_BZ)
                     enddo
                     call gideon_fd_d1_c(order=2*s1, q=q_line(1-s1:1+s1), ds=dxyz, d=d_field)
                     dq_gpu(b,i,j,k,VAR_DX) = dq_gpu(b,i,j,k,VAR_DX) + (1._R8P / kappa - 1._R8P) * (d_field * inv_mu_scale) &
                          - q_face_gpu(lid,i,lj,k,4)
                     !$acc loop seq
                     do ss = 1 - s1, 1 + s1
                        q_line(ss) = q_gpu(b,i,j+ss-1_I4P,k,VAR_BX)
                     enddo
                     call gideon_fd_d1_c(order=2*s1, q=q_line(1-s1:1+s1), ds=dxyz, d=d_field)
                     dq_gpu(b,i,j,k,VAR_DZ) = dq_gpu(b,i,j,k,VAR_DZ) + (1._R8P / kappa - 1._R8P) * (-d_field * inv_mu_scale) &
                          + q_face_gpu(lid,i,lj,k,3)
                     !$acc loop seq
                     do ss = 1 - s1, 1 + s1
                        q_line(ss) = q_gpu(b,i,j+ss-1_I4P,k,VAR_DZ)
                     enddo
                     call gideon_fd_d1_c(order=2*s1, q=q_line(1-s1:1+s1), ds=dxyz, d=d_field)
                     dq_gpu(b,i,j,k,VAR_BX) = dq_gpu(b,i,j,k,VAR_BX) + (1._R8P / kappa - 1._R8P) * (-d_field * inv_eps_scale) &
                          + q_face_gpu(lid,i,lj,k,2)
                     !$acc loop seq
                     do ss = 1 - s1, 1 + s1
                        q_line(ss) = q_gpu(b,i,j+ss-1_I4P,k,VAR_DX)
                     enddo
                     call gideon_fd_d1_c(order=2*s1, q=q_line(1-s1:1+s1), ds=dxyz, d=d_field)
                     dq_gpu(b,i,j,k,VAR_BZ) = dq_gpu(b,i,j,k,VAR_BZ) + (1._R8P / kappa - 1._R8P) * (d_field * inv_eps_scale) &
                          - q_face_gpu(lid,i,lj,k,1)
                  endif
               enddo
            enddo
         enddo
      enddo
      endsubroutine apply_y_face_field_correction_dev

      subroutine compute_y_face_pml_rhs_dev(q_face_gpu, dq_face_gpu, blocks_gpu, start_gpu, cells_gpu, gamma_gpu, alpha_gpu, &
           kappa_gpu, lam_gpu)
      real(R8P),    intent(in)    :: q_face_gpu(:,:,:,:,:)
      real(R8P),    intent(inout) :: dq_face_gpu(:,:,:,:,:)
      real(R8P),    intent(inout) :: lam_gpu(:,:,:,:,:) !< Decay rate (written with the exact decay).
      integer(I4P), intent(in)    :: blocks_gpu(:), start_gpu(:), cells_gpu(:)
      real(R8P),    intent(in)    :: gamma_gpu(:,:), alpha_gpu(:,:), kappa_gpu(:,:)
      integer(I4P)                :: b, cells, i, j, j0, k, lid, lj, ss
      real(R8P)                   :: alpha, d_field, dxyz, gamma, kappa
      real(R8P)                   :: q_line(1-GIDEON_S_MAX:1+GIDEON_S_MAX)
      !$acc routine(gideon_fd_d1_c)
      !$omp declare target(gideon_fd_d1_c)

      !$acc parallel loop gang vector collapse(4) independent &
      !$acc& DEVICEVAR(q_gpu,q_face_gpu,dq_face_gpu,lam_gpu,blocks_gpu,start_gpu,cells_gpu,gamma_gpu,alpha_gpu,kappa_gpu,dxyz_gpu) &
      !$acc& firstprivate(s1, inv_eps_scale, inv_mu_scale, exact) private(b,cells,j,j0,lj,d_field,dxyz,gamma,alpha,kappa,ss,q_line)
      !$omp OMPLOOP collapse(4) &
      !$omp& DEVICEPTR(q_gpu,q_face_gpu,dq_face_gpu,lam_gpu,blocks_gpu,start_gpu,cells_gpu,gamma_gpu,alpha_gpu,kappa_gpu,dxyz_gpu) &
      !$omp& firstprivate(s1, inv_eps_scale, inv_mu_scale, exact) private(b,cells,j,j0,lj,d_field,dxyz,gamma,alpha,kappa,ss,q_line)
      do k = 1, nk
         do lj = 1, ubound(q_face_gpu, dim=3)
            do i = 1, ni
               do lid = 1, size(blocks_gpu)
                  b = blocks_gpu(lid)
                  j0 = start_gpu(lid)
                  cells = cells_gpu(lid)
                  if (lj <= cells) then
                     j = j0 + lj - 1_I4P
                     dxyz = dxyz_gpu(b,2)
                     gamma = gamma_gpu(lid,lj)
                     alpha = alpha_gpu(lid,lj)
                     kappa = kappa_gpu(lid,lj)
                     !$acc loop seq
                     do ss = 1 - s1, 1 + s1
                        q_line(ss) = q_gpu(b,i,j+ss-1_I4P,k,VAR_DX)
                     enddo
                     call gideon_fd_d1_c(order=2*s1, q=q_line(1-s1:1+s1), ds=dxyz, d=d_field)
                     if (exact) then ! the decay integrated by SELAH: the source alone, lambda for its decay=
                        lam_gpu(lid,i,lj,k,1) = alpha + gamma / kappa
                        dq_face_gpu(lid,i,lj,k,1) = gamma / kappa**2 * d_field * inv_eps_scale
                     else
                        dq_face_gpu(lid,i,lj,k,1) = gamma / kappa**2 * d_field * inv_eps_scale - (alpha + gamma / kappa) &
                             * q_face_gpu(lid,i,lj,k,1)
                     endif
                     !$acc loop seq
                     do ss = 1 - s1, 1 + s1
                        q_line(ss) = q_gpu(b,i,j+ss-1_I4P,k,VAR_DZ)
                     enddo
                     call gideon_fd_d1_c(order=2*s1, q=q_line(1-s1:1+s1), ds=dxyz, d=d_field)
                     if (exact) then ! the decay integrated by SELAH: the source alone, lambda for its decay=
                        lam_gpu(lid,i,lj,k,2) = alpha + gamma / kappa
                        dq_face_gpu(lid,i,lj,k,2) = gamma / kappa**2 * d_field * inv_eps_scale
                     else
                        dq_face_gpu(lid,i,lj,k,2) = gamma / kappa**2 * d_field * inv_eps_scale - (alpha + gamma / kappa) &
                             * q_face_gpu(lid,i,lj,k,2)
                     endif
                     !$acc loop seq
                     do ss = 1 - s1, 1 + s1
                        q_line(ss) = q_gpu(b,i,j+ss-1_I4P,k,VAR_BX)
                     enddo
                     call gideon_fd_d1_c(order=2*s1, q=q_line(1-s1:1+s1), ds=dxyz, d=d_field)
                     if (exact) then ! the decay integrated by SELAH: the source alone, lambda for its decay=
                        lam_gpu(lid,i,lj,k,3) = alpha + gamma / kappa
                        dq_face_gpu(lid,i,lj,k,3) = gamma / kappa**2 * d_field * inv_mu_scale
                     else
                        dq_face_gpu(lid,i,lj,k,3) = gamma / kappa**2 * d_field * inv_mu_scale - (alpha + gamma / kappa) &
                             * q_face_gpu(lid,i,lj,k,3)
                     endif
                     !$acc loop seq
                     do ss = 1 - s1, 1 + s1
                        q_line(ss) = q_gpu(b,i,j+ss-1_I4P,k,VAR_BZ)
                     enddo
                     call gideon_fd_d1_c(order=2*s1, q=q_line(1-s1:1+s1), ds=dxyz, d=d_field)
                     if (exact) then ! the decay integrated by SELAH: the source alone, lambda for its decay=
                        lam_gpu(lid,i,lj,k,4) = alpha + gamma / kappa
                        dq_face_gpu(lid,i,lj,k,4) = gamma / kappa**2 * d_field * inv_mu_scale
                     else
                        dq_face_gpu(lid,i,lj,k,4) = gamma / kappa**2 * d_field * inv_mu_scale - (alpha + gamma / kappa) &
                             * q_face_gpu(lid,i,lj,k,4)
                     endif
                  endif
               enddo
            enddo
         enddo
      enddo
      endsubroutine compute_y_face_pml_rhs_dev

      subroutine apply_z_face_field_correction_dev(q_face_gpu, blocks_gpu, start_gpu, cells_gpu, kappa_gpu)
      real(R8P),    intent(in)    :: q_face_gpu(:,:,:,:,:)
      integer(I4P), intent(in)    :: blocks_gpu(:), start_gpu(:), cells_gpu(:)
      real(R8P),    intent(in)    :: kappa_gpu(:,:)
      integer(I4P)                :: b, cells, i, j, k, k0, lid, lk, ss
      real(R8P)                   :: d_field, dxyz, kappa
      real(R8P)                   :: q_line(1-GIDEON_S_MAX:1+GIDEON_S_MAX)
      !$acc routine(gideon_fd_d1_c)
      !$omp declare target(gideon_fd_d1_c)

      !$acc parallel loop gang vector collapse(4) independent &
      !$acc& DEVICEVAR(q_gpu, dq_gpu, q_face_gpu, blocks_gpu, start_gpu, cells_gpu, kappa_gpu, dxyz_gpu) &
      !$acc& firstprivate(s1, inv_eps_scale, inv_mu_scale) private(b,cells,k,k0,lk,d_field,dxyz,kappa,ss,q_line)
      !$omp OMPLOOP collapse(4) DEVICEPTR(q_gpu, dq_gpu, q_face_gpu, blocks_gpu, start_gpu, cells_gpu, kappa_gpu, dxyz_gpu) &
      !$omp& firstprivate(s1, inv_eps_scale, inv_mu_scale) private(b,cells,k,k0,lk,d_field,dxyz,kappa,ss,q_line)
      do lk = 1, ubound(q_face_gpu, dim=4)
         do j = 1, nj
            do i = 1, ni
               do lid = 1, size(blocks_gpu)
                  b = blocks_gpu(lid)
                  k0 = start_gpu(lid)
                  cells = cells_gpu(lid)
                  if (lk <= cells) then
                     k = k0 + lk - 1_I4P
                     dxyz = dxyz_gpu(b,3)
                     kappa = kappa_gpu(lid,lk)
                     !$acc loop seq
                     do ss = 1 - s1, 1 + s1
                        q_line(ss) = q_gpu(b,i,j,k+ss-1_I4P,VAR_BY)
                     enddo
                     call gideon_fd_d1_c(order=2*s1, q=q_line(1-s1:1+s1), ds=dxyz, d=d_field)
                     dq_gpu(b,i,j,k,VAR_DX) = dq_gpu(b,i,j,k,VAR_DX) + (1._R8P / kappa - 1._R8P) * (-d_field * inv_mu_scale) &
                          + q_face_gpu(lid,i,j,lk,4)
                     !$acc loop seq
                     do ss = 1 - s1, 1 + s1
                        q_line(ss) = q_gpu(b,i,j,k+ss-1_I4P,VAR_BX)
                     enddo
                     call gideon_fd_d1_c(order=2*s1, q=q_line(1-s1:1+s1), ds=dxyz, d=d_field)
                     dq_gpu(b,i,j,k,VAR_DY) = dq_gpu(b,i,j,k,VAR_DY) + (1._R8P / kappa - 1._R8P) * (d_field * inv_mu_scale) &
                          - q_face_gpu(lid,i,j,lk,3)
                     !$acc loop seq
                     do ss = 1 - s1, 1 + s1
                        q_line(ss) = q_gpu(b,i,j,k+ss-1_I4P,VAR_DY)
                     enddo
                     call gideon_fd_d1_c(order=2*s1, q=q_line(1-s1:1+s1), ds=dxyz, d=d_field)
                     dq_gpu(b,i,j,k,VAR_BX) = dq_gpu(b,i,j,k,VAR_BX) + (1._R8P / kappa - 1._R8P) * (d_field * inv_eps_scale) &
                          - q_face_gpu(lid,i,j,lk,2)
                     !$acc loop seq
                     do ss = 1 - s1, 1 + s1
                        q_line(ss) = q_gpu(b,i,j,k+ss-1_I4P,VAR_DX)
                     enddo
                     call gideon_fd_d1_c(order=2*s1, q=q_line(1-s1:1+s1), ds=dxyz, d=d_field)
                     dq_gpu(b,i,j,k,VAR_BY) = dq_gpu(b,i,j,k,VAR_BY) + (1._R8P / kappa - 1._R8P) * (-d_field * inv_eps_scale) &
                          + q_face_gpu(lid,i,j,lk,1)
                  endif
               enddo
            enddo
         enddo
      enddo
      endsubroutine apply_z_face_field_correction_dev

      subroutine compute_z_face_pml_rhs_dev(q_face_gpu, dq_face_gpu, blocks_gpu, start_gpu, cells_gpu, gamma_gpu, alpha_gpu, &
           kappa_gpu, lam_gpu)
      real(R8P),    intent(in)    :: q_face_gpu(:,:,:,:,:)
      real(R8P),    intent(inout) :: dq_face_gpu(:,:,:,:,:)
      real(R8P),    intent(inout) :: lam_gpu(:,:,:,:,:) !< Decay rate (written with the exact decay).
      integer(I4P), intent(in)    :: blocks_gpu(:), start_gpu(:), cells_gpu(:)
      real(R8P),    intent(in)    :: gamma_gpu(:,:), alpha_gpu(:,:), kappa_gpu(:,:)
      integer(I4P)                :: b, cells, i, j, k, k0, lid, lk, ss
      real(R8P)                   :: alpha, d_field, dxyz, gamma, kappa
      real(R8P)                   :: q_line(1-GIDEON_S_MAX:1+GIDEON_S_MAX)
      !$acc routine(gideon_fd_d1_c)
      !$omp declare target(gideon_fd_d1_c)

      !$acc parallel loop gang vector collapse(4) independent &
      !$acc& DEVICEVAR(q_gpu,q_face_gpu,dq_face_gpu,lam_gpu,blocks_gpu,start_gpu,cells_gpu,gamma_gpu,alpha_gpu,kappa_gpu,dxyz_gpu) &
      !$acc& firstprivate(s1, inv_eps_scale, inv_mu_scale, exact) private(b,cells,k,k0,lk,d_field,dxyz,gamma,alpha,kappa,ss,q_line)
      !$omp OMPLOOP collapse(4) &
      !$omp& DEVICEPTR(q_gpu,q_face_gpu,dq_face_gpu,lam_gpu,blocks_gpu,start_gpu,cells_gpu,gamma_gpu,alpha_gpu,kappa_gpu,dxyz_gpu) &
      !$omp& firstprivate(s1, inv_eps_scale, inv_mu_scale, exact) private(b,cells,k,k0,lk,d_field,dxyz,gamma,alpha,kappa,ss,q_line)
      do lk = 1, ubound(q_face_gpu, dim=4)
         do j = 1, nj
            do i = 1, ni
               do lid = 1, size(blocks_gpu)
                  b = blocks_gpu(lid)
                  k0 = start_gpu(lid)
                  cells = cells_gpu(lid)
                  if (lk <= cells) then
                     k = k0 + lk - 1_I4P
                     dxyz = dxyz_gpu(b,3)
                     gamma = gamma_gpu(lid,lk)
                     alpha = alpha_gpu(lid,lk)
                     kappa = kappa_gpu(lid,lk)
                     !$acc loop seq
                     do ss = 1 - s1, 1 + s1
                        q_line(ss) = q_gpu(b,i,j,k+ss-1_I4P,VAR_DX)
                     enddo
                     call gideon_fd_d1_c(order=2*s1, q=q_line(1-s1:1+s1), ds=dxyz, d=d_field)
                     if (exact) then ! the decay integrated by SELAH: the source alone, lambda for its decay=
                        lam_gpu(lid,i,j,lk,1) = alpha + gamma / kappa
                        dq_face_gpu(lid,i,j,lk,1) = gamma / kappa**2 * d_field * inv_eps_scale
                     else
                        dq_face_gpu(lid,i,j,lk,1) = gamma / kappa**2 * d_field * inv_eps_scale - (alpha + gamma / kappa) &
                             * q_face_gpu(lid,i,j,lk,1)
                     endif
                     !$acc loop seq
                     do ss = 1 - s1, 1 + s1
                        q_line(ss) = q_gpu(b,i,j,k+ss-1_I4P,VAR_DY)
                     enddo
                     call gideon_fd_d1_c(order=2*s1, q=q_line(1-s1:1+s1), ds=dxyz, d=d_field)
                     if (exact) then ! the decay integrated by SELAH: the source alone, lambda for its decay=
                        lam_gpu(lid,i,j,lk,2) = alpha + gamma / kappa
                        dq_face_gpu(lid,i,j,lk,2) = gamma / kappa**2 * d_field * inv_eps_scale
                     else
                        dq_face_gpu(lid,i,j,lk,2) = gamma / kappa**2 * d_field * inv_eps_scale - (alpha + gamma / kappa) &
                             * q_face_gpu(lid,i,j,lk,2)
                     endif
                     !$acc loop seq
                     do ss = 1 - s1, 1 + s1
                        q_line(ss) = q_gpu(b,i,j,k+ss-1_I4P,VAR_BX)
                     enddo
                     call gideon_fd_d1_c(order=2*s1, q=q_line(1-s1:1+s1), ds=dxyz, d=d_field)
                     if (exact) then ! the decay integrated by SELAH: the source alone, lambda for its decay=
                        lam_gpu(lid,i,j,lk,3) = alpha + gamma / kappa
                        dq_face_gpu(lid,i,j,lk,3) = gamma / kappa**2 * d_field * inv_mu_scale
                     else
                        dq_face_gpu(lid,i,j,lk,3) = gamma / kappa**2 * d_field * inv_mu_scale - (alpha + gamma / kappa) &
                             * q_face_gpu(lid,i,j,lk,3)
                     endif
                     !$acc loop seq
                     do ss = 1 - s1, 1 + s1
                        q_line(ss) = q_gpu(b,i,j,k+ss-1_I4P,VAR_BY)
                     enddo
                     call gideon_fd_d1_c(order=2*s1, q=q_line(1-s1:1+s1), ds=dxyz, d=d_field)
                     if (exact) then ! the decay integrated by SELAH: the source alone, lambda for its decay=
                        lam_gpu(lid,i,j,lk,4) = alpha + gamma / kappa
                        dq_face_gpu(lid,i,j,lk,4) = gamma / kappa**2 * d_field * inv_mu_scale
                     else
                        dq_face_gpu(lid,i,j,lk,4) = gamma / kappa**2 * d_field * inv_mu_scale - (alpha + gamma / kappa) &
                             * q_face_gpu(lid,i,j,lk,4)
                     endif
                  endif
               enddo
            enddo
         enddo
      enddo
      endsubroutine compute_z_face_pml_rhs_dev
   endsubroutine apply_pml_fd_centered_ade_dev

   subroutine fd_centered_plain_dev_kernel(ni, nj, nk, ngc, blocks_number, var_jx, var_jy, var_jz, s1, &
                                           inv_mu_scale, inv_eps_scale, dxyz_gpu, q_gpu, dq_gpu)
   !< Centered-FD Maxwell residual without hyperbolic cleaning.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc, blocks_number, var_jx, var_jy, var_jz, s1
   real(R8P),    intent(in)    :: inv_mu_scale, inv_eps_scale
   real(R8P),    intent(in)    :: dxyz_gpu(1:,1:)
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(inout) :: dq_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   integer(I4P)                :: i, j, k, b, s
   real(R8P)                   :: curlD(3), curlB(3), dxyz_b(3)
   real(R8P)                   :: qsx_y(1-GIDEON_S_MAX:1+GIDEON_S_MAX), qsx_z(1-GIDEON_S_MAX:1+GIDEON_S_MAX)
   real(R8P)                   :: qsy_x(1-GIDEON_S_MAX:1+GIDEON_S_MAX), qsy_z(1-GIDEON_S_MAX:1+GIDEON_S_MAX)
   real(R8P)                   :: qsz_x(1-GIDEON_S_MAX:1+GIDEON_S_MAX), qsz_y(1-GIDEON_S_MAX:1+GIDEON_S_MAX)

   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(dxyz_gpu,q_gpu,dq_gpu) &
   !$acc& firstprivate(var_jx,var_jy,var_jz,s1,inv_mu_scale,inv_eps_scale)                 &
   !$acc& private(curlD,curlB,qsx_y,qsx_z,qsy_x,qsy_z,qsz_x,qsz_y,dxyz_b)
   !$omp OMPLOOP collapse(4) DEVICEPTR(dxyz_gpu,q_gpu,dq_gpu) &
   !$omp& firstprivate(var_jx,var_jy,var_jz,s1,inv_mu_scale,inv_eps_scale) &
   !$omp& private(curlD,curlB,qsx_y,qsx_z,qsy_x,qsy_z,qsz_x,qsz_y,dxyz_b)
   do k=1,nk
   do j=1,nj
   do i=1,ni
   do b=1,blocks_number
      dxyz_b(1) = dxyz_gpu(b,1) ; dxyz_b(2) = dxyz_gpu(b,2) ; dxyz_b(3) = dxyz_gpu(b,3)
      !$acc loop seq
      do s=1-s1, 1+s1
         qsx_y(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_DY)
         qsx_z(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_DZ)
         qsy_x(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_DX)
         qsy_z(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_DZ)
         qsz_x(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_DX)
         qsz_y(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_DY)
      enddo
      call gideon_fd_curl_c(order=2*s1, vy_x=qsx_y(1-s1:1+s1), vz_x=qsx_z(1-s1:1+s1), vx_y=qsy_x(1-s1:1+s1), &
                            vz_y=qsy_z(1-s1:1+s1), vx_z=qsz_x(1-s1:1+s1), vy_z=qsz_y(1-s1:1+s1), dxyz=dxyz_b, c=curlD)
      !$acc loop seq
      do s=1-s1, 1+s1
         qsx_y(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_BY)
         qsx_z(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_BZ)
         qsy_x(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_BX)
         qsy_z(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_BZ)
         qsz_x(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_BX)
         qsz_y(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_BY)
      enddo
      call gideon_fd_curl_c(order=2*s1, vy_x=qsx_y(1-s1:1+s1), vz_x=qsx_z(1-s1:1+s1), vx_y=qsy_x(1-s1:1+s1), &
                            vz_y=qsy_z(1-s1:1+s1), vx_z=qsz_x(1-s1:1+s1), vy_z=qsz_y(1-s1:1+s1), dxyz=dxyz_b, c=curlB)
      dq_gpu(b,i,j,k,VAR_DX) =  curlB(1) * inv_mu_scale - q_gpu(b,i,j,k,var_jx)
      dq_gpu(b,i,j,k,VAR_DY) =  curlB(2) * inv_mu_scale - q_gpu(b,i,j,k,var_jy)
      dq_gpu(b,i,j,k,VAR_DZ) =  curlB(3) * inv_mu_scale - q_gpu(b,i,j,k,var_jz)
      dq_gpu(b,i,j,k,VAR_BX) = -curlD(1) * inv_eps_scale
      dq_gpu(b,i,j,k,VAR_BY) = -curlD(2) * inv_eps_scale
      dq_gpu(b,i,j,k,VAR_BZ) = -curlD(3) * inv_eps_scale
   enddo
   enddo
   enddo
   enddo
   endsubroutine fd_centered_plain_dev_kernel

   subroutine fd_centered_phi_dev_kernel(ni, nj, nk, ngc, blocks_number, var_jx, var_jy, var_jz, s1, &
                                         inv_mu_scale, inv_eps_scale, chi_wave, alpha, ivar_phi, &
                                         rho_ivar, use_rho, dxyz_gpu, q_gpu, dq_gpu)
   !< Centered-FD Maxwell residual with phi cleaning only.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc, blocks_number, var_jx, var_jy, var_jz, s1, ivar_phi
   integer(I4P), intent(in)    :: rho_ivar, use_rho
   real(R8P),    intent(in)    :: inv_mu_scale, inv_eps_scale, chi_wave, alpha
   real(R8P),    intent(in)    :: dxyz_gpu(1:,1:)
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(inout) :: dq_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   integer(I4P)                :: i, j, k, b, s
   real(R8P)                   :: curlD(3), curlB(3), gradphi(3), divergenceD, dxyz_b(3)
   real(R8P)                   :: qsx_y(1-GIDEON_S_MAX:1+GIDEON_S_MAX), qsx_z(1-GIDEON_S_MAX:1+GIDEON_S_MAX)
   real(R8P)                   :: qsy_x(1-GIDEON_S_MAX:1+GIDEON_S_MAX), qsy_z(1-GIDEON_S_MAX:1+GIDEON_S_MAX)
   real(R8P)                   :: qsz_x(1-GIDEON_S_MAX:1+GIDEON_S_MAX), qsz_y(1-GIDEON_S_MAX:1+GIDEON_S_MAX)
   real(R8P)                   :: qsx_x(1-GIDEON_S_MAX:1+GIDEON_S_MAX), qsy_y(1-GIDEON_S_MAX:1+GIDEON_S_MAX)
   real(R8P)                   :: qsz_z(1-GIDEON_S_MAX:1+GIDEON_S_MAX)

   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(dxyz_gpu,q_gpu,dq_gpu) &
   !$acc& firstprivate(var_jx,var_jy,var_jz,s1,inv_mu_scale,inv_eps_scale,chi_wave,alpha,ivar_phi,rho_ivar,use_rho) &
   !$acc& private(curlD,curlB,gradphi,divergenceD,qsx_y,qsx_z,qsy_x,qsy_z,qsz_x,qsz_y,qsx_x,qsy_y,qsz_z,dxyz_b)
   !$omp OMPLOOP collapse(4) DEVICEPTR(dxyz_gpu,q_gpu,dq_gpu) &
   !$omp& firstprivate(var_jx,var_jy,var_jz,s1,inv_mu_scale,inv_eps_scale,chi_wave,alpha,ivar_phi,rho_ivar,use_rho) &
   !$omp& private(curlD,curlB,gradphi,divergenceD,qsx_y,qsx_z,qsy_x,qsy_z,qsz_x,qsz_y,qsx_x,qsy_y,qsz_z,dxyz_b)
   do k=1,nk
   do j=1,nj
   do i=1,ni
   do b=1,blocks_number
      dxyz_b(1) = dxyz_gpu(b,1) ; dxyz_b(2) = dxyz_gpu(b,2) ; dxyz_b(3) = dxyz_gpu(b,3)
      !$acc loop seq
      do s=1-s1, 1+s1
         qsx_y(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_DY)
         qsx_z(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_DZ)
         qsy_x(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_DX)
         qsy_z(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_DZ)
         qsz_x(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_DX)
         qsz_y(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_DY)
      enddo
      call gideon_fd_curl_c(order=2*s1, vy_x=qsx_y(1-s1:1+s1), vz_x=qsx_z(1-s1:1+s1), vx_y=qsy_x(1-s1:1+s1), &
                            vz_y=qsy_z(1-s1:1+s1), vx_z=qsz_x(1-s1:1+s1), vy_z=qsz_y(1-s1:1+s1), dxyz=dxyz_b, c=curlD)
      !$acc loop seq
      do s=1-s1, 1+s1
         qsx_y(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_BY)
         qsx_z(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_BZ)
         qsy_x(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_BX)
         qsy_z(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_BZ)
         qsz_x(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_BX)
         qsz_y(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_BY)
      enddo
      call gideon_fd_curl_c(order=2*s1, vy_x=qsx_y(1-s1:1+s1), vz_x=qsx_z(1-s1:1+s1), vx_y=qsy_x(1-s1:1+s1), &
                            vz_y=qsy_z(1-s1:1+s1), vx_z=qsz_x(1-s1:1+s1), vy_z=qsz_y(1-s1:1+s1), dxyz=dxyz_b, c=curlB)
      !$acc loop seq
      do s=1-s1, 1+s1
         qsx_x(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_DX)
         qsy_y(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_DY)
         qsz_z(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_DZ)
      enddo
      call gideon_fd_divergence_c(order=2*s1, vx_x=qsx_x(1-s1:1+s1), vy_y=qsy_y(1-s1:1+s1), vz_z=qsz_z(1-s1:1+s1), &
                                  dxyz=dxyz_b, div=divergenceD)
      if (use_rho /= 0_I4P) divergenceD = divergenceD - q_gpu(b,i,j,k,rho_ivar)
      !$acc loop seq
      do s=1-s1, 1+s1
         qsx_x(s) = q_gpu(b,i+s-1,j    ,k    ,ivar_phi)
         qsy_y(s) = q_gpu(b,i    ,j+s-1,k    ,ivar_phi)
         qsz_z(s) = q_gpu(b,i    ,j    ,k+s-1,ivar_phi)
      enddo
      call gideon_fd_gradient_c(order=2*s1, qx=qsx_x(1-s1:1+s1), qy=qsy_y(1-s1:1+s1), qz=qsz_z(1-s1:1+s1), dxyz=dxyz_b, &
                                g=gradphi)
      dq_gpu(b,i,j,k,VAR_DX) =  curlB(1) * inv_mu_scale - gradphi(1) - q_gpu(b,i,j,k,var_jx)
      dq_gpu(b,i,j,k,VAR_DY) =  curlB(2) * inv_mu_scale - gradphi(2) - q_gpu(b,i,j,k,var_jy)
      dq_gpu(b,i,j,k,VAR_DZ) =  curlB(3) * inv_mu_scale - gradphi(3) - q_gpu(b,i,j,k,var_jz)
      dq_gpu(b,i,j,k,VAR_BX) = -curlD(1) * inv_eps_scale
      dq_gpu(b,i,j,k,VAR_BY) = -curlD(2) * inv_eps_scale
      dq_gpu(b,i,j,k,VAR_BZ) = -curlD(3) * inv_eps_scale
      dq_gpu(b,i,j,k,ivar_phi) = -(chi_wave * chi_wave) * divergenceD - alpha * q_gpu(b,i,j,k,ivar_phi)
   enddo
   enddo
   enddo
   enddo
   endsubroutine fd_centered_phi_dev_kernel

   subroutine fd_centered_psi_dev_kernel(ni, nj, nk, ngc, blocks_number, var_jx, var_jy, var_jz, s1, &
                                         inv_mu_scale, inv_eps_scale, chi_wave, alpha, ivar_psi, &
                                         dxyz_gpu, q_gpu, dq_gpu)
   !< Centered-FD Maxwell residual with psi cleaning only.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc, blocks_number, var_jx, var_jy, var_jz, s1, ivar_psi
   real(R8P),    intent(in)    :: inv_mu_scale, inv_eps_scale, chi_wave, alpha
   real(R8P),    intent(in)    :: dxyz_gpu(1:,1:)
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(inout) :: dq_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   integer(I4P)                :: i, j, k, b, s
   real(R8P)                   :: curlD(3), curlB(3), gradpsi(3), divergenceB, dxyz_b(3)
   real(R8P)                   :: qsx_y(1-GIDEON_S_MAX:1+GIDEON_S_MAX), qsx_z(1-GIDEON_S_MAX:1+GIDEON_S_MAX)
   real(R8P)                   :: qsy_x(1-GIDEON_S_MAX:1+GIDEON_S_MAX), qsy_z(1-GIDEON_S_MAX:1+GIDEON_S_MAX)
   real(R8P)                   :: qsz_x(1-GIDEON_S_MAX:1+GIDEON_S_MAX), qsz_y(1-GIDEON_S_MAX:1+GIDEON_S_MAX)
   real(R8P)                   :: qsx_x(1-GIDEON_S_MAX:1+GIDEON_S_MAX), qsy_y(1-GIDEON_S_MAX:1+GIDEON_S_MAX)
   real(R8P)                   :: qsz_z(1-GIDEON_S_MAX:1+GIDEON_S_MAX)

   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(dxyz_gpu,q_gpu,dq_gpu) &
   !$acc& firstprivate(var_jx,var_jy,var_jz,s1,inv_mu_scale,inv_eps_scale,chi_wave,alpha,ivar_psi) &
   !$acc& private(curlD,curlB,gradpsi,divergenceB,qsx_y,qsx_z,qsy_x,qsy_z,qsz_x,qsz_y,qsx_x,qsy_y,qsz_z,dxyz_b)
   !$omp OMPLOOP collapse(4) DEVICEPTR(dxyz_gpu,q_gpu,dq_gpu) &
   !$omp& firstprivate(var_jx,var_jy,var_jz,s1,inv_mu_scale,inv_eps_scale,chi_wave,alpha,ivar_psi) &
   !$omp& private(curlD,curlB,gradpsi,divergenceB,qsx_y,qsx_z,qsy_x,qsy_z,qsz_x,qsz_y,qsx_x,qsy_y,qsz_z,dxyz_b)
   do k=1,nk
   do j=1,nj
   do i=1,ni
   do b=1,blocks_number
      dxyz_b(1) = dxyz_gpu(b,1) ; dxyz_b(2) = dxyz_gpu(b,2) ; dxyz_b(3) = dxyz_gpu(b,3)
      !$acc loop seq
      do s=1-s1, 1+s1
         qsx_y(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_DY)
         qsx_z(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_DZ)
         qsy_x(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_DX)
         qsy_z(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_DZ)
         qsz_x(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_DX)
         qsz_y(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_DY)
      enddo
      call gideon_fd_curl_c(order=2*s1, vy_x=qsx_y(1-s1:1+s1), vz_x=qsx_z(1-s1:1+s1), vx_y=qsy_x(1-s1:1+s1), &
                            vz_y=qsy_z(1-s1:1+s1), vx_z=qsz_x(1-s1:1+s1), vy_z=qsz_y(1-s1:1+s1), dxyz=dxyz_b, c=curlD)
      !$acc loop seq
      do s=1-s1, 1+s1
         qsx_y(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_BY)
         qsx_z(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_BZ)
         qsy_x(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_BX)
         qsy_z(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_BZ)
         qsz_x(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_BX)
         qsz_y(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_BY)
      enddo
      call gideon_fd_curl_c(order=2*s1, vy_x=qsx_y(1-s1:1+s1), vz_x=qsx_z(1-s1:1+s1), vx_y=qsy_x(1-s1:1+s1), &
                            vz_y=qsy_z(1-s1:1+s1), vx_z=qsz_x(1-s1:1+s1), vy_z=qsz_y(1-s1:1+s1), dxyz=dxyz_b, c=curlB)
      !$acc loop seq
      do s=1-s1, 1+s1
         qsx_x(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_BX)
         qsy_y(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_BY)
         qsz_z(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_BZ)
      enddo
      call gideon_fd_divergence_c(order=2*s1, vx_x=qsx_x(1-s1:1+s1), vy_y=qsy_y(1-s1:1+s1), vz_z=qsz_z(1-s1:1+s1), &
                                  dxyz=dxyz_b, div=divergenceB)
      !$acc loop seq
      do s=1-s1, 1+s1
         qsx_x(s) = q_gpu(b,i+s-1,j    ,k    ,ivar_psi)
         qsy_y(s) = q_gpu(b,i    ,j+s-1,k    ,ivar_psi)
         qsz_z(s) = q_gpu(b,i    ,j    ,k+s-1,ivar_psi)
      enddo
      call gideon_fd_gradient_c(order=2*s1, qx=qsx_x(1-s1:1+s1), qy=qsy_y(1-s1:1+s1), qz=qsz_z(1-s1:1+s1), dxyz=dxyz_b, &
                                g=gradpsi)
      dq_gpu(b,i,j,k,VAR_DX) =  curlB(1) * inv_mu_scale - q_gpu(b,i,j,k,var_jx)
      dq_gpu(b,i,j,k,VAR_DY) =  curlB(2) * inv_mu_scale - q_gpu(b,i,j,k,var_jy)
      dq_gpu(b,i,j,k,VAR_DZ) =  curlB(3) * inv_mu_scale - q_gpu(b,i,j,k,var_jz)
      dq_gpu(b,i,j,k,VAR_BX) = -curlD(1) * inv_eps_scale - gradpsi(1)
      dq_gpu(b,i,j,k,VAR_BY) = -curlD(2) * inv_eps_scale - gradpsi(2)
      dq_gpu(b,i,j,k,VAR_BZ) = -curlD(3) * inv_eps_scale - gradpsi(3)
      dq_gpu(b,i,j,k,ivar_psi) = -(chi_wave * chi_wave) * divergenceB - alpha * q_gpu(b,i,j,k,ivar_psi)
   enddo
   enddo
   enddo
   enddo
   endsubroutine fd_centered_psi_dev_kernel

   subroutine fd_centered_phi_psi_dev_kernel(ni, nj, nk, ngc, blocks_number, var_jx, var_jy, var_jz, s1, &
                                             inv_mu_scale, inv_eps_scale, chi_wave, alpha, ivar_phi, ivar_psi, &
                                             rho_ivar, use_rho, dxyz_gpu, q_gpu, dq_gpu)
   !< Centered-FD Maxwell residual with phi/psi cleaning.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc, blocks_number, var_jx, var_jy, var_jz, s1, ivar_phi, ivar_psi
   integer(I4P), intent(in)    :: rho_ivar, use_rho
   real(R8P),    intent(in)    :: inv_mu_scale, inv_eps_scale, chi_wave, alpha
   real(R8P),    intent(in)    :: dxyz_gpu(1:,1:)
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(inout) :: dq_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   integer(I4P)                :: i, j, k, b, s
   real(R8P)                   :: curlD(3), curlB(3), gradphi(3), gradpsi(3), divergenceD, divergenceB, dxyz_b(3)
   real(R8P)                   :: qsx_y(1-GIDEON_S_MAX:1+GIDEON_S_MAX), qsx_z(1-GIDEON_S_MAX:1+GIDEON_S_MAX)
   real(R8P)                   :: qsy_x(1-GIDEON_S_MAX:1+GIDEON_S_MAX), qsy_z(1-GIDEON_S_MAX:1+GIDEON_S_MAX)
   real(R8P)                   :: qsz_x(1-GIDEON_S_MAX:1+GIDEON_S_MAX), qsz_y(1-GIDEON_S_MAX:1+GIDEON_S_MAX)
   real(R8P)                   :: qsx_x(1-GIDEON_S_MAX:1+GIDEON_S_MAX), qsy_y(1-GIDEON_S_MAX:1+GIDEON_S_MAX)
   real(R8P)                   :: qsz_z(1-GIDEON_S_MAX:1+GIDEON_S_MAX)

   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(dxyz_gpu,q_gpu,dq_gpu) &
   !$acc& firstprivate(var_jx,var_jy,var_jz,s1,inv_mu_scale,inv_eps_scale,chi_wave,alpha) &
   !$acc& firstprivate(ivar_phi,ivar_psi,rho_ivar,use_rho) &
   !$acc& private(curlD,curlB,gradphi,gradpsi,divergenceD,divergenceB,qsx_y,qsx_z,qsy_x,qsy_z,qsz_x,qsz_y, &
   !$acc&         qsx_x,qsy_y,qsz_z,dxyz_b)
   !$omp OMPLOOP collapse(4) DEVICEPTR(dxyz_gpu,q_gpu,dq_gpu) &
   !$omp& firstprivate(var_jx,var_jy,var_jz,s1,inv_mu_scale,inv_eps_scale,chi_wave,alpha) &
   !$omp& firstprivate(ivar_phi,ivar_psi,rho_ivar,use_rho) &
   !$omp& private(curlD,curlB,gradphi,gradpsi,divergenceD,divergenceB,qsx_y,qsx_z,qsy_x,qsy_z,qsz_x,qsz_y, &
   !$omp&         qsx_x,qsy_y,qsz_z,dxyz_b)
   do k=1,nk
   do j=1,nj
   do i=1,ni
   do b=1,blocks_number
      dxyz_b(1) = dxyz_gpu(b,1) ; dxyz_b(2) = dxyz_gpu(b,2) ; dxyz_b(3) = dxyz_gpu(b,3)
      !$acc loop seq
      do s=1-s1, 1+s1
         qsx_y(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_DY)
         qsx_z(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_DZ)
         qsy_x(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_DX)
         qsy_z(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_DZ)
         qsz_x(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_DX)
         qsz_y(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_DY)
      enddo
      call gideon_fd_curl_c(order=2*s1, vy_x=qsx_y(1-s1:1+s1), vz_x=qsx_z(1-s1:1+s1), vx_y=qsy_x(1-s1:1+s1), &
                            vz_y=qsy_z(1-s1:1+s1), vx_z=qsz_x(1-s1:1+s1), vy_z=qsz_y(1-s1:1+s1), dxyz=dxyz_b, c=curlD)
      !$acc loop seq
      do s=1-s1, 1+s1
         qsx_y(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_BY)
         qsx_z(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_BZ)
         qsy_x(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_BX)
         qsy_z(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_BZ)
         qsz_x(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_BX)
         qsz_y(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_BY)
      enddo
      call gideon_fd_curl_c(order=2*s1, vy_x=qsx_y(1-s1:1+s1), vz_x=qsx_z(1-s1:1+s1), vx_y=qsy_x(1-s1:1+s1), &
                            vz_y=qsy_z(1-s1:1+s1), vx_z=qsz_x(1-s1:1+s1), vy_z=qsz_y(1-s1:1+s1), dxyz=dxyz_b, c=curlB)
      !$acc loop seq
      do s=1-s1, 1+s1
         qsx_x(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_DX)
         qsy_y(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_DY)
         qsz_z(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_DZ)
      enddo
      call gideon_fd_divergence_c(order=2*s1, vx_x=qsx_x(1-s1:1+s1), vy_y=qsy_y(1-s1:1+s1), vz_z=qsz_z(1-s1:1+s1), &
                                  dxyz=dxyz_b, div=divergenceD)
      if (use_rho /= 0_I4P) divergenceD = divergenceD - q_gpu(b,i,j,k,rho_ivar)
      !$acc loop seq
      do s=1-s1, 1+s1
         qsx_x(s) = q_gpu(b,i+s-1,j    ,k    ,ivar_phi)
         qsy_y(s) = q_gpu(b,i    ,j+s-1,k    ,ivar_phi)
         qsz_z(s) = q_gpu(b,i    ,j    ,k+s-1,ivar_phi)
      enddo
      call gideon_fd_gradient_c(order=2*s1, qx=qsx_x(1-s1:1+s1), qy=qsy_y(1-s1:1+s1), qz=qsz_z(1-s1:1+s1), dxyz=dxyz_b, &
                                g=gradphi)
      !$acc loop seq
      do s=1-s1, 1+s1
         qsx_x(s) = q_gpu(b,i+s-1,j    ,k    ,VAR_BX)
         qsy_y(s) = q_gpu(b,i    ,j+s-1,k    ,VAR_BY)
         qsz_z(s) = q_gpu(b,i    ,j    ,k+s-1,VAR_BZ)
      enddo
      call gideon_fd_divergence_c(order=2*s1, vx_x=qsx_x(1-s1:1+s1), vy_y=qsy_y(1-s1:1+s1), vz_z=qsz_z(1-s1:1+s1), &
                                  dxyz=dxyz_b, div=divergenceB)
      !$acc loop seq
      do s=1-s1, 1+s1
         qsx_x(s) = q_gpu(b,i+s-1,j    ,k    ,ivar_psi)
         qsy_y(s) = q_gpu(b,i    ,j+s-1,k    ,ivar_psi)
         qsz_z(s) = q_gpu(b,i    ,j    ,k+s-1,ivar_psi)
      enddo
      call gideon_fd_gradient_c(order=2*s1, qx=qsx_x(1-s1:1+s1), qy=qsy_y(1-s1:1+s1), qz=qsz_z(1-s1:1+s1), dxyz=dxyz_b, &
                                g=gradpsi)
      dq_gpu(b,i,j,k,VAR_DX) =  curlB(1) * inv_mu_scale - gradphi(1) - q_gpu(b,i,j,k,var_jx)
      dq_gpu(b,i,j,k,VAR_DY) =  curlB(2) * inv_mu_scale - gradphi(2) - q_gpu(b,i,j,k,var_jy)
      dq_gpu(b,i,j,k,VAR_DZ) =  curlB(3) * inv_mu_scale - gradphi(3) - q_gpu(b,i,j,k,var_jz)
      dq_gpu(b,i,j,k,VAR_BX) = -curlD(1) * inv_eps_scale - gradpsi(1)
      dq_gpu(b,i,j,k,VAR_BY) = -curlD(2) * inv_eps_scale - gradpsi(2)
      dq_gpu(b,i,j,k,VAR_BZ) = -curlD(3) * inv_eps_scale - gradpsi(3)
      dq_gpu(b,i,j,k,ivar_phi) = -(chi_wave * chi_wave) * divergenceD - alpha * q_gpu(b,i,j,k,ivar_phi)
      dq_gpu(b,i,j,k,ivar_psi) = -(chi_wave * chi_wave) * divergenceB - alpha * q_gpu(b,i,j,k,ivar_psi)
   enddo
   enddo
   enddo
   enddo
   endsubroutine fd_centered_phi_psi_dev_kernel

   subroutine compute_residuals_fv_centered_dev(self, q_gpu, dq_gpu, s, flux_register)
   !< Compute residuals, space operator, centered finite volume scheme — FNL device
   !< backend (issue #23 R2). 1:1 structural mirror of
   !< `prism_cpu_object%compute_residuals_fv_centered`: ghost refresh on q,
   !< pointwise Maxwell fluxes at ALL cells (incl. ghosts) into `flxyz_c_gpu`,
   !< three staggered face-reconstruction sweeps into `fl{x,y,z}_f_gpu` (the m=0 SOTA
   !< primitive, already `acc routine seq`), flux difference + J source into `dq_gpu`.
   !< The Maxwell-flux variant is selected ONCE at host side, then a specialized
   !< device kernel runs with no per-cell variant branch. Inter-realm seam accumulation
   !< (issue #23 R3): after the
   !< face sweeps, at the realm's FINAL RK substage only (α.r1, CPU parity), the seam
   !< face skins are device-packed, D2H-copied (tiny slabs) and accumulated into the
   !< HOST-side flux register — see accumulate_seam_fluxes_fv_dev.
   !<
   !< Race discipline (CLAUDE-gpu): the kernels below are MODULE-LEVEL procedures
   !< (not contained here) with constant-bound private gathers — the certified
   !< #22 F2/F3 pattern.
   class(prism_fnl_object), intent(inout)           :: self       !< The equation.
   real(R8P),               intent(inout)           :: q_gpu(1:,         &
                                                            1-self%ngc:,&
                                                            1-self%ngc:,&
                                                            1-self%ngc:,&
                                                            1:)  !< Conservative variables.
   real(R8P),               intent(inout)           :: dq_gpu(1:,         &
                                                             1-self%ngc:,&
                                                             1-self%ngc:,&
                                                             1-self%ngc:,&
                                                             1:) !< Residuals.
   integer(I4P),            intent(in),    optional :: s          !< Stage counter (gates the seam-flux accumulation).
   class(flux_register_object), intent(inout), optional :: flux_register !< Forest's flux register for FV seam reflux.
   integer(I4P)                                     :: stage_idx  !< Captured stage index (CPU-parity gate).
   real(R8P)                                        :: alpha      !< Optional GLM damping rate.

   stage_idx = 0_I4P ; if (present(s)) stage_idx = s
   ! Collective ghost update on every rank, blocks or not (see compute_residuals_fd_centered_dev, issue #52).
   if (present(s)) then
      call self%update_ghost(q_gpu=q_gpu, s=s)
   else
      call self%update_ghost(q_gpu=q_gpu)
   endif
   if (self%blocks_number > 0) then
      select case(self%fv_flux_variant)
      case(FV_FLUX_VARIANT_MAXWELL)
         call fv_cell_fluxes_maxwell_dev_kernel(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                                nv_c=self%nv_c, blocks_number=self%blocks_number, &
                                                chi=self%physics%chi, q_gpu=q_gpu, flxyz_c_gpu=self%flxyz_c_gpu)
      case(FV_FLUX_VARIANT_MAXWELL_ADIM)
         call fv_cell_fluxes_maxwell_adim_dev_kernel(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                                     nv_c=self%nv_c, blocks_number=self%blocks_number, &
                                                     chi=self%physics%chi, q_gpu=q_gpu, flxyz_c_gpu=self%flxyz_c_gpu)
      case(FV_FLUX_VARIANT_MAXWELL_DIV_D)
         call fv_cell_fluxes_maxwell_div_d_dev_kernel(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                                      nv_c=self%nv_c, blocks_number=self%blocks_number, &
                                                      chi=self%physics%chi, q_gpu=q_gpu, flxyz_c_gpu=self%flxyz_c_gpu)
      case(FV_FLUX_VARIANT_MAXWELL_DIV_B)
         call fv_cell_fluxes_maxwell_div_b_dev_kernel(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                                      nv_c=self%nv_c, blocks_number=self%blocks_number, &
                                                      chi=self%physics%chi, q_gpu=q_gpu, flxyz_c_gpu=self%flxyz_c_gpu)
      case(FV_FLUX_VARIANT_MAXWELL_DIV_D_B)
         call fv_cell_fluxes_maxwell_div_d_b_dev_kernel(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                                        nv_c=self%nv_c, blocks_number=self%blocks_number, &
                                                        chi=self%physics%chi, q_gpu=q_gpu, flxyz_c_gpu=self%flxyz_c_gpu)
      case(FV_FLUX_VARIANT_MAXWELL_ADIM_DIV_D)
         call fv_cell_fluxes_maxwell_adim_div_d_dev_kernel(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                                           nv_c=self%nv_c, blocks_number=self%blocks_number, &
                                                           chi=self%physics%chi, q_gpu=q_gpu, flxyz_c_gpu=self%flxyz_c_gpu)
      case(FV_FLUX_VARIANT_MAXWELL_ADIM_DIV_B)
         call fv_cell_fluxes_maxwell_adim_div_b_dev_kernel(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                                           nv_c=self%nv_c, blocks_number=self%blocks_number, &
                                                           chi=self%physics%chi, q_gpu=q_gpu, flxyz_c_gpu=self%flxyz_c_gpu)
      case(FV_FLUX_VARIANT_MAXWELL_ADIM_DIV_D_B)
         call fv_cell_fluxes_maxwell_adim_div_d_b_dev_kernel(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                                             nv_c=self%nv_c, blocks_number=self%blocks_number, &
                                                             chi=self%physics%chi, q_gpu=q_gpu, flxyz_c_gpu=self%flxyz_c_gpu)
      case default
         call mpih%error_stop(msg=': unknown FV flux variant in FNL backend')
      end select
      call fv_recon_x_dev_kernel(s1=self%fdv_half_stencils(1), ni=self%ni, nj=self%nj,        &
                                 nk=self%nk, ngc=self%ngc, nv_c=self%nv_c,                    &
                                 blocks_number=self%blocks_number,                            &
                                 flxyz_c_gpu=self%flxyz_c_gpu, flx_f_gpu=self%flx_f_gpu)
      call fv_recon_y_dev_kernel(s1=self%fdv_half_stencils(1), ni=self%ni, nj=self%nj,        &
                                 nk=self%nk, ngc=self%ngc, nv_c=self%nv_c,                    &
                                 blocks_number=self%blocks_number,                            &
                                 flxyz_c_gpu=self%flxyz_c_gpu, fly_f_gpu=self%fly_f_gpu)
      call fv_recon_z_dev_kernel(s1=self%fdv_half_stencils(1), ni=self%ni, nj=self%nj,        &
                                 nk=self%nk, ngc=self%ngc, nv_c=self%nv_c,                    &
                                 blocks_number=self%blocks_number,                            &
                                 flxyz_c_gpu=self%flxyz_c_gpu, flz_f_gpu=self%flz_f_gpu)
      ! Seam flux accumulation (issue #23 R3), CPU parity with compute_residuals_fv_centered's
      ! hook: every RK stage accumulates its just-reconstructed face fluxes, BEFORE the
      ! conservative update consumes them, weighted by the SSP coefficient beta_s, so the
      ! register holds the step flux sum_s beta_s F_s (ported from FLUME, issue #35 P5).
      if (present(flux_register) .and. stage_idx >= 1_I4P &
                                 .and. allocated(self%adam%maps%inter_realm_face_register_index)) then
         if (flux_register%nfaces > 0_I4P) then
            call accumulate_seam_fluxes_fv_dev(self, self%ts%stage_weight(stage_idx), flux_register)
         endif
      endif
      alpha = self%physics%alpha
      if (self%fv_add_phi_damping .and. self%fv_add_psi_damping) then
         call fv_flux_diff_phi_psi_dev_kernel(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                              nv_c=self%nv_c, blocks_number=self%blocks_number, &
                                              var_jx=self%physics%var_jx, var_jy=self%physics%var_jy, &
                                              var_jz=self%physics%var_jz, chi_wave=self%fd_chi_wave, alpha=alpha, &
                                              fv_ivar_phi=self%fv_ivar_phi, fv_ivar_psi=self%fv_ivar_psi, &
                                              rho_ivar=self%nv, &
                                              use_rho=merge(1_I4P, 0_I4P, is_pic_model(self%physics%physical_model)), &
                                              dxyz_gpu=self%field_fnl%dxyz_gpu, flx_f_gpu=self%flx_f_gpu, &
                                              fly_f_gpu=self%fly_f_gpu, flz_f_gpu=self%flz_f_gpu, q_gpu=q_gpu, dq_gpu=dq_gpu)
      elseif (self%fv_add_phi_damping) then
         call fv_flux_diff_phi_dev_kernel(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                          nv_c=self%nv_c, blocks_number=self%blocks_number, &
                                          var_jx=self%physics%var_jx, var_jy=self%physics%var_jy, &
                                          var_jz=self%physics%var_jz, chi_wave=self%fd_chi_wave, alpha=alpha, &
                                          fv_ivar_phi=self%fv_ivar_phi, dxyz_gpu=self%field_fnl%dxyz_gpu, &
                                          rho_ivar=self%nv, &
                                          use_rho=merge(1_I4P, 0_I4P, is_pic_model(self%physics%physical_model)), &
                                          flx_f_gpu=self%flx_f_gpu, fly_f_gpu=self%fly_f_gpu, flz_f_gpu=self%flz_f_gpu, &
                                          q_gpu=q_gpu, dq_gpu=dq_gpu)
      elseif (self%fv_add_psi_damping) then
         call fv_flux_diff_psi_dev_kernel(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                          nv_c=self%nv_c, blocks_number=self%blocks_number, &
                                          var_jx=self%physics%var_jx, var_jy=self%physics%var_jy, &
                                          var_jz=self%physics%var_jz, alpha=alpha, &
                                          fv_ivar_psi=self%fv_ivar_psi, dxyz_gpu=self%field_fnl%dxyz_gpu, &
                                          flx_f_gpu=self%flx_f_gpu, fly_f_gpu=self%fly_f_gpu, flz_f_gpu=self%flz_f_gpu, &
                                          q_gpu=q_gpu, dq_gpu=dq_gpu)
      else
         call fv_flux_diff_plain_dev_kernel(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                            nv_c=self%nv_c, blocks_number=self%blocks_number, &
                                            var_jx=self%physics%var_jx, var_jy=self%physics%var_jy, &
                                            var_jz=self%physics%var_jz, dxyz_gpu=self%field_fnl%dxyz_gpu, &
                                            flx_f_gpu=self%flx_f_gpu, fly_f_gpu=self%fly_f_gpu, flz_f_gpu=self%flz_f_gpu, &
                                            q_gpu=q_gpu, dq_gpu=dq_gpu)
      endif
   endif
   endsubroutine compute_residuals_fv_centered_dev

   subroutine fv_cell_fluxes_maxwell_dev_kernel(ni, nj, nk, ngc, nv_c, blocks_number, chi, q_gpu, flxyz_c_gpu)
   !< Pointwise plain dimensional Maxwell fluxes at every cell (incl. ghosts).
   integer(I4P), intent(in)    :: ni, nj, nk, ngc, blocks_number
   integer(I4P), intent(in)    :: nv_c
   real(R8P),    intent(in)    :: chi
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(inout) :: flxyz_c_gpu(1:,1:,1:,1-ngc:,1-ngc:,1-ngc:,1:)
   integer(I4P), parameter     :: NVC_CAP=8_I4P
   real(R8P)                   :: qv(1:NVC_CAP), fv(1:NVC_CAP), sir(1:3)
   integer(I4P)                :: i, j, k, b, d, v

   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(q_gpu, flxyz_c_gpu) &
   !$acc& firstprivate(ni, nj, nk, ngc, nv_c, blocks_number, chi)                        &
   !$acc& private(qv, fv, sir)
   !$omp OMPLOOP collapse(4) DEVICEPTR(q_gpu, flxyz_c_gpu) &
   !$omp& firstprivate(ni, nj, nk, ngc, nv_c, blocks_number, chi) &
   !$omp& private(qv, fv, sir)
   do k=1-ngc, nk+ngc
   do j=1-ngc, nj+ngc
   do i=1-ngc, ni+ngc
   do b=1, blocks_number
      !$acc loop seq
      do v=1, nv_c
         qv(v) = q_gpu(b,i,j,k,v)
      enddo
      !$acc loop seq
      do d=1, 3
         sir(1) = 0._R8P ; sir(2) = 0._R8P ; sir(3) = 0._R8P ; sir(d) = 1._R8P
         call compute_convective_fluxes_maxwell(sir=sir, q=qv(1:nv_c), f=fv(1:nv_c), chi=chi)
         do v=1, nv_c
            flxyz_c_gpu(b,1,d,i,j,k,v) = fv(v)
         enddo
      enddo
   enddo
   enddo
   enddo
   enddo
   endsubroutine fv_cell_fluxes_maxwell_dev_kernel

   subroutine fv_cell_fluxes_maxwell_adim_dev_kernel(ni, nj, nk, ngc, nv_c, blocks_number, chi, q_gpu, flxyz_c_gpu)
   !< Pointwise plain adimensional Maxwell fluxes at every cell (incl. ghosts).
   integer(I4P), intent(in)    :: ni, nj, nk, ngc, blocks_number
   integer(I4P), intent(in)    :: nv_c
   real(R8P),    intent(in)    :: chi
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(inout) :: flxyz_c_gpu(1:,1:,1:,1-ngc:,1-ngc:,1-ngc:,1:)
   integer(I4P), parameter     :: NVC_CAP=8_I4P
   real(R8P)                   :: qv(1:NVC_CAP), fv(1:NVC_CAP), sir(1:3)
   integer(I4P)                :: i, j, k, b, d, v

   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(q_gpu, flxyz_c_gpu) &
   !$acc& firstprivate(ni, nj, nk, ngc, nv_c, blocks_number, chi)                        &
   !$acc& private(qv, fv, sir)
   !$omp OMPLOOP collapse(4) DEVICEPTR(q_gpu, flxyz_c_gpu) &
   !$omp& firstprivate(ni, nj, nk, ngc, nv_c, blocks_number, chi) &
   !$omp& private(qv, fv, sir)
   do k=1-ngc, nk+ngc
   do j=1-ngc, nj+ngc
   do i=1-ngc, ni+ngc
   do b=1, blocks_number
      !$acc loop seq
      do v=1, nv_c
         qv(v) = q_gpu(b,i,j,k,v)
      enddo
      !$acc loop seq
      do d=1, 3
         sir(1) = 0._R8P ; sir(2) = 0._R8P ; sir(3) = 0._R8P ; sir(d) = 1._R8P
         call compute_convective_fluxes_maxwell_adim(sir=sir, q=qv(1:nv_c), f=fv(1:nv_c), chi=chi)
         do v=1, nv_c
            flxyz_c_gpu(b,1,d,i,j,k,v) = fv(v)
         enddo
      enddo
   enddo
   enddo
   enddo
   enddo
   endsubroutine fv_cell_fluxes_maxwell_adim_dev_kernel

   subroutine fv_cell_fluxes_maxwell_div_d_dev_kernel(ni, nj, nk, ngc, nv_c, blocks_number, chi, q_gpu, flxyz_c_gpu)
   !< Pointwise dimensional Maxwell fluxes with D hyperbolic cleaning.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc, blocks_number
   integer(I4P), intent(in)    :: nv_c
   real(R8P),    intent(in)    :: chi
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(inout) :: flxyz_c_gpu(1:,1:,1:,1-ngc:,1-ngc:,1-ngc:,1:)
   integer(I4P), parameter     :: NVC_CAP=8_I4P
   real(R8P)                   :: qv(1:NVC_CAP), fv(1:NVC_CAP), sir(1:3)
   integer(I4P)                :: i, j, k, b, d, v

   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(q_gpu, flxyz_c_gpu) &
   !$acc& firstprivate(ni, nj, nk, ngc, nv_c, blocks_number, chi)                        &
   !$acc& private(qv, fv, sir)
   !$omp OMPLOOP collapse(4) DEVICEPTR(q_gpu, flxyz_c_gpu) &
   !$omp& firstprivate(ni, nj, nk, ngc, nv_c, blocks_number, chi) &
   !$omp& private(qv, fv, sir)
   do k=1-ngc, nk+ngc
   do j=1-ngc, nj+ngc
   do i=1-ngc, ni+ngc
   do b=1, blocks_number
      !$acc loop seq
      do v=1, nv_c
         qv(v) = q_gpu(b,i,j,k,v)
      enddo
      !$acc loop seq
      do d=1, 3
         sir(1) = 0._R8P ; sir(2) = 0._R8P ; sir(3) = 0._R8P ; sir(d) = 1._R8P
         call compute_convective_fluxes_maxwell_div_d(sir=sir, q=qv(1:nv_c), f=fv(1:nv_c), chi=chi)
         do v=1, nv_c
            flxyz_c_gpu(b,1,d,i,j,k,v) = fv(v)
         enddo
      enddo
   enddo
   enddo
   enddo
   enddo
   endsubroutine fv_cell_fluxes_maxwell_div_d_dev_kernel

   subroutine fv_cell_fluxes_maxwell_div_b_dev_kernel(ni, nj, nk, ngc, nv_c, blocks_number, chi, q_gpu, flxyz_c_gpu)
   !< Pointwise dimensional Maxwell fluxes with B hyperbolic cleaning.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc, blocks_number
   integer(I4P), intent(in)    :: nv_c
   real(R8P),    intent(in)    :: chi
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(inout) :: flxyz_c_gpu(1:,1:,1:,1-ngc:,1-ngc:,1-ngc:,1:)
   integer(I4P), parameter     :: NVC_CAP=8_I4P
   real(R8P)                   :: qv(1:NVC_CAP), fv(1:NVC_CAP), sir(1:3)
   integer(I4P)                :: i, j, k, b, d, v

   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(q_gpu, flxyz_c_gpu) &
   !$acc& firstprivate(ni, nj, nk, ngc, nv_c, blocks_number, chi)                        &
   !$acc& private(qv, fv, sir)
   !$omp OMPLOOP collapse(4) DEVICEPTR(q_gpu, flxyz_c_gpu) &
   !$omp& firstprivate(ni, nj, nk, ngc, nv_c, blocks_number, chi) &
   !$omp& private(qv, fv, sir)
   do k=1-ngc, nk+ngc
   do j=1-ngc, nj+ngc
   do i=1-ngc, ni+ngc
   do b=1, blocks_number
      !$acc loop seq
      do v=1, nv_c
         qv(v) = q_gpu(b,i,j,k,v)
      enddo
      !$acc loop seq
      do d=1, 3
         sir(1) = 0._R8P ; sir(2) = 0._R8P ; sir(3) = 0._R8P ; sir(d) = 1._R8P
         call compute_convective_fluxes_maxwell_div_b(sir=sir, q=qv(1:nv_c), f=fv(1:nv_c), chi=chi)
         do v=1, nv_c
            flxyz_c_gpu(b,1,d,i,j,k,v) = fv(v)
         enddo
      enddo
   enddo
   enddo
   enddo
   enddo
   endsubroutine fv_cell_fluxes_maxwell_div_b_dev_kernel

   subroutine fv_cell_fluxes_maxwell_div_d_b_dev_kernel(ni, nj, nk, ngc, nv_c, blocks_number, chi, q_gpu, flxyz_c_gpu)
   !< Pointwise dimensional Maxwell fluxes with D/B hyperbolic cleaning.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc, blocks_number
   integer(I4P), intent(in)    :: nv_c
   real(R8P),    intent(in)    :: chi
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(inout) :: flxyz_c_gpu(1:,1:,1:,1-ngc:,1-ngc:,1-ngc:,1:)
   integer(I4P), parameter     :: NVC_CAP=8_I4P
   real(R8P)                   :: qv(1:NVC_CAP), fv(1:NVC_CAP), sir(1:3)
   integer(I4P)                :: i, j, k, b, d, v

   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(q_gpu, flxyz_c_gpu) &
   !$acc& firstprivate(ni, nj, nk, ngc, nv_c, blocks_number, chi)                        &
   !$acc& private(qv, fv, sir)
   !$omp OMPLOOP collapse(4) DEVICEPTR(q_gpu, flxyz_c_gpu) &
   !$omp& firstprivate(ni, nj, nk, ngc, nv_c, blocks_number, chi) &
   !$omp& private(qv, fv, sir)
   do k=1-ngc, nk+ngc
   do j=1-ngc, nj+ngc
   do i=1-ngc, ni+ngc
   do b=1, blocks_number
      !$acc loop seq
      do v=1, nv_c
         qv(v) = q_gpu(b,i,j,k,v)
      enddo
      !$acc loop seq
      do d=1, 3
         sir(1) = 0._R8P ; sir(2) = 0._R8P ; sir(3) = 0._R8P ; sir(d) = 1._R8P
         call compute_convective_fluxes_maxwell_div_d_b(sir=sir, q=qv(1:nv_c), f=fv(1:nv_c), chi=chi)
         do v=1, nv_c
            flxyz_c_gpu(b,1,d,i,j,k,v) = fv(v)
         enddo
      enddo
   enddo
   enddo
   enddo
   enddo
   endsubroutine fv_cell_fluxes_maxwell_div_d_b_dev_kernel

   subroutine fv_cell_fluxes_maxwell_adim_div_d_dev_kernel(ni, nj, nk, ngc, nv_c, blocks_number, chi, q_gpu, flxyz_c_gpu)
   !< Pointwise adimensional Maxwell fluxes with D hyperbolic cleaning.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc, blocks_number
   integer(I4P), intent(in)    :: nv_c
   real(R8P),    intent(in)    :: chi
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(inout) :: flxyz_c_gpu(1:,1:,1:,1-ngc:,1-ngc:,1-ngc:,1:)
   integer(I4P), parameter     :: NVC_CAP=8_I4P
   real(R8P)                   :: qv(1:NVC_CAP), fv(1:NVC_CAP), sir(1:3)
   integer(I4P)                :: i, j, k, b, d, v

   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(q_gpu, flxyz_c_gpu) &
   !$acc& firstprivate(ni, nj, nk, ngc, nv_c, blocks_number, chi)                        &
   !$acc& private(qv, fv, sir)
   !$omp OMPLOOP collapse(4) DEVICEPTR(q_gpu, flxyz_c_gpu) &
   !$omp& firstprivate(ni, nj, nk, ngc, nv_c, blocks_number, chi) &
   !$omp& private(qv, fv, sir)
   do k=1-ngc, nk+ngc
   do j=1-ngc, nj+ngc
   do i=1-ngc, ni+ngc
   do b=1, blocks_number
      !$acc loop seq
      do v=1, nv_c
         qv(v) = q_gpu(b,i,j,k,v)
      enddo
      !$acc loop seq
      do d=1, 3
         sir(1) = 0._R8P ; sir(2) = 0._R8P ; sir(3) = 0._R8P ; sir(d) = 1._R8P
         call compute_convective_fluxes_maxwell_adim_div_d(sir=sir, q=qv(1:nv_c), f=fv(1:nv_c), chi=chi)
         do v=1, nv_c
            flxyz_c_gpu(b,1,d,i,j,k,v) = fv(v)
         enddo
      enddo
   enddo
   enddo
   enddo
   enddo
   endsubroutine fv_cell_fluxes_maxwell_adim_div_d_dev_kernel

   subroutine fv_cell_fluxes_maxwell_adim_div_b_dev_kernel(ni, nj, nk, ngc, nv_c, blocks_number, chi, q_gpu, flxyz_c_gpu)
   !< Pointwise adimensional Maxwell fluxes with B hyperbolic cleaning.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc, blocks_number
   integer(I4P), intent(in)    :: nv_c
   real(R8P),    intent(in)    :: chi
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(inout) :: flxyz_c_gpu(1:,1:,1:,1-ngc:,1-ngc:,1-ngc:,1:)
   integer(I4P), parameter     :: NVC_CAP=8_I4P
   real(R8P)                   :: qv(1:NVC_CAP), fv(1:NVC_CAP), sir(1:3)
   integer(I4P)                :: i, j, k, b, d, v

   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(q_gpu, flxyz_c_gpu) &
   !$acc& firstprivate(ni, nj, nk, ngc, nv_c, blocks_number, chi)                        &
   !$acc& private(qv, fv, sir)
   !$omp OMPLOOP collapse(4) DEVICEPTR(q_gpu, flxyz_c_gpu) &
   !$omp& firstprivate(ni, nj, nk, ngc, nv_c, blocks_number, chi) &
   !$omp& private(qv, fv, sir)
   do k=1-ngc, nk+ngc
   do j=1-ngc, nj+ngc
   do i=1-ngc, ni+ngc
   do b=1, blocks_number
      !$acc loop seq
      do v=1, nv_c
         qv(v) = q_gpu(b,i,j,k,v)
      enddo
      !$acc loop seq
      do d=1, 3
         sir(1) = 0._R8P ; sir(2) = 0._R8P ; sir(3) = 0._R8P ; sir(d) = 1._R8P
         call compute_convective_fluxes_maxwell_adim_div_b(sir=sir, q=qv(1:nv_c), f=fv(1:nv_c), chi=chi)
         do v=1, nv_c
            flxyz_c_gpu(b,1,d,i,j,k,v) = fv(v)
         enddo
      enddo
   enddo
   enddo
   enddo
   enddo
   endsubroutine fv_cell_fluxes_maxwell_adim_div_b_dev_kernel

   subroutine fv_cell_fluxes_maxwell_adim_div_d_b_dev_kernel(ni, nj, nk, ngc, nv_c, blocks_number, chi, q_gpu, flxyz_c_gpu)
   !< Pointwise adimensional Maxwell fluxes with D/B hyperbolic cleaning.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc, blocks_number
   integer(I4P), intent(in)    :: nv_c
   real(R8P),    intent(in)    :: chi
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(inout) :: flxyz_c_gpu(1:,1:,1:,1-ngc:,1-ngc:,1-ngc:,1:)
   integer(I4P), parameter     :: NVC_CAP=8_I4P
   real(R8P)                   :: qv(1:NVC_CAP), fv(1:NVC_CAP), sir(1:3)
   integer(I4P)                :: i, j, k, b, d, v

   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(q_gpu, flxyz_c_gpu) &
   !$acc& firstprivate(ni, nj, nk, ngc, nv_c, blocks_number, chi)                        &
   !$acc& private(qv, fv, sir)
   !$omp OMPLOOP collapse(4) DEVICEPTR(q_gpu, flxyz_c_gpu) &
   !$omp& firstprivate(ni, nj, nk, ngc, nv_c, blocks_number, chi) &
   !$omp& private(qv, fv, sir)
   do k=1-ngc, nk+ngc
   do j=1-ngc, nj+ngc
   do i=1-ngc, ni+ngc
   do b=1, blocks_number
      !$acc loop seq
      do v=1, nv_c
         qv(v) = q_gpu(b,i,j,k,v)
      enddo
      !$acc loop seq
      do d=1, 3
         sir(1) = 0._R8P ; sir(2) = 0._R8P ; sir(3) = 0._R8P ; sir(d) = 1._R8P
         call compute_convective_fluxes_maxwell_adim_div_d_b(sir=sir, q=qv(1:nv_c), f=fv(1:nv_c), chi=chi)
         do v=1, nv_c
            flxyz_c_gpu(b,1,d,i,j,k,v) = fv(v)
         enddo
      enddo
   enddo
   enddo
   enddo
   enddo
   endsubroutine fv_cell_fluxes_maxwell_adim_div_d_b_dev_kernel

   subroutine fv_recon_x_dev_kernel(s1, ni, nj, nk, ngc, nv_c, blocks_number, flxyz_c_gpu, flx_f_gpu)
   !< Reconstruct x-fluxes at x-faces from cell-center fluxes (issue #23 R2): per face
   !< i+1/2 (i = 0..ni), gather the 2*s1 cell-flux stencil into a constant-bound private
   !< buffer and call the m=0 SOTA face-reconstruction primitive (already acc routine seq).
   integer(I4P), intent(in)    :: s1                                                 !< Half FDV stencil length.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc, blocks_number                     !< Grids dimensions.
   integer(I4P), intent(in)    :: nv_c                                               !< Conservative variables number.
   real(R8P),    intent(in)    :: flxyz_c_gpu(1:,1:,1:,1-ngc:,1-ngc:,1-ngc:,1:)      !< Cell-center fluxes (b,1,d,i,j,k,v).
   real(R8P),    intent(inout) :: flx_f_gpu(1:,0:,1:,1:,1:)                          !< X-face fluxes (b,0:ni,j,k,v).
   real(R8P)                   :: qs(1-GIDEON_S_MAX:GIDEON_S_MAX)                          !< Private stencil gather.
   integer(I4P)                :: i, j, k, b, v, m                                   !< Counters.

   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(flxyz_c_gpu, flx_f_gpu) &
   !$acc& firstprivate(s1, ni, nj, nk, ngc, nv_c, blocks_number)                             &
   !$acc& private(qs)
   !$omp OMPLOOP collapse(4) DEVICEPTR(flxyz_c_gpu, flx_f_gpu) &
   !$omp& firstprivate(s1, ni, nj, nk, ngc, nv_c, blocks_number) &
   !$omp& private(qs)
   do k=1, nk
   do j=1, nj
   do i=0, ni
   do b=1, blocks_number
      !$acc loop seq
      do v=1, nv_c
         do m=1-s1, s1
            qs(m) = flxyz_c_gpu(b,1,1,i+m,j,k,v)
         enddo
         call gideon_fv_face_c(order=2*s1, q=qs(1-s1:s1), f=flx_f_gpu(b,i,j,k,v))
      enddo
   enddo
   enddo
   enddo
   enddo
   endsubroutine fv_recon_x_dev_kernel

   subroutine fv_recon_y_dev_kernel(s1, ni, nj, nk, ngc, nv_c, blocks_number, flxyz_c_gpu, fly_f_gpu)
   !< Reconstruct y-fluxes at y-faces (issue #23 R2); twin of fv_recon_x_dev_kernel.
   integer(I4P), intent(in)    :: s1                                                 !< Half FDV stencil length.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc, blocks_number                     !< Grids dimensions.
   integer(I4P), intent(in)    :: nv_c                                               !< Conservative variables number.
   real(R8P),    intent(in)    :: flxyz_c_gpu(1:,1:,1:,1-ngc:,1-ngc:,1-ngc:,1:)      !< Cell-center fluxes (b,1,d,i,j,k,v).
   real(R8P),    intent(inout) :: fly_f_gpu(1:,1:,0:,1:,1:)                          !< Y-face fluxes (b,i,0:nj,k,v).
   real(R8P)                   :: qs(1-GIDEON_S_MAX:GIDEON_S_MAX)                          !< Private stencil gather.
   integer(I4P)                :: i, j, k, b, v, m                                   !< Counters.

   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(flxyz_c_gpu, fly_f_gpu) &
   !$acc& firstprivate(s1, ni, nj, nk, ngc, nv_c, blocks_number)                             &
   !$acc& private(qs)
   !$omp OMPLOOP collapse(4) DEVICEPTR(flxyz_c_gpu, fly_f_gpu) &
   !$omp& firstprivate(s1, ni, nj, nk, ngc, nv_c, blocks_number) &
   !$omp& private(qs)
   do k=1, nk
   do j=0, nj
   do i=1, ni
   do b=1, blocks_number
      !$acc loop seq
      do v=1, nv_c
         do m=1-s1, s1
            qs(m) = flxyz_c_gpu(b,1,2,i,j+m,k,v)
         enddo
         call gideon_fv_face_c(order=2*s1, q=qs(1-s1:s1), f=fly_f_gpu(b,i,j,k,v))
      enddo
   enddo
   enddo
   enddo
   enddo
   endsubroutine fv_recon_y_dev_kernel

   subroutine fv_recon_z_dev_kernel(s1, ni, nj, nk, ngc, nv_c, blocks_number, flxyz_c_gpu, flz_f_gpu)
   !< Reconstruct z-fluxes at z-faces (issue #23 R2); twin of fv_recon_x_dev_kernel.
   integer(I4P), intent(in)    :: s1                                                 !< Half FDV stencil length.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc, blocks_number                     !< Grids dimensions.
   integer(I4P), intent(in)    :: nv_c                                               !< Conservative variables number.
   real(R8P),    intent(in)    :: flxyz_c_gpu(1:,1:,1:,1-ngc:,1-ngc:,1-ngc:,1:)      !< Cell-center fluxes (b,1,d,i,j,k,v).
   real(R8P),    intent(inout) :: flz_f_gpu(1:,1:,1:,0:,1:)                          !< Z-face fluxes (b,i,j,0:nk,v).
   real(R8P)                   :: qs(1-GIDEON_S_MAX:GIDEON_S_MAX)                          !< Private stencil gather.
   integer(I4P)                :: i, j, k, b, v, m                                   !< Counters.

   !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(flxyz_c_gpu, flz_f_gpu) &
   !$acc& firstprivate(s1, ni, nj, nk, ngc, nv_c, blocks_number)                             &
   !$acc& private(qs)
   !$omp OMPLOOP collapse(4) DEVICEPTR(flxyz_c_gpu, flz_f_gpu) &
   !$omp& firstprivate(s1, ni, nj, nk, ngc, nv_c, blocks_number) &
   !$omp& private(qs)
   do k=0, nk
   do j=1, nj
   do i=1, ni
   do b=1, blocks_number
      !$acc loop seq
      do v=1, nv_c
         do m=1-s1, s1
            qs(m) = flxyz_c_gpu(b,1,3,i,j,k+m,v)
         enddo
         call gideon_fv_face_c(order=2*s1, q=qs(1-s1:s1), f=flz_f_gpu(b,i,j,k,v))
      enddo
   enddo
   enddo
   enddo
   enddo
   endsubroutine fv_recon_z_dev_kernel

   subroutine fv_flux_diff_plain_dev_kernel(ni, nj, nk, ngc, nv_c, blocks_number, var_jx, var_jy, var_jz, &
                                            dxyz_gpu, flx_f_gpu, fly_f_gpu, flz_f_gpu, q_gpu, dq_gpu)
   !< Conservative flux difference + J source, no hyperbolic damping fields.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc, blocks_number
   integer(I4P), intent(in)    :: nv_c
   integer(I4P), intent(in)    :: var_jx, var_jy, var_jz
   real(R8P),    intent(in)    :: dxyz_gpu(1:,1:)
   real(R8P),    intent(in)    :: flx_f_gpu(1:,0:,1:,1:,1:)
   real(R8P),    intent(in)    :: fly_f_gpu(1:,1:,0:,1:,1:)
   real(R8P),    intent(in)    :: flz_f_gpu(1:,1:,1:,0:,1:)
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(inout) :: dq_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P)                   :: dxb, dyb, dzb
   integer(I4P)                :: i, j, k, b, v

   !$acc parallel loop independent gang vector collapse(4)                              &
   !$acc& DEVICEVAR(dxyz_gpu, flx_f_gpu, fly_f_gpu, flz_f_gpu, q_gpu, dq_gpu)            &
   !$acc& firstprivate(ni, nj, nk, nv_c, blocks_number, var_jx, var_jy, var_jz)
   !$omp OMPLOOP collapse(4) &
   !$omp& DEVICEPTR(dxyz_gpu, flx_f_gpu, fly_f_gpu, flz_f_gpu, q_gpu, dq_gpu) &
   !$omp& firstprivate(ni, nj, nk, nv_c, blocks_number, var_jx, var_jy, var_jz)
   do k=1, nk
   do j=1, nj
   do i=1, ni
   do b=1, blocks_number
      dxb = dxyz_gpu(b,1) ; dyb = dxyz_gpu(b,2) ; dzb = dxyz_gpu(b,3)
      !$acc loop seq
      do v=1, nv_c
         dq_gpu(b,i,j,k,v) = - (flx_f_gpu(b,i,j,k,v) - flx_f_gpu(b,i-1,j,k,v)) / dxb &
                             - (fly_f_gpu(b,i,j,k,v) - fly_f_gpu(b,i,j-1,k,v)) / dyb &
                             - (flz_f_gpu(b,i,j,k,v) - flz_f_gpu(b,i,j,k-1,v)) / dzb
      enddo
      dq_gpu(b,i,j,k,VAR_DX) = dq_gpu(b,i,j,k,VAR_DX) - q_gpu(b,i,j,k,var_jx)
      dq_gpu(b,i,j,k,VAR_DY) = dq_gpu(b,i,j,k,VAR_DY) - q_gpu(b,i,j,k,var_jy)
      dq_gpu(b,i,j,k,VAR_DZ) = dq_gpu(b,i,j,k,VAR_DZ) - q_gpu(b,i,j,k,var_jz)
   enddo
   enddo
   enddo
   enddo
   endsubroutine fv_flux_diff_plain_dev_kernel

   subroutine fv_flux_diff_phi_dev_kernel(ni, nj, nk, ngc, nv_c, blocks_number, var_jx, var_jy, var_jz, &
                                          chi_wave, alpha, fv_ivar_phi, rho_ivar, use_rho, dxyz_gpu, flx_f_gpu, fly_f_gpu, &
                                          flz_f_gpu, q_gpu, dq_gpu)
   !< Conservative flux difference + J source + phi damping.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc, blocks_number
   integer(I4P), intent(in)    :: nv_c
   integer(I4P), intent(in)    :: var_jx, var_jy, var_jz, fv_ivar_phi
   integer(I4P), intent(in)    :: rho_ivar, use_rho
   real(R8P),    intent(in)    :: chi_wave, alpha
   real(R8P),    intent(in)    :: dxyz_gpu(1:,1:)
   real(R8P),    intent(in)    :: flx_f_gpu(1:,0:,1:,1:,1:)
   real(R8P),    intent(in)    :: fly_f_gpu(1:,1:,0:,1:,1:)
   real(R8P),    intent(in)    :: flz_f_gpu(1:,1:,1:,0:,1:)
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(inout) :: dq_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P)                   :: dxb, dyb, dzb
   integer(I4P)                :: i, j, k, b, v

   !$acc parallel loop independent gang vector collapse(4)                              &
   !$acc& DEVICEVAR(dxyz_gpu, flx_f_gpu, fly_f_gpu, flz_f_gpu, q_gpu, dq_gpu)            &
   !$acc& firstprivate(ni, nj, nk, nv_c, blocks_number, var_jx, var_jy, var_jz, chi_wave, alpha, fv_ivar_phi, rho_ivar, use_rho)
   !$omp OMPLOOP collapse(4) &
   !$omp& DEVICEPTR(dxyz_gpu, flx_f_gpu, fly_f_gpu, flz_f_gpu, q_gpu, dq_gpu) &
   !$omp& firstprivate(ni, nj, nk, nv_c, blocks_number, var_jx, var_jy, var_jz, chi_wave, alpha, fv_ivar_phi, rho_ivar, use_rho)
   do k=1, nk
   do j=1, nj
   do i=1, ni
   do b=1, blocks_number
      dxb = dxyz_gpu(b,1) ; dyb = dxyz_gpu(b,2) ; dzb = dxyz_gpu(b,3)
      !$acc loop seq
      do v=1, nv_c
         dq_gpu(b,i,j,k,v) = - (flx_f_gpu(b,i,j,k,v) - flx_f_gpu(b,i-1,j,k,v)) / dxb &
                             - (fly_f_gpu(b,i,j,k,v) - fly_f_gpu(b,i,j-1,k,v)) / dyb &
                             - (flz_f_gpu(b,i,j,k,v) - flz_f_gpu(b,i,j,k-1,v)) / dzb
      enddo
      dq_gpu(b,i,j,k,VAR_DX) = dq_gpu(b,i,j,k,VAR_DX) - q_gpu(b,i,j,k,var_jx)
      dq_gpu(b,i,j,k,VAR_DY) = dq_gpu(b,i,j,k,VAR_DY) - q_gpu(b,i,j,k,var_jy)
      dq_gpu(b,i,j,k,VAR_DZ) = dq_gpu(b,i,j,k,VAR_DZ) - q_gpu(b,i,j,k,var_jz)
      if (use_rho /= 0_I4P) dq_gpu(b,i,j,k,fv_ivar_phi) = dq_gpu(b,i,j,k,fv_ivar_phi) + &
                                                        (chi_wave * chi_wave) * q_gpu(b,i,j,k,rho_ivar)
      dq_gpu(b,i,j,k,fv_ivar_phi) = dq_gpu(b,i,j,k,fv_ivar_phi) - alpha * q_gpu(b,i,j,k,fv_ivar_phi)
   enddo
   enddo
   enddo
   enddo
   endsubroutine fv_flux_diff_phi_dev_kernel

   subroutine fv_flux_diff_psi_dev_kernel(ni, nj, nk, ngc, nv_c, blocks_number, var_jx, var_jy, var_jz, &
                                          alpha, fv_ivar_psi, dxyz_gpu, flx_f_gpu, fly_f_gpu, flz_f_gpu, q_gpu, dq_gpu)
   !< Conservative flux difference + J source + psi damping.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc, blocks_number
   integer(I4P), intent(in)    :: nv_c
   integer(I4P), intent(in)    :: var_jx, var_jy, var_jz, fv_ivar_psi
   real(R8P),    intent(in)    :: alpha
   real(R8P),    intent(in)    :: dxyz_gpu(1:,1:)
   real(R8P),    intent(in)    :: flx_f_gpu(1:,0:,1:,1:,1:)
   real(R8P),    intent(in)    :: fly_f_gpu(1:,1:,0:,1:,1:)
   real(R8P),    intent(in)    :: flz_f_gpu(1:,1:,1:,0:,1:)
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(inout) :: dq_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P)                   :: dxb, dyb, dzb
   integer(I4P)                :: i, j, k, b, v

   !$acc parallel loop independent gang vector collapse(4)                              &
   !$acc& DEVICEVAR(dxyz_gpu, flx_f_gpu, fly_f_gpu, flz_f_gpu, q_gpu, dq_gpu)            &
   !$acc& firstprivate(ni, nj, nk, nv_c, blocks_number, var_jx, var_jy, var_jz, alpha, fv_ivar_psi)
   !$omp OMPLOOP collapse(4) &
   !$omp& DEVICEPTR(dxyz_gpu, flx_f_gpu, fly_f_gpu, flz_f_gpu, q_gpu, dq_gpu) &
   !$omp& firstprivate(ni, nj, nk, nv_c, blocks_number, var_jx, var_jy, var_jz, alpha, fv_ivar_psi)
   do k=1, nk
   do j=1, nj
   do i=1, ni
   do b=1, blocks_number
      dxb = dxyz_gpu(b,1) ; dyb = dxyz_gpu(b,2) ; dzb = dxyz_gpu(b,3)
      !$acc loop seq
      do v=1, nv_c
         dq_gpu(b,i,j,k,v) = - (flx_f_gpu(b,i,j,k,v) - flx_f_gpu(b,i-1,j,k,v)) / dxb &
                             - (fly_f_gpu(b,i,j,k,v) - fly_f_gpu(b,i,j-1,k,v)) / dyb &
                             - (flz_f_gpu(b,i,j,k,v) - flz_f_gpu(b,i,j,k-1,v)) / dzb
      enddo
      dq_gpu(b,i,j,k,VAR_DX) = dq_gpu(b,i,j,k,VAR_DX) - q_gpu(b,i,j,k,var_jx)
      dq_gpu(b,i,j,k,VAR_DY) = dq_gpu(b,i,j,k,VAR_DY) - q_gpu(b,i,j,k,var_jy)
      dq_gpu(b,i,j,k,VAR_DZ) = dq_gpu(b,i,j,k,VAR_DZ) - q_gpu(b,i,j,k,var_jz)
      dq_gpu(b,i,j,k,fv_ivar_psi) = dq_gpu(b,i,j,k,fv_ivar_psi) - alpha * q_gpu(b,i,j,k,fv_ivar_psi)
   enddo
   enddo
   enddo
   enddo
   endsubroutine fv_flux_diff_psi_dev_kernel

   subroutine fv_flux_diff_phi_psi_dev_kernel(ni, nj, nk, ngc, nv_c, blocks_number, var_jx, var_jy, var_jz, &
                                              chi_wave, alpha, fv_ivar_phi, fv_ivar_psi, rho_ivar, use_rho, dxyz_gpu, &
                                              flx_f_gpu, fly_f_gpu, flz_f_gpu, q_gpu, dq_gpu)
   !< Conservative flux difference + J source + phi/psi damping.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc, blocks_number
   integer(I4P), intent(in)    :: nv_c
   integer(I4P), intent(in)    :: var_jx, var_jy, var_jz, fv_ivar_phi, fv_ivar_psi
   integer(I4P), intent(in)    :: rho_ivar, use_rho
   real(R8P),    intent(in)    :: chi_wave, alpha
   real(R8P),    intent(in)    :: dxyz_gpu(1:,1:)
   real(R8P),    intent(in)    :: flx_f_gpu(1:,0:,1:,1:,1:)
   real(R8P),    intent(in)    :: fly_f_gpu(1:,1:,0:,1:,1:)
   real(R8P),    intent(in)    :: flz_f_gpu(1:,1:,1:,0:,1:)
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(inout) :: dq_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P)                   :: dxb, dyb, dzb
   integer(I4P)                :: i, j, k, b, v

   !$acc parallel loop independent gang vector collapse(4)                              &
   !$acc& DEVICEVAR(dxyz_gpu, flx_f_gpu, fly_f_gpu, flz_f_gpu, q_gpu, dq_gpu)            &
   !$acc& firstprivate(ni, nj, nk, nv_c, blocks_number, var_jx, var_jy, var_jz, chi_wave, alpha, &
   !$acc&              fv_ivar_phi, fv_ivar_psi, rho_ivar, use_rho)
   !$omp OMPLOOP collapse(4) &
   !$omp& DEVICEPTR(dxyz_gpu, flx_f_gpu, fly_f_gpu, flz_f_gpu, q_gpu, dq_gpu) &
   !$omp& firstprivate(ni, nj, nk, nv_c, blocks_number, var_jx, var_jy, var_jz, chi_wave, alpha, &
   !$omp&              fv_ivar_phi, fv_ivar_psi, rho_ivar, use_rho)
   do k=1, nk
   do j=1, nj
   do i=1, ni
   do b=1, blocks_number
      dxb = dxyz_gpu(b,1) ; dyb = dxyz_gpu(b,2) ; dzb = dxyz_gpu(b,3)
      !$acc loop seq
      do v=1, nv_c
         dq_gpu(b,i,j,k,v) = - (flx_f_gpu(b,i,j,k,v) - flx_f_gpu(b,i-1,j,k,v)) / dxb &
                             - (fly_f_gpu(b,i,j,k,v) - fly_f_gpu(b,i,j-1,k,v)) / dyb &
                             - (flz_f_gpu(b,i,j,k,v) - flz_f_gpu(b,i,j,k-1,v)) / dzb
      enddo
      dq_gpu(b,i,j,k,VAR_DX) = dq_gpu(b,i,j,k,VAR_DX) - q_gpu(b,i,j,k,var_jx)
      dq_gpu(b,i,j,k,VAR_DY) = dq_gpu(b,i,j,k,VAR_DY) - q_gpu(b,i,j,k,var_jy)
      dq_gpu(b,i,j,k,VAR_DZ) = dq_gpu(b,i,j,k,VAR_DZ) - q_gpu(b,i,j,k,var_jz)
      if (use_rho /= 0_I4P) dq_gpu(b,i,j,k,fv_ivar_phi) = dq_gpu(b,i,j,k,fv_ivar_phi) + &
                                                        (chi_wave * chi_wave) * q_gpu(b,i,j,k,rho_ivar)
      dq_gpu(b,i,j,k,fv_ivar_phi) = dq_gpu(b,i,j,k,fv_ivar_phi) - alpha * q_gpu(b,i,j,k,fv_ivar_phi)
      dq_gpu(b,i,j,k,fv_ivar_psi) = dq_gpu(b,i,j,k,fv_ivar_psi) - alpha * q_gpu(b,i,j,k,fv_ivar_psi)
   enddo
   enddo
   enddo
   enddo
   endsubroutine fv_flux_diff_phi_psi_dev_kernel

   subroutine accumulate_seam_fluxes_fv_dev(self, weight, flux_register)
   !< Accumulate the FV seam face fluxes of one RK stage, weighted by its SSP coefficient
   !< `weight = beta_s`, into the forest's flux register — FNL twin of
   !< `prism_cpu_object%accumulate_seam_fluxes_fv` (issue #23 R3).
   !<
   !< Register crossing (grilled R0 default): the flux register stays HOST-side.
   !< Per seam (block, fec) hit, a tiny device kernel packs the face skin into a
   !< contiguous device slab (inner axis fastest — the register's cell order), ONE
   !< D2H copy (~nv*nface_cells doubles, tens of KB per step) brings it to the
   !< host, and the shared register machinery does the rest: coarse side →
   !< `accumulate_coarse_flux` directly; fine side → quadrant offset from
   !< `maps%amr_seam_quadrant` (Morton-code precompute, issue #28 D2) + the pure 2:1 restriction
   !< `restrict_fine_face_to_quadrant` (moved to adam_flux_register_object, shared
   !< with the CPU backend) → `accumulate_fine_flux`. Fires at every RK stage,
   !< scaled by `weight`. Third-axis register index
   !< hardcoded to 1 (α.r1 collapsed register), exactly as on CPU.
   class(prism_fnl_object),     intent(inout) :: self          !< The realm.
   real(R8P),                   intent(in)    :: weight        !< Stage weight, the SSP coefficient beta_s.
   class(flux_register_object), intent(inout) :: flux_register !< Forest's flux register.
   real(R8P), pointer                         :: skin_gpu(:,:)   !< Device face-skin slab (nface_cells, nv_c).
   real(R8P), allocatable                     :: skin(:,:)       !< Host copy of the packed skin.
   real(R8P), allocatable                     :: flux_slab(:,:)  !< Register-shaped contribution (nv_reg, nface_cells).
   real(R8P), allocatable                     :: fine_face(:,:,:)!< Fine face flux (nv_c, inner_n, outer_n).
   integer(I4P)                               :: sgn_idx         !< Signed register index for (b, fec).
   integer(I4P)                               :: face_idx        !< |sgn_idx| → register face.
   integer(I4P)                               :: nv_reg          !< Register state-vector width.
   integer(I4P)                               :: nface_cells     !< Coarse-face skin cell count.
   integer(I4P)                               :: fec, b          !< Face, block counters.
   integer(I4P)                               :: inner_n, outer_n   !< Cell counts along tangential axes.
   integer(I4P)                               :: ioff, joff      !< Fine-block quadrant offset ∈ {0,1}.
   integer(I4P)                               :: ratios(2)       !< Refinement ratios of the tangential axes (#46).
   integer(I4P)                               :: c, v, fi, fo    !< Packing counters.
   integer(I4P)                               :: ierr            !< Device allocation error flag.

   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, nv_c=>self%nv_c)
   do b=1, self%blocks_number
      do fec=1, 6
         sgn_idx = self%adam%maps%inter_realm_face_register_index(b, fec)
         if (sgn_idx == 0_I4P) cycle
         face_idx = abs(sgn_idx)
         if (face_idx > flux_register%nfaces) cycle
         if (.not. allocated(flux_register%face(face_idx)%F_coarse)) cycle
         nv_reg      = int(size(flux_register%face(face_idx)%F_coarse, dim=1), I4P)
         nface_cells = flux_register%face(face_idx)%nface_cells
         ! Tangential extents per face (inner fastest in the linear index c) — CPU parity.
         select case (fec)
         case (1_I4P, 2_I4P) ; inner_n = nj ; outer_n = nk
         case (3_I4P, 4_I4P) ; inner_n = ni ; outer_n = nk
         case (5_I4P, 6_I4P) ; inner_n = ni ; outer_n = nj
         case default ; cycle
         end select

         call dev_alloc(fptr_dev=skin_gpu, lbounds=[1,1], ubounds=[inner_n*outer_n, nv_c], ierr=ierr)
         if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate skin_gpu in accumulate_seam_fluxes_fv')
         call fv_pack_face_skin_dev_kernel(fec=fec, ni=ni, nj=nj, nk=nk, nv_c=nv_c, b=b,       &
                                           inner_n=inner_n, outer_n=outer_n,                   &
                                           flx_f_gpu=self%flx_f_gpu, fly_f_gpu=self%fly_f_gpu, &
                                           flz_f_gpu=self%flz_f_gpu, skin_gpu=skin_gpu)
         allocate(skin(1:inner_n*outer_n, 1:nv_c))
         call dev_memcpy_from_device(dst=skin, src=skin_gpu)
         call dev_free(skin_gpu, mydev)

         allocate(flux_slab(1:nv_reg, 1:nface_cells))
         flux_slab = 0._R8P
         if (sgn_idx > 0_I4P) then
            ! Coarse side: the packed skin IS the register-order slab (transpose only).
            do c=1_I4P, nface_cells
               do v=1_I4P, nv_c
                  flux_slab(v, c) = skin(c, v)
               enddo
            enddo
            call flux_register%accumulate_coarse_flux(face_index=face_idx, stage=1_I4P, flux_face=weight*flux_slab)
         elseif (flux_register%face(face_idx)%seam_kind == SEAM_KIND_INTER_REALM) then
            ! Fine side of an inter-realm mirror seam (same resolution): the skin is accumulated unrestricted (issue #52
            ! P0, CPU parity; the FLUME twin of #37) into every register face it overlaps (issue #51: the blocks of the
            ! two realms need not line up, so the skin is this block's, not the register face's).
            deallocate(flux_slab)
            allocate(flux_slab(1:nv_reg, 1:inner_n*outer_n))
            flux_slab = 0._R8P
            do c=1_I4P, inner_n*outer_n
               do v=1_I4P, nv_c
                  flux_slab(v, c) = skin(c, v)
               enddo
            enddo
            associate(mp => self%adam%maps)
               call flux_register%accumulate_fine_overlaps(                                                          &
                  overlaps=mp%seam_overlap(:, mp%seam_overlap_start(b, fec):mp%seam_overlap_start(b, fec) +           &
                                              mp%seam_overlap_count(b, fec) - 1_I4P),                               &
                  inner_n=inner_n, skin=flux_slab, weight=weight)
            endassociate
         else
            ! Fine side: reshape to (nv_c, inner, outer), 2:1-restrict into this
            ! block's quadrant of the coarse skin. Quadrant offsets are read from
            ! `maps%amr_seam_quadrant`, precomputed at registration from Morton
            ! codes (issue #28 D2, CPU parity): the register's `coarse_block` is
            ! an owner-rank-LOCAL index, so deriving the quadrant from its
            ! emin/emax here reads an unrelated local block's geometry whenever
            ! the coarse partner lives on another rank.
            if (allocated(self%adam%maps%amr_seam_quadrant)) then
               ioff = self%adam%maps%amr_seam_quadrant(1, b, fec)
               joff = self%adam%maps%amr_seam_quadrant(2, b, fec)
            else
               ioff = 0_I4P ; joff = 0_I4P
            endif
            allocate(fine_face(1:nv_c, 1:inner_n, 1:outer_n))
            do fo=1_I4P, outer_n
               do fi=1_I4P, inner_n
                  c = (fo - 1_I4P)*inner_n + fi
                  do v=1_I4P, nv_c
                     fine_face(v, fi, fo) = skin(c, v)
                  enddo
               enddo
            enddo
            ratios = face_tangential_ratios(fec=fec, refine_ratio=self%adam%maps%refine_ratio)
            call restrict_fine_face_to_quadrant(fine_face=fine_face, inner_n=inner_n, outer_n=outer_n, &
                                                ioff=ioff, joff=joff, slab=flux_slab, inner_ratio=ratios(1), &
                                                outer_ratio=ratios(2))
            call flux_register%accumulate_fine_flux(face_index=face_idx, stage=1_I4P, flux_face=weight*flux_slab)
            deallocate(fine_face)
         endif
         deallocate(skin, flux_slab)
      enddo
   enddo
   endassociate
   endsubroutine accumulate_seam_fluxes_fv_dev

   subroutine fv_pack_face_skin_dev_kernel(fec, ni, nj, nk, nv_c, b, inner_n, outer_n, &
                                           flx_f_gpu, fly_f_gpu, flz_f_gpu, skin_gpu)
   !< Pack one block's face flux skin into a contiguous device slab (issue #23 R3):
   !< `skin_gpu(c, v)` with `c = (outer-1)*inner_n + inner` — the register cell order,
   !< identical to the CPU pack (pack_coarse_face / fine_face_cell mappings). Scalar
   !< element reads/writes only: no private arrays, no section actuals. The `fec`
   !< branch is uniform per launch (firstprivate scalar). Tiny kernel: one launch per
   !< seam (block, fec) hit, once per step.
   integer(I4P), intent(in)    :: fec                        !< Face code 1..6 (-x,+x,-y,+y,-z,+z).
   integer(I4P), intent(in)    :: ni, nj, nk                 !< Interior cell counts.
   integer(I4P), intent(in)    :: nv_c                       !< Conservative variables number.
   integer(I4P), intent(in)    :: b                          !< Block index.
   integer(I4P), intent(in)    :: inner_n, outer_n           !< Tangential cell counts (inner fastest).
   real(R8P),    intent(in)    :: flx_f_gpu(1:,0:,1:,1:,1:)  !< X-face fluxes.
   real(R8P),    intent(in)    :: fly_f_gpu(1:,1:,0:,1:,1:)  !< Y-face fluxes.
   real(R8P),    intent(in)    :: flz_f_gpu(1:,1:,1:,0:,1:)  !< Z-face fluxes.
   real(R8P),    intent(inout) :: skin_gpu(1:,1:)            !< Packed skin (inner_n*outer_n, nv_c).
   integer(I4P)                :: ii, o, v                   !< Counters.

   !$acc parallel loop independent gang vector collapse(2)                    &
   !$acc& DEVICEVAR(flx_f_gpu, fly_f_gpu, flz_f_gpu, skin_gpu)                &
   !$acc& firstprivate(fec, ni, nj, nk, nv_c, b, inner_n, outer_n)
   !$omp OMPLOOP collapse(2) &
   !$omp& DEVICEPTR(flx_f_gpu, fly_f_gpu, flz_f_gpu, skin_gpu) &
   !$omp& firstprivate(fec, ni, nj, nk, nv_c, b, inner_n, outer_n)
   do o=1, outer_n
   do ii=1, inner_n
      select case (fec)
      case (1_I4P)
         do v=1, nv_c ; skin_gpu((o-1)*inner_n+ii, v) = flx_f_gpu(b, 0,  ii, o, v) ; enddo ! -x: inner=j, outer=k
      case (2_I4P)
         do v=1, nv_c ; skin_gpu((o-1)*inner_n+ii, v) = flx_f_gpu(b, ni, ii, o, v) ; enddo ! +x
      case (3_I4P)
         do v=1, nv_c ; skin_gpu((o-1)*inner_n+ii, v) = fly_f_gpu(b, ii, 0,  o, v) ; enddo ! -y: inner=i, outer=k
      case (4_I4P)
         do v=1, nv_c ; skin_gpu((o-1)*inner_n+ii, v) = fly_f_gpu(b, ii, nj, o, v) ; enddo ! +y
      case (5_I4P)
         do v=1, nv_c ; skin_gpu((o-1)*inner_n+ii, v) = flz_f_gpu(b, ii, o, 0,  v) ; enddo ! -z: inner=i, outer=j
      case (6_I4P)
         do v=1, nv_c ; skin_gpu((o-1)*inner_n+ii, v) = flz_f_gpu(b, ii, o, nk, v) ; enddo ! +z
      endselect
   enddo
   enddo
   endsubroutine fv_pack_face_skin_dev_kernel

   subroutine fv_apply_reflux_face_dev_kernel(axis, sgn, b, ni, nj, nk, ngc, nv_reg, nface_cells, &
                                              scale, delta_gpu, q_gpu)
   !< Apply the Berger-Colella end-of-step correction for ONE register face to the
   !< committed q_gpu (issue #23 R4): per skin cell c (register cell order — the
   !< SAME (axis, sgn) → (i,j,k) mapping as the CPU apply), add
   !< scale * delta(v, c) to every state row. Scalar element ops only: no private
   !< arrays, no section actuals; each c writes a distinct cell (disjoint), the
   !< inner v loop is per-thread seq. Tiny kernel — one launch per face per step.
   integer(I4P), intent(in)    :: axis, sgn                  !< Face normal axis (1..3) and sign (+-1).
   integer(I4P), intent(in)    :: b                          !< Coarse block index.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc            !< Grids dimensions.
   integer(I4P), intent(in)    :: nv_reg                     !< Register state-vector width.
   integer(I4P), intent(in)    :: nface_cells                !< Skin cell count.
   real(R8P),    intent(in)    :: scale                      !< sign * dt / dx_coarse.
   real(R8P),    intent(in)    :: delta_gpu(1:,1:)           !< Flux mismatch slab (nv_reg, nface_cells).
   real(R8P),    intent(inout) :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Committed conservative variables.
   integer(I4P)                :: c, c0, i, j, k, v          !< Counters / decoded cell indexes.

   !$acc parallel loop independent gang vector          &
   !$acc& DEVICEVAR(delta_gpu, q_gpu)                   &
   !$acc& firstprivate(axis, sgn, b, ni, nj, nk, nv_reg, nface_cells, scale)
   !$omp OMPLOOP DEVICEPTR(delta_gpu, q_gpu) &
   !$omp& firstprivate(axis, sgn, b, ni, nj, nk, nv_reg, nface_cells, scale)
   do c=1, nface_cells
      c0 = c - 1
      select case (axis)
      case (1_I4P)  ! x-normal face: i fixed; tangentials (j, k) walk (mod nj, div nj).
         i = merge(ni, 1_I4P, sgn > 0_I4P) ; j = 1_I4P + mod(c0, nj) ; k = 1_I4P + c0/nj
      case (2_I4P)  ! y-normal face: j fixed; tangentials (i, k) walk (mod ni, div ni).
         i = 1_I4P + mod(c0, ni) ; j = merge(nj, 1_I4P, sgn > 0_I4P) ; k = 1_I4P + c0/ni
      case (3_I4P)  ! z-normal face: k fixed; tangentials (i, j) walk (mod ni, div ni).
         i = 1_I4P + mod(c0, ni) ; j = 1_I4P + c0/ni ; k = merge(nk, 1_I4P, sgn > 0_I4P)
      case default
         i = 0_I4P ; j = 0_I4P ; k = 0_I4P
      endselect
      if (i /= 0_I4P) then
         !$acc loop seq
         do v=1, nv_reg
            q_gpu(b,i,j,k,v) = q_gpu(b,i,j,k,v) + scale * delta_gpu(v,c)
         enddo
      endif
   enddo
   endsubroutine fv_apply_reflux_face_dev_kernel

   ! numerical methods, time operators
   subroutine integrate_rk_ssp_pic(self)
   !< Integrate PIC equations with SSP RK on device: the field on SELAH's Butcher form (#132), the stage state the
   !< stepper's device register (the stage current is deposited into it, as into the former stage buffer).
   implicit none
   class(prism_fnl_object), intent(inout) :: self         !< The equation.
   real(R8P), pointer                     :: u(:,:,:,:,:) !< Stage state (device).
   real(R8P), pointer                     :: up(:,:)      !< Particles' stage state (companion, device).
   integer(I4P)                           :: s            !< Counter.

   call ts_begin_step(self)
   call pic_begin_step(self)
   call pml_begin_step(self)

   call self%initialize_charge_conservation_diagnostic

   do s=1, self%ts%stages()
      call ts_begin_stage(self, s=s)
      u => self%ts%stage_state()
      call pic_begin_stage(self, k=s, up=up)
      call pml_begin_stage(self, k=s)

      call self%pic_fnl%particle_cartesian_grid_index_dev(field_fnl=self%field_fnl, field=self%adam%field, &
                                                          grid=self%adam%grid, q_pic_gpu=up)
      call self%pic_fnl%current_weighting_dev(field_fnl=self%field_fnl, field=self%adam%field, grid=self%adam%grid, &
                                              q_gpu=u, &
                                              q_pic_gpu=up, nv=self%nv)
      call self%fold_deposited_ghosts_dev(q_gpu=u, &
                                          v_first=self%physics%var_Jx, v_last=self%physics%var_Jz)
      call self%accumulate_charge_conservation_current(q_gpu=u, &
                                                       weight=self%ts%stage_weight(s), s=s)
      call self%register_pic_deposition_on_coils_dev(q_gpu=u, stage=.true., check_current=.true., &
                                                     context='integrate_rk_ssp_pic(stage current)')
      call self%compute_coils_current(q_gpu=u, gamm=self%ts%stage_time(s))
      call self%compute_residuals_dev(q_gpu=u, dq_gpu=self%dq_gpu, s=s)
      if (s==1) call self%save_residuals

      call self%gather_with_external_fields(q_gpu=u, q_pic_gpu=up, dt=self%time%dt, time=self%time%time, &
                                            gamm=self%ts%stage_time(s))

      call self%ts%set_rhs(field=self%adam%field, dq=self%dq_gpu)
      call ts_end_stage(self, s=s)
      call pic_residual(self, up=up)
      call pic_end_stage(self, k=s)
      call pml_end_stage(self, k=s)
   enddo

   call ts_finish_step(self)
   call pic_finish_step(self)
   call pml_finish_step(self)

   call self%apply_fwl_flows
   call self%pic_fnl%particle_cartesian_grid_index_dev(field_fnl=self%field_fnl, field=self%adam%field, &
                                                       grid=self%adam%grid, q_pic_gpu=self%pic_fnl%q_pic_gpu)
   call self%pic_fnl%current_weighting_dev(field_fnl=self%field_fnl, field=self%adam%field, grid=self%adam%grid, &
                                           q_gpu=self%q_gpu, q_pic_gpu=self%pic_fnl%q_pic_gpu, nv=self%nv)
   call self%fold_deposited_ghosts_dev(q_gpu=self%q_gpu, v_first=self%physics%var_Jx, v_last=self%physics%var_Jz)
   call self%pic_fnl%particle_weighting_dev(field_fnl=self%field_fnl, field=self%adam%field, grid=self%adam%grid, &
                                            q_gpu=self%q_gpu, q_pic_gpu=self%pic_fnl%q_pic_gpu, nv=self%nv)
   call self%fold_deposited_ghosts_dev(q_gpu=self%q_gpu, v_first=self%nv, v_last=self%nv)
   call self%register_pic_deposition_on_coils_dev(q_gpu=self%q_gpu, stage=.false., check_current=.true., check_charge=.true., &
                                                  context='integrate_rk_ssp_pic(final deposition)')
   call self%compute_coils_current(q_gpu=self%q_gpu)
   call self%finalize_charge_conservation_diagnostic
   ! the particle terms of the plasma frequencies, while q_pic, pic_fields and the map are aligned (issue #129, R7)
   if (self%plasma_freq%active) call self%compute_plasma_frequencies(cells=.false.)
   ! bring the particles beyond a periodic face back in the domain only now: until the end-of-step deposit is done they
   ! stay in the ghost halo of the block on that face (wrapped, they would jump to the blocks of another rank)
   call self%pic_fnl%wrap_periodic_positions_dev
   ! hand the particles that left the blocks of this rank to their new owners
   call self%migrate_particles
   call self%locate_particles_end_of_step
   endsubroutine integrate_rk_ssp_pic

   subroutine gather_pic_fields_dev(self, q_gpu, q_pic_gpu)
   !< Gather E and B at the particles into pic_fnl%pic_fields_gpu: the coherent gathers of totorica and esirkepov_Q<N> run in
   !< conserving_fnl (P^T on the virtual block, then the base shape), every other model is the pic_fnl gather. The
   !< neighbour list of q_pic_gpu must be current.
   class(prism_fnl_object), intent(inout) :: self                                             !< The equation.
   real(R8P),               intent(in)    :: q_gpu(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Fields on device.
   real(R8P),               intent(in)    :: q_pic_gpu(1:,1:)                                 !< Particles on device.

   ! the split DC coils: their static field is added to B where the coherent gathers copy the fields (build_external_coils
   ! refuses them with any other gather)
   if (self%pic%matched_gather() .and. self%conserving_fnl%blocks .and. self%coil%external_coils_number > 0_I4P) then
      call self%conserving_fnl%coherent_field_weighting_blocks(field_fnl=self%field_fnl, maps=self%adam%maps,      &
                                                               tree=self%adam%tree,&
                                                               pic_fnl=self%pic_fnl, field=self%adam%field,        &
                                                               grid=self%adam%grid,                                &
                                                               pic_fields_gpu=self%pic_fnl%pic_fields_gpu, q=q_gpu, &
                                                               q_pic_gpu=q_pic_gpu, nv=self%nv,                    &
                                                               b_ext=self%coil_fnl%b_external_gpu)
   elseif (self%pic%matched_gather() .and. self%conserving_fnl%blocks) then
      ! issue #112, M3 F3d: P^T on the blocks of this rank
      call self%conserving_fnl%coherent_field_weighting_blocks(field_fnl=self%field_fnl, maps=self%adam%maps,      &
                                                               tree=self%adam%tree,&
                                                               pic_fnl=self%pic_fnl, field=self%adam%field,        &
                                                               grid=self%adam%grid,                                &
                                                               pic_fields_gpu=self%pic_fnl%pic_fields_gpu, q=q_gpu, &
                                                               q_pic_gpu=q_pic_gpu, nv=self%nv)
   elseif (self%pic%matched_gather() .and. self%coil%external_coils_number > 0_I4P) then
      call self%conserving_fnl%coherent_field_weighting(pic_fnl=self%pic_fnl, field_fnl=self%field_fnl, &
                                                        field=self%adam%field, grid=self%adam%grid, &
                                                        pic_fields_gpu=self%pic_fnl%pic_fields_gpu, q=q_gpu, &
                                                        q_pic_gpu=q_pic_gpu, nv=self%nv, b_ext=self%coil_fnl%b_external_gpu)
   elseif (self%pic%matched_gather()) then
      call self%conserving_fnl%coherent_field_weighting(pic_fnl=self%pic_fnl, field_fnl=self%field_fnl, &
                                                        field=self%adam%field, grid=self%adam%grid, &
                                                        pic_fields_gpu=self%pic_fnl%pic_fields_gpu, q=q_gpu, &
                                                        q_pic_gpu=q_pic_gpu, nv=self%nv)
   else
      call self%pic_fnl%field_weighting_dev(field_fnl=self%field_fnl, field=self%adam%field, grid=self%adam%grid, &
                                            pic_fields_gpu=self%pic_fnl%pic_fields_gpu, q_gpu=q_gpu, &
                                            q_pic_gpu=q_pic_gpu, nv=self%nv)
   endif
   endsubroutine gather_pic_fields_dev

   subroutine gather_with_external_fields(self, q_gpu, q_pic_gpu, dt, time, gamm)
   !< Gather E and B at the particles with the external fields added (CPU twin: the copy q_view/q_gather of the CPU
   !< backend). The external fields are added to a copy of the field, never to q_gpu itself: adding them in place and
   !< subtracting them after the gather left a roundoff of eps |B_ext| in the state at every call, which accumulated over
   !< the steps (a particle gyrating in 0.43 T, self field 1e-13 T, diverged with the step count). The copy is the
   !< conserving current's gather_gpu when it has one (as at t0 and in its stages), else ext_gather_gpu, allocated on
   !< first use (accounted in estimate_backend_memory_fnl). Without external fields: the plain gather of q_gpu.
   class(prism_fnl_object), intent(inout)        :: self                                             !< The equation.
   real(R8P),               intent(in)           :: q_gpu(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Fields on device.
   real(R8P),               intent(in)           :: q_pic_gpu(1:,1:)                                 !< Particles on device.
   real(R8P),               intent(in)           :: dt                                               !< Time step.
   real(R8P),               intent(in)           :: time                                             !< Current time.
   real(R8P),               intent(in), optional :: gamm                                             !< Stage time fraction.
   real(R8P), pointer                            :: buf(:,:,:,:,:)                                   !< The copy.
   integer(I4P)                                  :: ierr                                             !< Error status.
   integer(I4P)                                  :: b, i, j, k, v                                    !< Counters.
   integer(I4P)                                  :: lo(5), hi(5)                                     !< Bounds of q_gpu.

   if (self%external_fields%ef_type == EF_TYPE_NONE) then
      call self%gather_pic_fields_dev(q_gpu=q_gpu, q_pic_gpu=q_pic_gpu)
      return
   endif
   if (associated(self%conserving_fnl%gather_gpu)) then
      call self%conserving_fnl%copy_field(src=q_gpu, dst=self%conserving_fnl%gather_gpu)
      buf => self%conserving_fnl%gather_gpu
   else
      if (.not.associated(self%ext_gather_gpu)) then
         call dev_alloc(fptr_dev=self%ext_gather_gpu, ubounds=ubound(q_gpu), lbounds=lbound(q_gpu), init_value=0._R8P, &
                        ierr=ierr)
         if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate ext_gather_gpu in prism_fnl_object')
      endif
      buf => self%ext_gather_gpu
      lo = lbound(q_gpu) ; hi = ubound(q_gpu)
      !$acc parallel loop independent gang vector collapse(5) DEVICEVAR(q_gpu,buf)
      !$omp OMPLOOP collapse(5) DEVICEPTR(q_gpu,buf)
      do v=lo(5), hi(5)
      do k=lo(4), hi(4)
      do j=lo(3), hi(3)
      do i=lo(2), hi(2)
      do b=lo(1), hi(1)
         buf(b,i,j,k,v) = q_gpu(b,i,j,k,v)
      enddo
      enddo
      enddo
      enddo
      enddo
   endif
   call add_external_fields_dev(external_fields=self%external_fields, field_gpu=self%field_fnl, dt=dt, time=time, &
                                q_gpu=buf, gamm=gamm)
   call self%gather_pic_fields_dev(q_gpu=buf, q_pic_gpu=q_pic_gpu)
   endsubroutine gather_with_external_fields

   subroutine fold_deposited_ghosts_dev(self, q_gpu, v_first, v_last)
   !< Fold the PIC deposits that spilled into ghost cells back onto the cells they mirror, on this rank and across ranks,
   !< then refill the ghosts. CPU twin: prism_common_object%fold_deposited_ghosts. With one rank this is reduce_ghost_local_gpu
   !< alone. Collective: called even by a rank without particles (its deposits are zero).
   class(prism_fnl_object), intent(inout) :: self    !< The equation.
   real(R8P),               intent(inout) :: q_gpu(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Field variables on device.
   integer(I4P),            intent(in)    :: v_first !< First variable to fold.
   integer(I4P),            intent(in)    :: v_last  !< Last variable to fold.

   call self%field_fnl%reduce_ghost_local_gpu(q_gpu=q_gpu, v_first=v_first, v_last=v_last)
   if (mpih%procs_number > 1_I4P) then
      call self%field_fnl%reduce_ghost_mpi_gpu(comm_map_send_ptr_ghost=self%adam%maps%comm_map_send_ptr_ghost, &
                                               comm_map_recv_ptr_ghost=self%adam%maps%comm_map_recv_ptr_ghost, &
                                               q_gpu=q_gpu, v_first=v_first, v_last=v_last)
      call self%field_fnl%update_ghost_local_gpu(q_gpu=q_gpu)
      call self%field_fnl%update_ghost_mpi_gpu(comm_map_send_ptr_ghost=self%adam%maps%comm_map_send_ptr_ghost, &
                                               comm_map_recv_ptr_ghost=self%adam%maps%comm_map_recv_ptr_ghost, &
                                               q_gpu=q_gpu)
   endif
   endsubroutine fold_deposited_ghosts_dev

   subroutine migrate_particles(self)
   !< Hand the particles that left the blocks of this rank to their new owners (end of a time step), then align the local
   !< particle counts of the device helpers. No-op with one rank.
   class(prism_fnl_object), intent(inout) :: self !< The equation.

   if (mpih%procs_number == 1_I4P) return
   if (self%pic_fnl%mig_scratch) then
      ! the conserving stage target is free between steps (#112 A5; sort_particles_dev uses it the same way)
      call self%pic_fnl%migrate_particles_dev(pic=self%pic, field_fnl=self%field_fnl, field=self%adam%field, &
                                              grid=self%adam%grid, scratch=self%conserving_fnl%q_next_gpu)
   else
      call self%pic_fnl%migrate_particles_dev(pic=self%pic, field_fnl=self%field_fnl, field=self%adam%field, &
                                              grid=self%adam%grid)
   endif
   call self%sync_particle_number
   endsubroutine migrate_particles

   subroutine sync_particle_number(self)
   !< Copy the number of particles owned by this rank (host pic, after injection/distribution, restart or migration) into
   !< the device helpers, whose kernels loop on it. The particle arrays keep the capacity of the rank (issue #112).
   class(prism_fnl_object), intent(inout) :: self !< The equation.

   self%pic_fnl%particle_number = self%pic%particle_number
   if (trim(self%pic%current_weighting_model) == CONSERVING_CURRENT_WEIGHTING_MODEL) &
      self%conserving_fnl%particle_number = self%pic%particle_number
   endsubroutine sync_particle_number

   subroutine integrate_rk_ssp_pic_charge_conserving(self)
   !< Integrate PIC equations with SSP RK and charge-conserving current reconstruction on device.
   !< CPU twin: prism_cpu_object%integrate_rk_ssp_pic_charge_conserving (same call sequence). The stage field is the RK stage
   !< buffer itself (the CPU copies it into q_stage, which is only read until assign_stage overwrites the buffer).
   implicit none
   class(prism_fnl_object), intent(inout) :: self  !< The equation.
   real(R8P), pointer                     :: u(:,:,:,:,:) !< Stage state (device).
   real(R8P), pointer                     :: up(:,:)      !< Particles' stage state (companion, device).
   integer(I4P)                           :: s, nrk, var_jx
   logical                                :: cleanup

   associate(cc=>self%conserving_fnl)
   nrk = self%ts%stages()
   var_jx = self%physics%var_jx
   cleanup = cc%tail_cleanup
   call cc%prepare(field=self%adam%field, grid=self%adam%grid)
   ! issue #112 A1: the blocks within reach of a particle (particle-cell map of the end of the previous step), on which
   ! alone the per-block filters, their exchanges and the gather maps run during this step
   ! (#112 A4: with coils the same reduction gathers the slots of their interior support cells)
   if (self%coil%total_coils_number > 0_I4P) then
      if (allocated(self%coil_fnl%support_host) .and. self%coil_fnl%support_interior > 0_I4P) then
         call cc%update_active_blocks(pic_fnl=self%pic_fnl, np=cc%particle_number, with_coils=.true., &
                                      coil_cells=self%coil_fnl%support_host(:,1:self%coil_fnl%support_interior))
      else
         call cc%update_active_blocks(pic_fnl=self%pic_fnl, np=cc%particle_number, with_coils=.true.)
      endif
   else
      call cc%update_active_blocks(pic_fnl=self%pic_fnl, np=cc%particle_number)
   endif
   call cc%prepare_blocks(maps=self%adam%maps, tree=self%adam%tree, grid=self%adam%grid)
   call ts_begin_step(self)
   call pic_begin_step(self)
   call pml_begin_step(self)
   if (cleanup) call cc%copy_particles(src=self%pic_fnl%q_pic_gpu, dst=cc%q_ref_gpu)
   cc%residual_max = 0._R8P
   call self%initialize_charge_conservation_diagnostic

   do s=1, nrk
      call ts_begin_stage(self, s=s)
      u => self%ts%stage_state()
      call pic_begin_stage(self, k=s, up=up)
      call pml_begin_stage(self, k=s)

      ! compute_stage fills only the interior cells and the stage ghosts are refreshed by compute_residuals_dev, which
      ! here runs after the gather: refresh them now, or the gather reads stale ghosts at block interfaces and walls
      ! (no coil re-stamp: the stage current is solved and stamped below)
      call self%field_fnl%update_ghost_local_gpu(q_gpu=u)
      call self%field_fnl%update_ghost_mpi_gpu(comm_map_send_ptr_ghost=self%adam%maps%comm_map_send_ptr_ghost, &
                                               comm_map_recv_ptr_ghost=self%adam%maps%comm_map_recv_ptr_ghost, &
                                               q_gpu=u)
      call self%set_boundary_conditions(q_gpu=u)

      ! gather at the stage particles, then the particle right-hand side
      call self%pic_fnl%particle_cartesian_grid_index_dev(field_fnl=self%field_fnl, field=self%adam%field, &
                                                          grid=self%adam%grid, q_pic_gpu=up)
      if (self%external_fields%ef_type /= EF_TYPE_NONE) then
         call cc%copy_field(src=u, dst=cc%gather_gpu)
         call add_external_fields_dev(external_fields=self%external_fields, field_gpu=self%field_fnl, &
                                      dt=self%time%dt, time=self%time%time, q_gpu=cc%gather_gpu, gamm=self%ts%stage_time(s))
         call self%gather_pic_fields_dev(q_gpu=cc%gather_gpu, &
                                         q_pic_gpu=up)
      else
         call self%gather_pic_fields_dev(q_gpu=u, &
                                         q_pic_gpu=up)
      endif
      call pic_residual(self, up=up)

      ! stage trajectory end point (SELAH's look-ahead state, the state of stage s+1; #134 D5) and its charge change
      call self%pic_st%lookahead(s, pic_box(self), self%time%dt, self%pic_fnl%q_pic_gpu, cc%q_next_gpu)
      if (cleanup) call cc%copy_particles(src=cc%q_next_gpu, dst=cc%q_hist_gpu(:,:,s))
      if (cc%blocks) then
         ! issue #112, M3 F3: the matched current on the blocks of this rank, its stage combination and its ghosts
         call cc%deposit_matched_current_blocks(field_fnl=self%field_fnl, maps=self%adam%maps, &
                                                tree=self%adam%tree, grid=self%adam%grid, q=u, var_jx=var_jx, &
                                                q_ref=self%pic_fnl%q_pic_gpu, q_to=cc%q_next_gpu,                  &
                                                owner=self%pic_fnl%neighbour_list_gpu, p_first=1_I4P,             &
                                                p_last=cc%particle_number, dt=self%time%dt, stage=s)
         call cc%combine_block_current(st=self%ts%st, s=s, q=u, var_jx=var_jx)
         call cc%store_block_current(field_fnl=self%field_fnl, maps=self%adam%maps, q=u, var_jx=var_jx, exchange=.false.)
      else
         if (cc%box_current) then
            ! the stage slot receives the matched current built on the trajectory boxes, combined over the stages as the
            ! sources are (the solve is linear)
            call cc%deposit_matched_current_box(q_ref=self%pic_fnl%q_pic_gpu, q_to=cc%q_next_gpu, h=cc%h_gpu(:,:,:,:,:,s), &
                                                p_first=1_I4P, p_last=cc%particle_number, dt=self%time%dt, stage=s)
         else
            call cc%esirkepov_displacement(field_fnl=self%field_fnl, q_ref=self%pic_fnl%q_pic_gpu, q_to=cc%q_next_gpu, &
                                           h=cc%h_gpu(:,:,:,:,:,s), p_first=1_I4P, p_last=cc%particle_number, stage=s)
         endif
         ! the source of the particles of all the ranks
         call cc%reduce_virtual(a=cc%h_gpu(:,:,:,:,:,s), boxed=cc%box_current)
         if (cc%absorbing .and. .not.cc%box_current) call cc%reduce_virtual(a=cc%hb_gpu(:,:,:,:,:,s))
         call cc%combine_stage_source(st=self%ts%st, s=s)

         ! stage current
         if (cc%box_current) then
            call cc%store_box_current(q=u, var_jx=var_jx, hq=cc%h_gpu(:,:,:,:,:,s))
         elseif (cleanup) then
            call cc%solve_modified_with_cleanup(pic_fnl=self%pic_fnl, field_fnl=self%field_fnl, q=u, &
                                                var_jx=var_jx, q_ref=self%pic_fnl%q_pic_gpu, q_hist=cc%q_hist_gpu, &
                                                active_stage=s, st=self%ts%st, dt=self%time%dt, &
                                                mixed_source=cc%h_gpu(:,:,:,:,:,s))
         else
            call cc%solve_dispatch(field_fnl=self%field_fnl, q=u, var_jx=var_jx, &
                                   hq=cc%h_gpu(:,:,:,:,:,s), dt=self%time%dt, stage=s)
         endif
      endif
      call self%accumulate_charge_conservation_current(q_gpu=u, weight=self%ts%stage_weight(s), s=s)
      call self%register_pic_deposition_on_coils_dev(q_gpu=u, stage=.true., check_current=.true., &
                                                     context='integrate_rk_ssp_pic_charge_conserving(stage current)', &
                                                     active_set=cc%blocks)
      call self%compute_coils_current(q_gpu=u, gamm=self%ts%stage_time(s))
      ! the field ghosts were exchanged before the gather and since then only the current changed, which the residual
      ! reads pointwise: skip the residual's exchange (#111), keep its boundary conditions and coil re-stamp
      self%stage_ghosts_fresh = .true.
      call self%compute_residuals_dev(q_gpu=u, dq_gpu=self%dq_gpu, s=s)
      self%stage_ghosts_fresh = .false.
      if (s==1) call self%save_residuals

      call self%ts%set_rhs(field=self%adam%field, dq=self%dq_gpu)
      call ts_end_stage(self, s=s)
      call pml_end_stage(self, k=s)
   enddo

   call ts_finish_step(self)
   call pic_finish_step(self)
   call pml_finish_step(self)
   call self%apply_fwl_flows

   ! end-of-step charge and current
   call deposit_end_of_step_charge_dev(self)
   call self%finalize_charge_conservation_diagnostic
   if (cc%blocks) then
      call cc%store_block_current(field_fnl=self%field_fnl, maps=self%adam%maps, q=self%q_gpu, var_jx=var_jx, s_hist=nrk)
   elseif (cc%box_current) then
      call cc%store_box_current(q=self%q_gpu, var_jx=var_jx, hq=cc%h_gpu(:,:,:,:,:,nrk))
   elseif (cleanup) then
      call cc%solve_modified_with_cleanup(pic_fnl=self%pic_fnl, field_fnl=self%field_fnl, q=self%q_gpu, var_jx=var_jx, &
                                          q_ref=cc%q_ref_gpu, q_hist=cc%q_hist_gpu, active_stage=nrk, st=self%ts%st, &
                                          dt=self%time%dt, mixed_source=cc%h_gpu(:,:,:,:,:,nrk))
   else
      call cc%solve_dispatch(field_fnl=self%field_fnl, q=self%q_gpu, var_jx=var_jx, hq=cc%h_gpu(:,:,:,:,:,nrk), &
                             dt=self%time%dt, stage=nrk)
   endif
   call self%register_pic_deposition_on_coils_dev(q_gpu=self%q_gpu, stage=.false., check_current=.true., &
                                                  check_charge=.true., &
                                                  context='integrate_rk_ssp_pic_charge_conserving(final deposition)', &
                                                  active_set=cc%blocks)
   call self%compute_coils_current(q_gpu=self%q_gpu)
   endassociate
   ! the particle terms of the plasma frequencies, while q_pic, pic_fields and the map are aligned (issue #129, R7)
   if (self%plasma_freq%active) call self%compute_plasma_frequencies(cells=.false.)
   ! EXPERIMENTAL (outflow R1s): the particles absorbed at the PML planes, removed with the static correction (CPU twin)
   if (self%pic%bc%absorb_at_plane) call remove_at_planes_with_correction_dev(self)
   ! absorbing faces: the particles whose shape has left the domain are removed after the end-of-step deposit (CPU twin)
   call self%pic_fnl%remove_absorbed_dev(pic=self%pic, q_pic=self%q_pic, field_fnl=self%field_fnl, field=self%adam%field, &
                                         grid=self%adam%grid)
   if (any(self%pic%bc%is_absorbing)) call self%sync_particle_number
   ! reflecting faces: the particles beyond them mirrored back, velocities by the wall model (CPU twin)
   if (self%pic%bc%any_reflecting()) then
      call self%pic_fnl%reflect_particles_dev(step=self%time%it)
      call self%pic_fnl%particle_cartesian_grid_index_dev(field_fnl=self%field_fnl, field=self%adam%field, &
                                                          grid=self%adam%grid, q_pic_gpu=self%pic_fnl%q_pic_gpu)
   endif
   ! the wall fates of the next contacts (barrier selector), before the next deposit (CPU twin)
   call self%pic_fnl%decide_fates_dev(pic=self%pic)
   ! periodic faces: positions wrapped after the end-of-step deposit, before the migration (as integrate_rk_ssp_pic)
   call self%pic_fnl%wrap_periodic_positions_dev
   ! hand the particles that left the blocks of this rank to their new owners
   call self%migrate_particles
   call self%locate_particles_end_of_step
   endsubroutine integrate_rk_ssp_pic_charge_conserving

   subroutine deposit_end_of_step_charge_dev(self)
   !< The end-of-step charge of the conserving path (located particles, matched or modified deposit), q_gpu(nv). Also
   !< after the removal at the PML planes (remove_at_planes_with_correction_dev).
   class(prism_fnl_object), intent(inout) :: self !< The equation.

   associate(cc=>self%conserving_fnl)
   call self%pic_fnl%particle_cartesian_grid_index_dev(field_fnl=self%field_fnl, field=self%adam%field, &
                                                       grid=self%adam%grid, q_pic_gpu=self%pic_fnl%q_pic_gpu)
   if (cc%blocks) then
      call cc%deposit_matched_charge_blocks(field_fnl=self%field_fnl, maps=self%adam%maps, &
                                            tree=self%adam%tree, grid=self%adam%grid, pic_fnl=self%pic_fnl, &
                                            q=self%q_gpu, nv=self%nv)
   elseif (cc%solver == CONSERVING_SOLVER_MODIFIED) then
      call cc%deposit_modified_charge(pic_fnl=self%pic_fnl, field_fnl=self%field_fnl, field=self%adam%field, &
                                      grid=self%adam%grid, q=self%q_gpu, nv=self%nv)
   else
      call self%pic_fnl%particle_weighting_dev(field_fnl=self%field_fnl, field=self%adam%field, grid=self%adam%grid, &
                                               q_gpu=self%q_gpu, q_pic_gpu=self%pic_fnl%q_pic_gpu, nv=self%nv)
      call self%fold_deposited_ghosts_dev(q_gpu=self%q_gpu, v_first=self%nv, v_last=self%nv)
   endif
   endassociate
   endsubroutine deposit_end_of_step_charge_dev

   subroutine build_removal_solver_dev(self)
   !< EXPERIMENTAL (outflow R1s): the static stretching of the CFS layers along each axis, h = alpha/(kappa alpha + gamma),
   !< c = gamma/(kappa (kappa alpha + gamma)) (1 and 0 out of the layers), and the rate h' of h, with the CPU formulas,
   !< and the separable solver of prism_fnl_pic_removal_object.
   class(prism_fnl_object), intent(inout) :: self !< The equation.
   real(R8P), allocatable :: hh(:,:), cc(:,:), hp(:,:)
   integer(I4P), allocatable :: off(:,:)
   integer(I4P) :: n(3), f, d, w, i, ig, b
   real(R8P)    :: ds(3), dist, span, depth, gam, alp, kap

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
      span = real(w - 1_I4P, R8P) * ds(d)
      do i=1, w
         dist = real(i - 1_I4P, R8P) * ds(d)
         depth = 1._R8P ; if (span > 0._R8P) depth = 1._R8P - dist / span
         depth = max(0._R8P, min(1._R8P, depth))
         gam = self%pml%gamma_max * depth**2
         alp = self%pml%alpha_min + (self%pml%alpha_max - self%pml%alpha_min) * (1._R8P - depth)**2
         kap = 1._R8P + (self%pml%k_max - 1._R8P) * depth**2
         ig = merge(i, n(d) + 1_I4P - i, mod(f, 2_I4P) == 1_I4P)
         hh(ig,d) = alp / (kap*alp + gam)
         cc(ig,d) = gam / (kap*(kap*alp + gam))
         hp(ig,d) = gam / (kap*alp + gam)**2
      enddo
   enddo
   allocate(off(self%adam%field%blocks_number,3)) ; off = 0_I4P
   do b=1, self%adam%field%blocks_number
      off(b,:) = nint((self%adam%field%emin(:,b) - self%adam%grid%domain_emin) / ds)
   enddo
   call self%removal_fnl%initialize(n=n, ds=ds, periodic=self%pic%bc%is_periodic, h=hh, c=cc, hp=hp, &
                                    half_stencil=self%fdv_half_stencils(1), nb=self%adam%field%blocks_number, ni=self%ni, &
                                    nj=self%nj, nk=self%nk, off=off)
   if (mpih%myrank == 0) call mpih%print_message('PIC removal at the PML planes (FNL): static solver built, cells '// &
                                                 trim(str(n(1),.true.))//' x '//trim(str(n(2),.true.))//' x '// &
                                                 trim(str(n(3),.true.)))
   endsubroutine build_removal_solver_dev

   subroutine remove_at_planes_with_correction_dev(self)
   !< EXPERIMENTAL (outflow R1s), device twin of the CPU remove_at_planes_with_correction: the particles absorbed at the
   !< PML planes removed, the field of their charge taken away (prism_fnl_pic_removal_object). The static stretching of the
   !< CFS layers along each axis, h = alpha/(kappa alpha + gamma), c = gamma/(kappa (kappa alpha + gamma)), is built on the
   !< host at the first removal with the CPU formulas.
   class(prism_fnl_object), intent(inout) :: self !< The equation.
   real(R8P), allocatable :: hh(:,:), cc(:,:)
   integer(I4P), allocatable :: off(:,:)
   integer(I4P) :: n(3), f, d, w, i, ig, b, removed_all
   real(R8P)    :: ds(3), dist, span, depth, gam, alp, kap, inv_eps_scale, t_start, t_rem, t_dep, t_solve, rmax

   t_start = MPI_WTIME()
   removed_all = self%removal_fnl%count_removed(pic_fnl=self%pic_fnl, pic=self%pic)
   if (removed_all == 0_I4P) return
   ds = self%adam%field%dxyz(:,1)
   n = nint((self%adam%grid%domain_emax - self%adam%grid%domain_emin) / ds)
   if (.not.self%removal_fnl%active) call build_removal_solver_dev(self)
   call self%removal_fnl%save_charge(q_gpu=self%q_gpu, ngc=self%ngc, nv=self%nv, ni=self%ni, nj=self%nj, nk=self%nk)
   call self%removal_fnl%remove_particles(pic_fnl=self%pic_fnl, pic=self%pic, removed_all=removed_all)
   call self%sync_particle_number
   !$acc wait
   t_rem = MPI_WTIME()
   call deposit_end_of_step_charge_dev(self)
   !$acc wait
   t_dep = MPI_WTIME()
   select case (self%physics%physical_model)
   case (ADIM_EM_PHYSICAL_MODEL, ADIM_PIC_PHYSICAL_MODEL)
      inv_eps_scale = 1._R8P
   case default
      inv_eps_scale = 1._R8P / EPS0
   endselect
   call self%removal_fnl%solve_and_correct(q_gpu=self%q_gpu, ngc=self%ngc, nv=self%nv, ni=self%ni, nj=self%nj, &
                                           nk=self%nk, pml_fnl=self%pml_fnl, inv_eps_scale=inv_eps_scale, &
                                           t_solve=t_solve, gauss_rho=rmax)
   !$acc wait
   if (self%pic%bc%removal_magnetic) call correct_removed_magnetic_dev(self, removed_all)
   if (mpih%myrank == 0) call mpih%print_message('PIC removed at the PML planes (FNL): '//trim(str(removed_all,.true.))// &
                                                 ' particles, max|rho| '//trim(str(rmax))//', in all '// &
                                                 trim(str(self%removal_fnl%removed,.true.))//'; time s: total '// &
                                                 trim(str(MPI_WTIME()-t_start))//' (removal '//trim(str(t_rem-t_start))// &
                                                 ', charge deposit '//trim(str(t_dep-t_rem))//', solve '// &
                                                 trim(str(t_solve))//' of which exchanges '// &
                                                 trim(str(self%removal_fnl%t_comm))//')')
   endsubroutine remove_at_planes_with_correction_dev

   subroutine correct_removed_magnetic_dev(self, removed_all)
   !< [PIC] wall_removal_magnetic: the magnetic field of the removed particles taken away too, right after their static field
   !< (solve_and_correct: its potential phi, of all of them, is still there). Two forms with the same result, the one with
   !< fewer solves is taken: m <= 3 particles, B_c = mu (v_m x D_c + sum_p<m (v_p - v_m) x D_c,p), m - 1 solves on the charge
   !< of one particle; more, three solves on their current, one per component. The deposit of the end-of-step charge runs on
   !< the removed particles alone, their charge column weighted; the charge slot is put back at the end.
   class(prism_fnl_object), intent(inout) :: self        !< The equation.
   integer(I4P),            intent(in)    :: removed_all !< Particles removed in this step, all ranks.
   real(R8P),    pointer :: q_all(:,:)
   integer(I4P), pointer :: nl_all(:,:)
   real(R8P), allocatable :: v(:,:)
   integer(I4P)          :: np_all, np_cc, d, solves, first
   real(R8P)             :: t0, t, t_solve, mu, w(3)
   logical               :: single

   t0 = MPI_WTIME() ; t_solve = 0._R8P ; mu = 1._R8P / self%fd_inv_mu_scale
   single = removed_all <= 3_I4P ; solves = merge(removed_all - 1_I4P, 3_I4P, single)
   if (single) then
      allocate(v(3,removed_all))
      call self%removal_fnl%removed_velocities(removed_all=removed_all, first=first, v=v)
      call self%removal_fnl%correct_magnetic(q_gpu=self%q_gpu, ngc=self%ngc, nv=self%nv, ni=self%ni, nj=self%nj, nk=self%nk, &
                                             w=v(:,removed_all), mu=mu, t_solve=t, solved=.true.)
   endif
   if (solves > 0_I4P) then
   call self%removal_fnl%swap_charge_slot(q_gpu=self%q_gpu, nv=self%nv, save_slot=.true.)
   q_all => self%pic_fnl%q_pic_gpu ; nl_all => self%pic_fnl%neighbour_list_gpu
   np_all = self%pic_fnl%particle_number ; np_cc = self%conserving_fnl%particle_number
   self%pic_fnl%q_pic_gpu => self%removal_fnl%q_rem_gpu ; self%pic_fnl%neighbour_list_gpu => self%removal_fnl%nl_rem_gpu
   self%pic_fnl%particle_number = self%removal_fnl%removing ; self%conserving_fnl%particle_number = self%removal_fnl%removing
   do d=1, solves
      if (single) then
         call self%removal_fnl%weigh_single(m=self%removal_fnl%removing, p=d-first)
         w = v(:,d) - v(:,removed_all)
      else
         call self%removal_fnl%weigh_velocity(m=self%removal_fnl%removing, d=d)
         w = 0._R8P ; w(d) = 1._R8P
      endif
      call deposit_end_of_step_charge_dev(self)
      call self%removal_fnl%correct_magnetic(q_gpu=self%q_gpu, ngc=self%ngc, nv=self%nv, ni=self%ni, nj=self%nj, nk=self%nk, &
                                             w=w, mu=mu, t_solve=t, solved=.false.)
      t_solve = t_solve + t
   enddo
   self%pic_fnl%q_pic_gpu => q_all ; self%pic_fnl%neighbour_list_gpu => nl_all
   self%pic_fnl%particle_number = np_all ; self%conserving_fnl%particle_number = np_cc
   call self%removal_fnl%swap_charge_slot(q_gpu=self%q_gpu, nv=self%nv, save_slot=.false.)
   endif
   !$acc wait
   if (mpih%myrank == 0) call mpih%print_message('PIC removal, magnetic part (FNL): time s: total '// &
                                                 trim(str(MPI_WTIME()-t0))//', '//trim(str(solves,.true.))//' solves '// &
                                                 trim(str(t_solve)))
   endsubroutine correct_removed_magnetic_dev

   subroutine initialize_pic_conserving_current_time_zero(self)
   !< Deposit rho (esirkepov_Q<N>) and the conserving current at t=0 on device, then return them to the host q.
   !< CPU twins: deposit_pic_modified_charge + initialize_pic_conserving_current_time_zero, called at the same point of
   !< set_initial_conditions (before the host-side elliptic solves that read rho and J).
   !< The current is the instantaneous one, the dt -> 0 limit of the chord q -+ dt/2 v (the kernels' `linear`, exact shape
   !< derivative), as on the CPU; shapes without a derivative (NGP, the filtered B-splines of a non-matched solver) keep
   !< the finite chord.
   implicit none
   class(prism_fnl_object), intent(inout) :: self !< The equation.
   logical                                :: lin  !< The instantaneous current (else the finite chord).

   associate(cc=>self%conserving_fnl)
   ! geometry may have changed in the IC/AMR loop: refresh the device copies the kernels read
   call self%field_fnl%copy_cpu_gpu(field=self%adam%field, maps=self%adam%maps)
   call cc%prepare(field=self%adam%field, grid=self%adam%grid, force=.true.)
   call dev_memcpy_to_device(bb=self%db5, ij=[1,5], tb=self%hb5, dst=self%q_gpu, src=self%q, buf=self%buf_5D_R8P)
   call self%pic_fnl%copy_cpu_gpu(pic=self%pic, q_pic=self%q_pic, pic_fields=self%pic_fields)
   call self%pic_fnl%particle_cartesian_grid_index_dev(field_fnl=self%field_fnl, field=self%adam%field, &
                                                       grid=self%adam%grid, q_pic_gpu=self%pic_fnl%q_pic_gpu)
   if (cc%blocks) then
      call cc%prepare_blocks(maps=self%adam%maps, tree=self%adam%tree, grid=self%adam%grid)
      call cc%deposit_matched_charge_blocks(field_fnl=self%field_fnl, maps=self%adam%maps, &
                                            tree=self%adam%tree, grid=self%adam%grid, pic_fnl=self%pic_fnl, &
                                            q=self%q_gpu, nv=self%nv)
   elseif (cc%solver == CONSERVING_SOLVER_MODIFIED) then
      call cc%deposit_modified_charge(pic_fnl=self%pic_fnl, field_fnl=self%field_fnl, field=self%adam%field, &
                                      grid=self%adam%grid, q=self%q_gpu, nv=self%nv)
   endif

   ! the solvers divide the charge change by the first CFL step (the finite chord spans it); with lin the chord has
   ! zero length (q_ref = q_next = the particles) and the kernels take its first order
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
   call cc%build_centered_trajectory(q_pic=self%pic_fnl%q_pic_gpu, dt=merge(0._R8P, self%time%dt, lin))
   if (cc%blocks) then
      ! issue #112, M3 F3: the matched current on the blocks of this rank
      call cc%prepare_blocks(maps=self%adam%maps, tree=self%adam%tree, grid=self%adam%grid)
      call cc%deposit_matched_current_blocks(field_fnl=self%field_fnl, maps=self%adam%maps, &
                                             tree=self%adam%tree, grid=self%adam%grid, q=self%q_gpu, &
                                             var_jx=self%physics%var_jx, q_ref=cc%q_ref_gpu, q_to=cc%q_next_gpu, &
                                             owner=self%pic_fnl%neighbour_list_gpu, p_first=1_I4P,              &
                                             p_last=cc%particle_number, dt=self%time%dt, stage=1_I4P, linear=lin)
      call cc%store_block_current(field_fnl=self%field_fnl, maps=self%adam%maps, q=self%q_gpu, &
                                  var_jx=self%physics%var_jx)
   elseif (cc%box_current) then
      call cc%deposit_matched_current_box(q_ref=cc%q_ref_gpu, q_to=cc%q_next_gpu, h=cc%h_gpu(:,:,:,:,:,1), &
                                          p_first=1_I4P, p_last=cc%particle_number, dt=self%time%dt, stage=1_I4P, &
                                          linear=lin)
   else
      call cc%esirkepov_displacement(field_fnl=self%field_fnl, q_ref=cc%q_ref_gpu, q_to=cc%q_next_gpu, &
                                     h=cc%h_gpu(:,:,:,:,:,1), p_first=1_I4P, p_last=cc%particle_number, stage=1_I4P, &
                                     linear=lin, dt=self%time%dt)
   endif
   ! the source of the particles of all the ranks
   if (.not.cc%blocks) call cc%reduce_virtual(a=cc%h_gpu(:,:,:,:,:,1), boxed=cc%box_current)
   if (cc%absorbing .and. .not.cc%box_current) call cc%reduce_virtual(a=cc%hb_gpu(:,:,:,:,:,1))
   if (cc%blocks) then
      continue
   elseif (cc%box_current) then
      call cc%store_box_current(q=self%q_gpu, var_jx=self%physics%var_jx, hq=cc%h_gpu(:,:,:,:,:,1))
   elseif (cc%tail_cleanup) then
      call cc%copy_particles(src=cc%q_next_gpu, dst=cc%q_hist_gpu(:,:,1))
      call cc%solve_modified_with_cleanup(pic_fnl=self%pic_fnl, field_fnl=self%field_fnl, q=self%q_gpu, &
                                          var_jx=self%physics%var_jx, q_ref=cc%q_ref_gpu, q_hist=cc%q_hist_gpu, &
                                          active_stage=0_I4P, st=self%ts%st, dt=self%time%dt, &
                                          mixed_source=cc%h_gpu(:,:,:,:,:,1), linear=lin)
   else
      call cc%solve_dispatch(field_fnl=self%field_fnl, q=self%q_gpu, var_jx=self%physics%var_jx, &
                             hq=cc%h_gpu(:,:,:,:,:,1), dt=self%time%dt, stage=1_I4P)
   endif
   ! plasma on coil cells is registered on the host by compute_coils_current_time_zero, once initialize_coils built J_vec
   call dev_memcpy_from_device(bb=self%db5, ij=[1,5], tb=self%hb5, dst=self%q, src=self%q_gpu, buf=self%buf_5D_R8P)
   endassociate
   endsubroutine initialize_pic_conserving_current_time_zero

   function pic_box(self) result(bx)
   !< The particles' companion box: the active particles, every component (q_pic_gpu(capacity, 8)).
   class(prism_fnl_object), intent(in) :: self !< The equation.
   type(box)                           :: bx   !< Box.

   bx = box_interior(lb=[1_I4P, 1_I4P], ub=[self%pic%particle_number, PIC_VARIABLES_NUMBER], ngc=0_I4P, components=.false.)
   endfunction pic_box

   subroutine pic_begin_step(self)
   !< Open the step of the particles' companion (#134 D5).
   class(prism_fnl_object), intent(inout) :: self !< The equation.

   call self%pic_st%begin_step(pic_box(self), self%pic_fnl%q_pic_gpu)
   endsubroutine pic_begin_step

   subroutine pic_begin_stage(self, k, up)
   !< Open stage k of the particles' companion: SELAH builds the particles' stage state, `up` (device).
   class(prism_fnl_object), intent(inout) :: self    !< The equation.
   integer(I4P),            intent(in)    :: k       !< Stage.
   real(R8P), pointer,      intent(out)   :: up(:,:) !< Particles' stage state.

   call self%pic_st%begin_stage(k, pic_box(self), self%time%dt, self%pic_fnl%q_pic_gpu)
   call self%pic_st%stage_state_view(up)
   endsubroutine pic_begin_stage

   subroutine pic_residual(self, up)
   !< The particles' residual at their stage state, into the companion's register (device): x' = v, v' = (q/m) (E + v x
   !< B), the fields gathered at the stage positions (`pic_fields_gpu`, D scaled to E); charge and mass constant.
   class(prism_fnl_object), intent(inout) :: self    !< The equation.
   real(R8P), pointer,      intent(in)    :: up(:,:) !< Particles' stage state.
   real(R8P), pointer                     :: r(:,:)  !< Residual register.
   real(R8P), pointer                     :: f(:,:)  !< Fields at the particles.
   real(R8P)                              :: inv_eps !< D to E.
   real(R8P)                              :: vx, vy, vz, ex, ey, ez, bx, by, bz, fx, fy, fz, charge, mass !< Particle.
   real(R8P)                              :: lo1, lo2, lo3, hi1, hi2, hi3 !< Thresholds of the ballistic zone.
   integer(I4P)                           :: n, np   !< Counter, particles.

   inv_eps = 1._R8P / EPS0 ; if (is_adim_model(self%physics%physical_model)) inv_eps = 1._R8P
   call self%pic_st%rhs_register_view(r)
   f => self%pic_fnl%pic_fields_gpu
   np = self%pic%particle_number
   lo1 = self%pml%ballistic_lo(1) ; lo2 = self%pml%ballistic_lo(2) ; lo3 = self%pml%ballistic_lo(3)
   hi1 = self%pml%ballistic_hi(1) ; hi2 = self%pml%ballistic_hi(2) ; hi3 = self%pml%ballistic_hi(3)
   !$acc parallel loop independent DEVICEVAR(up, r, f) firstprivate(lo1, lo2, lo3, hi1, hi2, hi3) &
   !$acc& private(vx, vy, vz, ex, ey, ez, bx, by, bz, fx, fy, fz, charge, mass)
   !$omp OMPLOOP DEVICEPTR(up, r, f) firstprivate(lo1, lo2, lo3, hi1, hi2, hi3) &
   !$omp& private(vx, vy, vz, ex, ey, ez, bx, by, bz, fx, fy, fz, charge, mass)
   do n=1, np
      vx = up(n,4) ; vy = up(n,5) ; vz = up(n,6)
      charge = up(n,7) ; mass = up(n,8)
      ex = f(n,1) * inv_eps ; ey = f(n,2) * inv_eps ; ez = f(n,3) * inv_eps
      bx = f(n,4) ; by = f(n,5) ; bz = f(n,6)
      fx = charge * (ex + (vy * bz - vz * by))
      fy = charge * (ey + (vz * bx - vx * bz))
      fz = charge * (ez + (vx * by - vy * bx))
      r(n,1) = vx ; r(n,2) = vy ; r(n,3) = vz
      ! ballistic zone deep in the PML (prism_pml_object%set_ballistic): no field acts on the particle
      if (up(n,1) <= lo1 .or. up(n,2) <= lo2 .or. up(n,3) <= lo3 .or. &
          up(n,1) >= hi1 .or. up(n,2) >= hi2 .or. up(n,3) >= hi3) then
         fx = 0._R8P ; fy = 0._R8P ; fz = 0._R8P
      endif
      r(n,4) = fx / mass ; r(n,5) = fy / mass ; r(n,6) = fz / mass
      r(n,7) = 0._R8P ; r(n,8) = 0._R8P ; r(n,9) = 0._R8P ! charge, mass and identifier are constant
      r(n,PIC_VAR_WALL) = 0._R8P                              ! and so is the wall marker
   enddo
   endsubroutine pic_residual

   subroutine pic_end_stage(self, k)
   !< Close stage k of the particles' companion, its residual written (`pic_residual`).
   class(prism_fnl_object), intent(inout) :: self !< The equation.
   integer(I4P),            intent(in)    :: k    !< Stage.

   call self%pic_st%end_stage(k, pic_box(self), self%time%dt, self%pic_fnl%q_pic_gpu)
   endsubroutine pic_end_stage

   subroutine pic_finish_step(self)
   !< Close the step of the particles' companion: SELAH advances the particles (device).
   class(prism_fnl_object), intent(inout) :: self !< The equation.

   call self%pic_st%finish_step(pic_box(self), self%time%dt, self%pic_fnl%q_pic_gpu)
   endsubroutine pic_finish_step

   subroutine pml_begin_step(self)
   !< Open the step of every PML face companion (#134 D5; nothing without an integrated PML).
   class(prism_fnl_object), intent(inout) :: self !< The equation.

   if (.not.self%pml_st%enabled) return
   if (self%pml_st%active(PML_FACE_X_M)) call self%pml_st%begin_step(f=PML_FACE_X_M, q=self%pml_fnl%q_pml_x_m_gpu)
   if (self%pml_st%active(PML_FACE_X_P)) call self%pml_st%begin_step(f=PML_FACE_X_P, q=self%pml_fnl%q_pml_x_p_gpu)
   if (self%pml_st%active(PML_FACE_Y_M)) call self%pml_st%begin_step(f=PML_FACE_Y_M, q=self%pml_fnl%q_pml_y_m_gpu)
   if (self%pml_st%active(PML_FACE_Y_P)) call self%pml_st%begin_step(f=PML_FACE_Y_P, q=self%pml_fnl%q_pml_y_p_gpu)
   if (self%pml_st%active(PML_FACE_Z_M)) call self%pml_st%begin_step(f=PML_FACE_Z_M, q=self%pml_fnl%q_pml_z_m_gpu)
   if (self%pml_st%active(PML_FACE_Z_P)) call self%pml_st%begin_step(f=PML_FACE_Z_P, q=self%pml_fnl%q_pml_z_p_gpu)
   endsubroutine pml_begin_step

   subroutine pml_begin_stage(self, k)
   !< Open stage k of every PML face companion: SELAH builds the faces' stage states.
   class(prism_fnl_object), intent(inout) :: self !< The equation.
   integer(I4P),            intent(in)    :: k    !< Stage.

   if (.not.self%pml_st%enabled) return
   if (self%pml_st%active(PML_FACE_X_M)) call self%pml_st%begin_stage(f=PML_FACE_X_M, k=k, dt=self%time%dt, &
                                           q=self%pml_fnl%q_pml_x_m_gpu)
   if (self%pml_st%active(PML_FACE_X_P)) call self%pml_st%begin_stage(f=PML_FACE_X_P, k=k, dt=self%time%dt, &
                                           q=self%pml_fnl%q_pml_x_p_gpu)
   if (self%pml_st%active(PML_FACE_Y_M)) call self%pml_st%begin_stage(f=PML_FACE_Y_M, k=k, dt=self%time%dt, &
                                           q=self%pml_fnl%q_pml_y_m_gpu)
   if (self%pml_st%active(PML_FACE_Y_P)) call self%pml_st%begin_stage(f=PML_FACE_Y_P, k=k, dt=self%time%dt, &
                                           q=self%pml_fnl%q_pml_y_p_gpu)
   if (self%pml_st%active(PML_FACE_Z_M)) call self%pml_st%begin_stage(f=PML_FACE_Z_M, k=k, dt=self%time%dt, &
                                           q=self%pml_fnl%q_pml_z_m_gpu)
   if (self%pml_st%active(PML_FACE_Z_P)) call self%pml_st%begin_stage(f=PML_FACE_Z_P, k=k, dt=self%time%dt, &
                                           q=self%pml_fnl%q_pml_z_p_gpu)
   endsubroutine pml_begin_stage

   subroutine pml_end_stage(self, k)
   !< Close stage k of every PML face companion, the residuals written by the stage's residual.
   class(prism_fnl_object), intent(inout) :: self !< The equation.
   integer(I4P),            intent(in)    :: k    !< Stage.

   if (.not.self%pml_st%enabled) return
   if (self%pml_st%active(PML_FACE_X_M)) call self%pml_st%end_stage(f=PML_FACE_X_M, k=k, dt=self%time%dt, &
                                           q=self%pml_fnl%q_pml_x_m_gpu)
   if (self%pml_st%active(PML_FACE_X_P)) call self%pml_st%end_stage(f=PML_FACE_X_P, k=k, dt=self%time%dt, &
                                           q=self%pml_fnl%q_pml_x_p_gpu)
   if (self%pml_st%active(PML_FACE_Y_M)) call self%pml_st%end_stage(f=PML_FACE_Y_M, k=k, dt=self%time%dt, &
                                           q=self%pml_fnl%q_pml_y_m_gpu)
   if (self%pml_st%active(PML_FACE_Y_P)) call self%pml_st%end_stage(f=PML_FACE_Y_P, k=k, dt=self%time%dt, &
                                           q=self%pml_fnl%q_pml_y_p_gpu)
   if (self%pml_st%active(PML_FACE_Z_M)) call self%pml_st%end_stage(f=PML_FACE_Z_M, k=k, dt=self%time%dt, &
                                           q=self%pml_fnl%q_pml_z_m_gpu)
   if (self%pml_st%active(PML_FACE_Z_P)) call self%pml_st%end_stage(f=PML_FACE_Z_P, k=k, dt=self%time%dt, &
                                           q=self%pml_fnl%q_pml_z_p_gpu)
   endsubroutine pml_end_stage

   subroutine pml_finish_step(self)
   !< Close the step of every PML face companion: SELAH advances the device face arrays.
   class(prism_fnl_object), intent(inout) :: self !< The equation.

   if (.not.self%pml_st%enabled) return
   if (self%pml_st%active(PML_FACE_X_M)) call self%pml_st%finish_step(f=PML_FACE_X_M, dt=self%time%dt, q=self%pml_fnl%q_pml_x_m_gpu)
   if (self%pml_st%active(PML_FACE_X_P)) call self%pml_st%finish_step(f=PML_FACE_X_P, dt=self%time%dt, q=self%pml_fnl%q_pml_x_p_gpu)
   if (self%pml_st%active(PML_FACE_Y_M)) call self%pml_st%finish_step(f=PML_FACE_Y_M, dt=self%time%dt, q=self%pml_fnl%q_pml_y_m_gpu)
   if (self%pml_st%active(PML_FACE_Y_P)) call self%pml_st%finish_step(f=PML_FACE_Y_P, dt=self%time%dt, q=self%pml_fnl%q_pml_y_p_gpu)
   if (self%pml_st%active(PML_FACE_Z_M)) call self%pml_st%finish_step(f=PML_FACE_Z_M, dt=self%time%dt, q=self%pml_fnl%q_pml_z_m_gpu)
   if (self%pml_st%active(PML_FACE_Z_P)) call self%pml_st%finish_step(f=PML_FACE_Z_P, dt=self%time%dt, q=self%pml_fnl%q_pml_z_p_gpu)
   endsubroutine pml_finish_step

   subroutine integrate_rk_ls_dev(self)
   !< Integrate equation, time operator, RK classical low storage schemes on the device: SELAH's two-register form (#132),
   !< every stage on q_gpu; the residual of each stage into dq_gpu (the residual log is stage 1's), copied into the
   !< stepper's residual register.
   class(prism_fnl_object), intent(inout) :: self !< The equation.
   integer(I4P)                           :: s    !< Counter.

   call self%compute_coils_current(q_gpu=self%q_gpu)
   call ts_begin_step(self)
   do s=1, self%ts%stages()
      call ts_begin_stage(self, s=s)
      call self%compute_residuals_dev(q_gpu=self%q_gpu, dq_gpu=self%dq_gpu, s=s)
      if (s==1) call self%save_residuals
      call self%ts%set_rhs(field=self%adam%field, dq=self%dq_gpu)
      call ts_end_stage(self, s=s)
   enddo
   call ts_finish_step(self)
   call self%apply_fwl_flows
   call self%compute_coils_current(q_gpu=self%q_gpu)

   endsubroutine integrate_rk_ls_dev

   subroutine integrate_rk_ssp_dev(self)
   !< Integrate equation, time operator, SSP RK schemes on the device: SELAH's Butcher form (#132), each stage state on
   !< the stepper's device register, its residual into dq_gpu, copied into the stepper's residual register (dq_gpu keeps
   !< the last stage's residual, as before: the step residual is not asked); the PML auxiliary fields advance in step on
   !< their own storage with the same tableau.
   class(prism_fnl_object), intent(inout) :: self         !< The equation.
   real(R8P), pointer                     :: u(:,:,:,:,:) !< Stage state (device).
   integer(I4P)                           :: s            !< Counter.

   call ts_begin_step(self)
   call pml_begin_step(self)
   do s=1, self%ts%stages()
      call ts_begin_stage(self, s=s)
      u => self%ts%stage_state()
      call pml_begin_stage(self, k=s)
      call self%compute_coils_current(q_gpu=u, gamm=self%ts%stage_time(s))
      call self%compute_residuals_dev(q_gpu=u, dq_gpu=self%dq_gpu, s=s)
      call self%ts%set_rhs(field=self%adam%field, dq=self%dq_gpu)
      call ts_end_stage(self, s=s)
      call pml_end_stage(self, k=s)
   enddo
   call ts_finish_step(self)
   if (self%ib%solids_number<=0) call self%save_residuals
   call pml_finish_step(self)
   call self%apply_fwl_flows
   call self%compute_coils_current(q_gpu=self%q_gpu)

   endsubroutine integrate_rk_ssp_dev

   subroutine ts_begin_step(self)
   !< Open the stepper's step on q_gpu; the solid cells are masked with immersed solids.
   class(prism_fnl_object), intent(inout) :: self !< The equation.

   if (self%ib%solids_number>0) then
      call self%ts%begin_step(field=self%adam%field, q=self%q_gpu, phi=self%ib_fnl%phi_gpu)
   else
      call self%ts%begin_step(field=self%adam%field, q=self%q_gpu)
   endif
   endsubroutine ts_begin_step

   subroutine ts_begin_stage(self, s)
   !< Open stage `s` of the stepper: its state; the solid cells are masked with immersed solids.
   class(prism_fnl_object), intent(inout) :: self !< The equation.
   integer(I4P),            intent(in)    :: s    !< Stage.

   if (self%ib%solids_number>0) then
      call self%ts%begin_stage(k=s, field=self%adam%field, dt=self%time%dt, q=self%q_gpu, phi=self%ib_fnl%phi_gpu)
   else
      call self%ts%begin_stage(k=s, field=self%adam%field, dt=self%time%dt, q=self%q_gpu)
   endif
   endsubroutine ts_begin_stage

   subroutine ts_end_stage(self, s)
   !< Close stage `s` of the stepper (the two-register forms advance q_gpu here); masked with immersed solids.
   class(prism_fnl_object), intent(inout) :: self !< The equation.
   integer(I4P),            intent(in)    :: s    !< Stage.

   if (self%ib%solids_number>0) then
      call self%ts%end_stage(k=s, field=self%adam%field, dt=self%time%dt, q=self%q_gpu, phi=self%ib_fnl%phi_gpu)
   else
      call self%ts%end_stage(k=s, field=self%adam%field, dt=self%time%dt, q=self%q_gpu)
   endif
   endsubroutine ts_end_stage

   subroutine ts_finish_step(self)
   !< Close the stepper's step: the Butcher form advances q_gpu (no step residual: dq_gpu keeps the last stage's
   !< residual, as the former device update_q left it).
   class(prism_fnl_object), intent(inout) :: self !< The equation.

   if (self%ib%solids_number>0) then
      call self%ts%finish_step(field=self%adam%field, dt=self%time%dt, q=self%q_gpu, phi=self%ib_fnl%phi_gpu)
   else
      call self%ts%finish_step(field=self%adam%field, dt=self%time%dt, q=self%q_gpu)
   endif
   endsubroutine ts_finish_step

   subroutine is_done_forest(self, done)
   !< Decide whether this realm has reached its local termination criterion.
   !<
   !< Invoked by forest%is_done. PRISM-FNL override: matches the legacy
   !< condition inline in simulate — terminate when either the simulated
   !< time has reached self%time%time_max (time-driven mode, it_max <= 0) or
   !< the iteration count has reached self%time%it_max (iteration-driven mode).
   !< Today the test reads time-state from the `time` module singleton,
   !< so `self` is unused; once the forest takes over time bookkeeping
   !< the body will consume self%time%* instead.
   class(prism_fnl_object), intent(in)  :: self !< The realm.
   logical,                 intent(out) :: done !< True if this realm is done evolving.

   done = ((self%time%it_max <= 0).and.(self%time%time >= self%time%time_max)).or.&
          ((self%time%it >= self%time%it_max).and.(self%time%it_max > 0))
   endsubroutine is_done_forest

   subroutine finalize_forest(self)
   !< Shut this realm down: final state dump, close residuals file, finalize
   !< MPI handler.
   implicit none
   class(prism_fnl_object), intent(inout) :: self !< The realm.
   logical                                :: is_open

   !call self%compute_energy_error !Cazzo
   call self%save_simulation_data
   call self%io%close_file_residuals
   call self%report_plasma_on_coils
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
      ! unit 0 (stderr): no history was opened (no PIC, or [PIC].(charge_conservation_save) absent)
      if (self%io%charge_conservation_history_unit /= 0_I4P) then
         inquire(unit=self%io%charge_conservation_history_unit, opened=is_open)
         if (is_open) close(self%io%charge_conservation_history_unit)
      endif
      inquire(unit=self%io%divergence_history_unit, opened=is_open)
      if (is_open) close(self%io%divergence_history_unit)
   endif
   call self%destroy()
   endsubroutine finalize_forest

   subroutine initialize_process_context(self, verbose)
   !< Initialize the process context once (the forest calls it before any realm, #80 P3): `mpih`, the single handler, and
   !< the binding of the rank to its device (HERALD's, then FUNDAL's `dev_init`; `bind_device`, #158).
   class(prism_fnl_object), intent(inout)        :: self    !< The equation (carries no MPI state).
   logical,          intent(in), optional :: verbose !< Trigger verbose output.

   call bind_device(verbose=verbose)
   endsubroutine initialize_process_context

   subroutine finalize_mpi_forest(self)
   !< Finalize `mpih`, the single handler, and MPI with it.
   !<
   !< Called ONCE by forest%finalize after every realm's finalize_forest (see the base for the rationale).
   class(prism_fnl_object), intent(inout) :: self !< The realm (carries no MPI state).

   call mpih%finalize
   endsubroutine finalize_mpi_forest

   subroutine simulate(self, filename)
   !< Perform the simulation: legacy single-realm entry point.
   class(prism_fnl_object), intent(inout) :: self      !< The equation.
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

   ! forest orchestrator contract methods overridings
   ! hooks of the library initialize_forest template (#80 P3)
   subroutine initialize_app_forest(self, filename, realms_number)
   !< Template hook: the PRISM backend (common data, dispatch, backend data).
   class(prism_fnl_object), intent(inout)        :: self          !< The realm.
   character(*),            intent(in)           :: filename      !< Input parameters file name.
   integer(I4P),            intent(in), optional :: realms_number !< Realm count; divides the budget.

   call self%initialize_prism(filename=filename, realms_number=realms_number)
   if (.not.self%io%restart) call mpih%print_message('impose initial conditions start')
   endsubroutine initialize_app_forest

   subroutine restart_state_forest(self)
   !< Template hook: the state from the restart files, then the coils and the t0 state on it.
   class(prism_fnl_object), intent(inout) :: self !< The realm.

   call mpih%print_message('restart simulation from "'//trim(self%io%restart_basename)//'" files')
   call self%load_restart_files(t=self%time%it, time=self%time%time)
   self%restarted_at = self%time%it
   call mpih%print_message('restart [t, time]: '//trim(str(self%time%it))//', '//trim(str(self%time%time)))
   call self%set_initial_conditions(is_restart=.true.)
   endsubroutine restart_state_forest

   subroutine set_initial_state_forest(self)
   !< Template hook: the initial conditions on the current grid (and the coils, the t0 solves).
   class(prism_fnl_object), intent(inout) :: self !< The realm.

   call self%set_initial_conditions(is_restart=.false.)
   endsubroutine set_initial_state_forest

   subroutine post_initial_state_forest(self)
   !< Template hook: the ghost update, the t0 diagnostics, the history files.
   class(prism_fnl_object), intent(inout) :: self !< The realm.
   integer(I4P)                                     :: i             !< Counter.
   integer(I4P)                                     :: n             !< Coil counter.
   integer(I4P)                                     :: b             !< Block counter.
   real(R8P)                                        :: max_div_D     !< Max div(D) (or div(D)-rho), interior, t0 diagnostic.
   real(R8P)                                        :: max_div_B     !< Max div(B), interior, t0 diagnostic.
   real(R8P)                                        :: max_div_J     !< Max div(J), interior, t0 diagnostic.

   ! Device topology resync (issue #22 F0/GA2): amr_update rebuilt the host tree/field/maps and the template rebuilt the
   ! ghost maps AFTER the last set_initial_conditions' copy_cpu_gpu push: re-push everything (q, coils, field coords/dxyz
   ! AND the maps) so the device sees the final refined topology (a restart pushed it in load_restart_files). Verbose:
   ! this copy establishes the FINAL device topology, its printed map row counts are the record of what the kernels use.
   if (.not.self%io%restart) call self%copy_cpu_gpu(verbose=.true.)
   if (.not.self%io%restart) call mpih%print_message('impose initial conditions finish')

   associate(hs => self%fdv_half_stencils(1))
   call self%compute_divergence(hs=hs, ivar=1_I4P, q=self%q(VAR_DX:VAR_DZ,:,:,:,:), divergence=self%divergence(1,:,:,:,:))
   call self%compute_divergence(hs=hs, ivar=1_I4P, q=self%q(VAR_BX:VAR_BZ,:,:,:,:), divergence=self%divergence(2,:,:,:,:))
   endassociate
   ! interior cells only, absorbing layers (and the cells whose stencil reaches them) excluded: CPU twin
   call self%compute_max_divergence_outside_absorbing_layers(hs=self%fdv_half_stencils(1), max_div_D=max_div_D, &
                                                             max_div_B=max_div_B, max_div_J=max_div_J)
   call mpih%print_message('Initial conditions setting completed')
   if (self%physics%physical_model == EM_PHYSICAL_MODEL .or. self%physics%physical_model == ADIM_EM_PHYSICAL_MODEL) then
      call mpih%print_message('   max div(D) outside absorbing layers at t0='//trim(str(max_div_D)))
   elseif (is_pic_model(self%physics%physical_model)) then
      call mpih%print_message('   max div(D)-rho outside absorbing layers at t0='//trim(str(max_div_D)))
   endif
   call mpih%print_message('   max div(B) outside absorbing layers at t0='//trim(str(max_div_B)))

   call self%update_ghost(q_gpu=self%q_gpu)

   call mpih%print_message('Coils initialization values')
   do n=1, self%coil%total_coils_number
      call self%compute_divergence(hs=self%fdv_half_stencils(1), ivar=1_I4P, q=self%coil%J_vec(1:3,:,:,:,:,n), &
                                    divergence=self%divergence(3,:,:,:,:))
      call mpih%print_message('Coil n='//trim(str(n,.true.)))
      call mpih%print_message('   max div(j_vec)='//trim(str(maxval(abs(self%divergence(3,1:self%ni,1:self%nj,1:self%nk, &
                                                                                       1:self%blocks_number))))))
   enddo

   call mpih%print_message('assigned block number: '//trim(str(self%adam%field%blocks_number,.true.)))
   do b = 1, self%adam%field%blocks_number
      call mpih%print_message('  b='//trim(str(b,.true.))//' code='//trim(str(self%adam%field%code(b))))
   enddo

   if (.not.self%io%restart .and. self%pic%problem_type == SINGLE_PARTICLE_TYPE_PROBLEM) then
      call initialize_single_particle_output(filename='single_particle_output.dat')
   endif

   call self%copy_gpu_cpu
   associate(hs => self%fdv_half_stencils(1))
   call self%compute_divergence(hs=hs, ivar=1_I4P, q=self%q, divergence=self%divergence(1,:,:,:,:))
   call self%compute_divergence(hs=hs, ivar=4_I4P, q=self%q, divergence=self%divergence(2,:,:,:,:))
   call self%compute_divergence(hs=hs, ivar=self%physics%var_Jx, q=self%q, divergence=self%divergence(3,:,:,:,:))
   endassociate

   call self%compute_max_divergence_outside_absorbing_layers(hs=self%fdv_half_stencils(1), max_div_D=max_div_D, &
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
   call self%save_energy_history(is_to_open=.true.) !Cazzo
   call self%save_grms_history(is_to_open=.true.)
   call self%save_magnetic_field_at_center_domain_history(is_to_open=.true.)
   call self%save_probes_history(is_to_open=.true.)
   call self%compute_max_divergence
   ! issue #22 F1: pass the maxima compute_max_divergence just stored — the former locals were never assigned
   call self%save_divergence_history(is_to_open=.true., div_D=self%max_divergence_D, div_B=self%max_divergence_B, &
                                     div_J=self%max_divergence_J)
   if (is_pic_model(self%physics%physical_model) .and. self%pic%charge_conservation_save > 0_I4P) &
      call self%io%save_charge_conservation_history(time=0._R8P, Q_particles=0._R8P, Q_deposited=0._R8P, &
                                                    Q_deposition_error=0._R8P, R_cont_L1=0._R8P, R_cont_L2=0._R8P, &
                                                    R_cont_Linf=0._R8P, dQ_num_net=0._R8P, dQ_num_abs=0._R8P, &
                                                    Gauss_L1=0._R8P, Gauss_L2=0._R8P, Gauss_Linf=0._R8P, &
                                                    is_to_open=.true., do_write=.false.)
   call self%io%open_file_residuals(nv=self%nv)

   if (self%plasma_freq%active) then
      call self%plasma_freq_fnl%initialize(nb=self%nb, ni=self%adam%grid%ni, nj=self%adam%grid%nj, nk=self%adam%grid%nk)
      ! on restart the particle terms are those of the restart file (issue #129, R7): only the cell term from the restored map
      call self%compute_plasma_frequencies(particles=.not.self%io%restart)
      call mpih%print_message(self%plasma_freq%description())
   endif
   call report_device_memory
   call check_pic_reserve
   ! Lock AMR (issue #22 GA6): the FNL device state cannot follow a regrid past this point —
   ! any later amr_update call error_stops instead of computing on stale device maps.
   self%amr_locked_ = .true.
   contains
      subroutine report_device_memory
      !< Device memory in use at the end of the initialization against the blocks budget (issue #112): the block slots,
      !< the reserve estimated for the allocations outside them, and the rest that neither counts (runtime context,
      !< maps, buffers, FFT plans). The used memory counts every process sharing the device. The migration buffers are
      !< allocated at the first migration, after this report.
      integer(I8P) :: mem_free, mem_total !< Device memory, bytes.
      real(R8P)    :: slots               !< Block slots, GB.
      real(R8P)    :: used                !< Device memory in use, GB.

      call dev_get_device_memory_info(mem_free=mem_free, mem_total=mem_total)
      used = real(mem_total - mem_free, R8P)/1e9_R8P
      slots = real(self%nb, R8P)*real(self%blocks_fields_number, R8P)*8._R8P*real(self%adam%grid%block_weight, R8P)/1e9_R8P
      call mpih%print_message('device memory after initialization: '//trim(str(used, .true.))//' GB used of '// &
                                  trim(str(real(mem_total, R8P)/1e9_R8P, .true.))//' GB; block slots '//          &
                                  trim(str(self%nb, .true.))//' x '//trim(str(self%blocks_fields_number, .true.))// &
                                  ' fields = '//trim(str(slots, .true.))//' GB, reserve estimate '//              &
                                  trim(str(self%reserved_memory, .true.))//' GB, rest '//                         &
                                  trim(str(used - slots - self%reserved_memory, .true.))//' GB')
      call report_rest
      endsubroutine report_device_memory

      subroutine report_rest
      !< The part of the rest held by the device copies of the library maps and block geometry (`field_fnl`, issue #112
      !< M6), array by array from their allocated sizes, and what remains after them (runtime context, FFT plans, others).
      !< The ghost maps towards other ranks have one row per cell and variable (`comm_map_*_ghost_cell(c*nv, :)`, I8P)
      !< and the buffers one value per cell and variable: the remote ghost cells are reported with their bytes per cell.
      integer(I8P) :: mem_free, mem_total !< Device memory, bytes.
      integer(I8P) :: local, recv, send   !< Ghost maps: local, receive, send (bytes).
      integer(I8P) :: buffers             !< Ghost send and receive buffers (bytes).
      integer(I8P) :: crown, seam         !< BC crown map, inter-realm seam maps and buffers (bytes).
      integer(I8P) :: geometry            !< Block cell coordinates and spacings (bytes).
      integer(I8P) :: total               !< All of the above (bytes).
      integer(I8P) :: remote              !< Remote ghost cells received (rows of the receive map / nv).
      real(R8P)    :: used                !< Device memory in use, GB.
      real(R8P)    :: slots               !< Block slots, GB.

      associate(m => self%field_fnl%maps, f => self%field_fnl)
      local = 0_I8P ; recv = 0_I8P ; send = 0_I8P ; buffers = 0_I8P ; crown = 0_I8P ; seam = 0_I8P ; geometry = 0_I8P
      if (associated(m%local_map_ghost_cell_gpu)) local = bytes_i8(size(m%local_map_ghost_cell_gpu, kind=I8P))
      ! the local fill's two device copies of those rows (#157 C4): the heavy rows (I8P) and the packed copy rows (I4P)
      if (associated(m%local_map_ghost_heavy_gpu)) local = local + bytes_i8(size(m%local_map_ghost_heavy_gpu, kind=I8P))
      if (associated(m%local_map_ghost_copy_gpu)) local = local + 4_I8P*size(m%local_map_ghost_copy_gpu, kind=I8P)
      if (associated(m%comm_map_recv_ghost_cell_gpu)) recv = bytes_i8(size(m%comm_map_recv_ghost_cell_gpu, kind=I8P))
      if (associated(m%comm_map_send_ghost_cell_gpu)) send = bytes_i8(size(m%comm_map_send_ghost_cell_gpu, kind=I8P))
      if (associated(m%send_buffer_ghost_gpu)) buffers = buffers + bytes_i8(size(m%send_buffer_ghost_gpu, kind=I8P))
      if (associated(m%recv_buffer_ghost_gpu)) buffers = buffers + bytes_i8(size(m%recv_buffer_ghost_gpu, kind=I8P))
      if (associated(m%local_map_bc_crown_gpu)) crown = bytes_i8(size(m%local_map_bc_crown_gpu, kind=I8P))
      if (associated(m%seam_local_map_ghost_cell_gpu)) seam = seam + 4_I8P*size(m%seam_local_map_ghost_cell_gpu, kind=I8P)
      if (associated(m%seam_local_send_buf_gpu)) seam = seam + bytes_i8(size(m%seam_local_send_buf_gpu, kind=I8P))
      if (associated(m%seam_local_recv_buf_gpu)) seam = seam + bytes_i8(size(m%seam_local_recv_buf_gpu, kind=I8P))
      if (associated(m%seam_mpi_send_cell_gpu)) seam = seam + 4_I8P*size(m%seam_mpi_send_cell_gpu, kind=I8P)
      if (associated(m%seam_mpi_recv_cell_gpu)) seam = seam + 4_I8P*size(m%seam_mpi_recv_cell_gpu, kind=I8P)
      if (associated(f%x_cell_gpu)) geometry = geometry + bytes_i8(size(f%x_cell_gpu, kind=I8P))
      if (associated(f%y_cell_gpu)) geometry = geometry + bytes_i8(size(f%y_cell_gpu, kind=I8P))
      if (associated(f%z_cell_gpu)) geometry = geometry + bytes_i8(size(f%z_cell_gpu, kind=I8P))
      if (associated(f%dxyz_gpu)) geometry = geometry + bytes_i8(size(f%dxyz_gpu, kind=I8P))
      remote = 0_I8P
      if (associated(m%comm_map_recv_ghost_cell_gpu)) remote = size(m%comm_map_recv_ghost_cell_gpu, dim=1, kind=I8P)/ &
                                                                max(1_I8P, int(self%nv, I8P))
      endassociate
      total = local + recv + send + buffers + crown + seam + geometry
      call dev_get_device_memory_info(mem_free=mem_free, mem_total=mem_total)
      used = real(mem_total - mem_free, R8P)/1e9_R8P
      slots = real(self%nb, R8P)*real(self%blocks_fields_number, R8P)*8._R8P*real(self%adam%grid%block_weight, R8P)/1e9_R8P
      call mpih%print_message('device memory, rest: ghost maps local '//gb(local)//', receive '//gb(recv)//         &
                                  ', send '//gb(send)//', buffers '//gb(buffers)//' ('//trim(str(remote, .true.))//      &
                                  ' remote ghost cells, '//trim(str((recv + send + buffers)/max(1_I8P, remote), .true.))// &
                                  ' B each), BC crown '//gb(crown)//', seam '//gb(seam)//', block geometry '//            &
                                  gb(geometry)//'; total '//gb(total)//' GB, rest after them '//                          &
                                  trim(str(used - slots - self%reserved_memory - real(total, R8P)/1e9_R8P, .true.))//' GB')
      endsubroutine report_rest

      pure function bytes_i8(n) result(b)
      !< Bytes of n 8-byte elements (I8P maps, R8P buffers).
      integer(I8P), intent(in) :: n !< Elements.
      integer(I8P)             :: b !< Bytes.

      b = 8_I8P*n
      endfunction bytes_i8

      function gb(b) result(s)
      !< Bytes as GB, for the report.
      integer(I8P), intent(in)  :: b !< Bytes.
      character(:), allocatable :: s !< GB.

      s = trim(str(real(b, R8P)/1e9_R8P, .true.))
      endfunction gb

      subroutine check_pic_reserve
      !< The PIC device arrays allocated outside the block slots, counted array by array, against the reserve the blocks
      !< budget took for them from the input (issue #130). Both come from the same functions, so they agree to the byte:
      !< a difference means an allocation outside conserving_layout / pic_fnl_device_bytes (or an input read differently
      !< by the budget), whose memory the budget did not leave free. Stops the run. The londrillo line matrices built at
      !< the first prepare count as pending until then.
      integer(I8P) :: reserve   !< Reserve of the budget, bytes.
      integer(I8P) :: particles !< pic_fnl, bytes.
      integer(I8P) :: companion !< SELAH registers of the particles' companion, bytes.
      integer(I8P) :: current   !< Conserving current, bytes.
      integer(I8P) :: pending   !< Conserving current, layout bytes not allocated yet.
      integer(I8P) :: total     !< Allocated and pending, bytes.
      integer(I8P) :: field         !< One block field on every slot, bytes.
      integer(I8P) :: gather        !< gq_gpu and gather_gpu, bytes.
      integer(I8P) :: gather_fields !< Their block fields in the budget.
      integer(I8P) :: wp2           !< wp2_gpu, bytes.
      integer(I8P) :: wp2_fields    !< Its block fields in the budget.

      if (.not.is_pic_model(self%physics%physical_model)) return
      reserve = nint(self%reserved_memory*1e9_R8P, I8P)
      particles = self%pic_fnl%allocated_bytes()
      companion = 0_I8P
      if (associated(self%pic_st%regs)) companion = size(self%pic_st%regs, kind=I8P)*storage_size(1._R8P, kind=I8P)/8_I8P
      current = self%conserving_fnl%allocated_bytes(pending=pending)
      total = particles + companion + current + pending
      call mpih%print_message('PIC device memory outside the block slots: '//trim(str(total, .true.))//' B (particles '// &
                                  trim(str(particles, .true.))//', companion '//trim(str(companion, .true.))//            &
                                  ', conserving '//trim(str(current, .true.))//' + '//trim(str(pending, .true.))//        &
                                  ' pending), reserve '//trim(str(reserve, .true.))//' B')
      if (total /= reserve) &
         call mpih%error_stop(msg=': the PIC device arrays ('//trim(str(total, .true.))//' B) differ from the '// &
                                      'reserve of the blocks budget ('//trim(str(reserve, .true.))//' B): an allocation '// &
                                      'outside conserving_layout / pic_fnl_device_bytes (issue #130)')
      ! the PIC arrays on the block slots against the block fields the budget counted for them (8-bis): gq_gpu and
      ! gather_gpu exactly, wp2_gpu (two interior fields) within its fields rounded up
      field = int(self%nb, I8P)*int(self%adam%grid%block_weight, I8P)*storage_size(1._R8P, kind=I8P)/8_I8P
      gather = self%conserving_fnl%allocated_slot_bytes()
      gather_fields = int(self%conserving_fnl%layout%slot_fields(), I8P)
      wp2 = self%plasma_freq_fnl%allocated_bytes()
      wp2_fields = 0_I8P
      if (self%plasma_freq%active) wp2_fields = int(plasma_frequencies_block_fields(ni=self%adam%grid%ni, &
                                                                                    nj=self%adam%grid%nj, &
                                                                                    nk=self%adam%grid%nk, &
                                                                                    ngc=self%adam%grid%ngc), I8P)
      call mpih%print_message('PIC device memory on the block slots: gather '//trim(str(gather, .true.))//' B of '// &
                                  trim(str(gather_fields, .true.))//' fields ('//trim(str(gather_fields*field, .true.))// &
                                  ' B), wp2 '//trim(str(wp2, .true.))//' B within '//trim(str(wp2_fields, .true.))//   &
                                  ' fields ('//trim(str(wp2_fields*field, .true.))//' B)')
      if (self%conserving_fnl%allocated_block_current_bytes() > &
          int(self%conserving_fnl%layout%block_current_fields(), I8P)*field) &
         call mpih%error_stop(msg=': the per-block stage currents exceed their block fields in the budget (#112 M3 F3)')
      if (gather /= gather_fields*field .or. wp2 > wp2_fields*field) &
         call mpih%error_stop(msg=': the PIC arrays on the block slots differ from the block fields of the budget: '// &
                                      'an allocation outside conserving_layout%slot_fields / '// &
                                      'plasma_frequencies_block_fields (issue #130)')
      endsubroutine check_pic_reserve
   endsubroutine post_initial_state_forest

   subroutine compute_local_dt_forest(self, dt_local)
   !< Compute this realm's local stability-limited dt (no MPI reduction).
   !<
   !< Invoked by forest%compute_global_dt during the min reduction across all realms in the forest. The reduction
   !< itself is the orchestrator's job; this method computes only the value local to `self`.
   !< Compute this realm's local stability-limited dt (no MPI reduction).
   class(prism_fnl_object), intent(in)  :: self     !< The realm.
   real(R8P),               intent(out) :: dt_local !< Local stability-limited dt.
   real(R8P)                            :: dxyz_min !< Minimum space step.

   call compute_dxyz_min_kernel(blocks_number=self%blocks_number, dxyz_gpu=self%field_fnl%dxyz_gpu, dxyz_min=dxyz_min)
   dxyz_min = dxyz_min * 0.5_R8P
   dt_local = self%time%CFL*dxyz_min / self%physics%evmax
   if (self%physics%alpha > 0._R8P) dt_local = min(dt_local, 1._R8P / self%physics%alpha)
   if (self%pml%enabled .and. self%pml%gamma_eff_max > 0._R8P) &
      dt_local = min(dt_local, self%pml%C_gamma / self%pml%gamma_eff_max)
   ! PIC: the plasma frequencies of the previous step (or t0) may lower the step (adam_prism_plasma_frequencies_object)
   dt_local = self%plasma_freq%dt_limit(dt_cfl=dt_local)
   contains
      subroutine compute_dxyz_min_kernel(blocks_number, dxyz_gpu, dxyz_min)
      !< Compute minimum space step accordingly, kernel device.
      integer(I4P), intent(in)  :: blocks_number   !< Blocks number.
      real(R8P),    intent(in)  :: dxyz_gpu(1:,1:) !< Delta cells GPU [nb,3].
      real(R8P),    intent(out) :: dxyz_min        !< Minimum space step.
      integer(I4P)              :: b               !< Counter.

      dxyz_min = huge(0._R8P)
      !$acc parallel loop independent gang vector DEVICEVAR(dxyz_gpu) firstprivate (blocks_number) reduction(min: dxyz_min)
      !$omp OMPLOOP DEVICEPTR(dxyz_gpu) firstprivate(blocks_number) reduction(min: dxyz_min)
      do b=1, blocks_number
         dxyz_min = min(dxyz_min, dxyz_gpu(b,1), dxyz_gpu(b,2), dxyz_gpu(b,3))
      enddo
      endsubroutine compute_dxyz_min_kernel
   endsubroutine compute_local_dt_forest

   subroutine advance_one_step_forest(self, dt)
   !< Advance this realm by one full timestep of size `dt`.
   !<
   !< Invoked by forest%evolve_one_step once per realm per timestep. Owns the integration itself, i.e. everything that turns
   !< `q` at time `t` into `q` at time `t + dt`.
   class(prism_fnl_object), intent(inout) :: self    !< The realm.
   real(R8P),               intent(in)    :: dt      !< Timestep size from the forest's global reduction.
   real(R8P)                              :: dt_step !< Local copy, possibly capped for time_max.

   self%time%it = self%time%it + 1
   dt_step = dt
   self%time%dt_source = self%plasma_freq%dt_source(dt=dt)
   self%time%omega_dt = self%plasma_freq%wmax*dt
   call self%plasma_freq%check_step(dt=dt)
   if ((self%time%it_max <= 0).and.(self%time%time+dt_step > self%time%time_max)) dt_step = self%time%time_max - self%time%time
   self%time%dt = dt_step
   call self%integrate_dev
   self%time%time = self%time%time + dt_step
   call self%time%print_progress(nodes_number=self%adam%tree%nodes_number)
   endsubroutine advance_one_step_forest

   function stages_per_step_forest(self) result(K)
   !< Number of integrator stages this realm exposes per step (FNL).
   !<
   !< SSP-only contract, twin of `prism_cpu_object%stages_per_step_forest`
   !< (issue #25): the staged protocol reads `gamm(k)` per stage and
   !< `beta_gpu` in `close_step_forest` — for low-storage schemes those are
   !< never allocated (the FNL symptom was CUDA_ERROR_ILLEGAL_ADDRESS in
   !< `rk_update_q_dev` through a bogus `beta_gpu`). Refusing here leaves
   !< the fused fast path — where LS schemes legitimately run — untouched.
   class(prism_fnl_object), intent(in) :: self !< The realm.
   integer(I4P)                        :: K    !< Number of integrator stages per step.

   K = 0
   if (self%ts%is_butcher()) then
      K = self%ts%stages()
   else
      call mpih%error_stop(msg=': RK scheme "'//trim(adjustl(self%ts%scheme))//'" is not stage-splittable: '  // &
                               'the staged forest path (multi-realm, or intra-realm AMR seam faces) requires '// &
                               'an SSP scheme (runge-kutta-ssp-*); low-storage schemes run only on the fused '// &
                               'single-realm/no-seam fast path')
   endif
   endfunction stages_per_step_forest

   subroutine open_step_forest(self, dt)
   !< Per-step prologue on the multi-realm path: set dt, init RK stages.
   !<
   !< Mirrors the head of `integrate_rk_ssp`: external-field prelude (if active), `rk%initialize_stages(q=self%q)`, and
   !< the per-step time bookkeeping `advance_one_step_forest` does inline (it increment, dt cap for time_max, self%time%dt update).
   !< Time advance and progress print run in `close_step_forest`, mirroring the legacy ordering.
   class(prism_fnl_object), intent(inout) :: self    !< The realm.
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
   call pml_begin_step(self)
   endsubroutine open_step_forest

   subroutine begin_stage_forest(self, k, K_total, dt, realm)
   !< Begin integrator stage `k` on the multi-realm path (FNL).
   !<
   !< Mirrors the FIRST line of `integrate_rk_ssp`'s substage body:
   !< `ts_begin_stage(self, s=k)`: SELAH builds the device stage state of k
   !< from the previous stages and `self%q_gpu`, and this publishes the stage buffer to
   !< peers by setting `self%stage_active = k`. No ghost reads, no
   !< peer-realm access — peer realms may not yet have opened their
   !< stage-`k` buffer when this fires.
   class(prism_fnl_object), intent(inout)                   :: self     !< The realm.
   integer(I4P),            intent(in)                      :: k        !< Stage index (1..K_total).
   integer(I4P),            intent(in)                      :: K_total  !< Forest-wide stage count for this step.
   real(R8P),               intent(in)                      :: dt       !< Timestep size from the forest.
   type(realm_pointer),     intent(inout), optional, target :: realm(:) !< Sibling realms (contract parity).
   real(R8P), pointer                                       :: u(:,:,:,:,:) !< Stage state (device).

   self%stage_active = k
   call ts_begin_stage(self, s=k)
   ! the end_of_step seams (#132 rule 1, closes #116): SELAH never writes a ghost cell, so the stage state, when it is
   ! not q_gpu itself, takes the seam ghosts of q_gpu, which hold the peer state of the step's alpha fill (#113)
   if (.not.self%ts%state_is_q(k)) call self%seam_ghosts_to_state_fnl
   call pml_begin_stage(self, k=k)
   u => self%ts%stage_state()
   call self%compute_coils_current(q_gpu=u, gamm=self%ts%stage_time(k))
   endsubroutine begin_stage_forest

   subroutine seam_ghosts_to_state_fnl(self)
   !< Copy the ghosts of `q_gpu` of the end_of_step seams into the stepper's stage state (#132 rule 1, #116): the stage
   !< reads the peer state of the last exchange (the device twin of `adam_seam_exchange%seam_ghosts_to_state`).
   !<
   !< Named `_fnl` because the library's public `seam_ghosts_to_state` arrives here through `use :: adam_common_library`:
   !< a module procedure of the same name conflicts with it (F2023 14.2.2), which flang and gfortran refuse and only
   !< nvfortran accepts (#162).
   class(prism_fnl_object), intent(inout) :: self         !< The realm.
   real(R8P), pointer                     :: u(:,:,:,:,:) !< Stage state (device).
   integer(I4P)                           :: p            !< Peer slot.

   u => self%ts%stage_state()
   associate(maps=>self%adam%maps, maps_fnl=>self%field_fnl%maps)
   if (.not.allocated(maps%seam_local_cadence)) return
   do p=1_I4P, int(size(maps%seam_local_cadence), I4P)
      if (maps%seam_local_cadence(p) /= CADENCE_END_OF_STEP) cycle
      if (maps%seam_local_peer_row_count(p) > 0_I4P)                                                                  &
         call seam_ghosts_to_state_dev(row_start=maps%seam_local_peer_row_start(p),                                  &
                                       row_count=maps%seam_local_peer_row_count(p), nv=self%nv, ngc=self%ngc,        &
                                       cols=[3_I4P, 7_I4P, 8_I4P, 9_I4P],                                            &
                                       rows_gpu=maps_fnl%seam_local_map_ghost_cell_gpu, q_gpu=self%q_gpu, u_gpu=u)
      if (maps%seam_mpi_recv_row_count(p) > 0_I4P)                                                                    &
         call seam_ghosts_to_state_dev(row_start=maps%seam_mpi_recv_row_start(p),                                    &
                                       row_count=maps%seam_mpi_recv_row_count(p), nv=self%nv, ngc=self%ngc,          &
                                       cols=[2_I4P, 3_I4P, 4_I4P, 5_I4P],                                            &
                                       rows_gpu=maps_fnl%seam_mpi_recv_cell_gpu, q_gpu=self%q_gpu, u_gpu=u)
   enddo
   endassociate
   endsubroutine seam_ghosts_to_state_fnl

   subroutine end_stage_forest(self, k, K_total, dt, realm, flux_register)
   !< Close integrator stage `k`: residuals + stage assignment in one sweep (FNL).
   !<
   !< This is the FNL forest's Phase 3 TBP. Inter-realm seam ghost cells
   !< on the stage state of k are already filled by Phase 2 (which
   !< called `fill_seam_from_peer_forest` on this realm and its
   !< peers), so `compute_residuals_dev` reads valid halo data and
   !< the stage's residual write
   !< no longer races with peer reads.
   !<
   !< `realm` accepted on contract for parity but unused: the seam has
   !< already been refreshed by the forest. FV seam-flux ACCUMULATION is
   !< threaded through `flux_register` (issue #23 R3, CPU parity); the
   !< reflux APPLICATION (`apply_reflux_to_stage_forest`) remains a no-op
   !< until #23 R4.
   class(prism_fnl_object),     intent(inout)                   :: self          !< The realm.
   integer(I4P),                intent(in)                      :: k             !< Stage index (1..K_total).
   integer(I4P),                intent(in)                      :: K_total       !< Forest-wide stage count for this step.
   real(R8P),                   intent(in)                      :: dt            !< Timestep size from the forest.
   type(realm_pointer),         intent(inout), optional, target :: realm(:)      !< Sibling realms (FNL parity only; unused).
   class(flux_register_object), intent(inout), optional         :: flux_register !< Forest's flux register for FV reflux.

   real(R8P), pointer                                           :: u(:,:,:,:,:)  !< Stage state (device).

   if (present(realm)) continue
   u => self%ts%stage_state()
   if (present(flux_register)) then
      call self%compute_residuals_dev(q_gpu=u, dq_gpu=self%dq_gpu, s=k, flux_register=flux_register)
   else
      call self%compute_residuals_dev(q_gpu=u, dq_gpu=self%dq_gpu, s=k)
   endif
   call self%ts%set_rhs(field=self%adam%field, dq=self%dq_gpu)
   call ts_end_stage(self, s=k)
   call pml_end_stage(self, k=k)
   endsubroutine end_stage_forest

   subroutine close_step_forest(self, dt)
   !< Per-step epilogue on the multi-realm path: q assembly, BC, div-clean,
   !< residual save, coil source refresh, time advance, progress print (FNL).
   class(prism_fnl_object), intent(inout) :: self !< The realm.
   real(R8P),               intent(in)    :: dt   !< Timestep size from the forest.

   call ts_finish_step(self)
   if (self%ib%solids_number<=0) call self%save_residuals
   call pml_finish_step(self)
   call self%apply_fwl_flows
   call self%compute_coils_current(q_gpu=self%q_gpu)

   self%time%time = self%time%time + self%time%dt
   call self%time%print_progress(nodes_number=self%adam%tree%nodes_number)
   ! Clear active-stage marker (mirror of CPU). Inter-step get_cell /
   ! `fill_seam_from_peer_forest` queries read self%q_gpu (committed) instead of
   ! a stale stage state of the previous step.
   self%stage_active = 0_I4P
   endsubroutine close_step_forest

   ! Inter-realm seam ghost-fill contract — PRISM FNL override.
   !
   ! Same signature as CPU (`fill_seam_from_peer_forest(self, peer, p_idx)`);
   ! only the body differs. Walks the DEVICE-resident seam map
   ! (`maps_fnl%seam_local_map_ghost_cell_gpu`) under an OpenACC
   ! `parallel loop` and copies peer's active GPU buffer cells into self's
   ! GPU ghost cells. No host staging; same-rank peers share device
   ! memory so the cross-realm read is a device-to-device copy on the
   ! same GPU. Cross-rank peers (not yet implemented) will instead route
   ! the same row range through the `seam_comm_map_*` MPI path
   ! (GPU-direct MPI_Isend/MPI_Irecv on the device-resident
   ! `seam_mpi_send/recv_buf_gpu`).

   subroutine fill_seam_from_peer_forest(self, peer, p_idx)
   !< FNL twin of `prism_cpu_object%fill_seam_from_peer_forest`. Walks the
   !< host-side row-range bookkeeping (`seam_local_peer_row_start/count`,
   !< populated by `build_seam_local_map` on the host), then dispatches
   !< an OpenACC kernel that reads peer's GPU buffer at peer-INTERIOR
   !< coords (FNL layout `(b,i,j,k,v)`) and writes self's GPU buffer at
   !< recv-side coords.
   class(prism_fnl_object), intent(inout)         :: self
   class(realm_object),     intent(in),    target :: peer
   integer(I4P),            intent(in)            :: p_idx
   integer(I4P)                                   :: c, v, row
   integer(I4P)                                   :: b_send, i_send, j_send, k_send
   integer(I4P)                                   :: b_recv, i_recv, j_recv, k_recv
   integer(I4P)                                   :: row_start, row_count
   integer(I4P)                                   :: nv_loc, ngc_loc
   integer(I4P)                                   :: self_s, peer_s
   integer(I4P), pointer                          :: rows_gpu(:,:)
   real(R8P),    pointer                          :: dst_gpu(:,:,:,:,:) !< Own active buffer.
   real(R8P),    pointer                          :: src_gpu(:,:,:,:,:) !< Peer active buffer.

   row_start = self%adam%maps%seam_local_peer_row_start(p_idx)
   row_count = self%adam%maps%seam_local_peer_row_count(p_idx)
   rows_gpu => self%field_fnl%maps%seam_local_map_ghost_cell_gpu
   nv_loc   = self%nv
   ngc_loc  = self%ngc
   self_s   = self%stage_active
   select type (peer)
   class is (prism_fnl_object)
      peer_s = peer%stage_active
      ! the active device buffers (#132 rule 2): the stepper's stage state while a stage is open and its state is not
      ! q_gpu, else q_gpu
      dst_gpu => self%q_gpu
      if (self_s > 0_I4P) then
         if (.not.self%ts%state_is_q(self_s)) dst_gpu => self%ts%stage_state()
      endif
      src_gpu => peer%q_gpu
      if (peer_s > 0_I4P) then
         if (.not.peer%ts%state_is_q(peer_s)) src_gpu => peer%ts%stage_state()
      endif
      !$acc parallel loop collapse(2) independent DEVICEVAR(rows_gpu, dst_gpu, src_gpu) &
      !$acc&                                     firstprivate(ngc_loc, nv_loc, row_start, row_count)
      !$omp OMPLOOP collapse(2) DEVICEPTR(rows_gpu, dst_gpu, src_gpu) &
      !$omp& firstprivate(ngc_loc, nv_loc, row_start, row_count)
      do c = 1, row_count
         do v = 1, nv_loc
            row    = row_start + c - 1
            b_send = rows_gpu(row, 2) ; i_send = rows_gpu(row, 4)
            j_send = rows_gpu(row, 5) ; k_send = rows_gpu(row, 6)
            b_recv = rows_gpu(row, 3) ; i_recv = rows_gpu(row, 7)
            j_recv = rows_gpu(row, 8) ; k_recv = rows_gpu(row, 9)
            dst_gpu(b_recv, i_recv, j_recv, k_recv, v) = src_gpu(b_send, i_send, j_send, k_send, v)
         enddo
      enddo
   class default
      call mpih%error_stop(msg='prism_fnl_object%fill_seam_from_peer_forest: peer realm is not prism_fnl_object')
   end select
   endsubroutine fill_seam_from_peer_forest

   subroutine pack_seam_cells_forest(self, p_idx, buf)
   !< Pack the ghost values of the seam send rows of peer slot `p_idx` from the active device buffer (`q_gpu` when
   !< `stage_active == 0`, else the active stage state) into the host `buf`, `nv` values per row: cell copies, or
   !< the 2:1 interpolations and restrictions of a refined seam (issues #40, #52).
   class(prism_fnl_object), intent(in)  :: self       !< The realm.
   integer(I4P),            intent(in)  :: p_idx      !< Peer slot (the realm owning the ghosts).
   real(R8P),               intent(out) :: buf(:)     !< Packed values.
   real(R8P), pointer                   :: buf_gpu(:) !< Device packed values.
   real(R8P), pointer                   :: a(:,:,:,:,:) !< Active buffer.
   integer(I4P)                         :: row_start  !< First send row.
   integer(I4P)                         :: row_count  !< Send rows.
   integer(I4P)                         :: ierr       !< Error status.

   row_start = self%adam%maps%seam_mpi_send_row_start(p_idx)
   row_count = self%adam%maps%seam_mpi_send_row_count(p_idx)
   if (row_count == 0_I4P) return
   call dev_alloc(fptr_dev=buf_gpu, lbounds=[1], ubounds=[self%nv*row_count], ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate buf_gpu in pack_seam_cells_forest')
   a => self%q_gpu ! the active buffer (#132 rule 2)
   if (self%stage_active > 0_I4P) then
      if (.not.self%ts%state_is_q(self%stage_active)) a => self%ts%stage_state()
   endif
   call pack_seam_rows_dev(row_start=row_start, row_count=row_count, nv=self%nv, ngc=self%ngc,              &
                           regime=self%adam%maps%seam_ghost_fill,                                          &
                           rows_gpu=self%field_fnl%maps%seam_mpi_send_cell_gpu, q_gpu=a, buf_gpu=buf_gpu,  &
                           density_var=self%adam%maps%seam_density_var, ratio=self%adam%maps%refine_ratio, &
                           rho_gpu=self%field_fnl%maps%seam_mpi_send_rho_gpu)
   call dev_memcpy_from_device(dst=buf, src=buf_gpu)
   call dev_free(buf_gpu, mydev)
   endsubroutine pack_seam_cells_forest

   subroutine unpack_seam_cells_forest(self, p_idx, buf)
   !< Unpack the host `buf` into this realm's seam ghosts of the cross-rank receive rows of peer slot `p_idx`, on the
   !< active device buffer, `nv` values per row (issue #40).
   class(prism_fnl_object), intent(inout) :: self       !< The realm.
   integer(I4P),            intent(in)    :: p_idx      !< Peer slot (the realm owning the cells).
   real(R8P),               intent(in)    :: buf(:)     !< Packed values.
   real(R8P), pointer                     :: buf_gpu(:) !< Device packed values.
   real(R8P), pointer                     :: a(:,:,:,:,:) !< Active buffer.
   integer(I4P)                           :: row_start  !< First receive row.
   integer(I4P)                           :: row_count  !< Receive rows.
   integer(I4P)                           :: ierr       !< Error status.

   row_start = self%adam%maps%seam_mpi_recv_row_start(p_idx)
   row_count = self%adam%maps%seam_mpi_recv_row_count(p_idx)
   if (row_count == 0_I4P) return
   call dev_alloc(fptr_dev=buf_gpu, lbounds=[1], ubounds=[self%nv*row_count], ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate buf_gpu in unpack_seam_cells_forest')
   call dev_memcpy_to_device(dst=buf_gpu, src=buf)
   a => self%q_gpu ! the active buffer (#132 rule 2)
   if (self%stage_active > 0_I4P) then
      if (.not.self%ts%state_is_q(self%stage_active)) a => self%ts%stage_state()
   endif
   call unpack_seam_rows_dev(row_start=row_start, row_count=row_count, nv=self%nv, ngc=self%ngc,            &
                             rows_gpu=self%field_fnl%maps%seam_mpi_recv_cell_gpu, buf_gpu=buf_gpu, q_gpu=a)
   call dev_free(buf_gpu, mydev)
   endsubroutine unpack_seam_cells_forest

   subroutine after_topology_build_forest(self)
   !< Propagate the freshly-built host seam maps and per-peer buffers to
   !< device-resident counterparts on `field_fnl%maps`. Invoked by the
   !< forest at the end of `populate_inter_realm_topology` AFTER
   !< `build_seam_local_map` has populated `self%adam%maps%seam_local_*`.
   class(prism_fnl_object), intent(inout) :: self

   call self%field_fnl%maps%copy_cpu_gpu(maps=self%adam%maps, nijk=[self%adam%grid%ni, self%adam%grid%nj, self%adam%grid%nk], &
                                         ngc=self%adam%grid%ngc)
   endsubroutine after_topology_build_forest

   subroutine apply_reflux_to_stage_forest(self, stage, dt, flux_register)
   !< PRISM-FNL override of the Berger-Colella reflux correction TBP —
   !< the apply twin of `prism_cpu_object%apply_reflux_to_stage_forest`
   !< (issue #23 R4, M4 semantics).
   !<
   !< **α.r1 cadence: end-of-step barrier.** Fires exactly once per realm
   !< per step at `stage == self%ts%stages()`; earlier substages return
   !< immediately. For each register face whose coarse side this realm —
   !< and this RANK (#28 D4) — owns, the correction
   !< `sign*(dt/dx_coarse)*(F_coarse − F_fine_sum)(:,:,1)` is applied to
   !< the COMMITTED `q_gpu` on the one-cell-thick coarse seam skin (this
   !< TBP runs AFTER `close_step_forest`'s `update_q`). Full step weight
   !< `dt/dx` — NOT a stage RK coefficient, and NOT a `q_rk_gpu(...,stage)`
   !< write (both were the pre-M4 sketch's errors: `ark` is never
   !< allocated for the SSP family, and a stage-buffer write would
   !< entangle the stage beta weight — see the CPU apply's M4 note).
   !< The tiny host mismatch slab is H2D-copied per face and
   !< `fv_apply_reflux_face_dev_kernel` adds it to `q_gpu` (scalar ops
   !< only, disjoint cells).
   class(prism_fnl_object),     intent(inout) :: self          !< The realm.
   integer(I4P),                intent(in)    :: stage         !< Integrator stage 1..K_total.
   real(R8P),                   intent(in)    :: dt            !< Time step.
   class(flux_register_object), intent(in)    :: flux_register !< Forest's flux register.
   integer(I4P)                               :: f             !< Register face counter.
   integer(I4P)                               :: axis, sgn     !< Face normal axis and sign.
   integer(I4P)                               :: nv_reg        !< Register state-vector width.
   integer(I4P)                               :: nface_cells   !< Coarse-face skin cell count.
   integer(I4P)                               :: ierr          !< Device allocation error flag.
   real(R8P)                                  :: dx_coarse     !< Coarse spacing along the face normal.
   real(R8P)                                  :: scale_        !< Correction scale: sign * dt / dx_coarse.
   real(R8P), allocatable                     :: delta(:,:)    !< Host flux mismatch F_coarse - F_fine_sum (:,:,1).
   real(R8P), pointer                         :: delta_gpu(:,:)!< Device copy of the mismatch slab.

   ! α.r1 end-of-step gate: parity with PRISM-CPU M3. Returns immediately
   ! for any non-final substage.
   if (stage /= self%ts%stages()) return
   if (.not. flux_register%is_initialized_) return
   if (flux_register%nfaces == 0_I4P)       return
   if (.not. allocated(flux_register%face)) return

   ! Issue #23 R4 — the correction application, M4 semantics (CPU parity): for each
   ! face this realm owns the coarse side of, apply sign*(dt/dx_coarse)*(F_coarse -
   ! F_fine_sum)(:,:,1) to the COMMITTED q_gpu on the one-cell-thick coarse seam
   ! skin, once per realm per step (this TBP runs AFTER close_step_forest's
   ! update_q). Full step weight dt/dx — NOT a stage RK coefficient (see the CPU
   ! apply's M4 note). The tiny host mismatch slab is H2D-copied and a per-face
   ! device kernel adds it to q_gpu (scalar ops only, disjoint cells).
   do f=1_I4P, flux_register%nfaces
      associate(face_f => flux_register%face(f))
      if (face_f%coarse_realm == self%realm_index) then
      ! Issue #28 D4 (CPU parity): only the coarse block's OWNER rank applies
      ! (and prints) this face — `coarse_block` is an owner-rank-LOCAL field
      ! slot, an aliased unrelated block on any other rank. Accumulators are
      ! complete on every rank after reduce_fine_sums (#28 D3).
      if (face_f%coarse_rank == mpih%myrank) then
      if (allocated(face_f%F_coarse) .and. allocated(face_f%F_fine_sum)) then
         call face_axis_sign(face_f%coarse_face, axis, sgn)
         if (axis /= 0_I4P) then
            dx_coarse = self%adam%field%dxyz(axis, face_f%coarse_block)
            if (dx_coarse > 0._R8P) then
               ! Register-level diagnostic (issue #23 R3): format matched with the CPU
               ! apply — the two backends' register contents stay log-comparable.
               call mpih%print_message('reflux face '//trim(str(f, .true.))//' coarse_block '//                 &
                                           trim(str(face_f%coarse_block, .true.))//' max|F_coarse-F_fine_sum| = '// &
                                           trim(str(maxval(abs(face_f%F_coarse(:,:,1) - face_f%F_fine_sum(:,:,1))))))
               ! Scale by the step the update used, self%time%dt: on the last step of a time-driven
               ! run open_step_forest caps it to land on time_max, while the forest's `dt` argument
               ! is the uncapped value (issue #38; measured on FLUME: 1.3e-9 of the mass lost).
               scale_      = real(sgn, R8P) * self%time%dt / dx_coarse
               nv_reg      = int(size(face_f%F_coarse, dim=1), I4P)
               nface_cells = face_f%nface_cells
               allocate(delta(1:nv_reg, 1:nface_cells))
               delta = face_f%F_coarse(:,:,1) - face_f%F_fine_sum(:,:,1)
               call dev_alloc(fptr_dev=delta_gpu, lbounds=[1,1], ubounds=[nv_reg,nface_cells], ierr=ierr)
               if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate delta_gpu in apply_reflux_to_stage_forest')
               call dev_memcpy_to_device(dst=delta_gpu, src=delta)
               call fv_apply_reflux_face_dev_kernel(axis=axis, sgn=sgn, b=face_f%coarse_block,          &
                                                    ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,   &
                                                    nv_reg=nv_reg, nface_cells=nface_cells,             &
                                                    scale=scale_, delta_gpu=delta_gpu, q_gpu=self%q_gpu)
               call dev_free(delta_gpu, mydev)
               deallocate(delta)
            endif
         endif
      endif
      endif
      endif
      endassociate
   enddo
   endsubroutine apply_reflux_to_stage_forest

   subroutine post_step_forest(self, dt, t, it, do_save_state, do_save_residuals, do_save_restart, do_amr, realm)
   !< Run PRISM-FNL's per-timestep post-step work: state IO, energy
   !< diagnostics, max-divergence diagnostics.
   !<
   !< Invoked by forest%post_step. v1 implementation is the verbatim post-
   !< step block formerly inline in `simulate` — every action runs every
   !< step, since today's cadence is enforced inside the save_* routines
   !< themselves (e.g. save_simulation_data honours `io%it_save`). The
   !< `do_*` flags are signature-only for now: when the forest takes
   !< over cadence the flags will gate the individual calls. For now
   !< they are accepted but unused, preserving present-day behavior
   !< bit-for-bit.
   !<
   !< `dt`, `t`, `it` are not consumed by the current body; they are on
   !< the contract so the forest can supply them once it owns time-state
   !< (today they are still read from the `time` module singleton).
   !<
   !< Optional `realm(:)`: forwarded to save_simulation_data and
   !< update_ghost for the dummy-argument inter-realm halo refresh path.
   implicit none
   class(prism_fnl_object), intent(inout)                   :: self              !< The realm.
   real(R8P),               intent(in)                      :: dt                !< Timestep size just advanced.
   real(R8P),               intent(in)                      :: t                 !< Simulation time after the advance.
   integer(I4P),            intent(in)                      :: it                !< Iteration index after the advance.
   logical,                 intent(in),    optional         :: do_save_state     !< Save state output this step.
   logical,                 intent(in),    optional         :: do_save_residuals !< Save residuals output this step.
   logical,                 intent(in),    optional         :: do_save_restart   !< Save restart dump this step.
   logical,                 intent(in),    optional         :: do_amr            !< Run AMR update this step.
   type(realm_pointer),     intent(inout), optional, target :: realm(:)          !< Sibling realms for inter-realm halo refresh.
   real(R8P)                                                :: current_residual  !< Max conserving-current solver residual.

   if (self%io_prism%save_memory_status) then
      call save_memory_status_cpu(file_name='memory_cpu-'//mpih%myrankstr//'.dat', tag=str(self%time%it,.true.))
      call save_memory_status_gpu(file_name='memory_gpu-'//mpih%myrankstr//'.dat', tag=str(self%time%it,.true.))
   endif
   if (self%time%is_on_cadence(self%amr%frequency)) then
      call mpih%barrier(tictoc=.true.)
      !call self%amr_update
      call mpih%barrier(tictoc=.true.)
   endif
   call self%save_simulation_data
   call self%update_ghost(q_gpu=self%q_gpu) !Cazzo
   ! Issue #31 (CPU-parity): self%update_ghost fills the intra-realm ghosts + physical BCs
   ! but NOT the inter-realm seam (the forest owns that). The max-divergence diagnostic
   ! below reads an s1-deep stencil that, at seam-adjacent cells, needs the seam ghosts —
   ! which update_ghost leaves stale/BC-filled, producing a spurious div(B) at the seam skin
   ! (the evolved field is div-free). Re-establish the inter-realm seam from peers on the
   ! committed q_gpu (stage_active==0 → fill writes self%q_gpu) before the diagnostic.
   ! Mirrors the CPU fix in prism_cpu_object%post_step_forest.
   ! Local and cross-rank seam rows (issue #40); every rank calls it for every realm, in the same order.
   if (present(realm)) call seam_fill_all(self=self, realm=realm)
   call self%compute_energy
   if (self%grms%do_save_history) call self%compute_grms
   if (self%magnetic_field_at_center_domain%do_save_history) call self%compute_magnetic_field_at_center_domain
   !call self%save_energy_error !Cazzo
   call self%save_energy_history !Cazzo
   call self%save_coils_current_diagnostics
   call self%save_grms_history
   call self%save_magnetic_field_at_center_domain_history
   call self%save_probes_history
   call self%compute_max_divergence
   current_residual = 0._R8P
   if (self%conserving_fnl%enabled) then
      current_residual = self%conserving_fnl%residual_max
      call MPI_ALLREDUCE(MPI_IN_PLACE, current_residual, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)
   endif
   ! issue #22 F1: pass the maxima compute_max_divergence just stored — the former locals were never assigned
   call self%save_divergence_history(div_D=self%max_divergence_D, div_B=self%max_divergence_B, &
                                     div_J=self%max_divergence_J, current_solver_residual=current_residual)
   call self%save_charge_conservation_diagnostic
   ! plasma frequencies of the state just reached: they limit the next step (the particle terms were taken at the end of
   ! the step, before the wrap and the migration, issue #129 R7)
   if (self%plasma_freq%active) call self%compute_plasma_frequencies(particles=.false.)
   endsubroutine post_step_forest

   ! numerical methods
   subroutine compute_plasma_frequencies(self, particles, cells)
   !< Maxima of the plasma frequencies over the cells and the particles (collective): they limit the next PIC step.
   !< `particles` (Omega_c, transit: q_pic, pic_fields and the particle-cell map aligned, before the end-of-step wrap and
   !< migration) and `cells` (omega_p and the composite frequencies: the map of the final positions), both by default
   !< (issue #129, R7).
   class(prism_fnl_object), intent(inout)        :: self                         !< The equation.
   logical,                 intent(in), optional :: particles                    !< Particle terms (default true).
   logical,                 intent(in), optional :: cells                        !< Cell term (default true).
   real(R8P)                                     :: wpe2, wpi2, wce, wci, transit !< Local maxima.
   logical                                       :: do_p, do_c                   !< Terms.

   do_p = .true. ; if (present(particles)) do_p = particles
   do_c = .true. ; if (present(cells))     do_c = cells
   call self%plasma_freq_fnl%compute(pic_fnl=self%pic_fnl, field_fnl=self%field_fnl, grid=self%adam%grid, &
                                     inv_eps=self%plasma_freq%inv_eps, wpe2=wpe2, wpi2=wpi2, wce=wce, wci=wci, transit=transit, &
                                     particles=do_p, cells=do_c)
   if (do_p) call self%plasma_freq%set_particle_maxima(wce=wce, wci=wci, transit=transit)
   if (do_c) call self%plasma_freq%set_cell_maxima(wpe2=wpe2, wpi2=wpi2)
   endsubroutine compute_plasma_frequencies

   subroutine locate_particles_end_of_step(self)
   !< The particle-cell map of the final positions, after the end-of-step wrap and migration (issue #129, R7): the
   !< omega_p limit of the next step reads it, and the restart rebuilds the same. Only when they moved or reordered the
   !< particles: more than one rank or a periodic face.
   !< Every PIC_SORT_EVERY steps (of the run, so that a restart sorts at the same steps) the particles are ordered by block
   !< and cell first (issue #112 A2): the gather and the deposits of the next steps read and write neighbouring cells from
   !< neighbouring threads. With the conserving current only (its stage target is the scratch), never for a single-particle
   !< problem (its history follows the particle stored first).
   class(prism_fnl_object), intent(inout) :: self !< The equation.
   integer(I4P), parameter                :: PIC_SORT_EVERY = 20_I4P !< Steps between two orderings of the particles.

   if (self%conserving_fnl%enabled .and. trim(self%pic%problem_type) /= 'single_particle' .and. &
       mod(self%time%it, PIC_SORT_EVERY) == 0_I4P) then
      call self%pic_fnl%particle_cartesian_grid_index_dev(field_fnl=self%field_fnl, field=self%adam%field, &
                                                          grid=self%adam%grid, q_pic_gpu=self%pic_fnl%q_pic_gpu)
      call self%pic_fnl%sort_particles_dev(scratch=self%conserving_fnl%q_next_gpu, ni=self%adam%grid%ni, &
                                           nj=self%adam%grid%nj, nk=self%adam%grid%nk, ngc=self%adam%grid%ngc)
      call self%pic_fnl%particle_cartesian_grid_index_dev(field_fnl=self%field_fnl, field=self%adam%field, &
                                                          grid=self%adam%grid, q_pic_gpu=self%pic_fnl%q_pic_gpu)
      return
   endif
   if (mpih%procs_number == 1_I4P .and. .not.any(self%pic%bc%is_periodic)) return
   call self%pic_fnl%particle_cartesian_grid_index_dev(field_fnl=self%field_fnl, field=self%adam%field, &
                                                       grid=self%adam%grid, q_pic_gpu=self%pic_fnl%q_pic_gpu)
   endsubroutine locate_particles_end_of_step

   subroutine compute_dt(self)
   !< Compute the global stability-limited dt and store it on `self%time%dt`.
   !<
   !< Body delegates the local computation to compute_local_dt_forest
   !< (orchestrator contract method), then performs the legacy
   !< MPI_ALLREDUCE on MPI_COMM_WORLD for backward compatibility with
   !< simulate. The forest's `compute_global_dt` performs its own
   !< reduction, possibly on a per-realm sub-comm; the redundancy
   !< disappears once the legacy compute_dt is retired.
   class(prism_fnl_object), intent(inout) :: self !< The equation.

   call self%compute_local_dt_forest(dt_local=self%time%dt)
   call MPI_ALLREDUCE(MPI_IN_PLACE, self%time%dt, 1, MPI_REAL8, MPI_MIN, MPI_COMM_WORLD, mpih%error)
   endsubroutine compute_dt

   subroutine initialize_charge_conservation_diagnostic(self)
   !< Initialize rho_n/dt + sum_s beta_s div(J_s) diagnostic accumulator.
   implicit none
   class(prism_fnl_object), intent(inout) :: self !< The equation.

   self%charge_conservation_error_max = 0._R8P
   self%charge_conservation_ready = .false.
   self%charge_conservation_step = .false.
   if (.not. is_pic_model(self%physics%physical_model)) return
   if (.not. associated(self%charge_conservation_acc_gpu)) return
   if (.not. associated(self%charge_conservation_divj_gpu)) return
   ! [PIC].(charge_conservation_save): only the steps written to the history accumulate (time%it is this step)
   if (self%pic%charge_conservation_save <= 0_I4P) return
   if (mod(self%time%it, self%pic%charge_conservation_save) /= 0_I4P) return
   if (self%time%dt <= 0._R8P) return
   self%charge_conservation_step = .true.

   call initialize_charge_conservation_diagnostic_dev_kernel(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                                             blocks_number=self%blocks_number, nv=self%nv,     &
                                                             dt=self%time%dt, q_gpu=self%q_gpu,                &
                                                             acc_gpu=self%charge_conservation_acc_gpu,         &
                                                             divj_gpu=self%charge_conservation_divj_gpu)
   contains
      subroutine initialize_charge_conservation_diagnostic_dev_kernel(ni, nj, nk, ngc, blocks_number, nv, dt, &
                                                                      q_gpu, acc_gpu, divj_gpu)
      implicit none
      integer(I4P), intent(in)    :: ni, nj, nk, ngc, blocks_number, nv
      real(R8P),    intent(in)    :: dt
      real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
      real(R8P),    intent(inout) :: acc_gpu(1:,1-ngc:,1-ngc:,1-ngc:)
      real(R8P),    intent(inout) :: divj_gpu(1:,1-ngc:,1-ngc:,1-ngc:)
      integer(I4P)                :: i, j, k, b

      !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(q_gpu,acc_gpu,divj_gpu) firstprivate(nv,dt)
      !$omp OMPLOOP collapse(4) DEVICEPTR(q_gpu,acc_gpu,divj_gpu) firstprivate(nv,dt)
      do k=1-ngc,nk+ngc
      do j=1-ngc,nj+ngc
      do i=1-ngc,ni+ngc
      do b=1,blocks_number
         acc_gpu(b,i,j,k) = -q_gpu(b,i,j,k,nv) / dt
         divj_gpu(b,i,j,k) = 0._R8P
      enddo
      enddo
      enddo
      enddo
      endsubroutine initialize_charge_conservation_diagnostic_dev_kernel
   endsubroutine initialize_charge_conservation_diagnostic

   subroutine accumulate_charge_conservation_current(self, q_gpu, weight, s)
   !< Accumulate beta_s div(J_s) for the current PIC RK stage.
   implicit none
   class(prism_fnl_object), intent(inout) :: self
   real(R8P),               intent(inout) :: q_gpu(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:)
   real(R8P),               intent(in)    :: weight
   integer(I4P),            intent(in)    :: s
   integer(I4P)                           :: crown

   if (.not. is_pic_model(self%physics%physical_model)) return
   if (.not. self%charge_conservation_step) return
   if (.not. associated(self%charge_conservation_acc_gpu)) return
   if (.not. associated(self%charge_conservation_divj_gpu)) return

   ! CPU parity (prism_cpu_object%accumulate_charge_conservation_current): intra-realm ghost exchange only -- no physical
   ! BCs and no coil re-stamp (update_ghost would add the analytic coil J to the div(J) of the plasma current) -- then
   ! the current ghosts the solver assumes: odd mirror for the conserving solvers, zero otherwise.
   call self%field_fnl%update_ghost_local_gpu(q_gpu=q_gpu)
   call self%field_fnl%update_ghost_mpi_gpu(comm_map_send_ptr_ghost=self%adam%maps%comm_map_send_ptr_ghost, &
                                            comm_map_recv_ptr_ghost=self%adam%maps%comm_map_recv_ptr_ghost, q_gpu=q_gpu)
   if (self%conserving_fnl%enabled) then
      call self%conserving_fnl%impose_current_ghosts(q=q_gpu, var_jx=self%physics%var_jx)
   else
      ! physical boundary ghosts only: block interfaces and periodic faces keep the exchanged current
      if (associated(self%field_fnl%maps%local_map_bc_crown_gpu)) then
         do crown=1, self%ngc
            call zero_current_ghosts_dev_kernel(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, crown=crown,  &
                                                var_jx=self%physics%var_jx, var_jy=self%physics%var_jy, &
                                                var_jz=self%physics%var_jz,                             &
                                                local_map_bc_crown_gpu=self%field_fnl%maps%local_map_bc_crown_gpu, &
                                                q_gpu=q_gpu)
         enddo
      endif
   endif
   call accumulate_charge_conservation_current_dev_kernel(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                                          blocks_number=self%blocks_number,                 &
                                                          var_jx=self%physics%var_jx, var_jy=self%physics%var_jy, &
                                                          var_jz=self%physics%var_jz,                       &
                                                          s1=self%fdv_half_stencils(1), weight=weight,      &
                                                          dxyz_gpu=self%field_fnl%dxyz_gpu, q_gpu=q_gpu,    &
                                                          acc_gpu=self%charge_conservation_acc_gpu,         &
                                                          divj_gpu=self%charge_conservation_divj_gpu)
   contains
      subroutine zero_current_ghosts_dev_kernel(ni, nj, nk, ngc, crown, var_jx, var_jy, var_jz, local_map_bc_crown_gpu, q_gpu)
      !< Zero the normal current in the physical boundary ghosts of one crown. CPU twin: impose_zero_current_ghosts.
      implicit none
      integer(I4P), intent(in)    :: ni, nj, nk, ngc, crown
      integer(I4P), intent(in)    :: var_jx, var_jy, var_jz
      integer(I8P), intent(in)    :: local_map_bc_crown_gpu(1:,1:,1:)
      real(R8P),    intent(inout) :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
      integer(I4P)                :: c, i, j, k, b

      !$acc parallel loop independent gang vector DEVICEVAR(local_map_bc_crown_gpu, q_gpu) &
      !$acc& firstprivate(ni,nj,nk,crown,var_jx,var_jy,var_jz)
      !$omp OMPLOOP DEVICEPTR(local_map_bc_crown_gpu, q_gpu) firstprivate(ni,nj,nk,crown,var_jx,var_jy,var_jz)
      do c=1, size(local_map_bc_crown_gpu, dim=1)
         b = local_map_bc_crown_gpu(c, 1, crown)
         if (b > 0) then
            i = local_map_bc_crown_gpu(c, 2, crown)
            j = local_map_bc_crown_gpu(c, 3, crown)
            k = local_map_bc_crown_gpu(c, 4, crown)
            if (i < 1 .or. i > ni) q_gpu(b,i,j,k,var_jx) = 0._R8P
            if (j < 1 .or. j > nj) q_gpu(b,i,j,k,var_jy) = 0._R8P
            if (k < 1 .or. k > nk) q_gpu(b,i,j,k,var_jz) = 0._R8P
         endif
      enddo
      endsubroutine zero_current_ghosts_dev_kernel

      subroutine accumulate_charge_conservation_current_dev_kernel(ni, nj, nk, ngc, blocks_number, &
                                                                   var_jx, var_jy, var_jz, s1, weight, &
                                                                   dxyz_gpu, q_gpu, acc_gpu, divj_gpu)
      implicit none
      integer(I4P), intent(in)    :: ni, nj, nk, ngc, blocks_number
      integer(I4P), intent(in)    :: var_jx, var_jy, var_jz
      integer(I4P), intent(in)    :: s1
      real(R8P),    intent(in)    :: weight
      real(R8P),    intent(in)    :: dxyz_gpu(1:,1:)
      real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
      real(R8P),    intent(inout) :: acc_gpu(1:,1-ngc:,1-ngc:,1-ngc:)
      real(R8P),    intent(inout) :: divj_gpu(1:,1-ngc:,1-ngc:,1-ngc:)
      real(R8P)                   :: divergenceJ
      real(R8P)                   :: dxyz_b(3)
      integer(I4P)                :: i, j, k, b, ss

      !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(dxyz_gpu,q_gpu,acc_gpu,divj_gpu) &
      !$acc& firstprivate(var_jx,var_jy,var_jz,s1,weight) private(divergenceJ,dxyz_b)
      !$omp OMPLOOP collapse(4) DEVICEPTR(dxyz_gpu,q_gpu,acc_gpu,divj_gpu) &
      !$omp& firstprivate(var_jx,var_jy,var_jz,s1,weight) private(divergenceJ,dxyz_b)
      do k=1,nk
      do j=1,nj
      do i=1,ni
      do b=1,blocks_number
         dxyz_b(1) = dxyz_gpu(b,1) ; dxyz_b(2) = dxyz_gpu(b,2) ; dxyz_b(3) = dxyz_gpu(b,3)
         divergenceJ = 0._R8P
         !$acc loop seq
         do ss=1,s1
            divergenceJ = divergenceJ + FD_D1(ss,s1)*((q_gpu(b,i+ss,j,k,var_jx) - q_gpu(b,i-ss,j,k,var_jx))/dxyz_b(1) &
                                                     + (q_gpu(b,i,j+ss,k,var_jy) - q_gpu(b,i,j-ss,k,var_jy))/dxyz_b(2) &
                                                     + (q_gpu(b,i,j,k+ss,var_jz) - q_gpu(b,i,j,k-ss,var_jz))/dxyz_b(3))
         enddo
         divj_gpu(b,i,j,k) = divergenceJ
         acc_gpu(b,i,j,k) = acc_gpu(b,i,j,k) + weight * divergenceJ
      enddo
      enddo
      enddo
      enddo
      endsubroutine accumulate_charge_conservation_current_dev_kernel
   endsubroutine accumulate_charge_conservation_current

   subroutine finalize_charge_conservation_diagnostic(self)
   !< Finalize max |(rho_np1-rho_n)/dt + sum_s beta_s div(J_s)|.
   implicit none
   class(prism_fnl_object), intent(inout) :: self
   real(R8P)                              :: local_error

   if (.not. is_pic_model(self%physics%physical_model)) return
   if (.not. self%charge_conservation_step) return
   if (.not. associated(self%charge_conservation_acc_gpu)) return
   if (self%time%dt <= 0._R8P) return

   call finalize_charge_conservation_diagnostic_dev_kernel(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                                           blocks_number=self%blocks_number, nv=self%nv,     &
                                                           dt=self%time%dt, q_gpu=self%q_gpu,                &
                                                           acc_gpu=self%charge_conservation_acc_gpu,         &
                                                           local_error=local_error)
   self%charge_conservation_error_max = local_error
   self%charge_conservation_ready = .true.
   contains
      subroutine finalize_charge_conservation_diagnostic_dev_kernel(ni, nj, nk, ngc, blocks_number, nv, dt, &
                                                                    q_gpu, acc_gpu, local_error)
      implicit none
      integer(I4P), intent(in)    :: ni, nj, nk, ngc, blocks_number, nv
      real(R8P),    intent(in)    :: dt
      real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
      real(R8P),    intent(inout) :: acc_gpu(1:,1-ngc:,1-ngc:,1-ngc:)
      real(R8P),    intent(out)   :: local_error
      real(R8P)                   :: error_max
      integer(I4P)                :: i, j, k, b

      error_max = 0._R8P
      !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(q_gpu,acc_gpu) firstprivate(nv,dt) reduction(max:error_max)
      !$omp OMPLOOP collapse(4) DEVICEPTR(q_gpu,acc_gpu) firstprivate(nv,dt) reduction(max:error_max)
      do k=1,nk
      do j=1,nj
      do i=1,ni
      do b=1,blocks_number
         acc_gpu(b,i,j,k) = acc_gpu(b,i,j,k) + q_gpu(b,i,j,k,nv) / dt
         error_max = max(error_max, abs(acc_gpu(b,i,j,k)))
      enddo
      enddo
      enddo
      enddo
      local_error = error_max
      endsubroutine finalize_charge_conservation_diagnostic_dev_kernel
   endsubroutine finalize_charge_conservation_diagnostic

   subroutine save_charge_conservation_diagnostic(self)
   !< Save the 12-column PIC charge-conservation diagnostic for the current completed step.
   implicit none
   class(prism_fnl_object), intent(inout) :: self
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
   real(R8P)                              :: R_cont_L1
   real(R8P)                              :: R_cont_L2
   real(R8P)                              :: dQ_num_net
   real(R8P)                              :: dQ_num_abs
   real(R8P)                              :: Gauss_L1
   real(R8P)                              :: Gauss_L2

   if (.not. is_pic_model(self%physics%physical_model)) return
   if (.not. self%charge_conservation_ready) return
   if (.not. associated(self%charge_conservation_acc_gpu)) return
   if (self%time%dt <= 0._R8P) return

   Q_particles = 0._R8P
   if (associated(self%pic_fnl%q_pic_gpu) .and. self%pic_fnl%particle_number > 0_I4P) &
      call compute_particles_charge_dev_kernel(particle_number=self%pic_fnl%particle_number, &
                                               q_pic_gpu=self%pic_fnl%q_pic_gpu, Q_particles=Q_particles)
   call compute_charge_conservation_sums_dev_kernel(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                                    blocks_number=self%blocks_number, nv=self%nv,     &
                                                    s1=self%fdv_half_stencils(1),                     &
                                                    dxyz_gpu=self%field_fnl%dxyz_gpu, q_gpu=self%q_gpu, &
                                                    acc_gpu=self%charge_conservation_acc_gpu,         &
                                                    Q_deposited=Q_deposited, R_sum=R_sum,             &
                                                    R_abs_sum=R_abs_sum, R2_sum=R2_sum, R_linf=R_linf, &
                                                    Gauss_abs_sum=Gauss_abs_sum, Gauss2_sum=Gauss2_sum, &
                                                    Gauss_linf=Gauss_linf, volume_local=volume_local)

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
   contains
      subroutine compute_particles_charge_dev_kernel(particle_number, q_pic_gpu, Q_particles)
      implicit none
      integer(I4P), intent(in)  :: particle_number
      real(R8P),    intent(in)  :: q_pic_gpu(1:,1:)
      real(R8P),    intent(out) :: Q_particles
      real(R8P)                 :: qsum
      integer(I4P)              :: n

      qsum = 0._R8P
      !$acc parallel loop independent gang vector DEVICEVAR(q_pic_gpu) reduction(+:qsum)
      !$omp OMPLOOP DEVICEPTR(q_pic_gpu) reduction(+:qsum)
      do n=1,particle_number
         qsum = qsum + q_pic_gpu(n,7)
      enddo
      Q_particles = qsum
      endsubroutine compute_particles_charge_dev_kernel

      subroutine compute_charge_conservation_sums_dev_kernel(ni, nj, nk, ngc, blocks_number, nv, s1, &
                                                             dxyz_gpu, q_gpu, acc_gpu,                &
                                                             Q_deposited, R_sum, R_abs_sum, R2_sum,  &
                                                             R_linf, Gauss_abs_sum, Gauss2_sum,      &
                                                             Gauss_linf, volume_local)
      implicit none
      integer(I4P), intent(in)  :: ni, nj, nk, ngc, blocks_number, nv, s1
      real(R8P),    intent(in)  :: dxyz_gpu(1:,1:)
      real(R8P),    intent(in)  :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
      real(R8P),    intent(in)  :: acc_gpu(1:,1-ngc:,1-ngc:,1-ngc:)
      real(R8P),    intent(out) :: Q_deposited, R_sum, R_abs_sum, R2_sum, R_linf
      real(R8P),    intent(out) :: Gauss_abs_sum, Gauss2_sum, Gauss_linf, volume_local
      real(R8P)                 :: qdep, rsum, rabs, r2, rmax
      real(R8P)                 :: gabs, g2, gmax, volsum
      real(R8P)                 :: cell_volume, residual, gauss_error, divD
      real(R8P)                 :: dxyz_b(3)
      integer(I4P)              :: i, j, k, b, ss

      qdep = 0._R8P ; rsum = 0._R8P ; rabs = 0._R8P ; r2 = 0._R8P ; rmax = 0._R8P
      gabs = 0._R8P ; g2 = 0._R8P ; gmax = 0._R8P ; volsum = 0._R8P
      !$acc parallel loop independent gang vector collapse(4) DEVICEVAR(dxyz_gpu,q_gpu,acc_gpu) &
      !$acc& firstprivate(nv,s1) private(cell_volume,residual,gauss_error,divD,dxyz_b)          &
      !$acc& reduction(+:qdep,rsum,rabs,r2,gabs,g2,volsum) reduction(max:rmax,gmax)
      !$omp OMPLOOP collapse(4) DEVICEPTR(dxyz_gpu,q_gpu,acc_gpu)                               &
      !$omp& firstprivate(nv,s1) private(cell_volume,residual,gauss_error,divD,dxyz_b)          &
      !$omp& reduction(+:qdep,rsum,rabs,r2,gabs,g2,volsum) reduction(max:rmax,gmax)
      do k=1,nk
      do j=1,nj
      do i=1,ni
      do b=1,blocks_number
         dxyz_b(1) = dxyz_gpu(b,1) ; dxyz_b(2) = dxyz_gpu(b,2) ; dxyz_b(3) = dxyz_gpu(b,3)
         cell_volume = dxyz_b(1) * dxyz_b(2) * dxyz_b(3)
         divD = 0._R8P
         !$acc loop seq
         do ss=1,s1
            divD = divD + FD_D1(ss,s1)*((q_gpu(b,i+ss,j,k,VAR_DX) - q_gpu(b,i-ss,j,k,VAR_DX))/dxyz_b(1) &
                                       + (q_gpu(b,i,j+ss,k,VAR_DY) - q_gpu(b,i,j-ss,k,VAR_DY))/dxyz_b(2) &
                                       + (q_gpu(b,i,j,k+ss,VAR_DZ) - q_gpu(b,i,j,k-ss,VAR_DZ))/dxyz_b(3))
         enddo
         residual = acc_gpu(b,i,j,k)
         gauss_error = divD - q_gpu(b,i,j,k,nv)
         qdep = qdep + q_gpu(b,i,j,k,nv) * cell_volume
         rsum = rsum + residual * cell_volume
         rabs = rabs + abs(residual) * cell_volume
         r2 = r2 + residual * residual * cell_volume
         rmax = max(rmax, abs(residual))
         gabs = gabs + abs(gauss_error) * cell_volume
         g2 = g2 + gauss_error * gauss_error * cell_volume
         gmax = max(gmax, abs(gauss_error))
         volsum = volsum + cell_volume
      enddo
      enddo
      enddo
      enddo
      Q_deposited = qdep
      R_sum = rsum
      R_abs_sum = rabs
      R2_sum = r2
      R_linf = rmax
      Gauss_abs_sum = gabs
      Gauss2_sum = g2
      Gauss_linf = gmax
      volume_local = volsum
      endsubroutine compute_charge_conservation_sums_dev_kernel
   endsubroutine save_charge_conservation_diagnostic

   subroutine compute_energy(self)
   !< Compute energy.
   class(prism_fnl_object), intent(inout) :: self          !< The equation.
   real(R8P)                              :: energy_D      !< Energy of D field.
   real(R8P)                              :: energy_B      !< Energy of B field.
   real(R8P)                              :: coil_power    !< Coil power.
   real(R8P)                              :: poynting_flux !< Total Poynting flux from boundary.
   real(R8P)                              :: sums(4)       !< The four sums, reduced together.

   call compute_e_dev_kernel(ni=self%ni,nj=self%nj,nk=self%nk,ngc=self%ngc,blocks_number=self%blocks_number,&
                             ivar=VAR_DX,dxyz_gpu=self%field_fnl%dxyz_gpu,q_gpu=self%q_gpu,energy=energy_D)
   if (self%coil%external_coils_number > 0_I4P) then
      ! the total field: the split DC coils field plus the evolved one
      call compute_e_total_b_dev_kernel(ni=self%ni,nj=self%nj,nk=self%nk,ngc=self%ngc,blocks_number=self%blocks_number,&
                                        dxyz_gpu=self%field_fnl%dxyz_gpu,q_gpu=self%q_gpu,                         &
                                        b_ext_gpu=self%coil_fnl%b_external_gpu,energy=energy_B)
   else
      call compute_e_dev_kernel(ni=self%ni,nj=self%nj,nk=self%nk,ngc=self%ngc,blocks_number=self%blocks_number,&
                                ivar=VAR_BX,dxyz_gpu=self%field_fnl%dxyz_gpu,q_gpu=self%q_gpu,energy=energy_B)
   endif
   if (self%coil%maxwell_coils_number > 0_I4P) then
      call compute_coil_power_dev_kernel(ni=self%ni,nj=self%nj,nk=self%nk,ngc=self%ngc,blocks_number=self%blocks_number,&
                                         ivar=self%physics%var_Jx,            &
                                         dxyz_gpu=self%field_fnl%dxyz_gpu,q_gpu=self%q_gpu,coil_power=coil_power)
   else
      coil_power = 0._R8P
   endif
   if (self%coil_fnl%external_number > 0_I4P) coil_power = coil_power + external_power()
   call compute_poynting_flux_dev_kernel(ni=self%ni,nj=self%nj,nk=self%nk,ngc=self%ngc,blocks_number=self%blocks_number,&
                                         s=self%fdv_half_stencils(1),                                                   &
                                         dxyz_gpu=self%field_fnl%dxyz_gpu,q_gpu=self%q_gpu,poynting_flux=poynting_flux)
   if (is_adim_model(self%physics%physical_model)) then
      energy_D = energy_D*EPS0
      energy_B = energy_B*MU0
      coil_power = coil_power*EPS0
      poynting_flux = poynting_flux*MU0
   endif
   ! one reduction for the four sums (issue #112 A4)
   sums = [energy_D, energy_B, coil_power, poynting_flux]
   call MPI_ALLREDUCE(MPI_IN_PLACE, sums, 4, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   energy_D = sums(1) ; energy_B = sums(2) ; coil_power = sums(3) ; poynting_flux = sums(4)
   if (allocated(self%energy_D  ).and.allocated(self%energy_B     ).and. &
       allocated(self%coil_power).and.allocated(self%Poynting_flux)) then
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
      subroutine compute_e_dev_kernel(ni,nj,nk,ngc,blocks_number,ivar,dxyz_gpu,q_gpu,energy)
      !< Compute energy of vector field starting from ivar, device kernel.
      integer(I4P), intent(in)  :: ni,nj,nk,ngc,blocks_number        !< Grids dimensions.
      integer(I4P), intent(in)  :: ivar                              !< Starting position of vector field.
      real(R8P),    intent(in)  :: dxyz_gpu(1:,1:)                   !< Delta cells GPU [nb,3].
      real(R8P),    intent(in)  :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Conservative variables.
      real(R8P),    intent(out) :: energy                            !< Energy of the vector field starting from ivar.
      real(R8P)                 :: const                             !< Costant for the energy computation.
      integer(I4P)              :: i,j,k,b                           !< Counter.

      if (ivar==VAR_DX) then
         const = EPS0
      elseif (ivar==VAR_BX) then
         const = MU0
      endif
      energy = 0.0_R8P
      !$acc parallel loop independent gang vector collapse(4) &
      !$acc& DEVICEVAR(q_gpu,dxyz_gpu) firstprivate(ni,nj,nk,blocks_number,ivar,const) reduction(+: energy)
      !$omp OMPLOOP collapse(4) &
      !$omp& DEVICEPTR(q_gpu,dxyz_gpu) firstprivate(ni,nj,nk,blocks_number,ivar,const) reduction(+: energy)
      do k=1, nk
      do j=1, nj
      do i=1, ni
      do b=1, blocks_number
         energy = energy + 0.5_R8P * (q_gpu(b,i,j,k,ivar  )*q_gpu(b,i,j,k,ivar  ) + &
                                      q_gpu(b,i,j,k,ivar+1)*q_gpu(b,i,j,k,ivar+1) + &
                                      q_gpu(b,i,j,k,ivar+2)*q_gpu(b,i,j,k,ivar+2))/const*(dxyz_gpu(b,1)*dxyz_gpu(b,2)*dxyz_gpu(b,3))
      enddo
      enddo
      enddo
      enddo
      endsubroutine compute_e_dev_kernel

      subroutine compute_e_total_b_dev_kernel(ni,nj,nk,ngc,blocks_number,dxyz_gpu,q_gpu,b_ext_gpu,energy)
      !< Energy of the total magnetic field, the evolved one plus the split DC coils field, device kernel.
      integer(I4P), intent(in)  :: ni,nj,nk,ngc,blocks_number            !< Grids dimensions.
      real(R8P),    intent(in)  :: dxyz_gpu(1:,1:)                       !< Delta cells GPU [nb,3].
      real(R8P),    intent(in)  :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)     !< Conservative variables.
      real(R8P),    intent(in)  :: b_ext_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Split DC coils field [nb,i,j,k,3].
      real(R8P),    intent(out) :: energy                                !< Energy.
      integer(I4P)              :: i,j,k,b                               !< Counter.

      energy = 0.0_R8P
      !$acc parallel loop independent gang vector collapse(4) &
      !$acc& DEVICEVAR(q_gpu,b_ext_gpu,dxyz_gpu) firstprivate(ni,nj,nk,blocks_number) reduction(+: energy)
      !$omp OMPLOOP collapse(4) &
      !$omp& DEVICEPTR(q_gpu,b_ext_gpu,dxyz_gpu) firstprivate(ni,nj,nk,blocks_number) reduction(+: energy)
      do k=1, nk
      do j=1, nj
      do i=1, ni
      do b=1, blocks_number
         energy = energy + 0.5_R8P * ((q_gpu(b,i,j,k,VAR_BX)+b_ext_gpu(b,i,j,k,1))**2 + &
                                      (q_gpu(b,i,j,k,VAR_BY)+b_ext_gpu(b,i,j,k,2))**2 + &
                                      (q_gpu(b,i,j,k,VAR_BZ)+b_ext_gpu(b,i,j,k,3))**2)/MU0* &
                           (dxyz_gpu(b,1)*dxyz_gpu(b,2)*dxyz_gpu(b,3))
      enddo
      enddo
      enddo
      enddo
      endsubroutine compute_e_total_b_dev_kernel

      function external_power() result(power)
      !< Power of the split DC coils on the field, -sum E . J_external dV on their cells (this rank), device kernel.
      real(R8P)             :: power                         !< Power.
      integer(I4P)          :: c, b, i, j, k, n              !< Counters.
      integer(I4P), pointer :: cells(:,:)                    !< Their cells (4,n).
      real(R8P),    pointer :: jx(:,:), q(:,:,:,:,:), d(:,:) !< Their current (3,n), the state, the cell sizes.

      power = 0._R8P
      n = self%coil_fnl%external_number
      cells => self%coil_fnl%external_support_gpu ; jx => self%coil_fnl%external_j_gpu
      q => self%q_gpu ; d => self%field_fnl%dxyz_gpu
      !$acc parallel loop independent gang vector DEVICEVAR(cells,jx,q,d) private(b,i,j,k) reduction(+: power)
      !$omp OMPLOOP DEVICEPTR(cells,jx,q,d) private(b,i,j,k) reduction(+: power)
      do c=1, n
         b = cells(1,c) ; i = cells(2,c) ; j = cells(3,c) ; k = cells(4,c)
         power = power - (q(b,i,j,k,VAR_DX  )*jx(1,c) + q(b,i,j,k,VAR_DX+1)*jx(2,c) + q(b,i,j,k,VAR_DX+2)*jx(3,c))/EPS0* &
                         (d(b,1)*d(b,2)*d(b,3))
      enddo
      endfunction external_power

      subroutine compute_coil_power_dev_kernel(ni,nj,nk,ngc,blocks_number,ivar,dxyz_gpu,q_gpu,coil_power)
      !< Compute coil power of vector field starting from ivar, device kernel.
      integer(I4P), intent(in)  :: ni,nj,nk,ngc,blocks_number        !< Grids dimensions.
      integer(I4P), intent(in)  :: ivar                              !< Starting position of vector field.
      real(R8P),    intent(in)  :: dxyz_gpu(1:,1:)                   !< Delta cells GPU [nb,3].
      real(R8P),    intent(in)  :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Conservative variables.
      real(R8P),    intent(out) :: coil_power                        !< Coil power of the vector field.
      integer(I4P)              :: i,j,k,b                           !< Counter.

      coil_power = 0.0_R8P
      !$acc parallel loop independent gang vector collapse(4) &
      !$acc& DEVICEVAR(q_gpu,dxyz_gpu) firstprivate(ni,nj,nk,blocks_number,ivar) reduction(+: coil_power)
      !$omp OMPLOOP collapse(4) &
      !$omp& DEVICEPTR(q_gpu,dxyz_gpu) firstprivate(ni,nj,nk,blocks_number,ivar) reduction(+: coil_power)
      do k=1, nk
      do j=1, nj
      do i=1, ni
      do b=1, blocks_number
         coil_power = coil_power-(q_gpu(b,i,j,k,VAR_DX  )*q_gpu(b,i,j,k,ivar  ) + &
                                  q_gpu(b,i,j,k,VAR_DX+1)*q_gpu(b,i,j,k,ivar+1) + &
                                  q_gpu(b,i,j,k,VAR_DX+2)*q_gpu(b,i,j,k,ivar+2))/EPS0*(dxyz_gpu(b,1)*dxyz_gpu(b,2)*dxyz_gpu(b,3))
      enddo
      enddo
      enddo
      enddo
      endsubroutine compute_coil_power_dev_kernel

      subroutine compute_poynting_flux_dev_kernel(ni,nj,nk,ngc,blocks_number,s,dxyz_gpu,q_gpu,poynting_flux)
      !< Compute Poynting flux, device kernel.
      integer(I4P), intent(in)  :: ni,nj,nk,ngc,blocks_number        !< Grids dimensions.
      integer(I4P), intent(in)  :: s                                 !< FDV half stencil.
      real(R8P),    intent(in)  :: dxyz_gpu(1:,1:)                   !< Delta cells GPU [nb,3].
      real(R8P),    intent(in)  :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Conservative variables.
      real(R8P),    intent(out) :: poynting_flux                     !< Power irradiated outside computational domain.
      integer(I4P)              :: i,j,k,b,v,m                       !< Counter.
      real(R8P)                 :: q_boundary(6)                     !< Variables at boundary for the Poynting flux computation.
      real(R8P)                 :: q_buff(1-GIDEON_S_MAX:GIDEON_S_MAX)     !< 1D contiguos buffer.
      real(R8P)                 :: cpb                               !< Cross product buffer, 1 component.

      poynting_flux = 0.0_R8P
      ! face -x
      !$acc parallel loop independent gang vector collapse(3)                 &
      !$acc& DEVICEVAR(q_gpu,dxyz_gpu) firstprivate(ni,nj,nk,blocks_number,s) &
      !$acc& private(v,m,cpb,q_boundary,q_buff) reduction(+: poynting_flux)
      !$omp OMPLOOP collapse(3) &
      !$omp& DEVICEPTR(q_gpu,dxyz_gpu) firstprivate(ni,nj,nk,blocks_number,s) &
      !$omp& private(v,m,cpb,q_boundary,q_buff) reduction(+: poynting_flux)
      do k=1, nk
      do j=1, nj
      do b=1, blocks_number
         do v=1, 6
            do m = 1-s, s
               q_buff(m) = q_gpu(b, m, j, k, v)
            enddo
            call gideon_fd_face_c(order=2*s, q=q_buff(1-s:s), f=q_boundary(v))
         enddo
         cpb = (q_boundary(2) * q_boundary(6)) - (q_boundary(3) * q_boundary(5))
         poynting_flux = poynting_flux + (-cpb/MU0)*(dxyz_gpu(b,2)*dxyz_gpu(b,3))
      enddo
      enddo
      enddo
      ! face +x
      !$acc parallel loop independent gang vector collapse(3) &
      !$acc& DEVICEVAR(q_gpu,dxyz_gpu) firstprivate(s) private(cpb,q_boundary,q_buff) reduction(+: poynting_flux)
      !$omp OMPLOOP collapse(3) &
      !$omp& DEVICEPTR(q_gpu,dxyz_gpu) firstprivate(s) private(cpb,q_boundary,q_buff) reduction(+: poynting_flux)
      do k=1, nk
      do j=1, nj
      do b=1, blocks_number
         do v=1, 6
            do m = 1-s, s
               q_buff(m) = q_gpu(b, ni+m, j, k, v)
            enddo
            call gideon_fd_face_c(order=2*s, q=q_buff(1-s:s), f=q_boundary(v))
         enddo
         cpb = (q_boundary(2) * q_boundary(6)) - (q_boundary(3) * q_boundary(5))
         poynting_flux = poynting_flux + (cpb/MU0)*(dxyz_gpu(b,2)*dxyz_gpu(b,3))
      enddo
      enddo
      enddo
      ! face -y
      !$acc parallel loop independent gang vector collapse(3) &
      !$acc& DEVICEVAR(q_gpu,dxyz_gpu) firstprivate(s) private(cpb,q_boundary,q_buff) reduction(+: poynting_flux)
      !$omp OMPLOOP collapse(3) &
      !$omp& DEVICEPTR(q_gpu,dxyz_gpu) firstprivate(s) private(cpb,q_boundary,q_buff) reduction(+: poynting_flux)
      do k=1, nk
      do i=1, ni
      do b=1, blocks_number
         do v=1, 6
            do m = 1-s, s
               q_buff(m) = q_gpu(b, i, m, k, v)
            enddo
            call gideon_fd_face_c(order=2*s, q=q_buff(1-s:s), f=q_boundary(v))
         enddo
         cpb = (q_boundary(3) * q_boundary(4)) - (q_boundary(1) * q_boundary(6))
         poynting_flux = poynting_flux + (-cpb/MU0)*(dxyz_gpu(b,1)*dxyz_gpu(b,3))
      enddo
      enddo
      enddo
      ! face +y
      !$acc parallel loop independent gang vector collapse(3) &
      !$acc& DEVICEVAR(q_gpu,dxyz_gpu) firstprivate(s) private(cpb,q_boundary,q_buff) reduction(+: poynting_flux)
      !$omp OMPLOOP collapse(3) &
      !$omp& DEVICEPTR(q_gpu,dxyz_gpu) firstprivate(s) private(cpb,q_boundary,q_buff) reduction(+: poynting_flux)
      do k=1, nk
      do i=1, ni
      do b=1, blocks_number
         do v=1, 6
            do m = 1-s, s
               q_buff(m) = q_gpu(b, i, nj+m, k, v)
            enddo
            call gideon_fd_face_c(order=2*s, q=q_buff(1-s:s), f=q_boundary(v))
         enddo
         cpb = (q_boundary(3) * q_boundary(4)) - (q_boundary(1) * q_boundary(6))
         poynting_flux = poynting_flux + (cpb/MU0)*(dxyz_gpu(b,1)*dxyz_gpu(b,3))
      enddo
      enddo
      enddo
      ! face -z
      !$acc parallel loop independent gang vector collapse(3) &
      !$acc& DEVICEVAR(q_gpu,dxyz_gpu) firstprivate(s) private(cpb,q_boundary,q_buff) reduction(+: poynting_flux)
      !$omp OMPLOOP collapse(3) &
      !$omp& DEVICEPTR(q_gpu,dxyz_gpu) firstprivate(s) private(cpb,q_boundary,q_buff) reduction(+: poynting_flux)
      do j=1, nj
      do i=1, ni
      do b=1, blocks_number
         do v=1, 6
            do m = 1-s, s
               q_buff(m) = q_gpu(b, i, j, m, v)
            enddo
            call gideon_fd_face_c(order=2*s, q=q_buff(1-s:s), f=q_boundary(v))
         enddo
         cpb = (q_boundary(1) * q_boundary(5)) - (q_boundary(2) * q_boundary(4))
         poynting_flux = poynting_flux + (-cpb/MU0)*(dxyz_gpu(b,1)*dxyz_gpu(b,2))
      enddo
      enddo
      enddo
      ! face +z
      !$acc parallel loop independent gang vector collapse(3) &
      !$acc& DEVICEVAR(q_gpu,dxyz_gpu) firstprivate(s) private(cpb,q_boundary,q_buff) reduction(+: poynting_flux)
      !$omp OMPLOOP collapse(3) &
      !$omp& DEVICEPTR(q_gpu,dxyz_gpu) firstprivate(s) private(cpb,q_boundary,q_buff) reduction(+: poynting_flux)
      do j=1, nj
      do i=1, ni
      do b=1, blocks_number
         do v=1, 6
            do m = 1-s, s
               q_buff(m) = q_gpu(b, i, j, nk+m, v)
            enddo
            call gideon_fd_face_c(order=2*s, q=q_buff(1-s:s), f=q_boundary(v))
         enddo
         cpb = (q_boundary(1) * q_boundary(5)) - (q_boundary(2) * q_boundary(4))
         poynting_flux = poynting_flux + (cpb/MU0)*(dxyz_gpu(b,1)*dxyz_gpu(b,2))
      enddo
      enddo
      enddo
      endsubroutine compute_poynting_flux_dev_kernel
   endsubroutine compute_energy

   subroutine compute_energy_error(self)
   !< Compute energy error.
   class(prism_fnl_object), intent(inout) :: self       !< The equation.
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
   class(prism_fnl_object), intent(inout) :: self
   integer(I4P), allocatable              :: hi_i(:), hi_j(:), hi_k(:), lo_i(:), lo_j(:), lo_k(:)
   integer(I4P)                           :: b, i, j, k
   integer(I4P)                           :: b_ref, i_ref, j_ref, k_ref
   integer(I8P)                           :: cells_domain
   integer(I8P)                           :: cells_3db
   real(R8P)                              :: best_r2_global, best_r2_local
   real(R8P)                              :: bref_candidate, bref_global, bref_local
   real(R8P)                              :: cells_count_3db
   real(R8P)                              :: cells_count_domain
   real(R8P)                              :: domain_center(3)
   real(R8P)                              :: half_length, radius2
   real(R8P)                              :: measure_3db
   real(R8P)                              :: measure_domain
   real(R8P)                              :: threshold
   real(R8P)                              :: weighted_absdiff_3db
   real(R8P)                              :: weighted_absdiff_domain
   real(R8P)                              :: weighted_sum_3db
   real(R8P)                              :: weighted_sum_domain
   real(R8P)                              :: x, y, z
   logical                                :: use_cylinder

   use_cylinder = self%grms%use_cylindrical_region
   domain_center = 0.5_R8P * (self%adam%grid%domain_emin + self%adam%grid%domain_emax)
   half_length = 0.5_R8P * self%grms%length
   radius2 = self%grms%radius * self%grms%radius
   allocate(lo_i(1:self%blocks_number), hi_i(1:self%blocks_number), lo_j(1:self%blocks_number), hi_j(1:self%blocks_number), &
            lo_k(1:self%blocks_number), hi_k(1:self%blocks_number))
   do b = 1, self%blocks_number
      call get_valid_window(self=self, hs=self%fdv_half_stencils(1), b=b, lo_i=lo_i(b), hi_i=hi_i(b), lo_j=lo_j(b), &
                            hi_j=hi_j(b), lo_k=lo_k(b), hi_k=hi_k(b))
   enddo

   best_r2_local = huge(1.0_R8P)
   bref_local = 0.0_R8P
   b_ref = 0_I4P ; i_ref = 1_I4P ; j_ref = 1_I4P ; k_ref = 1_I4P
   do b = 1, self%blocks_number
      if (lo_i(b) > hi_i(b) .or. lo_j(b) > hi_j(b) .or. lo_k(b) > hi_k(b)) cycle
      do k = lo_k(b), hi_k(b)
         z = self%adam%field%z_cell(k,b)
         do j = lo_j(b), hi_j(b)
            y = self%adam%field%y_cell(j,b)
            do i = lo_i(b), hi_i(b)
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
      call compute_bref_dev_kernel(b_ref=b_ref, i_ref=i_ref, j_ref=j_ref, k_ref=k_ref, ngc=self%ngc, q_gpu=self%q_gpu, &
           bref=bref_local)
   endif
   call MPI_ALLREDUCE(best_r2_local, best_r2_global, 1, MPI_REAL8, MPI_MIN, MPI_COMM_WORLD, mpih%error)
   bref_candidate = 0.0_R8P
   if (abs(best_r2_local - best_r2_global) <= 1.0E-12_R8P * max(1.0_R8P, abs(best_r2_global))) bref_candidate = bref_local
   bref_global = bref_candidate
   call MPI_ALLREDUCE(MPI_IN_PLACE, bref_global, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)

   threshold = GRMS_3DB_RATIO * bref_global
   call compute_grms_dev_kernel(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                s1=self%fdv_half_stencils(1), reference_B=bref_global, threshold=threshold, &
                                use_cylinder=use_cylinder, &
                                center_x=self%grms%center(1), center_y=self%grms%center(2), center_z=self%grms%center(3), &
                                axis_x=self%grms%axis(1), axis_y=self%grms%axis(2), axis_z=self%grms%axis(3), &
                                half_length=half_length, radius2=radius2, lo_i=lo_i, hi_i=hi_i, lo_j=lo_j, hi_j=hi_j, &
                                lo_k=lo_k, hi_k=hi_k, x_cell_gpu=self%field_fnl%x_cell_gpu, y_cell_gpu=self%field_fnl%y_cell_gpu, &
                                z_cell_gpu=self%field_fnl%z_cell_gpu, dxyz_gpu=self%field_fnl%dxyz_gpu, q_gpu=self%q_gpu, &
                                weighted_sum_domain=weighted_sum_domain, measure_domain=measure_domain, &
                                cells_count_domain=cells_count_domain, weighted_absdiff_domain=weighted_absdiff_domain, &
                                weighted_sum_3db=weighted_sum_3db, &
                                weighted_absdiff_3db=weighted_absdiff_3db, &
                                measure_3db=measure_3db, cells_count_3db=cells_count_3db)
   call MPI_ALLREDUCE(MPI_IN_PLACE, weighted_sum_domain, 1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, weighted_sum_3db, 1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, weighted_absdiff_domain, 1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, weighted_absdiff_3db, 1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, measure_domain, 1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, measure_3db, 1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, cells_count_domain, 1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, cells_count_3db, 1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)

   cells_domain = int(nint(cells_count_domain), I8P)
   cells_3db = int(nint(cells_count_3db), I8P)
   self%grms%reference_B = bref_global
   self%grms%threshold_B = threshold
   self%grms%domain_measure = measure_domain
   self%grms%measure_3db = measure_3db
   self%grms%domain_cells_number = cells_domain
   self%grms%cells_number_3db = cells_3db
   self%grms%grms_domain_B = 0.0_R8P
   self%grms%grms_3db_B = 0.0_R8P
   self%grms%grms_domain_B_normalized = 0.0_R8P
   self%grms%grms_3db_B_normalized = 0.0_R8P
   self%grms%absdiff_domain_B = 0.0_R8P
   self%grms%absdiff_3db_B = 0.0_R8P
   self%grms%absdiff_domain_B_normalized = 0.0_R8P
   self%grms%absdiff_3db_B_normalized = 0.0_R8P
   if (measure_domain > 0.0_R8P) self%grms%grms_domain_B = sqrt(weighted_sum_domain / measure_domain)
   if (measure_3db > 0.0_R8P) self%grms%grms_3db_B = sqrt(weighted_sum_3db / measure_3db)
   if (measure_domain > 0.0_R8P) self%grms%absdiff_domain_B = weighted_absdiff_domain / measure_domain
   if (measure_3db > 0.0_R8P) self%grms%absdiff_3db_B = weighted_absdiff_3db / measure_3db
   if (bref_global > 0.0_R8P) then
      self%grms%grms_domain_B_normalized = self%grms%grms_domain_B / bref_global
      self%grms%grms_3db_B_normalized = self%grms%grms_3db_B / bref_global
      self%grms%absdiff_domain_B_normalized = self%grms%absdiff_domain_B / bref_global
      self%grms%absdiff_3db_B_normalized = self%grms%absdiff_3db_B / bref_global
   endif
   deallocate(lo_i, hi_i, lo_j, hi_j, lo_k, hi_k)
   contains
      subroutine get_valid_window(self, hs, b, lo_i, hi_i, lo_j, hi_j, lo_k, hi_k)
      class(prism_fnl_object), intent(in)  :: self
      integer(I4P),            intent(in)  :: hs
      integer(I4P),            intent(in)  :: b
      integer(I4P),            intent(out) :: lo_i, hi_i, lo_j, hi_j, lo_k, hi_k

      lo_i = 1_I4P ; hi_i = self%ni
      lo_j = 1_I4P ; hi_j = self%nj
      lo_k = 1_I4P ; hi_k = self%nk
      if (allocated(self%fWLayer%ni_fWL)) then
         call exclude_face(lo=lo_i, hi=hi_i, face_first=self%fWLayer%ni_fWL(1,b,PML_FACE_X_M), &
                           face_last=self%fWLayer%ni_fWL(2,b,PML_FACE_X_M), is_minus=.true., hs=hs)
         call exclude_face(lo=lo_i, hi=hi_i, face_first=self%fWLayer%ni_fWL(1,b,PML_FACE_X_P), &
                           face_last=self%fWLayer%ni_fWL(2,b,PML_FACE_X_P), is_minus=.false., hs=hs)
         call exclude_face(lo=lo_j, hi=hi_j, face_first=self%fWLayer%nj_fWL(1,b,PML_FACE_Y_M), &
                           face_last=self%fWLayer%nj_fWL(2,b,PML_FACE_Y_M), is_minus=.true., hs=hs)
         call exclude_face(lo=lo_j, hi=hi_j, face_first=self%fWLayer%nj_fWL(1,b,PML_FACE_Y_P), &
                           face_last=self%fWLayer%nj_fWL(2,b,PML_FACE_Y_P), is_minus=.false., hs=hs)
         call exclude_face(lo=lo_k, hi=hi_k, face_first=self%fWLayer%nk_fWL(1,b,PML_FACE_Z_M), &
                           face_last=self%fWLayer%nk_fWL(2,b,PML_FACE_Z_M), is_minus=.true., hs=hs)
         call exclude_face(lo=lo_k, hi=hi_k, face_first=self%fWLayer%nk_fWL(1,b,PML_FACE_Z_P), &
                           face_last=self%fWLayer%nk_fWL(2,b,PML_FACE_Z_P), is_minus=.false., hs=hs)
      endif
      if (allocated(self%pml%ni_pml)) then
         call exclude_face(lo=lo_i, hi=hi_i, face_first=self%pml%ni_pml(1,b,PML_FACE_X_M), &
                           face_last=self%pml%ni_pml(2,b,PML_FACE_X_M), is_minus=.true., hs=hs)
         call exclude_face(lo=lo_i, hi=hi_i, face_first=self%pml%ni_pml(1,b,PML_FACE_X_P), &
                           face_last=self%pml%ni_pml(2,b,PML_FACE_X_P), is_minus=.false., hs=hs)
         call exclude_face(lo=lo_j, hi=hi_j, face_first=self%pml%nj_pml(1,b,PML_FACE_Y_M), &
                           face_last=self%pml%nj_pml(2,b,PML_FACE_Y_M), is_minus=.true., hs=hs)
         call exclude_face(lo=lo_j, hi=hi_j, face_first=self%pml%nj_pml(1,b,PML_FACE_Y_P), &
                           face_last=self%pml%nj_pml(2,b,PML_FACE_Y_P), is_minus=.false., hs=hs)
         call exclude_face(lo=lo_k, hi=hi_k, face_first=self%pml%nk_pml(1,b,PML_FACE_Z_M), &
                           face_last=self%pml%nk_pml(2,b,PML_FACE_Z_M), is_minus=.true., hs=hs)
         call exclude_face(lo=lo_k, hi=hi_k, face_first=self%pml%nk_pml(1,b,PML_FACE_Z_P), &
                           face_last=self%pml%nk_pml(2,b,PML_FACE_Z_P), is_minus=.false., hs=hs)
      endif
      endsubroutine get_valid_window

      pure subroutine exclude_face(lo, hi, face_first, face_last, is_minus, hs)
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
      endsubroutine exclude_face

      subroutine compute_bref_dev_kernel(b_ref, i_ref, j_ref, k_ref, ngc, q_gpu, bref)
      integer(I4P), intent(in)  :: b_ref, i_ref, j_ref, k_ref, ngc
      real(R8P),    intent(in)  :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
      real(R8P),    intent(out) :: bref
      integer(I4P)              :: one

      bref = 0.0_R8P
      !$acc parallel loop independent DEVICEVAR(q_gpu) private(one) reduction(max:bref)
      !$omp OMPLOOP DEVICEPTR(q_gpu) private(one) reduction(max:bref)
      do one = 1, 1
         bref = sqrt(q_gpu(b_ref,i_ref,j_ref,k_ref,VAR_BX)**2 + q_gpu(b_ref,i_ref,j_ref,k_ref,VAR_BY)**2)
      enddo
      endsubroutine compute_bref_dev_kernel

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

      subroutine compute_grms_dev_kernel(ni, nj, nk, ngc, blocks_number, s1, reference_B, threshold, use_cylinder, &
                                         center_x, center_y, center_z, &
                                         axis_x, axis_y, axis_z, half_length, radius2, lo_i, hi_i, lo_j, hi_j, lo_k, hi_k, &
                                         x_cell_gpu, y_cell_gpu, z_cell_gpu, dxyz_gpu, q_gpu, weighted_sum_domain, measure_domain, &
                                         cells_count_domain, weighted_absdiff_domain, weighted_sum_3db, weighted_absdiff_3db, &
                                         measure_3db, cells_count_3db)
      integer(I4P), intent(in)  :: ni, nj, nk, ngc, blocks_number, s1
      integer(I4P), intent(in)  :: lo_i(1:), hi_i(1:), lo_j(1:), hi_j(1:), lo_k(1:), hi_k(1:)
      real(R8P),    intent(in)  :: reference_B, threshold
      logical,      intent(in)  :: use_cylinder
      real(R8P),    intent(in)  :: center_x, center_y, center_z, axis_x, axis_y, axis_z, half_length, radius2
      real(R8P),    intent(in)  :: x_cell_gpu(1:,1-ngc:)
      real(R8P),    intent(in)  :: y_cell_gpu(1:,1-ngc:)
      real(R8P),    intent(in)  :: z_cell_gpu(1:,1-ngc:)
      real(R8P),    intent(in)  :: dxyz_gpu(1:,1:)
      real(R8P),    intent(in)  :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
      real(R8P),    intent(out) :: weighted_sum_domain, measure_domain, cells_count_domain
      real(R8P),    intent(out) :: weighted_absdiff_domain, weighted_sum_3db, weighted_absdiff_3db
      real(R8P),    intent(out) :: measure_3db, cells_count_3db
      real(R8P)                 :: absdiff, axial_distance, b_amp, b_minus, b_plus, dBdx, dBdy, dBdz, grad2, radial2_local
      integer(I4P)              :: b, i, j, k, s

      weighted_sum_domain = 0.0_R8P
      weighted_sum_3db = 0.0_R8P
      weighted_absdiff_domain = 0.0_R8P
      weighted_absdiff_3db = 0.0_R8P
      measure_domain = 0.0_R8P
      measure_3db = 0.0_R8P
      cells_count_domain = 0.0_R8P
      cells_count_3db = 0.0_R8P
      !$acc parallel loop collapse(4) DEVICEVAR(x_cell_gpu,y_cell_gpu,z_cell_gpu,dxyz_gpu,q_gpu) &
      !$acc& copyin(lo_i,hi_i,lo_j,hi_j,lo_k,hi_k) &
      !$acc& firstprivate(ni,nj,nk,blocks_number,s1,reference_B,threshold,use_cylinder,center_x,center_y,center_z) &
      !$acc& firstprivate(axis_x,axis_y,axis_z,half_length,radius2) &
      !$acc& private(absdiff,axial_distance,b_amp,b_minus,b_plus,dBdx,dBdy,dBdz,grad2,radial2_local,s) &
      !$acc& reduction(+: weighted_sum_domain, measure_domain, cells_count_domain, weighted_absdiff_domain) &
      !$acc& reduction(+: weighted_sum_3db, weighted_absdiff_3db, measure_3db, cells_count_3db)
      !$omp OMPLOOP collapse(4) DEVICEPTR(x_cell_gpu,y_cell_gpu,z_cell_gpu,dxyz_gpu,q_gpu) map(to:lo_i,hi_i,lo_j,hi_j,lo_k,hi_k) &
      !$omp& firstprivate(ni,nj,nk,blocks_number,s1,reference_B,threshold,use_cylinder,center_x,center_y,center_z) &
      !$omp& firstprivate(axis_x,axis_y,axis_z,half_length,radius2) &
      !$omp& private(absdiff,axial_distance,b_amp,b_minus,b_plus,dBdx,dBdy,dBdz,grad2,radial2_local,s) &
      !$omp& reduction(+: weighted_sum_domain, measure_domain, cells_count_domain, weighted_absdiff_domain) &
      !$omp& reduction(+: weighted_sum_3db, weighted_absdiff_3db, measure_3db, cells_count_3db)
      do k = 1, nk
      do j = 1, nj
      do i = 1, ni
      do b = 1, blocks_number
         if (i < lo_i(b) .or. i > hi_i(b) .or. j < lo_j(b) .or. j > hi_j(b) .or. k < lo_k(b) .or. k > hi_k(b)) cycle
         if (use_cylinder) then
            axial_distance = (x_cell_gpu(b,i) - center_x) * axis_x + (y_cell_gpu(b,j) - center_y) * axis_y + &
                             (z_cell_gpu(b,k) - center_z) * axis_z
            if (abs(axial_distance) > half_length) cycle
            radial2_local = (x_cell_gpu(b,i) - center_x)**2 + (y_cell_gpu(b,j) - center_y)**2 + (z_cell_gpu(b,k) - center_z)**2 - &
                            axial_distance * axial_distance
            if (radial2_local > radius2) cycle
         endif
         b_amp = sqrt(q_gpu(b,i,j,k,VAR_BX)**2 + q_gpu(b,i,j,k,VAR_BY)**2)
         dBdx = 0.0_R8P
         dBdy = 0.0_R8P
         dBdz = 0.0_R8P
         !$acc loop seq
         do s = 1, s1
            b_plus = sqrt(q_gpu(b,i+s,j,k,VAR_BX)**2 + q_gpu(b,i+s,j,k,VAR_BY)**2)
            b_minus = sqrt(q_gpu(b,i-s,j,k,VAR_BX)**2 + q_gpu(b,i-s,j,k,VAR_BY)**2)
            dBdx = dBdx + FD_D1(s,s1) * (b_plus - b_minus) / dxyz_gpu(b,1)
            b_plus = sqrt(q_gpu(b,i,j+s,k,VAR_BX)**2 + q_gpu(b,i,j+s,k,VAR_BY)**2)
            b_minus = sqrt(q_gpu(b,i,j-s,k,VAR_BX)**2 + q_gpu(b,i,j-s,k,VAR_BY)**2)
            dBdy = dBdy + FD_D1(s,s1) * (b_plus - b_minus) / dxyz_gpu(b,2)
            b_plus = sqrt(q_gpu(b,i,j,k+s,VAR_BX)**2 + q_gpu(b,i,j,k+s,VAR_BY)**2)
            b_minus = sqrt(q_gpu(b,i,j,k-s,VAR_BX)**2 + q_gpu(b,i,j,k-s,VAR_BY)**2)
            dBdz = dBdz + FD_D1(s,s1) * (b_plus - b_minus) / dxyz_gpu(b,3)
         enddo
         grad2 = dBdx*dBdx + dBdy*dBdy + dBdz*dBdz
         absdiff = abs(b_amp - reference_B)
         weighted_sum_domain = weighted_sum_domain + grad2 * (dxyz_gpu(b,1) * dxyz_gpu(b,2) * dxyz_gpu(b,3))
         weighted_absdiff_domain = weighted_absdiff_domain + absdiff * (dxyz_gpu(b,1) * dxyz_gpu(b,2) * dxyz_gpu(b,3))
         measure_domain = measure_domain + (dxyz_gpu(b,1) * dxyz_gpu(b,2) * dxyz_gpu(b,3))
         cells_count_domain = cells_count_domain + 1.0_R8P
         if (b_amp >= threshold) then
            weighted_sum_3db = weighted_sum_3db + grad2 * (dxyz_gpu(b,1) * dxyz_gpu(b,2) * dxyz_gpu(b,3))
            weighted_absdiff_3db = weighted_absdiff_3db + absdiff * (dxyz_gpu(b,1) * dxyz_gpu(b,2) * dxyz_gpu(b,3))
            measure_3db = measure_3db + (dxyz_gpu(b,1) * dxyz_gpu(b,2) * dxyz_gpu(b,3))
            cells_count_3db = cells_count_3db + 1.0_R8P
         endif
      enddo
      enddo
      enddo
      enddo
      endsubroutine compute_grms_dev_kernel
   endsubroutine compute_grms

   subroutine sample_probes(self)
   !< Sample the fields at the probes on the device; only the local sums reach the host.
   class(prism_fnl_object), intent(inout) :: self !< The equation.

   call self%probes_fnl%sample(probes=self%probes, ngc=self%ngc, q_gpu=self%q_gpu)
   endsubroutine sample_probes

   subroutine sync_probes(self)
   !< Copy the probe stencils, just built on the host, to the device.
   class(prism_fnl_object), intent(inout) :: self !< The equation.

   call self%probes_fnl%initialize(probes=self%probes, nv=size(self%q_name, kind=I4P))
   endsubroutine sync_probes

   subroutine compute_magnetic_field_at_center_domain(self)
   !< Compute the magnetic field interpolated at the geometrical domain center.
   class(prism_fnl_object), intent(inout) :: self
   integer(I4P)                          :: b, i, j, k
   integer(I4P)                          :: b_ref, i_ref, j_ref, k_ref
   integer(I4P)                          :: owner_rank
   real(R8P)                             :: best_r2_global(2)
   real(R8P)                             :: best_r2_local(2)
   real(R8P)                             :: center(3)
   real(R8P)                             :: distance2
   real(R8P)                             :: magnetic_field(3)
   real(R8P)                             :: sample_point(3)
   real(R8P)                             :: weighted_field_global(4)
   real(R8P)                             :: weighted_field_local(4)
   real(R8P)                             :: x, y, z

   center = 0.5_R8P * (self%adam%grid%domain_emin + self%adam%grid%domain_emax)
   best_r2_local = [huge(1.0_R8P), real(mpih%myrank, R8P)]
   magnetic_field = 0.0_R8P
   sample_point = center
   weighted_field_local = 0.0_R8P
   b_ref = 0_I4P ; i_ref = 1_I4P ; j_ref = 1_I4P ; k_ref = 1_I4P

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
                  b_ref = b ; i_ref = i ; j_ref = j ; k_ref = k
                  sample_point = [x, y, z]
               endif
            enddo
         enddo
      enddo
   enddo

   call compute_magnetic_field_at_center_domain_interp_dev_kernel(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                                                  blocks_number=self%blocks_number,                 &
                                                                  center_x=center(1), center_y=center(2),           &
                                                                  center_z=center(3),                               &
                                                                  x_cell_gpu=self%field_fnl%x_cell_gpu,             &
                                                                  y_cell_gpu=self%field_fnl%y_cell_gpu,             &
                                                                  z_cell_gpu=self%field_fnl%z_cell_gpu,             &
                                                                  dxyz_gpu=self%field_fnl%dxyz_gpu,                 &
                                                                  q_gpu=self%q_gpu,                                 &
                                                                  weighted_bx=weighted_field_local(1),              &
                                                                  weighted_by=weighted_field_local(2),              &
                                                                  weighted_bz=weighted_field_local(3),              &
                                                                  weight_sum=weighted_field_local(4))
   weighted_field_global = weighted_field_local
   call MPI_ALLREDUCE(MPI_IN_PLACE, weighted_field_global, 4, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)

   self%magnetic_field_at_center_domain%center = center
   if (weighted_field_global(4) > 100.0_R8P * epsilon(1.0_R8P)) then
      self%magnetic_field_at_center_domain%sample_point = center
      self%magnetic_field_at_center_domain%magnetic_field = weighted_field_global(1:3) / weighted_field_global(4)
      self%magnetic_field_at_center_domain%distance = 0.0_R8P
   else
      if (b_ref > 0_I4P) then
         call compute_magnetic_field_at_center_domain_sample_dev_kernel(b_ref=b_ref, i_ref=i_ref, j_ref=j_ref, k_ref=k_ref, &
                                                                        ngc=self%ngc, q_gpu=self%q_gpu, bx=magnetic_field(1), &
                                                                        by=magnetic_field(2), bz=magnetic_field(3))
      endif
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
   contains
      subroutine compute_magnetic_field_at_center_domain_interp_dev_kernel(ni, nj, nk, ngc, blocks_number, center_x, center_y, &
                                                                           center_z, x_cell_gpu, y_cell_gpu, z_cell_gpu,       &
                                                                           dxyz_gpu, q_gpu, weighted_bx, weighted_by,          &
                                                                           weighted_bz, weight_sum)
      integer(I4P), intent(in)  :: ni, nj, nk, ngc, blocks_number
      real(R8P),    intent(in)  :: center_x, center_y, center_z
      real(R8P),    intent(in)  :: x_cell_gpu(1:,1-ngc:)
      real(R8P),    intent(in)  :: y_cell_gpu(1:,1-ngc:)
      real(R8P),    intent(in)  :: z_cell_gpu(1:,1-ngc:)
      real(R8P),    intent(in)  :: dxyz_gpu(1:,1:)
      real(R8P),    intent(in)  :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
      real(R8P),    intent(out) :: weighted_bx, weighted_by, weighted_bz, weight_sum
      integer(I4P)              :: b, i, j, k
      real(R8P)                 :: weight, wx, wy, wz

      weighted_bx = 0.0_R8P ; weighted_by = 0.0_R8P ; weighted_bz = 0.0_R8P ; weight_sum = 0.0_R8P
      !$acc parallel loop collapse(4) DEVICEVAR(x_cell_gpu,y_cell_gpu,z_cell_gpu,dxyz_gpu,q_gpu) &
      !$acc& firstprivate(ni,nj,nk,blocks_number,center_x,center_y,center_z)                     &
      !$acc& private(wx,wy,wz,weight) reduction(+:weighted_bx,weighted_by,weighted_bz,weight_sum)
      !$omp OMPLOOP collapse(4) DEVICEPTR(x_cell_gpu,y_cell_gpu,z_cell_gpu,dxyz_gpu,q_gpu)        &
      !$omp& firstprivate(ni,nj,nk,blocks_number,center_x,center_y,center_z)                      &
      !$omp& private(wx,wy,wz,weight) reduction(+:weighted_bx,weighted_by,weighted_bz,weight_sum)
      do k = 1, nk
         do j = 1, nj
            do i = 1, ni
               do b = 1, blocks_number
                  wx = max(0.0_R8P, 1.0_R8P - abs(x_cell_gpu(b,i) - center_x) / dxyz_gpu(b,1))
                  wy = max(0.0_R8P, 1.0_R8P - abs(y_cell_gpu(b,j) - center_y) / dxyz_gpu(b,2))
                  wz = max(0.0_R8P, 1.0_R8P - abs(z_cell_gpu(b,k) - center_z) / dxyz_gpu(b,3))
                  weight = wx * wy * wz
                  if (weight > 0.0_R8P) then
                     weighted_bx = weighted_bx + weight * q_gpu(b,i,j,k,VAR_BX)
                     weighted_by = weighted_by + weight * q_gpu(b,i,j,k,VAR_BY)
                     weighted_bz = weighted_bz + weight * q_gpu(b,i,j,k,VAR_BZ)
                     weight_sum = weight_sum + weight
                  endif
               enddo
            enddo
         enddo
      enddo
      endsubroutine compute_magnetic_field_at_center_domain_interp_dev_kernel

      subroutine compute_magnetic_field_at_center_domain_sample_dev_kernel(b_ref, i_ref, j_ref, k_ref, ngc, q_gpu, bx, by, bz)
      integer(I4P), intent(in)  :: b_ref, i_ref, j_ref, k_ref, ngc
      real(R8P),    intent(in)  :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
      real(R8P),    intent(out) :: bx, by, bz
      integer(I4P)              :: one

      bx = 0.0_R8P ; by = 0.0_R8P ; bz = 0.0_R8P
      !$acc parallel loop independent DEVICEVAR(q_gpu) private(one) reduction(+:bx,by,bz)
      !$omp OMPLOOP DEVICEPTR(q_gpu) private(one) reduction(+:bx,by,bz)
      do one = 1, 1
         bx = q_gpu(b_ref,i_ref,j_ref,k_ref,VAR_BX)
         by = q_gpu(b_ref,i_ref,j_ref,k_ref,VAR_BY)
         bz = q_gpu(b_ref,i_ref,j_ref,k_ref,VAR_BZ)
      enddo
      endsubroutine compute_magnetic_field_at_center_domain_sample_dev_kernel
   endsubroutine compute_magnetic_field_at_center_domain

   subroutine compute_max_divergence_outside_absorbing_layers(self, hs, max_div_D, max_div_B, max_div_J)
   !< Host divergence maxima excluding ghost cells, absorbing layers and any cell whose centered-divergence stencil
   !< intersects them, from the host `divergence` array. CPU twin of the same name (prism_cpu_object); the device
   !< counterpart used during the run is compute_max_divergence.
   implicit none
   class(prism_fnl_object), intent(in)  :: self      !< The equation.
   integer(I4P),            intent(in)  :: hs        !< Half stencil of the divergence operator.
   real(R8P),               intent(out) :: max_div_D !< Max |div(D)| (|div(D)-rho| for PIC).
   real(R8P),               intent(out) :: max_div_B !< Max |div(B)|.
   real(R8P),               intent(out) :: max_div_J !< Max |div(J)|.
   real(R8P)                            :: max_div(3) !< The three maxima, reduced together.
   integer(I4P)                         :: b, lo_i, hi_i, lo_j, hi_j, lo_k, hi_k, rho_ivar

   max_div_D = 0._R8P
   max_div_B = 0._R8P
   max_div_J = 0._R8P
   rho_ivar = self%nv
   do b = 1, self%blocks_number
      lo_i = 1_I4P ; hi_i = self%ni
      lo_j = 1_I4P ; hi_j = self%nj
      lo_k = 1_I4P ; hi_k = self%nk
      if (allocated(self%fWLayer%ni_fWL)) then
         call exclude_face(lo=lo_i, hi=hi_i, face_first=self%fWLayer%ni_fWL(1,b,PML_FACE_X_M), &
                           face_last=self%fWLayer%ni_fWL(2,b,PML_FACE_X_M), is_minus=.true.)
         call exclude_face(lo=lo_i, hi=hi_i, face_first=self%fWLayer%ni_fWL(1,b,PML_FACE_X_P), &
                           face_last=self%fWLayer%ni_fWL(2,b,PML_FACE_X_P), is_minus=.false.)
         call exclude_face(lo=lo_j, hi=hi_j, face_first=self%fWLayer%nj_fWL(1,b,PML_FACE_Y_M), &
                           face_last=self%fWLayer%nj_fWL(2,b,PML_FACE_Y_M), is_minus=.true.)
         call exclude_face(lo=lo_j, hi=hi_j, face_first=self%fWLayer%nj_fWL(1,b,PML_FACE_Y_P), &
                           face_last=self%fWLayer%nj_fWL(2,b,PML_FACE_Y_P), is_minus=.false.)
         call exclude_face(lo=lo_k, hi=hi_k, face_first=self%fWLayer%nk_fWL(1,b,PML_FACE_Z_M), &
                           face_last=self%fWLayer%nk_fWL(2,b,PML_FACE_Z_M), is_minus=.true.)
         call exclude_face(lo=lo_k, hi=hi_k, face_first=self%fWLayer%nk_fWL(1,b,PML_FACE_Z_P), &
                           face_last=self%fWLayer%nk_fWL(2,b,PML_FACE_Z_P), is_minus=.false.)
      endif
      if (allocated(self%pml%ni_pml)) then
         call exclude_face(lo=lo_i, hi=hi_i, face_first=self%pml%ni_pml(1,b,PML_FACE_X_M), &
                           face_last=self%pml%ni_pml(2,b,PML_FACE_X_M), is_minus=.true.)
         call exclude_face(lo=lo_i, hi=hi_i, face_first=self%pml%ni_pml(1,b,PML_FACE_X_P), &
                           face_last=self%pml%ni_pml(2,b,PML_FACE_X_P), is_minus=.false.)
         call exclude_face(lo=lo_j, hi=hi_j, face_first=self%pml%nj_pml(1,b,PML_FACE_Y_M), &
                           face_last=self%pml%nj_pml(2,b,PML_FACE_Y_M), is_minus=.true.)
         call exclude_face(lo=lo_j, hi=hi_j, face_first=self%pml%nj_pml(1,b,PML_FACE_Y_P), &
                           face_last=self%pml%nj_pml(2,b,PML_FACE_Y_P), is_minus=.false.)
         call exclude_face(lo=lo_k, hi=hi_k, face_first=self%pml%nk_pml(1,b,PML_FACE_Z_M), &
                           face_last=self%pml%nk_pml(2,b,PML_FACE_Z_M), is_minus=.true.)
         call exclude_face(lo=lo_k, hi=hi_k, face_first=self%pml%nk_pml(1,b,PML_FACE_Z_P), &
                           face_last=self%pml%nk_pml(2,b,PML_FACE_Z_P), is_minus=.false.)
      endif
      if (lo_i > hi_i .or. lo_j > hi_j .or. lo_k > hi_k) cycle
      if (is_pic_model(self%physics%physical_model)) then
         ! in PIC runs rho is the last state variable: the electric constraint monitor is max|div(D) - rho|
         max_div_D = max(max_div_D, maxval(abs(self%divergence(1,lo_i:hi_i,lo_j:hi_j,lo_k:hi_k,b:b) - &
                                               self%q(rho_ivar,lo_i:hi_i,lo_j:hi_j,lo_k:hi_k,b:b))))
      else
         max_div_D = max(max_div_D, maxval(abs(self%divergence(1,lo_i:hi_i,lo_j:hi_j,lo_k:hi_k,b:b))))
      endif
      max_div_B = max(max_div_B, maxval(abs(self%divergence(2,lo_i:hi_i,lo_j:hi_j,lo_k:hi_k,b:b))))
      max_div_J = max(max_div_J, maxval(abs(self%divergence(3,lo_i:hi_i,lo_j:hi_j,lo_k:hi_k,b:b))))
   enddo
   ! one reduction for the three maxima (issue #112 A4)
   max_div = [max_div_D, max_div_B, max_div_J]
   call MPI_ALLREDUCE(MPI_IN_PLACE, max_div, 3, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)
   if (mpih%error /= MPI_SUCCESS) call mpih%error_stop(msg=': failed to reduce the divergence diagnostics')
   max_div_D = max_div(1) ; max_div_B = max_div(2) ; max_div_J = max_div(3)
   contains
      pure subroutine exclude_face(lo, hi, face_first, face_last, is_minus)
      !< Shrink a 1D window so that no retained cell uses a centered stencil intersecting the layer face.
      integer(I4P), intent(inout) :: lo, hi
      integer(I4P), intent(in)    :: face_first, face_last
      logical,      intent(in)    :: is_minus
      if (face_first <= 0_I4P .or. face_last <= 0_I4P) return
      if (is_minus) then
         lo = max(lo, face_last + hs + 1_I4P)
      else
         hi = min(hi, face_first - hs - 1_I4P)
      endif
      endsubroutine exclude_face
   endsubroutine compute_max_divergence_outside_absorbing_layers

   subroutine compute_max_divergence(self)
   !< Compute maximum divergence.
   implicit none
   class(prism_fnl_object), intent(inout) :: self           !< The equation.
   real(R8P)                              :: max_div(3)     !< Maximum divergence.
   integer(I4P), allocatable              :: valid_lo_i(:), valid_hi_i(:) !< Valid diagnostic i-window per block.
   integer(I4P), allocatable              :: valid_lo_j(:), valid_hi_j(:) !< Valid diagnostic j-window per block.
   integer(I4P), allocatable              :: valid_lo_k(:), valid_hi_k(:) !< Valid diagnostic k-window per block.
   integer(I4P)                           :: rho_ivar       !< Charge-density slot for PIC, appended at the end of q.
   integer(I4P)                           :: use_rho        !< Integerized PIC flag for OpenACC firstprivate handling.
   integer(I4P)                           :: b              !< Block counter.

   allocate(valid_lo_i(1:self%blocks_number), valid_hi_i(1:self%blocks_number), &
            valid_lo_j(1:self%blocks_number), valid_hi_j(1:self%blocks_number), &
            valid_lo_k(1:self%blocks_number), valid_hi_k(1:self%blocks_number))
   valid_lo_i = 1_I4P ; valid_hi_i = self%ni
   valid_lo_j = 1_I4P ; valid_hi_j = self%nj
   valid_lo_k = 1_I4P ; valid_hi_k = self%nk
   do b = 1, self%blocks_number
      if (allocated(self%fWLayer%ni_fWL)) then
         call exclude_stencil_contaminated_face(lo=valid_lo_i(b), hi=valid_hi_i(b), &
                                                face_first=self%fWLayer%ni_fWL(1,b,PML_FACE_X_M), &
                                                face_last=self%fWLayer%ni_fWL(2,b,PML_FACE_X_M), is_minus=.true., &
                                                hs=self%fdv_half_stencils(1))
         call exclude_stencil_contaminated_face(lo=valid_lo_i(b), hi=valid_hi_i(b), &
                                                face_first=self%fWLayer%ni_fWL(1,b,PML_FACE_X_P), &
                                                face_last=self%fWLayer%ni_fWL(2,b,PML_FACE_X_P), is_minus=.false., &
                                                hs=self%fdv_half_stencils(1))
         call exclude_stencil_contaminated_face(lo=valid_lo_j(b), hi=valid_hi_j(b), &
                                                face_first=self%fWLayer%nj_fWL(1,b,PML_FACE_Y_M), &
                                                face_last=self%fWLayer%nj_fWL(2,b,PML_FACE_Y_M), is_minus=.true., &
                                                hs=self%fdv_half_stencils(1))
         call exclude_stencil_contaminated_face(lo=valid_lo_j(b), hi=valid_hi_j(b), &
                                                face_first=self%fWLayer%nj_fWL(1,b,PML_FACE_Y_P), &
                                                face_last=self%fWLayer%nj_fWL(2,b,PML_FACE_Y_P), is_minus=.false., &
                                                hs=self%fdv_half_stencils(1))
         call exclude_stencil_contaminated_face(lo=valid_lo_k(b), hi=valid_hi_k(b), &
                                                face_first=self%fWLayer%nk_fWL(1,b,PML_FACE_Z_M), &
                                                face_last=self%fWLayer%nk_fWL(2,b,PML_FACE_Z_M), is_minus=.true., &
                                                hs=self%fdv_half_stencils(1))
         call exclude_stencil_contaminated_face(lo=valid_lo_k(b), hi=valid_hi_k(b), &
                                                face_first=self%fWLayer%nk_fWL(1,b,PML_FACE_Z_P), &
                                                face_last=self%fWLayer%nk_fWL(2,b,PML_FACE_Z_P), is_minus=.false., &
                                                hs=self%fdv_half_stencils(1))
      endif
      if (allocated(self%pml%ni_pml)) then
         call exclude_stencil_contaminated_face(lo=valid_lo_i(b), hi=valid_hi_i(b), &
                                                face_first=self%pml%ni_pml(1,b,PML_FACE_X_M), &
                                                face_last=self%pml%ni_pml(2,b,PML_FACE_X_M), is_minus=.true., &
                                                hs=self%fdv_half_stencils(1))
         call exclude_stencil_contaminated_face(lo=valid_lo_i(b), hi=valid_hi_i(b), &
                                                face_first=self%pml%ni_pml(1,b,PML_FACE_X_P), &
                                                face_last=self%pml%ni_pml(2,b,PML_FACE_X_P), is_minus=.false., &
                                                hs=self%fdv_half_stencils(1))
         call exclude_stencil_contaminated_face(lo=valid_lo_j(b), hi=valid_hi_j(b), &
                                                face_first=self%pml%nj_pml(1,b,PML_FACE_Y_M), &
                                                face_last=self%pml%nj_pml(2,b,PML_FACE_Y_M), is_minus=.true., &
                                                hs=self%fdv_half_stencils(1))
         call exclude_stencil_contaminated_face(lo=valid_lo_j(b), hi=valid_hi_j(b), &
                                                face_first=self%pml%nj_pml(1,b,PML_FACE_Y_P), &
                                                face_last=self%pml%nj_pml(2,b,PML_FACE_Y_P), is_minus=.false., &
                                                hs=self%fdv_half_stencils(1))
         call exclude_stencil_contaminated_face(lo=valid_lo_k(b), hi=valid_hi_k(b), &
                                                face_first=self%pml%nk_pml(1,b,PML_FACE_Z_M), &
                                                face_last=self%pml%nk_pml(2,b,PML_FACE_Z_M), is_minus=.true., &
                                                hs=self%fdv_half_stencils(1))
         call exclude_stencil_contaminated_face(lo=valid_lo_k(b), hi=valid_hi_k(b), &
                                                face_first=self%pml%nk_pml(1,b,PML_FACE_Z_P), &
                                                face_last=self%pml%nk_pml(2,b,PML_FACE_Z_P), is_minus=.false., &
                                                hs=self%fdv_half_stencils(1))
      endif
   enddo
   rho_ivar = self%nv
   use_rho = 0_I4P
   if (is_pic_model(self%physics%physical_model)) use_rho = 1_I4P

	call compute_max_divergence_dev_kernel(ni            = self%ni                  ,&
                                          nj            = self%nj                  ,&
                                          nk            = self%nk                  ,&
                                          blocks_number = self%blocks_number       ,&
														ngc           = self%ngc                 ,&
                                          var_jx        = self%physics%var_jx      ,&
                                          var_jy        = self%physics%var_jy      ,&
                                          var_jz        = self%physics%var_jz      ,&
                                          rho_ivar      = rho_ivar                 ,&
                                          use_rho       = use_rho                  ,&
                                          s1            = self%fdv_half_stencils(1),&
                                          valid_lo_i    = valid_lo_i               ,&
                                          valid_hi_i    = valid_hi_i               ,&
                                          valid_lo_j    = valid_lo_j               ,&
                                          valid_hi_j    = valid_hi_j               ,&
                                          valid_lo_k    = valid_lo_k               ,&
                                          valid_hi_k    = valid_hi_k               ,&
                                          dxyz_gpu      = self%field_fnl%dxyz_gpu  ,&
                                          q_gpu         = self%q_gpu               ,&
                                          max_div       = max_div)
   deallocate(valid_lo_i, valid_hi_i, valid_lo_j, valid_hi_j, valid_lo_k, valid_hi_k)

   call MPI_ALLREDUCE(MPI_IN_PLACE, max_div, 3, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)
   if (mpih%error /= MPI_SUCCESS) call mpih%error_stop(msg=': failed to reduce divergence diagnostics')
	self%max_divergence_D = max_div(1)
	self%max_divergence_B = max_div(2)
	self%max_divergence_J = max_div(3)
   contains
      pure subroutine exclude_stencil_contaminated_face(lo, hi, face_first, face_last, is_minus, hs)
      !< Shrink a 1D diagnostic window so that no retained cell uses a centered
      !< divergence stencil intersecting the selected absorbing layer face.
      implicit none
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

      subroutine compute_max_divergence_dev_kernel(ni, nj, nk, blocks_number, ngc,                       &
                                                   var_Jx, var_Jy, var_Jz, rho_ivar, use_rho, s1,        &
                                                   valid_lo_i, valid_hi_i, valid_lo_j, valid_hi_j,       &
                                                   valid_lo_k, valid_hi_k,                               &
                                                   dxyz_gpu, q_gpu, max_div)
		!< Compute maximum divergence of D, B and J fields, device kernel.
      implicit none
		integer(I4P), intent(in)  :: ni, nj, nk, blocks_number, ngc        !< Grids dimensions.
		integer(I4P), intent(in)  :: var_Jx, var_Jy, var_Jz                !< Current variables indices.
		integer(I4P), intent(in)  :: rho_ivar                              !< Charge-density slot for PIC.
		integer(I4P), intent(in)  :: use_rho                               !< Integerized PIC flag.
		integer(I4P), intent(in)  :: s1                                    !< FDV half stencil.
		integer(I4P), intent(in)  :: valid_lo_i(1:), valid_hi_i(1:)        !< Valid diagnostic i-window per block.
		integer(I4P), intent(in)  :: valid_lo_j(1:), valid_hi_j(1:)        !< Valid diagnostic j-window per block.
		integer(I4P), intent(in)  :: valid_lo_k(1:), valid_hi_k(1:)        !< Valid diagnostic k-window per block.
		real(R8P),    intent(in)  :: dxyz_gpu(1:,1:)                       !< Delta cells GPU [nb,3].
		real(R8P),    intent(in)  :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)     !< Conservative variables.
		real(R8P),    intent(out) :: max_div(3)                            !< Maximum divergence of D, B and J fields.
		! Stencil buffers MUST have compile-time-constant bounds (GIDEON_S_MAX), like the
		! residual kernels: runtime-sized (automatic) private arrays inside the acc
		! collapse(4) region are mis-privatized by nvfortran -- scheduling-dependent
		! garbage that grows with gang count (issue #22 F1: the divergence history read
		! O(1e3) on a bit-perfect solution, nondeterministically, above ~32 blocks).
		real(R8P)                 :: divergenceD, divergenceB, divergenceJ !< Divergence of D, B and J fields.
		real(R8P)                 :: max_divD, max_divB, max_divJ			 !< Maximum divergence of D, B and J fields.
		real(R8P)                 :: dxyz_b(3) !< Per-block deltas, PRIVATE copy (no strided-section temp: issue #22 F1-bis).
		integer(I4P)              :: i,j,k,b,s                             !< Counter.

		max_divD = 0.0_R8P
		max_divB = 0.0_R8P
		max_divJ = 0.0_R8P
		!$acc parallel loop independent gang vector collapse(4) DEVICEVAR(dxyz_gpu,q_gpu) &
      !$acc& copyin(valid_lo_i,valid_hi_i,valid_lo_j,valid_hi_j,valid_lo_k,valid_hi_k)                &
	   !$acc& firstprivate(var_jx,var_jy,var_jz,rho_ivar,use_rho,s1)                             &
	   !$acc& private(divergenceD,divergenceB,divergenceJ,dxyz_b) &
		!$acc& reduction(max: max_divD, max_divB, max_divJ)
		!$omp OMPLOOP collapse(4) DEVICEPTR(dxyz_gpu,q_gpu) &
      !$omp& map(to:valid_lo_i,valid_hi_i,valid_lo_j,valid_hi_j,valid_lo_k,valid_hi_k)                &
	   !$omp& firstprivate(var_jx,var_jy,var_jz,rho_ivar,use_rho,s1)                             &
	   !$omp& private(divergenceD,divergenceB,divergenceJ,dxyz_b) &
		!$omp& reduction(max: max_divD, max_divB, max_divJ)
	   do k=1,nk
	   do j=1,nj
	   do i=1,ni
	   do b=1,blocks_number
	      dxyz_b(1) = dxyz_gpu(b,1) ; dxyz_b(2) = dxyz_gpu(b,2) ; dxyz_b(3) = dxyz_gpu(b,3)
	      ! Buffer-free divergences (issue #22 F1-bis): the former private stencil
         ! buffers of this CONTAINED kernel were mis-privatized by nvfortran even
         ! with constant bounds (threads bled each other's fills: div(J) tracked
         ! div(D) with J identically zero, nondeterministically, seam-only because
         ! zero planes are race-invisible on the uniform cases). Scalars only:
         ! pair-form FD_D1 accumulation, no arrays, no callees.
         divergenceD = 0._R8P
         divergenceB = 0._R8P
         divergenceJ = 0._R8P
         !$acc loop seq
         do s=1, s1
            divergenceD = divergenceD + FD_D1(s,s1)*((q_gpu(b,i+s,j,k,VAR_DX) - q_gpu(b,i-s,j,k,VAR_DX))/dxyz_b(1)  &
                                                    + (q_gpu(b,i,j+s,k,VAR_DY) - q_gpu(b,i,j-s,k,VAR_DY))/dxyz_b(2)  &
                                                    + (q_gpu(b,i,j,k+s,VAR_DZ) - q_gpu(b,i,j,k-s,VAR_DZ))/dxyz_b(3))
            divergenceB = divergenceB + FD_D1(s,s1)*((q_gpu(b,i+s,j,k,VAR_BX) - q_gpu(b,i-s,j,k,VAR_BX))/dxyz_b(1)  &
                                                    + (q_gpu(b,i,j+s,k,VAR_BY) - q_gpu(b,i,j-s,k,VAR_BY))/dxyz_b(2)  &
                                                    + (q_gpu(b,i,j,k+s,VAR_BZ) - q_gpu(b,i,j,k-s,VAR_BZ))/dxyz_b(3))
            divergenceJ = divergenceJ + FD_D1(s,s1)*((q_gpu(b,i+s,j,k,var_Jx) - q_gpu(b,i-s,j,k,var_Jx))/dxyz_b(1)  &
                                                    + (q_gpu(b,i,j+s,k,var_Jy) - q_gpu(b,i,j-s,k,var_Jy))/dxyz_b(2)  &
                                                    + (q_gpu(b,i,j,k+s,var_Jz) - q_gpu(b,i,j,k-s,var_Jz))/dxyz_b(3))
         enddo
         if (use_rho /= 0_I4P) divergenceD = divergenceD - q_gpu(b,i,j,k,rho_ivar)
	         ! Absorbing-layer skin exclusion (CPU-parity): only cells outside fWLayer/PML
	         ! whose centered-divergence stencil cannot touch those layers contribute.
	         if (i >= valid_lo_i(b) .and. i <= valid_hi_i(b) .and. &
               j >= valid_lo_j(b) .and. j <= valid_hi_j(b) .and. &
               k >= valid_lo_k(b) .and. k <= valid_hi_k(b)) then
	            max_divD = max(max_divD, abs(divergenceD))
	            max_divB = max(max_divB, abs(divergenceB))
	            max_divJ = max(max_divJ, abs(divergenceJ))
         endif
      enddo
      enddo
      enddo
      enddo
		max_div(1) = max_divD
		max_div(2) = max_divB
		max_div(3) = max_divJ
		endsubroutine compute_max_divergence_dev_kernel
	endsubroutine compute_max_divergence

endmodule adam_prism_fnl_object
