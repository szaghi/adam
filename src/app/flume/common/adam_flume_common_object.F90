!< ADAM, FLUME common object: data and methods shared by all backends.
module adam_flume_common_object
!< ADAM, FLUME common object: data and methods shared by all backends.
!<
!< `flume_common_object` extends the library `realm_object` (which owns grid, tree, field, maps, IO, AMR, IB, RK and
!< WENO objects) with the FLUME physics layer. The backends (`flume_cpu_object`, `flume_fnl_object`) extend it and
!< implement the forest contract. Initialization order (issue #35, section 6.1): IO, numerics, physics (decides nv),
!< blocks budget with the real per-block fields count, realm, BCs (before the first map build, so periodicity is seen
!< by the tree), time, IC, diagnostics, fields allocation, uniform refinement.

! ADAM classes, libraries, parameters
use :: adam_amr_object,               only : amr_marker_object, AMR_DELTA_T_MAX, AMR_DELTA_T_X, AMR_DELTA_T_Y, AMR_DELTA_T_Z, &
                                             AMR_GEO, AMR_GEO_PRIMITIVE_BOX, AMR_GEO_SOLID, AMR_GEO_STL, AMR_GRAD, &
                                             AMR_JEANS, AMR_KOLMOGOROV, AMR_LOHNER, AMR_TV, AMR_USER, prolongation_name
use :: adam_amr_criterion_object,     only : amr_criterion_object, amr_criterion_pointer
use :: gideon,                        only : gideon_fd_d1_c
use :: adam_flux_register_object,     only : face_tangential_ratios, flux_register_object, reflux_cell_destination,       &
                                             reflux_cell_residuals,                                                       &
                                             restrict_fine_face_to_quadrant, SEAM_KIND_INTER_REALM, SEAM_KIND_INTRA_REALM_AMR
use :: adam_parameters,               only : AMR_PROLONGATION_CONSERVATIVE, TO_BE_DEREFINED, TO_BE_REFINED, TO_NOT_TOUCH
use :: adam_elliptic_object,          only : ELISHA_PATH_AUTO, ELISHA_PATH_HIERARCHICAL, ELISHA_PATH_SPECTRAL, &
                                             MG_SEAM_GHOST_SCALE
use :: adam_maps_object,              only : face_axis_sign, maps_object
use :: adam_realm_object,             only : realm_object
use :: adam_turbulence_object,        only : turbulence_object
use :: adam_tree_object,              only : NODE_BOUNDARY_CONDITION, NODE_STANDARD
use :: adam_tree_node_object,         only : tree_node_object
use :: adam_grid_object,              only : grid_object
use :: adam_ib_points_object,         only : ib_points_object
use :: adam_flume_silw_euler_library, only : silw_euler_ghost
use :: adam_flume_silw_ns_library,    only : ns_isothermal_wall, ns_ghost_primitive, HXX, HYY, HZZ, HXY, HXZ, HYZ
use :: adam_ib_object,                only : BCS_ISOTHERMAL
use :: adam_ib_points_object,         only : FUN_P0, FUN_Q0, FUN_DT1, FUN_DT2, FUNV_DN, FUNV_NN, FUNV_T1T1, &
                                             FUNV_T2T2, FUNV_NT1, FUNV_NT2, FUNV_T1T2
use :: adam_flume_dissipation_object, only : VISCOSITY_LAW_CONSTANT
use :: adam_ib_silw_library, only : SILW_EXTRAP_LINEAR, SILW_EXTRAP_MR_WENO, SILW_EXTRAP_HYBRID
use :: adam_stepper_object,           only : stepper_stored_fields, RK_1, RK_2, RK_SSP_11, RK_SSP_22
! ADAM singleton objects
use :: adam_ini_library, only : ini_check, ini_count_sections, ini_get
use :: adam_mpih_global,              only : mpih
! FLUME modules
use :: adam_flume_bc_object,          only : BC_HYDROSTATIC, BC_WALL_INVISCID, BC_WALL_ISOTHERMAL, BC_WALL_NOSLIP, &
                                             flume_bc_object
use :: adam_flume_hevi_object,        only : HEVI_NK_MAX
use :: adam_flume_diagnostics_object, only : flume_diagnostics_object
use :: adam_flume_polar_diag_object,  only : flume_polar_diag_object
use :: adam_flume_dissipation_library, only : temperature_law
use :: adam_flume_kolmogorov_library,  only : kolmogorov_block_max
use :: adam_flume_forcing_object,      only : flume_forcing_object
use :: adam_flume_eos_tables_library, only : eos_tables_exponents, eos_tables_segments
use :: adam_flume_euler_library,      only : conservative_to_auxiliary
use :: adam_flume_euler_baro_library, only : conservative_to_auxiliary_baro=>conservative_to_auxiliary
use :: adam_flume_euler_iso_library,  only : conservative_to_auxiliary_iso=>conservative_to_auxiliary
use :: adam_flume_euler_de_library,   only : conservative_to_auxiliary_de=>conservative_to_auxiliary
use :: adam_flume_euler_ps_library,   only : conservative_to_auxiliary_ps=>conservative_to_auxiliary
use :: adam_flume_euler_de_ps_library, only : conservative_to_auxiliary_de_ps=>conservative_to_auxiliary
use :: adam_flume_gravity_object,     only : POISSON_SOLVER_FFT, POISSON_SOLVER_MULTIGRID
use :: adam_flume_ic_object,          only : flume_ic_object
use :: adam_flume_numerics_object,    only : flume_numerics_object
use :: adam_flume_mhd_library,        only : mhd_conservative_to_auxiliary, mhd_eglm_conservative_to_auxiliary
use :: adam_flume_mhd_baro_library,   only : mhd_conservative_to_auxiliary_baro=>mhd_conservative_to_auxiliary
use :: adam_flume_mhd_iso_library,    only : mhd_conservative_to_auxiliary_iso=>mhd_conservative_to_auxiliary
use :: adam_flume_parameters,         only : EOS_IDEAL, has_entropy, is_hydrodynamic, has_inert_energy, has_mixed_glm, GLM_CH_CHECK_ERROR, &
                                             IA_BX, IA_BY, IA_BZ, IA_P,                                               &
                                             IA_R, IA_S, &
                                             IQ_BX, IQ_BY, IQ_BZ, IQ_R, IQ_RE, IQ_RU, IQ_RV, IQ_RW, IQ_S, MODEL_EULER,   &
                                             MODEL_EULER_DE, &
                                             MODEL_EULER_PS, MODEL_EULER_DE_PS, MODEL_EULER_ISO, MODEL_EULER_BARO, NS_MAX, &
                                             NV_AUX, NV_EULER, &
                                             MODEL_MHD, MODEL_MHD_EGLM, MODEL_MHD_GLM,            &
                                             MODEL_MHD_ISO, MODEL_MHD_GLM_ISO, MODEL_MHD_BARO, MODEL_MHD_GLM_BARO, S_MAX, &
                                             IQ_PSI, POSITIVITY_LIMITER_CELL, POSITIVITY_LIMITER_KAPPA,               &
                                             RECON_PRIMITIVE, RIEMANN_SOLVER_HLL,                                     &
                                             RIEMANN_SOLVER_HLLC, RIEMANN_SOLVER_HLLC_APC,                            &
                                             RIEMANN_SOLVER_HLLC_THORNBER, RIEMANN_SOLVER_HLLD, RIEMANN_SOLVER_LLF,   &
                                             REFLUX_POLICY_TROUBLED, SCHEME_SPACE_WENO, SCHEME_SPACE_WENO_RIEMANN
use :: adam_weno_object,              only : WENO_TENO_5, WENO_TENO_6, WENO_U_5, WENO_WEIGHTS_SI
use :: adam_flume_physics_object,     only : flume_physics_object
use :: adam_flume_reference_object,   only : flume_reference_object
use :: adam_flume_sensor_library,     only : compute_sensor_fields, sensor_inverse_range, sensor_range, NV_SENSOR, SENSOR_NAME
use :: adam_flume_sinks_object,       only : flume_sinks_object
use :: adam_flume_time_object,        only : flume_time_object
use :: adam_flume_wall_model_library, only : sample_cells, wall_coupling_viscosity, wall_model_solve, wall_model_solve_inverse, wall_model_solve_pressure, &
                                         wall_model_solve_convective, WM_CONV_CELLS
! third party modules
use :: finer,                         only : file_ini
use :: fundal,                        only : dev_alloc, dev_free, dev_memcpy_from_device, dev_memcpy_to_device
use :: motion,                        only : xh5f_file_object
use :: mpi
use :: penf,                          only : I4P, I8P, R8P, str, strz
use :: selah,                         only : additive_splitting, box, box_interior, stepper, FORM_SPLITTING,          &
                                             OPERATOR_FIELD, OPERATOR_FLOW, SCHEME_LIE, SCHEME_STRANG
use :: stringifor,                    only : string

implicit none
private
public :: flume_common_object
public :: equilibrium_seam_face
public :: regrid_phases_t
public :: ib_cut_spacing
public :: reflux_positivity_theta
public :: seam_skin_cell

character(len=11), parameter :: SCHEME_TIME_TAG="runge_kutta" !< Time-integration family tag (forest admissibility).
character(len=4),  parameter :: MHD_DERIVED_NAME(4)=['pt  ', 'beta', 'bmag', 'divb'] !< MHD derived fields names.

type :: equilibrium_seam_face
   !< The equilibrium's flux mismatch of one register face, `F_coarse - F_fine_sum` per skin cell (issue #73, M7-G2b).
   real(R8P), allocatable :: d(:,:) !< Mismatch [nv, nface_cells].
endtype equilibrium_seam_face

type :: regrid_phases_t
   !< The state of one runtime regrid across its phases, `regrid_begin/mark/apply/end_forest` (issue #110): a
   !< single-realm regrid runs them in a row (`regrid_forest`), a multi-realm forest one realm after the other.
   logical      :: active=.false.  !< The cadence asks for a regrid at this step.
   logical      :: marked=.false.  !< The realm marked its blocks (and refreshed its ghosts) in the current sweep.
   integer(I4P) :: sweeps=0_I4P    !< Sweeps that changed the grid.
   integer(I4P) :: refined=0_I4P   !< Blocks refined over the sweeps (replicated tree).
   integer(I4P) :: coarsened=0_I4P !< Families of children merged into their parent.
   integer(I4P) :: blocks=0_I4P    !< Blocks of this rank before the regrid.
   real(R8P)    :: seconds=0._R8P  !< Wall time at the start of the regrid (the FNL log).
endtype regrid_phases_t

type, extends(realm_object) :: flume_common_object
   !< FLUME common object: data and methods shared by all backends.
   ! AMR
   logical                        :: amr_locked_=.false. !< Runtime AMR locked after initialization.
   type(regrid_phases_t)          :: regrid_phase        !< The state of the current runtime regrid (issue #110).
   type(equilibrium_seam_face), allocatable :: seam_e(:) !< The equilibrium's 2:1 flux mismatch per register face (#73).
   type(amr_criterion_pointer), allocatable :: amr_criteria(:) !< Registered refinement criteria (issue #110, P4).
   type(amr_criterion_pointer), allocatable :: amr_marker_list(:) !< The `[amr_marker_N]` criteria, in input order:
                                                                  !< built-in and registered (issue #110, P4.2).
   ! immersed solids
   type(maps_object)              :: ib_maps             !< The ghost maps restricted to the cells the eikonal sweeps read
                                                         !< (#156 L2): ghost layer 1 next to a solid cell, on a block face.
   integer(I4P)                   :: ib_maps_generation=0_I4P !< Builds of ib_maps so far (a backend copy follows it).
   logical                        :: silw_auto=.false.   !< The sharp closure is the default's (`auto`, #178 3.4): its
                                                         !< point sets are built tolerant until the first stage, where
                                                         !< an incomplete set falls back to `legacy` (silw_check_points).
   logical                        :: silw_checked=.false. !< The first stage's check ran.
   type(ib_points_object)         :: ib_points           !< Point sets of the sharp closure (issue #178): built with phi
                                                         !< with `[solids] closure = silw` (3.1), or when
                                                         !< `ADAM_IB_POINTS_REPORT` is set (1.3).
   integer(I8P)                   :: silw_fallbacks=0_I8P !< Ghost points the sharp closure filled with the wall state
                                                         !< only (an inadmissible extrapolated state), since the start.
   logical, allocatable           :: silw_closed(:)      !< Solids whose wall faces E1 corrects: those not cut by a
                                                         !< non-periodic domain face (#178 3.6; found at the first stage).
   real(R8P),    allocatable      :: ib_frac(:,:,:,:)    !< Fluid fractions of the interior cells (#178 5.1, with the
                                                         !< conservation monitors) [ni, nj, nk, blocks].
   logical                        :: ib_frac_exact=.true. !< The fractions are exact (no FOSSIL surface).
   real(R8P),    allocatable      :: ib_leak(:)          !< L_h: the mass the wall faces let into each solid since the
                                                         !< start, this rank's share (#178 5.1).
   real(R8P)                      :: ib_outflow=0._R8P   !< Mass out of the domain faces next to fluid since the start,
                                                         !< this rank's share (#178 5.1).
   real(R8P)                      :: ib_mass0(2)=0._R8P  !< Fraction-weighted and staircase fluid mass at the start.
   integer(I4P)                   :: ib_monitor_unit=0_I4P !< Unit of the monitors' history (rank 0).
   logical                        :: ib_monitor_started=.false. !< The monitors have their references (#178 5.1).
   real(R8P)                      :: silw_defect_max=0._R8P !< Largest relative wall defect |R| / S of the mass
                                                           !< flux corrected by the conservative wall fluxes (#178 3.6).
   integer(I4P), allocatable      :: silw_report_steps(:) !< Steps at which the fills are written per ghost point
                                                         !< (`ADAM_SILW_SWITCH_STEPS`, comma-separated; #178 3.9).
   integer(I4P)                   :: silw_report_done=-1  !< The last step written.
   integer(I8P)                   :: silw_switches=0_I8P  !< Ghost-point fills where `silw_extrapolation = hybrid` took
                                                         !< the nonlinear weights (the TENO indicator fired), since the
                                                         !< start (issue #178 3.5).
   ! IO
   logical                        :: save_auxiliary_fields=.false. !< Save the auxiliary variables with the fields.
   ! GLM and div(B) monitors
   real(R8P)                      :: glm_speed_reported=0._R8P !< Largest wave speed above c_h reported so far.
   real(R8P)                      :: divb_reported=0._R8P      !< Largest monitored measure above divb_tol reported so far.
   integer(I4P),      allocatable :: divb_seam(:,:)            !< Seam faces flags of the div(B) history [nb, 6].
   ! fields data
   real(R8P),         allocatable :: q(:,:,:,:,:)        !< Conservative variables [nv, 1-ngc:ni+ngc, ..., nb].
   real(R8P),         allocatable :: dq(:,:,:,:,:)       !< Residuals [nv, 1-ngc:ni+ngc, ..., nb].
   real(R8P),         allocatable :: q_aux(:,:,:,:,:)    !< Auxiliary variables [nv_aux, 1-ngc:ni+ngc, ..., nb].
   type(turbulence_object)        :: turbulence          !< Subgrid-scale model (`[turbulence]`, issue #119, T1).
   type(flume_forcing_object) :: forcing !< Mass-flow forcing (`[forcing]`, issue #119, T3.1).
   integer(I4P),      allocatable :: wm_faces(:,:)       !< Wall model: block faces it holds [nb, 6] (issue #119, T3.3).
   logical                        :: has_wall_model=.false. !< Some face of the domain is modelled.
   integer(I4P),      allocatable :: ns_faces(:,:)       !< No-slip walls: block faces on them [nb, 6] (issue #119, the #65 mass leak).
   logical                        :: has_noslip=.false.  !< Some face of the domain is a no-slip wall of a hydrodynamic model.
   real(R8P),         allocatable :: wm_avg_x(:,:,:,:,:) !< Wall model input filter: the averaged u, v, w, p, rho and the pressure gradient along u (#121 S4d)
                                                         !< on the x faces [6, 2, nj, nk, nb], side 1 low.
   real(R8P),         allocatable :: wm_avg_y(:,:,:,:,:) !< The same on the y faces [6, ni, 2, nk, nb].
   real(R8P),         allocatable :: wm_avg_z(:,:,:,:,:) !< The same on the z faces [6, ni, nj, 2, nb].
   logical                        :: has_wm_filter=.false. !< Some modelled face filters its samples (`wall_model_filter` > 0) or its pressure gradient
                                                           !< (`wall_model_pressure_gradient_filter` > 0).
   integer(I4P)                   :: wm_avg_nv=6_I4P       !< Averages per wall face: the sample (5), the pressure gradient, and with
                                                           !< `wall_model_convection` the convection of WM_CONV_CELLS cells (#121 P2), and with
                                                           !< `wall_model_resolved_stress` four averages per cell for its resolved stress (#121 P3).
   logical                        :: has_wm_viscosity=.false. !< Some modelled face puts its eddy viscosity below the matching height.
   logical                        :: wm_filter_fresh=.true. !< The averages hold no history (start, regrid, a checkpoint without them): the next commit takes the sample.
   integer(I4P)                   :: wm_filter_it=-1_I4P !< The iteration whose sample the averages hold.
   integer(I4P),      allocatable :: hybrid_faces(:,:)   !< Hybrid scheme: block faces it must not read across [nb, 6].
   logical                        :: hybrid_has_faces=.false. !< Hybrid scheme: some block of the realm has such a face.
   real(R8P),         allocatable :: rho_eq(:,:,:,:)     !< Hydrostatic equilibrium density [1-ngc:ni+ngc, ..., nb] (#186, 2.2).
   logical                        :: rho_eq_valid=.false. !< `rho_eq` holds the current grid's ghost-filled equilibrium density.
   real(R8P)                      :: sgs_lambda=0._R8P   !< Local time step limit of the eddy viscosity.
   real(R8P),         allocatable :: phi_grav(:,:,:,:)   !< Gravitational potential [1-ngc:ni+ngc, ..., nb] (issue #81);
                                                         !< a one-cell placeholder without a potential.
   real(R8P)                      :: poisson_wall=0._R8P !< Wall time of the last Poisson solve (s).
   type(string),      allocatable :: q_name(:)           !< Conservative variables names.
   type(string),      allocatable :: dq_name(:)          !< Residuals names.
   type(string),      allocatable :: q_aux_name(:)       !< Auxiliary variables names.
   ! FLUME classes
   type(flume_bc_object)          :: bc                  !< Boundary conditions.
   type(flume_diagnostics_object) :: diagnostics         !< Diagnostics.
   type(flume_polar_diag_object)  :: polar_diag          !< In-situ polar FFT, Ertel PV, and energy budget (#186, 4.1).
   type(flume_ic_object)          :: ic                  !< Initial conditions.
   type(flume_numerics_object)    :: numerics            !< Numerics.
   type(flume_physics_object)     :: physics             !< Physics.
   type(flume_reference_object)   :: units               !< Reference layer (dimensional input, issue #49).
   real(R8P)                      :: limiter_dt=0._R8P   !< Forward-Euler step the positivity limiter makes
                                                         !< admissible: the active stage's (#134 D4).
   type(additive_splitting)       :: flows               !< The field step and the post-step flows (cooling, sinks):
                                                         !< SELAH's composition (lie, the field first; #134 D4).
   type(flume_sinks_object)       :: sinks               !< Sink particles (issue #94).
   type(flume_time_object)        :: time                !< Time handler.
   contains
      ! AMR methods
      procedure, pass(self) :: amr_update       !< Do AMR update (initialization-time only).
      ! hooks of the library initialize_forest template shared by the backends (#80 P3)
      procedure, pass(self) :: initial_amr_iterations_forest !< Template hook: [initial_conditions] AMR passes.
      procedure, pass(self) :: reset_time_forest             !< Template hook: time and step counter to zero.
      procedure, pass(self) :: set_initial_state_forest      !< Template hook: initial conditions and solids distance.
      procedure, pass(self) :: runtime_amr_forest !< Whether this realm regrids during the run (issue #74).
      procedure, pass(self) :: mark_by_geometry !< Mark blocks to be refined by a primitive geometric box.
      procedure, pass(self) :: mark_by_gradient !< Mark blocks by the gradient of a conservative or auxiliary variable.
      procedure, pass(self) :: mark_by_solid    !< Mark blocks crossed by the surface of an immersed solid.
      procedure, pass(self) :: mark_by_lohner   !< Mark blocks by the Loehner estimator of a variable (issue #74).
      procedure, pass(self) :: mark_by_jeans    !< Mark blocks by the cells per Jeans length (issue #91).
      procedure, pass(self) :: mark_by_kolmogorov !< Mark blocks by the local Kolmogorov resolution r = h/eta (issue #133).
      procedure, pass(self) :: mark_runtime     !< Combine the markers into the flags of a runtime regrid (issue #74).
      procedure, pass(self) :: register_amr_criterion !< Register a refinement criterion by name (issue #110, P4).
      procedure, pass(self) :: check_regridded_state !< Stop on an inadmissible state after a regrid (issue #74).
      procedure, pass(self) :: is_regrid_step   !< Whether the step just closed is a runtime regrid step (issue #74).
      ! public methods
      procedure, pass(self) :: accumulate_seam_skin  !< Route one weighted seam face skin to the forest's flux register.
      procedure, pass(self) :: add_seam_gravity_work !< Add the seam gravity work of self-gravity to a seam skin.
      procedure, pass(self) :: allocate_common       !< Allocate common data.
      procedure, pass(self) :: compute_fields_number !< Compute the block-sized fields allocated per block.
      procedure, pass(self) :: compute_phi           !< Compute the immersed solids distance function (host).
      procedure, pass(self) :: make_ib_maps          !< Build the ghost maps of the eikonal sweeps (#156 L2).
      procedure, pass(self) :: report_ib_points      !< Build the sharp closure's point sets and report them (#178 1.3).
      procedure, pass(self) :: silw_fill             !< Fill the ghost points with the sharp closure (#178 3.1).
      procedure, pass(self) :: ib_domain_faces       !< Block faces on the non-periodic domain faces (#178 5.1).
      procedure, pass(self) :: ib_monitor_fractions  !< Fluid fractions and the monitors' start (#178 5.1).
      procedure, pass(self) :: ib_monitor_save       !< The monitors' history row and bound (#178 5.1).
      procedure, pass(self), private :: check_silw   !< Resolve the closure, refuse what silw does not handle (#178).
      procedure, pass(self) :: silw_check_points     !< The default's fallback on incomplete point sets (#178 3.4).
      procedure, pass(self) :: destroy_common        !< Free common data.
      procedure, pass(self) :: glm_lambda            !< Return the GLM bound of the local dt, c_h max sum_d 1/dx_d.
      procedure, pass(self) :: hyperviscosity_lambda !< Return the explicit biharmonic hyperviscosity dt bound (#186).
      procedure, pass(self) :: is_equilibrium_balanced !< True when [gravity] or [planetary] equilibrium is active.
      procedure, pass(self) :: initialize            !< Initialize the common data.
      procedure, pass(self) :: log_dt_limit          !< Log which limit, hyperbolic or diffusive, sets dt.
      procedure, pass(self) :: log_gravity_regime    !< Log the velocity gravity adds in a step (issue #73).
      procedure, pass(self) :: log_self_gravity      !< Log the self-gravity regime (issue #81).
      procedure, pass(self) :: poisson_iterations    !< FCG iterations of the last multigrid solve.
      procedure, pass(self) :: wall_temperature_bound !< Return the hottest isothermal wall temperature of the dt bound.
      procedure, pass(self) :: null_freeze           !< Return the variable each null direction freezes.
      procedure, pass(self) :: output_factors        !< Return the output factors of written variables.
      procedure, pass(self) :: output_names          !< Return the names of every written variable.
      procedure, pass(self) :: report_divb           !< Reduce and save the div(B) norms, apply the divb_tol monitor.
      procedure, pass(self) :: report_glm_speed      !< Check c_h against the fastest wave (warning or stop).
      procedure, pass(self) :: nonfinite_total       !< Sum the non-finite values count over the ranks.
      procedure, pass(self) :: stop_nonfinite        !< Stop on a non-finite state, locating it on every rank.
      procedure, pass(self) :: load_restart_files    !< Load restart files.
      procedure, pass(self) :: reflux_cell_check     !< Check each coarse cell's reflux correction (issue #172).
      procedure, pass(self) :: save_restart_files    !< Save restart files.
      procedure, pass(self) :: load_wm_filter        !< Load the wall-model input filter averages of a restart (issue #119).
      procedure, pass(self) :: save_wm_filter        !< Save the wall-model input filter averages (issue #119).
      procedure, pass(self) :: wm_filter_to_host     !< Bring the filter averages to the host arrays (FNL: from the device).
      procedure, pass(self) :: wm_filter_to_device   !< Send the host filter averages where the backend reads them (FNL: the device).
      procedure, pass(self) :: advance_inflow_df     !< Move the digital-filter inflow on by the step (issue #119, T3.7).
      procedure, pass(self) :: inflow_df_to_device   !< Send the inflow ghost rows where the backend reads them (FNL: the device).
      procedure, pass(self) :: advance_inflow_rr     !< Rebuild the recycling inflow's ghost rows from the committed state (issue #121, S5).
      procedure, pass(self) :: inflow_rr_gather      !< Gather the recycling plane's cells of this rank on the host (FNL: from the device).
      procedure, pass(self) :: inflow_rr_to_device   !< Send the recycling inflow's ghost rows where the backend reads them (FNL: the device).
      procedure, pass(self) :: save_wall_history     !< Save the wall-model history on its cadence (issue #119, T3.7).
      procedure, pass(self) :: save_solid_loads      !< Save the wall pressure and loads of FOSSIL solids (issue #170, 4.3).
      procedure, pass(self) :: wall_history_to_host  !< Bring the state to the host for the wall-model history (FNL: from the device).
      procedure, pass(self) :: save_slices           !< Save the slices on their cadence.
      procedure, pass(self) :: save_xh5f             !< Save fields in XH5F format.
      procedure, pass(self) :: set_divb_seam         !< Set the seam faces flags of the div(B) history.
      procedure, pass(self) :: set_glm_damping       !< Set the GLM damping once the grid exists.
      procedure, pass(self) :: set_potential         !< Set the gravitational potential of the current grid.
      procedure, pass(self) :: solve_potential       !< Solve the self-gravity potential of a host state.
      procedure, pass(self) :: solve_potential_packed !< Solve the self-gravity potential of a packed density.
      procedure, pass(self) :: compute_sink_accelerations !< Mesh gravity at the sinks (issue #94).
      procedure, pass(self) :: deposit_sinks         !< Add the sinks' CIC mass to a packed density (issue #94).
      procedure, pass(self) :: set_limiter_dt        !< The positivity limiter's forward-Euler step of a stage.
      procedure, pass(self) :: refresh_sink_accelerations !< Re-solve the potential, the sinks' accelerations (#94).
      procedure, pass(self) :: step_sinks            !< Kick-drift-kick of the sinks, SELAH's Strang (#94, #134 D4).
      procedure, pass(self) :: wrap_sinks            !< Wrap the sinks on periodic faces, refuse a sink outside (#94).
      procedure, pass(self) :: sink_stencil          !< CIC stencil of a point: target points and weights (issue #94).
      procedure, pass(self) :: sinks_dt_limit        !< Time step limit of the sinks (issue #94).
      procedure, pass(self) :: accrete_sinks         !< Threshold accretion of the committed host state (issue #94).
      procedure, pass(self) :: accrete_cells         !< Threshold accretion on gathered cells (issue #94).
      procedure, pass(self) :: sink_accretion_cells  !< The cells within an accretion radius (issue #94).
      procedure, pass(self) :: create_sinks          !< Sink creation, Federrath et al. 2010 (issue #94).
      procedure, pass(self) :: merge_sinks           !< Merge bound, converging sinks (issue #94).
      procedure, pass(self) :: sink_accretion_radius !< Accretion radius of a point (issue #94).
      ! forest methods
      procedure, pass(self) :: coupling_descriptor_forest !< Return the realm coupling descriptor.
      ! private methods
      procedure, pass(self), private :: block_spacing    !< Return the spacing of a block by a delta criterion.
      procedure, pass(self), private :: check_ngc_number      !< Check the ghost cells number against the stencils.
      procedure, pass(self), private :: check_dissipation     !< Refuse the dissipative terms not implemented yet.
      procedure, pass(self), private :: check_hybrid          !< Refuse what the hybrid scheme does not handle.
      procedure, pass(self), private :: check_rsw_ec6         !< Refuse what `scheme_space = rsw-ec6` does not handle (#186).
      procedure, pass(self) :: set_wall_model_faces !< Flag the block faces of the wall model.
      procedure, pass(self) :: set_hybrid_faces      !< Flag the block faces the central flux must not read across.
      procedure, pass(self), private :: check_runtime_amr     !< Check [amr] frequency, default the prolongation (#74).
      procedure, pass(self), private :: build_amr_marker_list !< The [amr_marker_N] criteria, in input order (#110).
      procedure, pass(self), private :: check_divb_flux       !< Check [diagnostics] divb_flux (#68 A2).
      procedure, pass(self), private :: check_positivity_limiter !< Refuse the limiter where it cannot work.
      procedure, pass(self), private :: check_gravity !< Refuse gravity where it is not defined (issue #73).
      procedure, pass(self), private :: check_planetary !< Refuse planetary metric where it is not defined (issue #186).
      procedure, pass(self), private :: check_hevi !< Refuse vertical HEVI where its column contract is violated (#186).
      procedure, pass(self), private :: check_barotropic !< Refuse what a barotropic gas does not define (#100).
      procedure, pass(self), private :: check_slices     !< Check the slices interpolation types.
      procedure, pass(self), private :: check_weno_scheme     !< Refuse the centred WENO schemes.
      procedure, pass(self), private :: initialize_riemann_scheme !< Check and set up the weno-riemann scheme.
      procedure, pass(self), private :: compute_mhd_derived !< Compute the MHD derived output fields of one block.
      procedure, pass(self), private :: compute_q_aux_host !< Compute the auxiliary variables of the host q.
      procedure, pass(self), private :: fill_null_ghosts_host !< Fill the host q's ghosts beyond a null axis (output).
      procedure, pass(self), private :: io_initialize    !< Build the variables names.
endtype flume_common_object

! The built-in markers of `[amr_marker_N]` as refinement criteria (issue #110, P4.2): each holds its section's parameters
! and calls the FLUME marking method it wraps, unchanged, so the built-in and the registered criteria share one list
! (`amr_marker_list`) and one combination (`amr_update`, `mark_runtime`).
type, extends(amr_criterion_object) :: flume_box_marker
   !< Geometric box (`mode = 1`, `geo_type = box`): a block-local vote.
   type(amr_marker_object) :: m !< Its `[amr_marker_N]` parameters.
   contains
      procedure, pass(self) :: vote => box_vote
      procedure, pass(self) :: mark => box_mark
endtype flume_box_marker

type, abstract, extends(amr_criterion_object) :: flume_sweep_marker
   !< A built-in marker that marks every block at once (it compares neighbours, dilates its marks or needs the realm's
   !< auxiliaries): it overrides `mark`; a per-block `vote` does not exist for it.
   type(amr_marker_object) :: m !< Its `[amr_marker_N]` parameters.
   contains
      procedure, pass(self) :: vote => sweep_vote
endtype flume_sweep_marker

type, extends(flume_sweep_marker) :: flume_solid_marker
   !< Solid distance (`mode = 1`, `geo_type = solid`).
   contains
      procedure, pass(self) :: mark => solid_mark
endtype flume_solid_marker

type, extends(flume_sweep_marker) :: flume_fossil_marker
   !< The geometry of a FOSSIL solid (`mode = 1`, `geo_type = stl`, issue #170): its wall band and its sharp features.
   contains
      procedure, pass(self) :: mark => fossil_mark
endtype flume_fossil_marker

type, extends(flume_sweep_marker) :: flume_gradient_marker
   !< Field gradient (`mode = 2`).
   contains
      procedure, pass(self) :: mark => gradient_mark
endtype flume_gradient_marker

type, extends(flume_sweep_marker) :: flume_lohner_marker
   !< Loehner estimator (`mode = 4`), runtime regrids only.
   contains
      procedure, pass(self) :: mark => lohner_mark
endtype flume_lohner_marker

type, extends(flume_sweep_marker) :: flume_jeans_marker
   !< Jeans length resolution (`mode = 5`).
   contains
      procedure, pass(self) :: mark => jeans_mark
endtype flume_jeans_marker

type, extends(flume_sweep_marker) :: flume_kolmogorov_marker
   !< Local Kolmogorov resolution r = h/eta (`mode = 7`).
   contains
      procedure, pass(self) :: mark => kolmogorov_mark
endtype flume_kolmogorov_marker

contains
   ! AMR methods
   ! hooks of the library initialize_forest template shared by the backends (#80 P3)
   function initial_amr_iterations_forest(self) result(n)
   !< The passes of initial conditions + regrid before the final initial conditions, `ic%amr_iterations`.
   class(flume_common_object), intent(in) :: self !< The equation.
   integer(I4P)                           :: n    !< Passes.

   n = self%ic%amr_iterations
   endfunction initial_amr_iterations_forest

   subroutine reset_time_forest(self)
   !< The time and the step counter of a run from scratch to zero.
   class(flume_common_object), intent(inout) :: self !< The equation.

   self%time%time = 0._R8P
   self%time%it   = 0_I4P
   endsubroutine reset_time_forest

   subroutine set_initial_state_forest(self)
   !< The initial conditions on the current grid (host) and the solids distance function.
   class(flume_common_object), intent(inout) :: self !< The equation.

   call self%ic%set_initial_conditions(field=self%adam%field, q=self%q)
   call self%compute_phi
   endsubroutine set_initial_state_forest

   subroutine amr_update(self)
   !< Do AMR update: `amr%iters` sweeps over the markers until the grid stabilizes (initialization-time only). The
   !< markers are the criteria of `amr_marker_list` (issue #110, P4.2), each marking with `initial = .true.` and followed
   !< by an AMR update; a criterion that acts at runtime regrids only (`runtime_only`: the Loehner marker, which also
   !< reads the ghosts of the physical faces the backends fill, and every registered criterion) is skipped here.
   class(flume_common_object), intent(inout) :: self                !< The equation.
   logical                                   :: is_grid_changed     !< Flag to check grid changes for each marker.
   logical                                   :: is_grid_changed_all !< Flag to check grid changes for each iter.
   integer(I4P)                              :: i, i_marker         !< Counters.
   integer(I4P), allocatable                 :: votes(:)            !< One vote per local block.

   if (self%amr_locked_) &
      call mpih%error_stop(msg=': runtime AMR regrid is not supported, AMR is initialization-time only')
   amr: do i=1, self%amr%iters
      is_grid_changed_all = .false.
      do i_marker=1, size(self%amr_marker_list)
         if (self%amr_marker_list(i_marker)%ptr%runtime_only) cycle
         if (allocated(votes)) deallocate(votes)
         allocate(votes(self%blocks_number))
         call self%amr_marker_list(i_marker)%ptr%mark(realm=self, votes=votes, initial=.true.)
         self%adam%field%refinements_needed(1:self%blocks_number) = votes
         call self%adam%amr_update(is_marked_by_field=.true., do_blocks_reorder=.false., is_grid_changed=is_grid_changed, &
                                   q=self%q)
         is_grid_changed_all = is_grid_changed_all .or. is_grid_changed
      enddo
      if (.not.is_grid_changed_all) then
         call mpih%print_message('AMR grid stabilized after '//trim(str(i))//' AMR iterations')
         exit amr
      elseif (i == self%amr%iters) then
         call mpih%print_message('AMR grid is NOT stabilized after '//trim(str(i))//' AMR iterations')
      endif
   enddo amr
   endsubroutine amr_update

   subroutine mark_by_geometry(self, box_emin, box_emax, target_level, do_init)
   !< Mark blocks to be refined by a primitive axis-aligned box (deterministic, solution-independent).
   !<
   !< A block is flagged `TO_BE_REFINED` iff its centroid lies inside `[box_emin, box_emax]` and its refinement level
   !< is below `target_level`; every other block is left untouched (the marker is additive).
   class(flume_common_object), intent(inout)        :: self         !< The equation.
   real(R8P),                  intent(in)           :: box_emin(3)  !< Box minimum corner.
   real(R8P),                  intent(in)           :: box_emax(3)  !< Box maximum corner.
   integer(I4P),               intent(in)           :: target_level !< Refine blocks below this level.
   logical,                    intent(in), optional :: do_init      !< Re-initialize refinements queries.
   logical                                          :: do_init_     !< Re-initialize refinements queries, local var.
   real(R8P)                                        :: centroid(3)  !< Block centroid.
   integer(I4P)                                     :: b            !< Counter.

   do_init_ = .true. ; if (present(do_init)) do_init_ = do_init
   if (do_init_) self%adam%field%refinements_needed = [(TO_NOT_TOUCH, b=1, self%blocks_number)]
   associate(emin=>self%adam%field%emin, emax=>self%adam%field%emax, code=>self%adam%field%code, &
             tree=>self%adam%tree, refinements_needed=>self%adam%field%refinements_needed)
   do b=1, self%blocks_number
      centroid = 0.5_R8P * (emin(:,b) + emax(:,b))
      if (all(centroid >= box_emin) .and. all(centroid <= box_emax) .and. tree%level(code(b)) < target_level) &
         refinements_needed(b) = TO_BE_REFINED
   enddo
   endassociate
   endsubroutine mark_by_geometry

   subroutine mark_by_gradient(self, field, ivar, tol, delta_type, delta_fine, delta_coarse)
   !< Mark blocks by the gradient magnitude of a conservative (`field = 1`) or auxiliary (`field = 2`) variable.
   !<
   !< CHASE semantics: the admissible cell spacing of a block is `delta_fine` where `max |grad var| > tol`, else
   !< `delta_coarse`; a block coarser than admissible is refined, a block whose parent (spacing doubled) would still be
   !< admissible is derefined, any other block is left untouched. The spacing of a block is chosen by `delta_type`
   !< (`x`, `y`, `z` or `max`). The gradient is centred, across the block faces too: a jump lying on an internal face
   !< (between two blocks, or periodic) is seen by the cells on both sides of it (issue #76: with interior-only
   !< differences each block saw a constant state up to the face, and Sod on [0, 1], its jump on a block face at every
   !< level, was never refined there). It is one-sided at the faces on the realm boundary (physical or seam), whose
   !< ghosts it never reads. The caller refreshes the ghosts of the internal faces: the initial AMR on the host
   !< (`amr_update`), the runtime regrids with the backend's full ghost update (`regrid_forest`).
   class(flume_common_object), intent(inout) :: self         !< The equation.
   integer(I4P),               intent(in)    :: field        !< Marker field: 1 conservative, 2 auxiliary variables.
   integer(I4P),               intent(in)    :: ivar         !< Variable index in the marker field.
   real(R8P),                  intent(in)    :: tol          !< Gradient magnitude tolerance.
   character(*),               intent(in)    :: delta_type   !< Block spacing criterion: x, y, z, max.
   real(R8P),                  intent(in)    :: delta_fine   !< Admissible spacing where the gradient exceeds tol.
   real(R8P),                  intent(in)    :: delta_coarse !< Admissible spacing elsewhere.
   real(R8P), allocatable                    :: var(:,:,:)   !< Marker variable of one block, one ghost layer.
   real(R8P)                                 :: grad(3)      !< Gradient of one cell.
   real(R8P)                                 :: grad_max     !< Maximum gradient magnitude of one block.
   real(R8P)                                 :: dc           !< Block spacing.
   real(R8P)                                 :: delta        !< Admissible spacing.
   logical                                   :: open_(2,3)   !< The minus/plus face of each direction is internal.
   integer(I4P)                              :: b, i, j, k, d !< Counters.

   if ((field == 1_I4P .and. (ivar < 1_I4P .or. ivar > self%physics%nv))     .or. &
       (field == 2_I4P .and. (ivar < 1_I4P .or. ivar > self%physics%nv_aux)) .or. (field < 1_I4P .or. field > 2_I4P)) &
      call mpih%error_stop(msg=': AMR gradient marker: invalid field '//trim(str(field))//' / ivar '//trim(str(ivar)))
   self%adam%field%refinements_needed = [(TO_NOT_TOUCH, b=1, self%blocks_number)]
   if (field == 2_I4P) call self%compute_q_aux_host
   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, dxyz=>self%adam%field%dxyz, is_null=>self%adam%grid%null_xyz, &
             emin=>self%adam%field%emin, emax=>self%adam%field%emax, grid=>self%adam%grid,                       &
             refinements_needed=>self%adam%field%refinements_needed)
   allocate(var(0:ni+1,0:nj+1,0:nk+1))
   do b=1, self%blocks_number
      do d=1, 3
         open_(1,d) = grid%is_ijk_periodic(d) .or. emin(d,b) > grid%domain_emin(d) + 0.5_R8P * dxyz(d,b)
         open_(2,d) = grid%is_ijk_periodic(d) .or. emax(d,b) < grid%domain_emax(d) - 0.5_R8P * dxyz(d,b)
      enddo
      do k=0, nk+1
         do j=0, nj+1
            do i=0, ni+1
               if (field == 1_I4P) then
                  var(i,j,k) = self%q(ivar,i,j,k,b)
               else
                  var(i,j,k) = self%q_aux(ivar,i,j,k,b)
               endif
            enddo
         enddo
      enddo
      grad_max = 0._R8P
      do k=1, nk
         do j=1, nj
            do i=1, ni
               grad = 0._R8P
               if (.not.is_null(1) .and. ni > 1) grad(1) = line_derivative(var(:,j,k), i, dxyz(1,b), open_(:,1))
               if (.not.is_null(2) .and. nj > 1 .and. self%adam%tree%ratio >= 4_I4P) &
                  grad(2) = line_derivative(var(i,:,k), j, dxyz(2,b), open_(:,2))
               if (.not.is_null(3) .and. nk > 1 .and. self%adam%tree%ratio == 8_I4P) &
                  grad(3) = line_derivative(var(i,j,:), k, dxyz(3,b), open_(:,3))
               grad_max = max(grad_max, norm2(grad))
            enddo
         enddo
      enddo
      dc = self%block_spacing(b=b, delta_type=delta_type)
      delta = merge(delta_fine, delta_coarse, grad_max > tol)
      refinements_needed(b) = refinement_by_spacing(dc=dc, delta=delta)
   enddo
   endassociate
   contains
      pure function line_derivative(v, n, ds, is_open) result(dv)
      !< Return the derivative of a line at interior cell `n`: centred, one-sided at an end whose face is closed.
      real(R8P),    intent(in) :: v(0:)       !< Line of values, one ghost cell at each end.
      integer(I4P), intent(in) :: n           !< Cell index, 1 to size(v) - 2.
      real(R8P),    intent(in) :: ds          !< Cell spacing.
      logical,      intent(in) :: is_open(2)  !< The minus/plus end face is internal (its ghost is valid).
      real(R8P)                :: dv          !< Derivative.
      integer(I4P)             :: m           !< Last interior cell.

      m = size(v) - 2
      if (n == 1 .and. .not.is_open(1)) then
         dv = (v(2) - v(1)) / ds
      elseif (n == m .and. .not.is_open(2)) then
         dv = (v(m) - v(m-1)) / ds
      else
         dv = 0.5_R8P * (v(n+1) - v(n-1)) / ds
      endif
      endfunction line_derivative
   endsubroutine mark_by_gradient

   subroutine mark_by_solid(self, solid, delta_type, delta_fine, delta_coarse, band)
   !< Mark blocks by the surface of immersed solid `solid`: CHASE semantics, with the refine/derefine rule of the
   !< gradient marker.
   !<
   !< A block is crossed by the surface when its distance function (interior and ghost cells) changes sign; its
   !< admissible spacing is then `delta_fine`, `delta_coarse` otherwise. With `band > 0` (issue #178 1.3, decision D3) a
   !< block whose distance function comes within `band` of the surface on any cell, ghosts included, is fine too: the
   !< band where the sharp closure's ghost points, clouds and auxiliary points live, kept on the finest level through
   !< every regrid; `band = 0` is the former test. The distance function must be current (the
   !< caller computes it on the present grid). A run without solids, or a solid index out of range, is fatal (CHASE
   !< read `phi` unallocated in that case, issue #35 C-8).
   class(flume_common_object), intent(inout) :: self         !< The equation.
   integer(I4P),               intent(in)    :: solid        !< Solid index.
   character(*),               intent(in)    :: delta_type   !< Block spacing criterion: x, y, z, max.
   real(R8P),                  intent(in)    :: delta_fine   !< Admissible spacing across the surface.
   real(R8P),                  intent(in)    :: delta_coarse !< Admissible spacing elsewhere.
   real(R8P),                  intent(in)    :: band         !< Distance from the surface marked fine as well.
   real(R8P)                                 :: delta        !< Admissible spacing.
   integer(I4P)                              :: b            !< Counter.

   if (solid < 1_I4P .or. solid > self%ib%solids_number) &
      call mpih%error_stop(msg=': AMR solid marker: solid '//trim(str(solid))//' does not exist ([solids].(number) = '// &
                               trim(str(self%ib%solids_number))//')')
   self%adam%field%refinements_needed = [(TO_NOT_TOUCH, b=1, self%blocks_number)]
   do b=1, self%blocks_number
      delta = delta_coarse
      if (maxval(self%ib%phi(solid,:,:,:,b)) * minval(self%ib%phi(solid,:,:,:,b)) < 0._R8P) delta = delta_fine
      if (band > 0._R8P) then
         if (minval(abs(self%ib%phi(solid,:,:,:,b))) <= band) delta = delta_fine
      endif
      self%adam%field%refinements_needed(b) = refinement_by_spacing(dc=self%block_spacing(b=b, delta_type=delta_type), &
                                                                    delta=delta)
   enddo
   endsubroutine mark_by_solid

   subroutine mark_by_lohner(self, field, ivar, refine_tol, derefine_tol, epsilon, floor, buffer)
   !< Mark blocks by the Loehner (1987) estimator of a conservative (`field = 1`) or auxiliary (`field = 2`) variable
   !< (issue #74, D-M5-8).
   !<
   !< The dimension-sum form of FLASH and PLUTO: on a cell, `E = sqrt(sum_d N_d^2 / sum_d D_d^2)` over the active
   !< directions, `N_d = |u_+ - 2 u + u_-|` and `D_d = |u_+ - u| + |u - u_-| + epsilon (|u_+| + 2 |u| + |u_-|) + floor`,
   !< with `u_+-` the neighbours along `d`. `E` lies in [0, 1], independent of the scale of `u` and of the cell size:
   !< about 0 where `u` is smooth on the grid, about 1 at a jump; `epsilon` keeps ripples small relative to `u` from
   !< triggering. On a variable that vanishes in quiet regions (the field outside a magnetic loop) that filter filters
   !< nothing: round-off noise is all there is, and it reads `E ~ 1`; `floor`, an absolute variation (default 0, the
   !< FLASH/PLUTO form), turns the variations well below it into noise (#74 P4). A block takes the
   !< largest `E` over its interior cells and `buffer` ghost layers (a feature at a neighbour's edge marks this block
   !< too): refined above `refine_tol`, derefined below `derefine_tol`, untouched between (the hysteresis band keeps
   !< a block near the threshold from flipping at every regrid). The caller refreshes the ghost cells of `q`.
   class(flume_common_object), intent(inout) :: self         !< The equation.
   integer(I4P),               intent(in)    :: field        !< Marker field: 1 conservative, 2 auxiliary variables.
   integer(I4P),               intent(in)    :: ivar         !< Variable index in the marker field.
   real(R8P),                  intent(in)    :: refine_tol   !< Refine above this estimator value.
   real(R8P),                  intent(in)    :: derefine_tol !< Derefine below this estimator value.
   real(R8P),                  intent(in)    :: epsilon      !< Noise filter, relative to the variable.
   real(R8P),                  intent(in)    :: floor        !< Noise filter, absolute variation.
   integer(I4P),               intent(in)    :: buffer       !< Ghost layers the estimator reads.
   real(R8P)                                 :: u(-1:1,3)    !< The cell and its neighbours along each direction.
   real(R8P)                                 :: num, den     !< Numerator and denominator sums.
   real(R8P)                                 :: e_max        !< Largest estimator of a block.
   integer(I4P)                              :: lo(3), hi(3) !< Cells the estimator visits.
   integer(I4P)                              :: e(3,3)       !< Unit steps of the active directions (0 rows if null).
   integer(I4P)                              :: b, i, j, k, d, s !< Counters.

   if ((field == 1_I4P .and. (ivar < 1_I4P .or. ivar > self%physics%nv))     .or. &
       (field == 2_I4P .and. (ivar < 1_I4P .or. ivar > self%physics%nv_aux)) .or. (field < 1_I4P .or. field > 2_I4P)) &
      call mpih%error_stop(msg=': AMR Loehner marker: invalid field '//trim(str(field))//' / ivar '//trim(str(ivar)))
   if (field == 2_I4P) call self%compute_q_aux_host
   e = 0_I4P
   lo = 1_I4P ; hi = [self%ni, self%nj, self%nk]
   do d=1, merge(3_I4P, merge(2_I4P, 1_I4P, self%adam%tree%ratio == 4_I4P), self%adam%tree%ratio == 8_I4P)
      if (self%adam%grid%null_xyz(d) .or. hi(d) == 1_I4P) cycle
      e(d,d) = 1_I4P
      lo(d) = 1_I4P - buffer ; hi(d) = hi(d) + buffer
   enddo
   associate(refinements_needed=>self%adam%field%refinements_needed)
   refinements_needed = [(TO_NOT_TOUCH, b=1, self%blocks_number)]
   do b=1, self%blocks_number
      e_max = 0._R8P
      do k=lo(3), hi(3)
         do j=lo(2), hi(2)
            do i=lo(1), hi(1)
               num = 0._R8P ; den = 0._R8P
               do d=1, 3
                  if (e(d,d) == 0_I4P) cycle
                  do s=-1, 1
                     if (field == 1_I4P) then
                        u(s,d) = self%q(ivar, i+s*e(1,d), j+s*e(2,d), k+s*e(3,d), b)
                     else
                        u(s,d) = self%q_aux(ivar, i+s*e(1,d), j+s*e(2,d), k+s*e(3,d), b)
                     endif
                  enddo
                  num = num + (u(1,d) - 2._R8P * u(0,d) + u(-1,d))**2
                  den = den + (abs(u(1,d) - u(0,d)) + abs(u(0,d) - u(-1,d)) + &
                               epsilon * (abs(u(1,d)) + 2._R8P * abs(u(0,d)) + abs(u(-1,d))) + floor)**2
               enddo
               if (den > 0._R8P) e_max = max(e_max, sqrt(num / den))
            enddo
         enddo
      enddo
      if (e_max > refine_tol) then
         refinements_needed(b) = TO_BE_REFINED
      elseif (e_max < derefine_tol) then
         refinements_needed(b) = TO_BE_DEREFINED
      endif
   enddo
   endassociate
   endsubroutine mark_by_lohner

   subroutine mark_by_jeans(self, jeans_cells, jeans_cells_derefine, delta_type, refine_only)
   !< Mark blocks by the resolution of the local Jeans length (issue #91; Truelove et al. 1997, ApJ 489, L179).
   !<
   !< On a cell, `lambda_J = sqrt(pi c_s^2 / (G rho))` with the thermal sound speed `c_s^2 = gamma p / rho`, and for a
   !< barotropic gas `dP/drho` (issue #100, D-M13-4: the piecewise polytrope's `Gamma_k P / rho`). Magnetic support is
   !< not counted, so an MHD run refines at least as early as the hydrodynamic criterion asks. A block takes
   !< the smallest `lambda_J / h` over its interior cells, `h` its spacing by `delta_type`: refined below `jeans_cells`
   !< (Truelove: at least 4), derefined above `jeans_cells_derefine`, untouched between (the hysteresis band of Federrath
   !< et al. 2010). Cell-local: it reads no ghost cell. `refine_only` (the initial AMR) never asks to derefine.
   class(flume_common_object), intent(inout)        :: self                 !< The equation.
   real(R8P),                  intent(in)           :: jeans_cells          !< Refine below this many cells per lambda_J.
   real(R8P),                  intent(in)           :: jeans_cells_derefine !< Derefine above this many cells per lambda_J.
   character(*),               intent(in)           :: delta_type           !< Delta criterion of the block spacing.
   logical,                    intent(in), optional :: refine_only          !< Never ask to derefine.
   real(R8P), parameter                             :: PI=acos(-1._R8P)     !< Pi.
   logical                                          :: refine_only_         !< Never ask to derefine, local variable.
   real(R8P)                                        :: r_min                !< Smallest lambda_J^2 over a block's cells.
   real(R8P)                                        :: h                    !< Block spacing.
   real(R8P)                                        :: cells                !< Smallest cells per Jeans length of a block.
   integer(I4P)                                     :: b, i, j, k           !< Counters.

   refine_only_ = .false. ; if (present(refine_only)) refine_only_ = refine_only
   call self%compute_q_aux_host
   ! assigned on the component, not through the associate name: at the initial AMR the array is not sized yet, and only
   ! an allocatable variable is reallocated by the assignment
   self%adam%field%refinements_needed = [(TO_NOT_TOUCH, b=1, self%blocks_number)]
   associate(refinements_needed=>self%adam%field%refinements_needed, gamma=>self%physics%gamma, &
             g=>self%physics%gravity%grav_const)
   do b=1, self%blocks_number
      ! smallest lambda_J^2 = pi c_s^2 / (G rho) over the interior cells: pi gamma p / (G rho^2), or the barotropic c_s^2
      r_min = huge(1._R8P)
      do k=1, self%nk
         do j=1, self%nj
            do i=1, self%ni
               if (has_inert_energy(self%physics%model)) then
                  r_min = min(r_min, PI * self%physics%eos_sound_speed2(rho=self%q_aux(IA_R,i,j,k,b), e=0._R8P) / &
                                     (g * self%q_aux(IA_R,i,j,k,b)))
               else
                  r_min = min(r_min, PI * gamma * self%q_aux(IA_P,i,j,k,b) / (g * self%q_aux(IA_R,i,j,k,b)**2))
               endif
            enddo
         enddo
      enddo
      h = self%block_spacing(b=b, delta_type=delta_type)
      cells = sqrt(max(r_min, 0._R8P)) / h
      if (cells < jeans_cells) then
         refinements_needed(b) = TO_BE_REFINED
      elseif (cells > jeans_cells_derefine .and. .not.refine_only_) then
         refinements_needed(b) = TO_BE_DEREFINED
      endif
   enddo
   endassociate
   endsubroutine mark_by_jeans

   subroutine mark_by_kolmogorov(self, refine_tol, derefine_tol, refine_only)
   !< Mark blocks by the local Kolmogorov resolution `r = h / eta` (issue #133, phase 2; `kolmogorov_block_max`).
   !<
   !< On a cell `eta = (nu^3 / eps)^(1/4)`, `eps = 2 nu S_d:S_d` with `S_d` the deviatoric strain rate, `nu = mu(T) / rho`
   !< by the viscosity law of the run (molecular: an SGS eddy viscosity is not counted), and `h = (prod_d dx_d)^(1/n)` over
   !< the `n` active axes (a null axis does not enter). A block takes the largest `r` over its interior cells: refined
   !< above `refine_tol`, derefined below `derefine_tol`, untouched between (`0 < derefine_tol < refine_tol / 2`, checked
   !< at load: `r` halves across a level). The velocity gradient is the gradient marker's (centred, across the internal
   !< block faces; one-sided at the faces on the realm boundary, whose ghosts it never reads). The caller refreshes the
   !< ghosts of the internal faces. `refine_only` (the initial AMR) never asks to derefine.
   class(flume_common_object), intent(inout)        :: self         !< The equation.
   real(R8P),                  intent(in)           :: refine_tol   !< Refine above this r.
   real(R8P),                  intent(in)           :: derefine_tol !< Derefine below this r.
   logical,                    intent(in), optional :: refine_only  !< Never ask to derefine.
   logical                                          :: refine_only_ !< Never ask to derefine, local variable.
   real(R8P)                                        :: tref, suth   !< Viscosity law: reference temperature, Sutherland.
   real(R8P)                                        :: omega(2)     !< Exponents of the laws (viscosity, conductivity).
   real(R8P)                                        :: r_max        !< Largest r of a block.
   logical                                          :: open_(2,3)   !< The minus/plus face of each axis is internal.
   integer(I4P)                                     :: b, d         !< Counters.

   refine_only_ = .false. ; if (present(refine_only)) refine_only_ = refine_only
   call self%compute_q_aux_host
   call self%physics%dissipation%laws(tref=tref, suth=suth, omega_mu=omega(1), omega_k=omega(2))
   ! assigned on the component (see mark_by_jeans: at the initial AMR the array is not sized yet)
   self%adam%field%refinements_needed = [(TO_NOT_TOUCH, b=1, self%blocks_number)]
   associate(refinements_needed=>self%adam%field%refinements_needed, grid=>self%adam%grid, dxyz=>self%adam%field%dxyz, &
             emin=>self%adam%field%emin, emax=>self%adam%field%emax)
   do b=1, self%blocks_number
      do d=1, 3
         open_(1,d) = grid%is_ijk_periodic(d) .or. emin(d,b) > grid%domain_emin(d) + 0.5_R8P * dxyz(d,b)
         open_(2,d) = grid%is_ijk_periodic(d) .or. emax(d,b) < grid%domain_emax(d) - 0.5_R8P * dxyz(d,b)
      enddo
      r_max = kolmogorov_block_max(nv=self%physics%nv_aux, ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                   qa=self%q_aux(:,:,:,:,b), dxyz=dxyz(:,b), active=.not.grid%null_xyz,    &
                                   is_open=open_, mu0=self%physics%dissipation%mu, tref=tref, suth=suth,    &
                                   omega_mu=omega(1))
      if (r_max > refine_tol) then
         refinements_needed(b) = TO_BE_REFINED
      elseif (r_max < derefine_tol .and. .not.refine_only_) then
         refinements_needed(b) = TO_BE_DEREFINED
      endif
   enddo
   endassociate
   endsubroutine mark_by_kolmogorov

   subroutine mark_runtime(self)
   !< Combine the markers into the flags of a runtime regrid (issue #74, D-M5-8).
   !<
   !< Each marker votes per block: refine, keep (untouched) or derefine. A block is refined when any marker asks for it,
   !< derefined only when every marker agrees, untouched otherwise; a block at the base level (`iu_ref_levels`, the
   !< uniform level of the initial grid) is never derefined. The geometric box votes refine inside the box below its
   !< target level, keep inside at the target level, derefine elsewhere (outside the box, or inside above the target):
   !< as a vote it must not pin the grid outside its box, as it would if "untouched" vetoed the other markers there.
   !< The initial AMR (`amr_update`) is unchanged: there the markers act one after the other. The caller refreshes the
   !< ghost cells of `q` (the Loehner marker and the solid marker read them).
   class(flume_common_object), intent(inout) :: self         !< The equation.
   logical, allocatable                      :: refine(:)    !< Some marker asks to refine the block.
   logical, allocatable                      :: derefine(:)  !< Every marker so far agrees to derefine the block.
   integer(I4P), allocatable                 :: votes(:)     !< One marker's votes, one per local block.
   integer(I4P)                              :: base_level   !< Level below which no block derefines.
   integer(I4P)                              :: i_marker, b  !< Counters.

   allocate(refine(self%blocks_number), derefine(self%blocks_number), votes(self%blocks_number))
   refine = .false. ; derefine = .true.
   base_level = max(0_I4P, self%adam%tree%iu_ref_levels)
   associate(field=>self%adam%field, tree=>self%adam%tree)
   field%refinements_needed = [(TO_NOT_TOUCH, b=1, self%blocks_number)]
   do i_marker=1, size(self%amr_marker_list)
      ! the criteria of [amr_marker_N], built-in or registered (issue #110, P4.2), in input order
      call self%amr_marker_list(i_marker)%ptr%mark(realm=self, votes=votes, initial=.false.)
      do b=1, self%blocks_number
         if (all(votes(b) /= [TO_BE_REFINED, TO_NOT_TOUCH, TO_BE_DEREFINED])) &
            call mpih%error_stop(msg=': the criterion "'//self%amr_marker_list(i_marker)%ptr%name//'" voted '// &
                                     trim(str(votes(b)))//' (a vote is -1, 0 or 1)')
      enddo
      field%refinements_needed(1:self%blocks_number) = votes
      refine   = refine   .or.  field%refinements_needed(1:self%blocks_number) == TO_BE_REFINED
      derefine = derefine .and. field%refinements_needed(1:self%blocks_number) == TO_BE_DEREFINED
   enddo
   if (self%sinks%is_active) call sink_region(refine=refine, derefine=derefine) ! issue #94
   do b=1, self%blocks_number
      if (refine(b)) then
         field%refinements_needed(b) = TO_BE_REFINED
      elseif (derefine(b) .and. tree%level(field%code(b)) > base_level) then
         field%refinements_needed(b) = TO_BE_DEREFINED
      else
         field%refinements_needed(b) = TO_NOT_TOUCH
      endif
   enddo
   endassociate
   contains
      subroutine sink_region(refine, derefine)
      !< Keep the neighbourhood of every sink on the finest level (issue #94): a block within `r_acc + (frequency / 2 +
      !< 2)` cells of the finest level of a sink (its accretion radius, the half cell a sink may move per step until the
      !< next regrid, and its CIC stencil) is refined below the finest level and never derefined, whatever the other
      !< markers vote. The list is replicated: every rank marks its own blocks.
      logical, intent(inout) :: refine(:)   !< Some marker asks to refine the block.
      logical, intent(inout) :: derefine(:) !< Every marker agrees to derefine the block.
      real(R8P)              :: h, reach, gap(3), lo(3), hi(3) !< Finest spacing, reach, distance to the block box.
      integer(I4P)           :: bb, sk, d, lmax !< Counters, finest level.
      integer(I4P)           :: ncell(3)       !< Cells per block per direction.

      lmax = self%adam%tree%max_level
      ncell = [self%ni, self%nj, self%nk]
      h = huge(1._R8P)
      do d=1, 3
         if (self%adam%grid%null_xyz(d)) cycle
         h = min(h, self%adam%grid%block_dxyz(d,lmax) / real(ncell(d), R8P))
      enddo
      reach = (self%sinks%r_acc_cells + 0.5_R8P * real(max(self%amr%frequency, 1_I4P), R8P) + 2._R8P) * h
      do bb=1, self%blocks_number
         lo = self%adam%field%emin(:,bb) ; hi = self%adam%field%emax(:,bb)
         do sk=1, self%sinks%n
            ! the separation from the block box (0 inside), the minimum image along periodic directions
            gap = sink_separation(grid=self%adam%grid, a=0.5_R8P * (lo + hi), b=self%sinks%x(:,sk))
            gap = max(abs(gap) - 0.5_R8P * (hi - lo), 0._R8P)
            if (sqrt(sum(gap**2)) > reach) cycle
            derefine(bb) = .false.
            if (self%adam%tree%level(self%adam%field%code(bb)) < lmax) refine(bb) = .true.
         enddo
      enddo
      endsubroutine sink_region
   endsubroutine mark_runtime

   ! the built-in markers as refinement criteria (issue #110, P4.2)
   function box_vote(self, realm, b) result(mark)
   !< The geometric box's vote for block `b` at a runtime regrid: refine inside the box below its target level, keep
   !< inside at the target level, derefine elsewhere (outside the box, or inside above the target); as a vote it must not
   !< pin the grid outside its box, as it would if "untouched" vetoed the other markers there.
   class(flume_box_marker), intent(inout) :: self        !< The marker.
   class(realm_object),     intent(in)    :: realm       !< The realm.
   integer(I4P),            intent(in)    :: b           !< Local block index.
   integer(I4P)                           :: mark        !< The vote.
   real(R8P)                              :: centroid(3) !< Block centroid.

   associate(field=>realm%adam%field, tree=>realm%adam%tree)
   centroid = 0.5_R8P * (field%emin(:,b) + field%emax(:,b))
   if (all(centroid >= self%m%box_emin) .and. all(centroid <= self%m%box_emax)) then
      if (tree%level(field%code(b)) < self%m%target_level) then
         mark = TO_BE_REFINED
      elseif (tree%level(field%code(b)) == self%m%target_level) then
         mark = TO_NOT_TOUCH
      else
         mark = TO_BE_DEREFINED
      endif
   else
      mark = TO_BE_DEREFINED
   endif
   endassociate
   endfunction box_vote

   subroutine box_mark(self, realm, votes, initial)
   !< The geometric box: at the initial AMR the additive `mark_by_geometry` (refine inside below the target, leave the
   !< rest untouched), at a runtime regrid the per-block vote (`box_vote`).
   class(flume_box_marker), intent(inout) :: self     !< The marker.
   class(realm_object),     intent(inout) :: realm    !< The realm.
   integer(I4P),            intent(out)   :: votes(:) !< One vote per local block.
   logical,                 intent(in)    :: initial  !< The AMR of the initial condition.
   integer(I4P)                           :: b        !< Counter.

   if (initial) then
      select type(realm)
      class is(flume_common_object)
         call realm%mark_by_geometry(box_emin=self%m%box_emin, box_emax=self%m%box_emax, target_level=self%m%target_level)
      endselect
      votes = realm%adam%field%refinements_needed(1:size(votes))
   else
      do b=1, size(votes, kind=I4P)
         votes(b) = self%vote(realm=realm, b=b)
      enddo
   endif
   endsubroutine box_mark

   function sweep_vote(self, realm, b) result(mark)
   !< A marker that marks every block at once has no per-block vote: `mark` is the only entry.
   class(flume_sweep_marker), intent(inout) :: self  !< The marker.
   class(realm_object),       intent(in)    :: realm !< The realm.
   integer(I4P),              intent(in)    :: b     !< Local block index.
   integer(I4P)                             :: mark  !< The vote.

   mark = TO_NOT_TOUCH
   call mpih%error_stop(msg=': the built-in marker "'//self%name//'" marks every block at once (`mark`), it has no '// &
                            'per-block vote (block '//trim(str(b, .true.))//' of a realm of '//                     &
                            trim(str(realm%adam%field%blocks_number, .true.))//')')
   endfunction sweep_vote

   subroutine fossil_mark(self, realm, votes, initial)
   !< The FOSSIL marker (issue #170): a block is refined towards `delta_fine` when the wall of the solid passes within
   !< `band` of its cells, or a sharp feature within `feature_band` (`ib_object%mark_fossil`), towards `delta_coarse`
   !< otherwise, by the refine/derefine rule of the solid marker. It reads no phi: its vote holds at every regrid.
   class(flume_fossil_marker), intent(inout) :: self     !< The marker.
   class(realm_object),        intent(inout) :: realm    !< The realm.
   integer(I4P),               intent(out)   :: votes(:) !< One vote per local block.
   logical,                    intent(in)    :: initial  !< The AMR of the initial condition (unused: no phi read).
   logical, allocatable                      :: near(:)  !< Blocks near the wall or a feature.
   real(R8P)                                 :: delta    !< Admissible spacing.
   integer(I4P)                              :: b        !< Counter.

   select type(realm)
   class is(flume_common_object)
      allocate(near(realm%blocks_number))
      call realm%ib%mark_fossil(field=realm%adam%field, grid=realm%adam%grid, solid=self%m%solid, band=self%m%band, &
                                feature_band=self%m%feature_band, feature_angle=self%m%feature_angle, near=near)
      realm%adam%field%refinements_needed = [(TO_NOT_TOUCH, b=1, realm%blocks_number)]
      do b=1, realm%blocks_number
         delta = self%m%delta_coarse
         if (near(b)) delta = self%m%delta_fine
         realm%adam%field%refinements_needed(b) = refinement_by_spacing(dc=realm%block_spacing(b=b, &
                                                                        delta_type=self%m%delta_type), delta=delta)
      enddo
   endselect
   votes = realm%adam%field%refinements_needed(1:size(votes))
   endsubroutine fossil_mark

   subroutine solid_mark(self, realm, votes, initial)
   !< The solid marker (`mark_by_solid`); at the initial AMR the distance function is computed first.
   class(flume_solid_marker), intent(inout) :: self     !< The marker.
   class(realm_object),       intent(inout) :: realm    !< The realm.
   integer(I4P),              intent(out)   :: votes(:) !< One vote per local block.
   logical,                   intent(in)    :: initial  !< The AMR of the initial condition.

   select type(realm)
   class is(flume_common_object)
      if (initial) call realm%compute_phi
      call realm%mark_by_solid(solid=self%m%solid, delta_type=self%m%delta_type, delta_fine=self%m%delta_fine, &
                               delta_coarse=self%m%delta_coarse, band=self%m%band)
   endselect
   votes = realm%adam%field%refinements_needed(1:size(votes))
   endsubroutine solid_mark

   subroutine gradient_mark(self, realm, votes, initial)
   !< The gradient marker (`mark_by_gradient`). It reads the ghosts across internal block faces (issue #76): at the
   !< initial AMR the IC sets the interior only, so the host ghosts are refreshed first (local copies and MPI exchange;
   !< the physical faces are not read); without a uniform refinement (iu_ref_levels = 0) no ghost map is built before
   !< the first initial AMR update. At a runtime regrid the caller has refreshed them.
   class(flume_gradient_marker), intent(inout) :: self     !< The marker.
   class(realm_object),          intent(inout) :: realm    !< The realm.
   integer(I4P),                 intent(out)   :: votes(:) !< One vote per local block.
   logical,                      intent(in)    :: initial  !< The AMR of the initial condition.

   select type(realm)
   class is(flume_common_object)
      if (initial) then
         if (.not.allocated(realm%adam%maps%local_map_ghost_cell)) call realm%adam%make_comm_local_maps_ghost_bc
         call realm%adam%field%update_ghost_local(grid=realm%adam%grid, maps=realm%adam%maps, q=realm%q)
         call realm%adam%field%update_ghost_mpi(grid=realm%adam%grid, maps=realm%adam%maps, q=realm%q)
      endif
      call realm%mark_by_gradient(field=self%m%field, ivar=self%m%ivar, tol=self%m%tol, delta_type=self%m%delta_type, &
                                  delta_fine=self%m%delta_fine, delta_coarse=self%m%delta_coarse)
   endselect
   votes = realm%adam%field%refinements_needed(1:size(votes))
   endsubroutine gradient_mark

   subroutine lohner_mark(self, realm, votes, initial)
   !< The Loehner marker (`mark_by_lohner`), runtime regrids only (`runtime_only`): the estimator also reads the ghosts
   !< of the physical faces, which the host cannot fill at the initial AMR (the boundary conditions are the backends').
   class(flume_lohner_marker), intent(inout) :: self     !< The marker.
   class(realm_object),        intent(inout) :: realm    !< The realm.
   integer(I4P),               intent(out)   :: votes(:) !< One vote per local block.
   logical,                    intent(in)    :: initial  !< The AMR of the initial condition (never: runtime only).

   if (initial) call mpih%error_stop(msg=': the Loehner marker "'//self%name//'" acts at runtime regrids only')
   select type(realm)
   class is(flume_common_object)
      call realm%mark_by_lohner(field=self%m%field, ivar=self%m%ivar, refine_tol=self%m%refine_tol,          &
                                derefine_tol=self%m%derefine_tol, epsilon=self%m%epsilon, floor=self%m%floor, &
                                buffer=self%m%buffer)
   endselect
   votes = realm%adam%field%refinements_needed(1:size(votes))
   endsubroutine lohner_mark

   subroutine jeans_mark(self, realm, votes, initial)
   !< The Jeans marker (`mark_by_jeans`): cell-local (no ghosts); at the initial AMR it refines only, never derefines.
   class(flume_jeans_marker), intent(inout) :: self     !< The marker.
   class(realm_object),       intent(inout) :: realm    !< The realm.
   integer(I4P),              intent(out)   :: votes(:) !< One vote per local block.
   logical,                   intent(in)    :: initial  !< The AMR of the initial condition.

   select type(realm)
   class is(flume_common_object)
      if (initial) then
         call realm%mark_by_jeans(jeans_cells=self%m%jeans_cells, jeans_cells_derefine=self%m%jeans_cells_derefine, &
                                  delta_type=self%m%delta_type, refine_only=.true.)
      else
         call realm%mark_by_jeans(jeans_cells=self%m%jeans_cells, jeans_cells_derefine=self%m%jeans_cells_derefine, &
                                  delta_type=self%m%delta_type)
      endif
   endselect
   votes = realm%adam%field%refinements_needed(1:size(votes))
   endsubroutine jeans_mark

   subroutine kolmogorov_mark(self, realm, votes, initial)
   !< The Kolmogorov marker (`mark_by_kolmogorov`). It reads the ghosts across internal block faces, as the gradient
   !< marker: at the initial AMR they are refreshed on the host first (the physical faces are not read), at a runtime
   !< regrid the caller has refreshed them. At the initial AMR it refines only, never derefines.
   class(flume_kolmogorov_marker), intent(inout) :: self     !< The marker.
   class(realm_object),            intent(inout) :: realm    !< The realm.
   integer(I4P),                   intent(out)   :: votes(:) !< One vote per local block.
   logical,                        intent(in)    :: initial  !< The AMR of the initial condition.

   select type(realm)
   class is(flume_common_object)
      if (initial) then
         if (.not.allocated(realm%adam%maps%local_map_ghost_cell)) call realm%adam%make_comm_local_maps_ghost_bc
         call realm%adam%field%update_ghost_local(grid=realm%adam%grid, maps=realm%adam%maps, q=realm%q)
         call realm%adam%field%update_ghost_mpi(grid=realm%adam%grid, maps=realm%adam%maps, q=realm%q)
      endif
      call realm%mark_by_kolmogorov(refine_tol=self%m%refine_tol, derefine_tol=self%m%derefine_tol, refine_only=initial)
   endselect
   votes = realm%adam%field%refinements_needed(1:size(votes))
   endsubroutine kolmogorov_mark

   subroutine register_amr_criterion(self, criterion)
   !< Register a refinement criterion (issue #110, P4): `[amr_marker_N] mode = 6, name = <criterion%name>` selects it
   !< at runtime regrids. The realm keeps a pointer: the program owns the instance, which must have the TARGET attribute
   !< and outlive the simulation (a variable of the main program, or a SAVEd one; not a local of a procedure that returns
   !< before the run); a second criterion with the same name stops the run.
   class(flume_common_object),           intent(inout) :: self      !< The equation.
   class(amr_criterion_object), pointer, intent(in)    :: criterion !< The criterion (a TARGET actual is pointed to).
   type(amr_criterion_pointer), allocatable           :: grown(:)  !< The list, one longer.
   integer(I4P)                                       :: c         !< Counter.

   if (.not.allocated(criterion%name)) call mpih%error_stop(msg=': register_amr_criterion: the criterion has no name')
   if (.not.allocated(self%amr_criteria)) allocate(self%amr_criteria(0))
   do c=1, size(self%amr_criteria)
      if (self%amr_criteria(c)%ptr%name == criterion%name) &
         call mpih%error_stop(msg=': register_amr_criterion: "'//criterion%name//'" is registered twice')
   enddo
   allocate(grown(size(self%amr_criteria) + 1))
   grown(1:size(self%amr_criteria)) = self%amr_criteria
   grown(size(grown))%ptr => criterion
   call move_alloc(grown, self%amr_criteria)
   endsubroutine register_amr_criterion

   subroutine check_regridded_state(self)
   !< Stop on an inadmissible state after a runtime regrid (issue #74): density or pressure not positive on an interior
   !< cell. The conservative prolongation keeps every conserved variable in the range of its stencil, so the density
   !< stays positive, but the pressure is a nonlinear function of the conserved variables and a child of a cell next to
   !< a strong jump can lose it; the run is stopped here, at its cause, rather than later at a non-finite flux.
   class(flume_common_object), intent(inout) :: self    !< The equation.
   integer(I8P)                              :: n       !< Inadmissible cells number.
   integer(I4P)                              :: b, i, j, k !< Counters.
   real(R8P)                                 :: where_(4) !< First inadmissible cell of this rank: x, y, z, rank.

   call self%compute_q_aux_host
   n = 0_I8P
   where_ = [0._R8P, 0._R8P, 0._R8P, -1._R8P]
   do b=1, self%blocks_number
      do k=1, self%nk
         do j=1, self%nj
            do i=1, self%ni
               if (.not.(self%q_aux(1,i,j,k,b) > 0._R8P .and. self%q_aux(5,i,j,k,b) > 0._R8P)) then
                  if (n == 0_I8P) where_ = [self%adam%field%x_cell(i,b), self%adam%field%y_cell(j,b), &
                                            self%adam%field%z_cell(k,b), real(mpih%myrank, R8P)]
                  n = n + 1_I8P
               endif
            enddo
         enddo
      enddo
   enddo
   if (n > 0_I8P) print '(A)', mpih%myrankstr//'regrid: '//trim(str(n))//' inadmissible cells (rho or p <= 0), the '// &
                               'first at x = '//trim(str(where_(1)))//', y = '//trim(str(where_(2)))//', z = '//     &
                               trim(str(where_(3)))
   call MPI_ALLREDUCE(MPI_IN_PLACE, n, 1, MPI_INTEGER8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   if (n > 0_I8P) call mpih%error_stop(msg=': the state after the regrid has '//trim(str(n))//' inadmissible cells '// &
                                           '(rho or p <= 0; see the rank messages above)')
   endsubroutine check_regridded_state

   function is_regrid_step(self) result(yes)
   !< Return whether the step just closed is a runtime regrid step: `[amr] frequency > 0` and the step count a multiple
   !< of it (issue #74). The step count is restored by a restart, so a restarted run regrids on the same steps.
   class(flume_common_object), intent(in) :: self !< The equation.
   logical                                :: yes  !< True on a regrid step.

   yes = .false.
   if (self%amr%frequency <= 0_I4P .or. self%time%it <= 0_I4P) return
   yes = mod(self%time%it, self%amr%frequency) == 0_I4P
   endfunction is_regrid_step

   ! public methods
   subroutine accumulate_seam_skin(self, flux_register, b, fec, weight, skin)
   !< Route one seam face skin of block `b`, face `fec`, weighted by `weight`, to the forest's flux register.
   !<
   !< Shared by the backends (the register is host-side): the CPU packs `skin` from its face fluxes, the FNL backend
   !< packs it on the device and copies it to the host. `skin(v, c)` is the face flux with the cell index `c` running
   !< over the two tangential axes, inner fastest (x faces: j, k; y faces: i, k; z faces: i, j), the register order.
   !< Coarse side (positive register index): the skin is the coarse face. Fine side (negative index): on an intra-realm
   !< AMR seam the skin is 2:1-restricted (2x2 average; 2x1 across the unrefined z of a quadtree, issue #46) into this
   !< block's quadrant of the coarse face, the quadrant offset
   !< precomputed by the forest from the Morton codes (`maps%amr_seam_quadrant`); on an inter-realm mirror seam (same
   !< resolution) it is accumulated unrestricted into the register faces it overlaps (`maps%seam_overlap`, issue #51:
   !< the blocks of the two realms need not line up; one full-skin overlap when they do).
   !<
   !< FLUME weighs every stage by its SSP coefficient, `weight = beta_s`: the register then holds the flux of the
   !< whole step, `sum_s beta_s F_s`, exactly the flux the committed update `q + dt sum_s beta_s dq_s` used, and the
   !< end-of-step correction restores conservation to round-off (issue #35, P5; AMReX non-subcycled flux register).
   class(flume_common_object),  intent(in)    :: self                !< The equation.
   class(flux_register_object), intent(inout) :: flux_register       !< Forest's flux register.
   integer(I4P),                intent(in)    :: b                   !< Block index.
   integer(I4P),                intent(in)    :: fec                 !< Face (1..6: -x, +x, -y, +y, -z, +z).
   real(R8P),                   intent(in)    :: weight              !< Stage weight.
   real(R8P),                   intent(in)    :: skin(1:,1:)         !< Face skin (nv, inner_n*outer_n).
   real(R8P), allocatable                     :: slab(:,:)           !< Register-shaped contribution (nv_reg, nface_cells).
   real(R8P), allocatable                     :: fine_face(:,:,:)    !< Weighted fine face (nv, inner_n, outer_n).
   integer(I4P)                               :: sgn_idx, face_idx   !< Signed and absolute register face index.
   integer(I4P)                               :: inner_n, outer_n    !< Tangential cell counts.
   integer(I4P)                               :: ioff, joff          !< Fine-block quadrant offset.
   integer(I4P)                               :: nv                  !< Skin variables number.
   integer(I4P)                               :: ratios(2)           !< Refinement ratios of the tangential axes.
   integer(I4P)                               :: i, o                !< Inner and outer tangential counters.

   sgn_idx = self%adam%maps%inter_realm_face_register_index(b, fec)
   if (sgn_idx == 0_I4P) return
   face_idx = abs(sgn_idx)
   if (face_idx > flux_register%nfaces) return
   if (.not.allocated(flux_register%face(face_idx)%F_coarse)) return
   select case(fec)
   case(1_I4P, 2_I4P)
      inner_n = self%nj ; outer_n = self%nk
   case(3_I4P, 4_I4P)
      inner_n = self%ni ; outer_n = self%nk
   case default
      inner_n = self%ni ; outer_n = self%nj
   endselect
   nv = size(skin, dim=1)
   if (sgn_idx < 0_I4P .and. flux_register%face(face_idx)%seam_kind == SEAM_KIND_INTER_REALM) then
      ! same-resolution (mirror) inter-realm seam: the skin goes unrestricted into every register face it overlaps
      ! (issues #37, #51)
      associate(mp => self%adam%maps)
         call flux_register%accumulate_fine_overlaps(                                                                &
            overlaps=mp%seam_overlap(:, mp%seam_overlap_start(b, fec):mp%seam_overlap_start(b, fec) +                 &
                                        mp%seam_overlap_count(b, fec) - 1_I4P),                                     &
            inner_n=inner_n, skin=skin, weight=weight)
      endassociate
      return
   endif
   if (size(skin, dim=2) /= inner_n * outer_n .or. flux_register%face(face_idx)%nface_cells /= inner_n * outer_n) &
      call mpih%error_stop(msg=': accumulate_seam_skin: skin size differs from the register face (block '// &
                               trim(str(b))//', face '//trim(str(fec))//')')
   allocate(slab(size(flux_register%face(face_idx)%F_coarse, dim=1), inner_n * outer_n))
   slab = 0._R8P
   if (sgn_idx > 0_I4P) then
      slab(1:nv,:) = weight * skin
      call flux_register%accumulate_coarse_flux(face_index=face_idx, stage=1_I4P, flux_face=slab)
   else
      ioff = 0_I4P ; joff = 0_I4P
      if (allocated(self%adam%maps%amr_seam_quadrant)) then
         ioff = self%adam%maps%amr_seam_quadrant(1, b, fec)
         joff = self%adam%maps%amr_seam_quadrant(2, b, fec)
      endif
      allocate(fine_face(nv, inner_n, outer_n))
      ! the skin is (nv, inner_n*outer_n), inner fastest: copied by a loop, not `reshape`, which nvfortran runs through
      ! its general array runtime with heap traffic on every call (FNL on an A30: the device waited 59 ms per RK stage
      ! for this host loop, 3.6 ms with the loop; src/tests/flume/speedup/profile-couette3d/README.md, "Time with no
      ! kernel running")
      do o=1, outer_n
         do i=1, inner_n
            fine_face(:, i, o) = weight * skin(:, i + (o - 1_I4P) * inner_n)
         enddo
      enddo
      ratios = face_tangential_ratios(fec=fec, refine_ratio=self%adam%maps%refine_ratio)
      call restrict_fine_face_to_quadrant(fine_face=fine_face, inner_n=inner_n, outer_n=outer_n, ioff=ioff, joff=joff, &
                                          slab=slab, inner_ratio=ratios(1), outer_ratio=ratios(2))
      call flux_register%accumulate_fine_flux(face_index=face_idx, stage=1_I4P, flux_face=slab)
   endif
   endsubroutine accumulate_seam_skin

   subroutine add_seam_gravity_work(self, flux_register, b, fec, skin)
   !< Add the gravity work of self-gravity across a 2:1 AMR seam to the energy row of a seam skin (issue #81, P5b), so
   !< that the end-of-step reflux makes `E + W` telescope exactly at the seam.
   !<
   !< The potential sources give each cell `1/2 g F` per face (`add_potential_sources`), `g` its own face gravity and `F`
   !< the face mass flux. The mass update moves `A_f F_f` across every fine sub-face f of a coarse face, which changes
   !< `W` by `s A_f F_f (Phi_f - Phi_C)` (`s = +1` when the fine side lies at +axis of the coarse cell C), so exact
   !< `E + W` needs the seam's energy sources to sum to `s sum_f A_f F_f (Phi_C - Phi_f)`; the two kernels give instead
   !< the multigrid's mean-flux gravity (`(mean_f - Phi_C) / (1.5 h)` on both sides). The difference rides on the
   !< register's energy entry, which the reflux turns into `sgn (G_coarse - G_fine) / H` in the coarse cell:
   !<   - coarse skin: `G_c = -s 1/2 g_c F_c H` (takes the coarse cell's own seam source back);
   !<   - fine skin: `G_f = -F_f (Phi_C - Phi_f) + s 1/2 g_f F_f h` (the exact two-point work, less the fine cell's own
   !<     source, which stays: the fine cells keep the consistent gravity).
   !< The fine side recovers `Phi_C` from its ghost, `Phi_C = mean_f - 1.5 (Phi_f - Phi_ghost)` (the multigrid's ghost
   !< fill), `mean_f` the mean of the fine skin cells of the coarse face. Every term is per stage, weighted with the
   !< fluxes, so the identity holds stage by stage. Exact only where the reflux corrects every seam cell (not under the
   !< `troubled` reflux policy) and the positivity limiter does not act (its gravity energy correction, M7).
   class(flume_common_object),  intent(in)    :: self          !< The equation.
   class(flux_register_object), intent(in)    :: flux_register !< Forest's flux register.
   integer(I4P),                intent(in)    :: b             !< Block index.
   integer(I4P),                intent(in)    :: fec           !< Face (1..6: -x, +x, -y, +y, -z, +z).
   real(R8P),                   intent(inout) :: skin(1:,1:)   !< Face skin (nv, inner_n*outer_n).
   integer(I4P)                               :: sgn_idx       !< Signed register face index.
   integer(I4P)                               :: axis          !< Face normal axis.
   integer(I4P)                               :: s             !< +1 when the fine side lies at +axis of the coarse.
   integer(I4P)                               :: inner_n, outer_n !< Tangential cell counts.
   integer(I4P)                               :: ratios(2)     !< Tangential refinement ratios.
   integer(I4P)                               :: a, o, c, a0, o0, aa, oo !< Tangential counters.
   integer(I4P)                               :: ijk(3), gijk(3) !< Skin cell and its ghost.
   real(R8P)                                  :: dx            !< Normal spacing of this block.
   real(R8P)                                  :: g             !< Face gravity, -(Phi_+ - Phi_-) / dx.
   real(R8P)                                  :: phi_f, phi_g, phi_mean, phi_c !< Potentials.

   if (.not.(self%physics%gravity%self_gravity .and. self%elliptic%is_multigrid())) return
   if (has_inert_energy(self%physics%model)) return ! a barotropic gas has no energy row (issue #100, P4)
   sgn_idx = self%adam%maps%inter_realm_face_register_index(b, fec)
   if (sgn_idx == 0_I4P) return
   if (abs(sgn_idx) > flux_register%nfaces) return
   if (flux_register%face(abs(sgn_idx))%seam_kind /= SEAM_KIND_INTRA_REALM_AMR) return
   axis = (fec + 1_I4P) / 2_I4P
   dx = self%adam%field%dxyz(axis,b)
   select case(fec)
   case(1_I4P, 2_I4P)
      inner_n = self%nj ; outer_n = self%nk
   case(3_I4P, 4_I4P)
      inner_n = self%ni ; outer_n = self%nk
   case default
      inner_n = self%ni ; outer_n = self%nj
   endselect
   ratios = face_tangential_ratios(fec=fec, refine_ratio=self%adam%maps%refine_ratio)
   if (sgn_idx > 0_I4P) then ! coarse side
      s = merge(1_I4P, -1_I4P, mod(fec, 2_I4P) == 0_I4P)
   else                      ! fine side
      s = merge(1_I4P, -1_I4P, mod(fec, 2_I4P) == 1_I4P)
   endif
   do o=1, outer_n
      do a=1, inner_n
         c = a + (o - 1_I4P) * inner_n
         call cells(a, o, ijk, gijk)
         phi_f = self%phi_grav(ijk(1),ijk(2),ijk(3),b)
         phi_g = self%phi_grav(gijk(1),gijk(2),gijk(3),b)
         if (mod(fec, 2_I4P) == 1_I4P) then
            g = -(phi_f - phi_g) / dx
         else
            g = -(phi_g - phi_f) / dx
         endif
         if (sgn_idx > 0_I4P) then
            skin(IQ_RE,c) = skin(IQ_RE,c) - s * 0.5_R8P * g * skin(IQ_R,c) * dx
         else
            a0 = ((a - 1_I4P) / ratios(1)) * ratios(1)
            o0 = ((o - 1_I4P) / ratios(2)) * ratios(2)
            phi_mean = 0._R8P
            do oo=o0+1, o0+ratios(2)
               do aa=a0+1, a0+ratios(1)
                  call cells(aa, oo, ijk, gijk)
                  phi_mean = phi_mean + self%phi_grav(ijk(1),ijk(2),ijk(3),b)
               enddo
            enddo
            phi_mean = phi_mean / real(ratios(1) * ratios(2), R8P)
            phi_c = phi_mean - MG_SEAM_GHOST_SCALE * (phi_f - phi_g)
            skin(IQ_RE,c) = skin(IQ_RE,c) - skin(IQ_R,c) * (phi_c - phi_f) + s * 0.5_R8P * g * skin(IQ_R,c) * dx
         endif
      enddo
   enddo
   contains
      subroutine cells(ai, oi, sk, gh)
      !< The skin cell at tangential (ai, oi) of face fec and its ghost across the face.
      integer(I4P), intent(in)  :: ai, oi  !< Inner, outer tangential indexes.
      integer(I4P), intent(out) :: sk(3)   !< Skin cell.
      integer(I4P), intent(out) :: gh(3)   !< Ghost cell.
      integer(I4P)              :: n_axis  !< Cells along the normal.

      select case(fec)
      case(1_I4P, 2_I4P)
         sk = [0_I4P, ai, oi] ; n_axis = self%ni
      case(3_I4P, 4_I4P)
         sk = [ai, 0_I4P, oi] ; n_axis = self%nj
      case default
         sk = [ai, oi, 0_I4P] ; n_axis = self%nk
      endselect
      gh = sk
      if (mod(fec, 2_I4P) == 1_I4P) then
         sk(axis) = 1_I4P ; gh(axis) = 0_I4P
      else
         sk(axis) = n_axis ; gh(axis) = n_axis + 1_I4P
      endif
      endsubroutine cells
   endsubroutine add_seam_gravity_work

   subroutine allocate_common(self)
   !< Allocate common data.
   class(flume_common_object), intent(inout) :: self       !< The equation.
   integer(I4P)                              :: alloc_stat !< Allocation status.
   character(999)                            :: alloc_msg  !< Allocation error message.

   associate(nv=>self%physics%nv, nv_aux=>self%physics%nv_aux, ngc=>self%ngc, ni=>self%ni, nj=>self%nj, nk=>self%nk, &
             nb=>self%nb)
   allocate(self%q(1:nv,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:nb), stat=alloc_stat, errmsg=alloc_msg)
   if (alloc_stat /= 0_I4P) call mpih%error_stop(msg=': failed to allocate q: '//trim(alloc_msg))
   allocate(self%dq(1:nv,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:nb), stat=alloc_stat, errmsg=alloc_msg)
   if (alloc_stat /= 0_I4P) call mpih%error_stop(msg=': failed to allocate dq: '//trim(alloc_msg))
   allocate(self%q_aux(1:nv_aux,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:nb), stat=alloc_stat, errmsg=alloc_msg)
   if (alloc_stat /= 0_I4P) call mpih%error_stop(msg=': failed to allocate q_aux: '//trim(alloc_msg))
   if (self%physics%gravity%is_balanced .and. (self%numerics%is_hybrid .or. self%numerics%hybrid_sensor_diagnostics)) then
      allocate(self%rho_eq(1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:nb), stat=alloc_stat, errmsg=alloc_msg)
      if (alloc_stat /= 0_I4P) call mpih%error_stop(msg=': failed to allocate rho_eq: '//trim(alloc_msg))
      self%rho_eq = 0._R8P
   endif
   self%rho_eq_valid = .false.
   endassociate
   self%q     = 0._R8P
   self%dq    = 0._R8P
   self%q_aux = 0._R8P
   endsubroutine allocate_common

   subroutine compute_phi(self)
   !< Compute the distance function of the immersed solids on the host (a no-op without solids); the solids are
   !< static, so the backends compute it once per grid (initialization, restart, initial AMR). The ghost maps of the
   !< eikonal sweeps follow the distance function (make_ib_maps).
   class(flume_common_object), intent(inout) :: self !< The equation.

   if (self%ib%solids_number > 0_I4P) then
      call self%ib%compute_phi(field=self%adam%field, grid=self%adam%grid, verbose=.true.)
      call self%make_ib_maps
      call self%report_ib_points
      if (self%ib%conservation_history) call self%ib_monitor_fractions
   endif
   endsubroutine compute_phi

   subroutine ib_domain_faces(self, on_min, on_max)
   !< Flag the faces of the blocks in use that lie on the domain's non-periodic faces, per axis (#178 5.1).
   class(flume_common_object), intent(in)  :: self          !< The equation.
   logical, allocatable,       intent(out) :: on_min(:,:)   !< On the low face of axis d [3, blocks].
   logical, allocatable,       intent(out) :: on_max(:,:)   !< On the high face of axis d [3, blocks].
   real(R8P)                               :: lo(3), hi(3)  !< Block extent.
   integer(I4P)                            :: b, d          !< Counters.

   allocate(on_min(3,max(self%blocks_number, 1_I4P)), on_max(3,max(self%blocks_number, 1_I4P)), source=.false.)
   do b=1, self%blocks_number
      associate(f=>self%adam%field, g=>self%adam%grid)
      lo = [f%x_cell(1,b), f%y_cell(1,b), f%z_cell(1,b)] - 0.5_R8P * f%dxyz(:,b)
      hi = [f%x_cell(self%ni,b), f%y_cell(self%nj,b), f%z_cell(self%nk,b)] + 0.5_R8P * f%dxyz(:,b)
      do d=1, 3
         if (g%is_ijk_periodic(d) .or. g%null_xyz(d)) cycle
         on_min(d,b) = abs(lo(d) - g%domain_emin(d)) <= 0.5_R8P * f%dxyz(d,b)
         on_max(d,b) = abs(hi(d) - g%domain_emax(d)) <= 0.5_R8P * f%dxyz(d,b)
      enddo
      endassociate
   enddo
   endsubroutine ib_domain_faces

   subroutine ib_monitor_fractions(self)
   !< The fluid fractions of the current grid (#178 5.1); a regrid recomputes them and keeps the references (the regrid's
   !< own mass change then shows in D_h). The monitors start at the first stage of the run (the backend's stage hook
   !< calls `ib_monitor_save` on the stage's state, the start state, before it adds that stage's fluxes): phi is also
   !< built during the initial refinement, before the initial condition.
   class(flume_common_object), intent(inout) :: self    !< The equation.
   real(R8P)                                 :: measure !< Fluid measure.
   integer(I4P)                              :: b       !< Counter.

   if (allocated(self%ib_frac)) deallocate(self%ib_frac)
   allocate(self%ib_frac(self%ni,self%nj,self%nk,max(self%blocks_number, 1_I4P)), source=1._R8P)
   call self%ib%fluid_fractions(field=self%adam%field, grid=self%adam%grid, blocks_number=self%blocks_number, &
                                frac=self%ib_frac, exact=self%ib_frac_exact)
   measure = 0._R8P
   do b=1, self%blocks_number
      measure = measure + sum(self%ib_frac(:,:,:,b)) * product(self%adam%field%dxyz(:,b), mask=.not.self%adam%grid%null_xyz)
   enddo
   call MPI_ALLREDUCE(MPI_IN_PLACE, measure, 1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   if (mpih%myrank == 0) print '(A,ES24.16E3,A)', mpih%myrankstr//'[solids] fluid measure (sum of fractions x volumes): ', &
                                                  measure, merge(' (exact fractions)     ', ' (FOSSIL surface: sign)', &
                                                                 self%ib_frac_exact)
   if (.not.allocated(self%ib_leak)) then
      allocate(self%ib_leak(self%ib%solids_number), source=0._R8P)
      self%ib_outflow = 0._R8P
   endif
   endsubroutine ib_monitor_fractions

   subroutine ib_monitor_save(self, q)
   !< The conservation monitors of the immersed solids (issue #178 5.1; #64 section 4.6), one row per call to
   !< `<output_basename>-ib_conservation.dat` (collective): with M_h the fluid mass weighted by the exact fluid fractions,
   !< M_c the mass of the cells with phi <= 0 (the staircase the flux difference updates), B the mass out of the domain
   !< faces next to fluid and L_h(s) the mass the wall faces of solid s let in (the stages' wall fluxes, Butcher-weighted),
   !< it writes it, t, M_h, D_h / M_h(0) with D_h = M_h - M_h(0) + B, the staircase identity
   !< (M_c - M_c(0) + B + sum_s L_h(s)) / M_c(0) (round-off when the fluid cells change only through their faces), B and
   !< every L_h(s). With `[solids] conservation_tol` > 0 a |D_h| / M_h(0) above it warns, or stops the run with
   !< `conservation_error`. The first call sets M_h(0), M_c(0) and writes the header. The cut cells whose centre is in
   !< the solid enter M_h with the sharp closure's ghost values of q (#178 5.3): q's own solid cells hold what the
   !< committed state kept, the initial state under `closure = silw` (the fills write the stages' states), so the sum
   !< takes them from the closure's fill of q, returned without a scatter (collective, the clouds' gather; no counter
   !< moves). Under the legacy closure they are q's own.
   class(flume_common_object), intent(inout) :: self !< The equation.
   real(R8P), intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Host state (read only; the fill's
                                                                            !< interface, whose gather reads it).
   real(R8P), allocatable                    :: sums(:) !< M_h, M_c, B, L_h(:).
   real(R8P), allocatable                    :: gv(:,:) !< The closure's ghost values.
   real(R8P)                                 :: vol, dh !< Cell volume, relative defect.
   integer(I4P)                              :: b, i, j, k, ns !< Counters, all-solids slot.
   integer(I4P)                              :: g      !< Ghost point.
   character(32)                             :: fmt !< Row format.
   logical                                   :: start !< The start row.

   ns = self%ib%solids_number + 1_I4P
   allocate(sums(3+self%ib%solids_number), source=0._R8P)
   do b=1, self%blocks_number
      vol = product(self%adam%field%dxyz(:,b), mask=.not.self%adam%grid%null_xyz)
      do k=1, self%nk
         do j=1, self%nj
            do i=1, self%ni
               sums(1) = sums(1) + self%ib_frac(i,j,k,b) * q(IQ_R,i,j,k,b) * vol
               if (self%ib%phi(ns,i,j,k,b) <= 0._R8P) sums(2) = sums(2) + q(IQ_R,i,j,k,b) * vol
            enddo
         enddo
      enddo
   enddo
   if (self%ib%closure == 'silw') then ! the cut cells inside the solid at the closure's ghost values, not q's (#178 5.3)
      call self%silw_fill(q=q, values=gv)
      associate(p=>self%ib_points)
      do g=1, p%ngp
         if (p%gp_solid(g) < 1) cycle
         associate(i=>p%gp_cell(1,g), j=>p%gp_cell(2,g), k=>p%gp_cell(3,g), b=>p%gp_cell(4,g))
         sums(1) = sums(1) + self%ib_frac(i,j,k,b) * (gv(IQ_R,g) - q(IQ_R,i,j,k,b)) * &
                             product(self%adam%field%dxyz(:,b), mask=.not.self%adam%grid%null_xyz)
         endassociate
      enddo
      endassociate
   endif
   sums(3) = self%ib_outflow ; sums(4:) = self%ib_leak
   call MPI_ALLREDUCE(MPI_IN_PLACE, sums, size(sums), MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   start = .not.self%ib_monitor_started ! the start row: called by the first stage of a step, the step before it
   if (start) then
      self%ib_monitor_started = .true.
      self%ib_mass0 = sums(1:2)
      if (mpih%myrank == 0) then
         open(newunit=self%ib_monitor_unit, file=trim(self%io%output_basename)//'-ib_conservation.dat', status='replace', &
              action='write')
         write(self%ib_monitor_unit, '(A)') '# it t M_h D_h/M_h(0) staircase_identity B L_h(1..solids)'// &
                                            merge(' (exact fractions)     ', ' (FOSSIL surface: sign)', self%ib_frac_exact)
      endif
   endif
   dh = (sums(1) - self%ib_mass0(1) + sums(3)) / self%ib_mass0(1)
   if (mpih%myrank == 0) then
      write(fmt, '(A,I0,A)') '(I10,', 5 + self%ib%solids_number, 'ES24.15E3)'
      write(self%ib_monitor_unit, fmt) merge(self%time%it - 1_I4P, self%time%it, start), self%time%time, sums(1), dh, &
         (sums(2) - self%ib_mass0(2) + sums(3) + sum(sums(4:))) / self%ib_mass0(2), sums(3:)
      flush(self%ib_monitor_unit)
   endif
   if (self%ib%conservation_tol > 0._R8P .and. abs(dh) > self%ib%conservation_tol) then
      if (self%ib%conservation_error) then
         call mpih%error_stop(msg=': [solids].(conservation_tol): |D_h| / M_h(0) = '//trim(str(abs(dh)))//' at step '// &
                                  trim(str(self%time%it, .true.))//' (#178 5.1)')
      elseif (mpih%myrank == 0) then
         print '(A)', mpih%myrankstr//'warning: [solids] |D_h| / M_h(0) = '//trim(str(abs(dh)))//' above conservation_tol '// &
                      trim(str(self%ib%conservation_tol))//' at step '//trim(str(self%time%it, .true.))//' (#178 5.1)'
      endif
   endif
   endsubroutine ib_monitor_save

   subroutine report_ib_points(self)
   !< Build the point sets of the sharp closure on the current grid and print their totals (issue #178 1.3), when the
   !< environment variable `ADAM_IB_POINTS_REPORT` is set (any value): the lists follow phi, so they are rebuilt at
   !< initialization, restart and every regrid. Until the closure uses them (#178 3.1) they change nothing, and the build
   !< is not strict: a ghost point without a unique foot point or a full-rank cloud, and a cloud node off the ghost
   !< point's level, are counted, not fatal. The totals are sums over the ranks, the same for any decomposition, plus
   !< three decomposition-free checksums: the sums of |P_a|^2 over the ghost points, of the squared weights, and of the
   !< density fitted at the foot points from the cloud values (local ones and those gathered from the other ranks, 1.4).
   !< Collective.
   class(flume_common_object), intent(inout) :: self !< The equation.
   character(len=1)                          :: v    !< Environment value.
   integer(I4P)                              :: st   !< Variable status.
   integer(I8P)                              :: counts(7) !< Ghost points, nodes, remote nodes, slots, ambiguous,
                                                          !< deficient, level.
   real(R8P)                                 :: sums(3)   !< Checksums.
   real(R8P), allocatable                    :: buffer(:,:) !< Gathered values of the remote nodes.
   real(R8P)                                 :: value     !< Value at a node.
   integer(I4P)                              :: g, c, f   !< Counters.

   call get_environment_variable('ADAM_IB_POINTS_REPORT', v, status=st)
   if (self%ib%closure == 'silw') then ! the closure's lists: strict (the default's tolerant until its first stage)
      call self%ib_points%build(ib=self%ib, field=self%adam%field, grid=self%adam%grid, tree=self%adam%tree, &
                                alpha=self%ib%silw_alpha, strict=.not.(self%silw_auto .and. .not.self%silw_checked), &
                                viscous=any(self%ib%bc_type == BCS_ISOTHERMAL))
      if (st == 1) return ! no report asked
   else
      if (st == 1) return ! not set
      call self%ib_points%build(ib=self%ib, field=self%adam%field, grid=self%adam%grid, tree=self%adam%tree, &
                                alpha=self%ib%silw_alpha, strict=.false.)
   endif
   associate(p=>self%ib_points)
   counts = int([p%ngp, p%ncl, p%n_remote, p%nslots, p%n_ambiguous, p%n_rank_deficient, p%n_level], I8P)
   call p%gather(q=self%q, buffer=buffer)
   sums = 0._R8P
   do g=1, p%ngp
      sums(1) = sums(1) + sum(p%gp_foot(:,g)**2)
      do c=p%cl_off(g), p%cl_off(g+1)-1
         do f=1, size(p%cl_w, dim=1)
            sums(2) = sums(2) + p%cl_w(f,c)**2
         enddo
         ! the fit of the density at the foot point from the cloud values, local or gathered (issue #178 1.4)
         if (p%cl_slot(c) == 0) then
            value = self%q(1,p%cl_cell(1,c),p%cl_cell(2,c),p%cl_cell(3,c),p%cl_cell(4,c))
         else
            value = buffer(1,p%cl_slot(c))
         endif
         sums(3) = sums(3) + p%cl_w(1,c) * value
      enddo
   enddo
   endassociate
   call MPI_ALLREDUCE(MPI_IN_PLACE, counts, size(counts), MPI_INTEGER8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, sums, size(sums), MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   if (mpih%myrank == 0) print '(A,7I12,3ES24.16)', 'ib points (#178 1.3, 1.4): ghost points, cloud nodes, remote '// &
                                  'nodes, gather slots, ambiguous, rank deficient, off level; checksums |P_a|^2, w^2, '// &
                                  'rho fitted at P_a: ', counts, sums
   endsubroutine report_ib_points

   subroutine make_ib_maps(self)
   !< Build the ghost maps of the eikonal sweeps (#156 L2): the realm's ghost maps restricted to the ghost cells the
   !< sweeps read. A sweep updates only the interior cells inside a solid (phi > 0) from their six face neighbours
   !< (`ib_object%evolve_eikonal` and its FNL twin), so the only ghost values it reads lie in the ghost layer next to a
   !< solid cell on a block face. The exchanges before and between the sweeps fill those cells only; the main exchange
   !< after the sweeps fills every ghost. Collective. Rebuilt with phi, after every map change.
   class(flume_common_object), intent(inout) :: self !< The equation.
   logical, allocatable                      :: keep(:,:,:,:) !< Ghost cells the sweeps read [nb, i, j, k].
   integer(I4P)                              :: b, i, j, k, s !< Counters.

   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, ngc=>self%ngc, nb=>self%blocks_number, phi=>self%ib%phi, &
             solids=>self%ib%solids_number)
   allocate(keep(1:nb, 1-ngc:ni+ngc, 1-ngc:nj+ngc, 1-ngc:nk+ngc), source=.false.)
   do b=1, nb
      do k=1, nk
         do j=1, nj
            do i=1, ni
               if (.not.any(phi(1:solids,i,j,k,b) > 0._R8P)) cycle
               if (i == 1)  keep(b,0,j,k)    = .true.
               if (i == ni) keep(b,ni+1,j,k) = .true.
               if (j == 1)  keep(b,i,0,k)    = .true.
               if (j == nj) keep(b,i,nj+1,k) = .true.
               if (k == 1)  keep(b,i,j,0)    = .true.
               if (k == nk) keep(b,i,j,nk+1) = .true.
            enddo
         enddo
      enddo
   enddo
   call self%ib_maps%make_restricted_ghost_maps(parent=self%adam%maps, ngc=ngc, keep=keep)
   self%ib_maps_generation = self%ib_maps_generation + 1_I4P
   call mpih%print_message('eikonal ghost maps (#156 L2): '//trim(str(count(keep)))//' ghost cells, '//               &
                           trim(str(rows(self%ib_maps%local_map_ghost_cell)))//' of '//                             &
                           trim(str(rows(self%adam%maps%local_map_ghost_cell)))//' local rows, '//                  &
                           trim(str(self%ib_maps%comm_map_recv_ptr_ghost(mpih%procs_number)))//' of '//             &
                           trim(str(self%adam%maps%comm_map_recv_ptr_ghost(mpih%procs_number)))//' MPI receive slots, '// &
                           merge('with   ', 'without', self%ib_maps%restricted_uncovered)//' BC, '//            &
                           merge('with   ', 'without', self%ib_maps%restricted_derived)//' blend')
   endassociate
   contains
      pure integer(I4P) function rows(map)
      !< Rows of a map (0 when unallocated).
      integer(I8P), allocatable, intent(in) :: map(:,:) !< The map.

      rows = 0_I4P ; if (allocated(map)) rows = int(size(map, dim=1), I4P)
      endfunction rows
   endsubroutine make_ib_maps

   subroutine compute_fields_number(self, file_parameters, fields_number)
   !< Compute the block-sized fields FLUME allocates per block, the `fields_number` of the blocks budget.
   !<
   !< Both backends allocate the same nb-sized arrays, on the host (CPU) or on the device (FNL): `q`, `dq` (2 nv),
   !< `q_aux` (nv_aux), the three face fluxes (nv each, at their own size: `(ni+1) nj nk` cells for x, no ghosts, so the
   !< three count as `ceiling(nv x face cells / stored cells)` fields, #146; a 2-D block's are a tenth of one, counted as
   !< three whole fields before) and the Runge-Kutta stages
   !< (the SELAH stepper's registers, `stepper_stored_fields` nv, its residual register included, #132), plus the positivity limiter's cell factors (nv, q-shaped for the ghost exchange),
   !< the fourth-order gravity energy correction (1, every run, issue #73 M7-G2a), the equilibrium residual of the
   !< well-balanced mode (nv, M7-G2b), the gravitational potential (1, issue #81), the eddy viscosity (1, issue #119) and
   !< the immersed solids' distance function (solids + 1, issue #118).
   !< Requires `physics`, `numerics` and `turbulence` initialized; parses `[runge_kutta]` into `ts` (its library parser).
   class(flume_common_object), intent(inout) :: self            !< The equation.
   type(file_ini),             intent(in)    :: file_parameters !< Simulation parameters ini file handler.
   integer(I4P),               intent(out)   :: fields_number   !< Block-sized fields allocated per block.
   integer(I4P)                              :: stages_number   !< Runge-Kutta stage fields.
   integer(I4P)                              :: error           !< Error status.
   logical                                   :: ev, has_ev      !< A face's wall-model eddy viscosity, any face's.
   integer(I4P)                              :: solids_number   !< Immersed solids (issue #118).
   integer(I4P)                              :: f               !< Face counter.
   character(99)                             :: definition      !< A solid's definition (FOSSIL solids carry normals).
   integer(I4P)                              :: n(4)            !< [grid] ni, nj, nk, ngc.
   real(R8P)                                 :: face_cells      !< Cells of the three face fluxes of a block.
   real(R8P)                                 :: stored_cells    !< Cells a block-sized field stores, ghosts included.
   character(len=8), parameter               :: BC_SECTIONS(6)=['bc_x_min', 'bc_x_max', 'bc_y_min', 'bc_y_max', 'bc_z_min', 'bc_z_max'] !< Face sections.

   ! [runge_kutta] through the library parser, before ts%initialize (#80 P3: no app peek of a library section)
   call self%ts%load_from_file(file_parameters=file_parameters)
   stages_number = stepper_stored_fields(scheme=self%ts%scheme)
   if (stages_number < 0_I4P) &
      call mpih%error_stop(msg=': unknown Runge-Kutta scheme "'//self%ts%scheme//'" in [runge_kutta].(scheme)')
   ! the face fluxes at their own size (#146): the block sizes from [grid], read raw (the grid reads and checks them)
   n = [16_I4P, 16_I4P, 16_I4P, 2_I4P]
   call file_parameters%get(section_name='grid', option_name='ni',  val=n(1), error=error)
   call file_parameters%get(section_name='grid', option_name='nj',  val=n(2), error=error)
   call file_parameters%get(section_name='grid', option_name='nk',  val=n(3), error=error)
   call file_parameters%get(section_name='grid', option_name='ngc', val=n(4), error=error)
   face_cells = real(n(1) + 1, R8P) * n(2) * n(3) + real(n(1), R8P) * (n(2) + 1) * n(3) + real(n(1), R8P) * n(2) * (n(3) + 1)
   stored_cells = real(n(1) + 2 * n(4), R8P) * (n(2) + 2 * n(4)) * (n(3) + 2 * n(4))
   fields_number = self%physics%nv * (2_I4P + stages_number) + self%physics%nv_aux + &
                   min(3_I4P * self%physics%nv, ceiling(self%physics%nv * face_cells / stored_cells, I4P))
   if (self%numerics%positivity_limiter == POSITIVITY_LIMITER_CELL) fields_number = fields_number + self%physics%nv
   fields_number = fields_number + 1_I4P
   if (self%is_equilibrium_balanced()) fields_number = fields_number + self%physics%nv
   if (self%physics%gravity%has_potential) fields_number = fields_number + 1_I4P
   ! the eddy viscosity (issue #119, T1), also for the wall model's own below h alone (read here: the boundary conditions are loaded later)
   has_ev = .false.
   do f=1, 6
      call file_parameters%get(section_name=BC_SECTIONS(f), option_name='wall_model_eddy_viscosity', val=ev, error=error)
      if (error == 0) has_ev = has_ev .or. ev
   enddo
   if (self%turbulence%is_active .or. has_ev) fields_number = fields_number + 1_I4P
   if (self%numerics%is_hybrid) fields_number = fields_number + 1_I4P ! the sensor, 1 component (#175 3.2, #186 2.2)
   if (self%physics%gravity%is_balanced .and. (self%numerics%is_hybrid .or. self%numerics%hybrid_sensor_diagnostics)) &
      fields_number = fields_number + 1_I4P ! hydrostatic equilibrium density rho_eq (#186, 2.2)
   if (self%physics%hevi%is_active) fields_number = fields_number + 3_I4P ! hevi_dp_eq, hevi_s_eq, hevi_t_eq (#186, 3.3)
   ! the immersed solids' distance function `ib%phi` (solids + 1 fields, `ib_fnl%phi_gpu` on the device), read as
   ! ib_object%load_from_file reads it (the IB is initialized after the budget): out of the budget, a large node's
   ! capacity overcommitted the host by these fields (issue #118)
   call ini_get(file_parameters, 'solids', 'number', solids_number, default=ini_count_sections(file_parameters, 'solid_'))
   if (solids_number > 0_I4P) fields_number = fields_number + solids_number + 1_I4P
   ! the wall normals of the FOSSIL solids, three fields each (`ib%normal`, issue #170)
   do f=1, solids_number
      call file_parameters%get(section_name='solid_'//trim(str(f, .true.)), option_name='definition', val=definition, &
                               error=error)
      if (error == 0) then
         if (any(trim(adjustl(definition)) == ['stl  ', 'curve'])) fields_number = fields_number + 3_I4P
      endif
   enddo
   endsubroutine compute_fields_number

   subroutine destroy_common(self)
   !< Free common data.
   class(flume_common_object), intent(inout) :: self !< The equation.

   if (allocated(self%q))          deallocate(self%q)
   if (allocated(self%dq))         deallocate(self%dq)
   call self%ts%destroy
   if (allocated(self%q_aux))      deallocate(self%q_aux)
   if (allocated(self%rho_eq))     deallocate(self%rho_eq)
   self%rho_eq_valid = .false.
   if (allocated(self%phi_grav))   deallocate(self%phi_grav)
   call self%elliptic%destroy
   call self%polar_diag%destroy
   if (allocated(self%q_name))     deallocate(self%q_name)
   if (allocated(self%dq_name))    deallocate(self%dq_name)
   if (allocated(self%q_aux_name)) deallocate(self%q_aux_name)
   endsubroutine destroy_common

   function glm_lambda(self) result(lambda)
   !< Return the GLM bound of the local time step, `c_h max_b sum_{d active} 1 / dx_d` (issue #41, section 3.5): the
   !< `(B_n, psi)` waves travel at `c_h` along every active direction, the multi-dimensional form of `dt <= CFL dx / c_h`
   !< consistent with the fluid bound `sum_d (|u_d| + c_{f,d}) / dx_d`. Zero without GLM; local (the forest reduces dt).
   class(flume_common_object), intent(in) :: self   !< The equation.
   real(R8P)                              :: lambda !< GLM bound, c_h max sum_d 1 / dx_d.
   real(R8P)                              :: w(3)   !< Direction weights: 1 active, 0 null.
   integer(I4P)                           :: b      !< Counter.

   lambda = 0._R8P
   if (.not.self%physics%mhd%has_glm) return
   w = merge(0._R8P, 1._R8P, self%adam%grid%null_xyz)
   do b=1, self%blocks_number
      lambda = max(lambda, sum(w / self%adam%field%dxyz(:,b)))
   enddo
   lambda = self%physics%mhd%glm_ch * lambda
   endfunction glm_lambda

   pure function is_equilibrium_balanced(self) result(yes)
   !< Return true when well-balanced equilibrium residual subtraction is active (`[gravity]` or `[planetary]`).
   class(flume_common_object), intent(in) :: self !< The equation.
   logical                                :: yes  !< Well-balanced mode active.

   yes = self%physics%gravity%is_balanced .or. self%physics%planetary%is_balanced
   endfunction is_equilibrium_balanced

   function hyperviscosity_lambda(self) result(lambda)
   !< Return the explicit biharmonic stability bound `16 nu_4 m_map_max^4 max_b (sum_{d active} 1 / dx_d^2)^2` (#186, 1.2);
   !< under vertical HEVI-IMEX (`[hevi] active = .true.`), `add_hyperviscosity` acts horizontally only (`null_z` effective).
   class(flume_common_object), intent(in) :: self   !< The equation.
   real(R8P)                              :: lambda !< Hyperviscosity spectral radius bound.
   real(R8P)                              :: w(3), k2_b, m4
   logical                                :: is_null_hv(3)
   integer(I4P)                           :: b

   lambda = 0._R8P
   if (.not.self%physics%dissipation%has_hyperviscosity) return
   is_null_hv = [self%adam%grid%null_xyz(1), self%adam%grid%null_xyz(2),                                        &
                 self%adam%grid%null_xyz(3) .or.                                                                &
                 (self%physics%hevi%is_active .and. .not.(self%adam%grid%null_xyz(1) .and. self%adam%grid%null_xyz(2)))]
   w = merge(0._R8P, 1._R8P, is_null_hv)
   do b=1, self%blocks_number
      k2_b   = sum(w / (self%adam%field%dxyz(:,b)**2))
      lambda = max(lambda, k2_b * k2_b)
   enddo
   m4 = 1._R8P
   if (self%physics%planetary%is_active .and. self%physics%planetary%is_conformal) &
      m4 = self%physics%planetary%m_map_max**4
   lambda = 16._R8P * self%physics%dissipation%nu4 * m4 * lambda
   endfunction hyperviscosity_lambda

   subroutine initialize(self, filename, memory_avail, nv, fields_number, verbose, L0)
   !< Initialize the common data (issue #35, section 6.1, step 3).
   class(flume_common_object), intent(inout), target :: self           !< The equation.
   character(*),               intent(in)            :: filename       !< Input file name.
   real(R8P),                  intent(in), value     :: memory_avail   !< Memory available for single MPI process.
   integer(I4P),               intent(in), optional  :: nv             !< Unused: nv is decided by the physics.
   integer(I4P),               intent(in), optional  :: fields_number  !< Block-sized fields per block (default: computed).
   logical,                    intent(in), optional  :: verbose        !< Trigger verbose output.
   real(R8P),                  intent(in), optional  :: L0             !< Unused: FLUME is dimensional.
   logical                                           :: verbose_       !< Trigger verbose output, local variable.
   integer(I4P)                                      :: fields_number_ !< Block-sized fields per block, local variable.
   integer(I4P)                                      :: error          !< Error status.
   integer(I4P)                                      :: m, nfield      !< Counter, field substeps of the flows.

   verbose_ = .false. ; if (present(verbose)) verbose_ = verbose
   if (verbose_) call mpih%print_message('flume_common_object%initialize start')
   call self%io%initialize(filename=trim(filename), verbose=verbose_)
   ! dimensional input: convert it to code units in the loaded file, before any parser reads it (the IO options, read
   ! by io%initialize, are read again)
   call self%units%initialize(file_parameters=self%io%file_parameters)
   if (self%units%is_active) call self%io%load_from_file(file_parameters=self%io%file_parameters)
   associate(file_parameters=>self%io%file_parameters)
   call self%numerics%initialize(file_parameters=file_parameters)
   call self%physics%initialize(file_parameters=file_parameters)
   ! issue #119, T1: a subgrid-scale model runs the dissipative path, also with no viscosity
   call self%turbulence%load_from_file(file_parameters=file_parameters)
   call self%forcing%load_from_file(file_parameters=file_parameters, model=self%physics%model)
   if (self%turbulence%is_active) self%physics%dissipation%is_active = .true.
   if (present(fields_number)) then
      fields_number_ = fields_number
   else
      call self%compute_fields_number(file_parameters=file_parameters, fields_number=fields_number_)
   endif
   if (verbose_) call mpih%print_message('flume_common_object%initialize fields_number: '//trim(str(fields_number_)))
   self%with_fdv = .not.is_hydrodynamic(self%physics%model) ! [fdv] only for MHD: its stencil measures div(B) (#80 P5)
   self%with_weno = .not.(self%numerics%is_rsw_ec6 .and. .not.file_parameters%has_section(section_name='weno'))
   call self%realm_object%initialize(filename=filename, memory_avail=memory_avail, nv=self%physics%nv, &
                                     fields_number=fields_number_, verbose=verbose_)
   if (self%ts%is_imex() .neqv. self%physics%hevi%is_active) &
      call mpih%error_stop(msg=': [hevi].(active) = .true. and an IMEX [runge_kutta].(scheme) must be enabled '// &
                               'together (got scheme="'//trim(self%ts%scheme)//'", issue #186)')
   if (.not.self%with_weno) call self%weno%initialize(scheme=WENO_U_5)
   if (.not.is_hydrodynamic(self%physics%model) .and. self%ib%solids_number > 0_I4P) &
      call mpih%error_stop(msg=': immersed solids are not supported with [physics].(physical_model) = '// &
                               self%physics%physical_model)
   if (allocated(self%ib%fossil)) then ! the wall loads read a gamma-law pressure (issue #170, 4.3)
      if (any(self%ib%fossil%loads) .and. has_inert_energy(self%physics%model)) &
         call mpih%error_stop(msg=': [solid_N].(loads) needs a gamma-law gas, not [physics].(physical_model) = '// &
                                  self%physics%physical_model)
   endif
   call self%bc%initialize(file_parameters=file_parameters, physics=self%physics)
   call self%adam%grid%set_bc_type(bc_type=self%bc%bc_type)
   ! issue #103: realm_object%initialize built the tree and the maps before the BC types were known; rebuild them, or a
   ! periodic face of a grid not refined at init (iu_ref_levels = 0) keeps its boundary neighbours: the CPU stopped on
   ! the unknown crown row, the FNL BC kernel skipped it and left the periodic ghosts stale (a silently wrong solution)
   call self%adam%tree%rebuild_neighborhood(grid=self%adam%grid)
   call self%adam%make_comm_local_maps_ghost_bc
   call self%bc%df%setup(emin=self%adam%grid%domain_emin, emax=self%adam%grid%domain_emax, &
                         periodic=self%adam%grid%is_ijk_periodic) ! issue #119, T3.7 (nothing without the face)
   call self%bc%rr%setup(emin=self%adam%grid%domain_emin, emax=self%adam%grid%domain_emax, &
                         periodic=self%adam%grid%is_ijk_periodic, ngc=self%ngc) ! issue #121, S5 (nothing without the face)
   ! issue #101: the density and momenta (IQ_RU..IQ_RW follow IQ_R) of a coarse->fine seam ghost are clamped to the MP
   ! bound of the coarse cells around it, and a ghost whose clamped density is below 0.1 times its coarse anchor's takes
   ! the anchor's state (the injection value): the tricubic overshoots made the corner cells of a refined region run
   ! away (the Boss-Bodenheimer cloud, 23 c0)
   self%adam%maps%seam_density_var = IQ_R
   call self%time%initialize(file_parameters=file_parameters)
   call self%ic%initialize(file_parameters=file_parameters, physics=self%physics, &
                           length_ref=self%units%length, velocity_ref=self%units%velocity)
   call self%diagnostics%initialize(file_parameters=file_parameters)
   call self%polar_diag%load_from_file(file_parameters=file_parameters, planetary=self%physics%planetary, &
                                       model=self%physics%model, default_p_ref=self%ic%jet_p_base)
   call self%polar_diag%setup_grid(domain_emin=self%adam%grid%domain_emin, domain_emax=self%adam%grid%domain_emax, &
                                   null_xyz=self%adam%grid%null_xyz, nk_block=self%nk, ngc=self%ngc,               &
                                   planetary=self%physics%planetary)
   if (self%polar_diag%is_active) print '(A)', self%polar_diag%description()
   call ini_get(file_parameters, 'IO', 'save_auxiliary_fields', self%save_auxiliary_fields)
   call ini_check()
   call self%check_slices
   call self%check_weno_scheme
   call self%initialize_riemann_scheme
   call self%check_positivity_limiter
   call self%check_dissipation
   call self%check_hybrid
   call self%check_rsw_ec6
   call self%check_silw
   self%has_wall_model = any(self%bc%wall_modelled)
   ! the inviscid fluxes through a no-slip wall face are closed (only the pressure crosses): the mirrored ghost of an isothermal wall has another density,
   ! so the split flux carried mass, energy and scalars through it at O(h^3) (+11 % mass over a coarse channel run). MHD walls keep their fluxes.
   self%has_noslip = any(self%bc%bc_type == BC_WALL_NOSLIP .or. self%bc%bc_type == BC_WALL_ISOTHERMAL) .and. is_hydrodynamic(self%physics%model)
   if (self%has_wall_model) then
      if (self%physics%model /= MODEL_EULER .or. .not.self%physics%dissipation%has_viscosity .or. self%physics%dissipation%prandtl <= 0._R8P) &
         call mpih%error_stop(msg=': wall-modelled faces need [physics].(physical_model) = euler, a viscosity and a prandtl number')
      if (self%ngc < 3_I4P) call mpih%error_stop(msg=': wall-modelled faces need [grid].(ngc) >= 3')
      if (any(self%bc%wall_modelled(1:2)) .and. self%ni < 3_I4P .or. any(self%bc%wall_modelled(3:4)) .and. self%nj < 3_I4P .or. &
          any(self%bc%wall_modelled(5:6)) .and. self%nk < 3_I4P) call mpih%error_stop(msg=': wall-modelled faces need 3 cells per block along the normal')
   endif
   ! the input filter (#119): the host averages, sized by the block capacity; a placeholder of one element without a filter (the kernels take them anyway)
   self%has_wm_filter = self%has_wall_model .and. any(self%bc%wall_modelled .and. (self%bc%wm_filter > 0._R8P .or. self%bc%wm_pg_filter > 0._R8P))
   ! the model's eddy viscosity below h (#119): mu_t on the cells and 2 ghost layers, as a subgrid-scale model's, through the same flux kernels
   self%has_wm_viscosity = self%has_wall_model .and. any(self%bc%wall_modelled .and. self%bc%wm_viscosity)
   if (allocated(self%wm_avg_x)) deallocate(self%wm_avg_x, self%wm_avg_y, self%wm_avg_z)
   ! the convection-fed model (#121 P2) adds the filtered convection of its cells: averages 7 to 6 + WM_CONV_CELLS, only with the key (the .wmf
   ! layout of every other run is unchanged)
   self%wm_avg_nv = merge(6_I4P + WM_CONV_CELLS, 6_I4P, self%has_wall_model .and. any(self%bc%wall_modelled .and. self%bc%wm_conv))
   ! the resolved shear stress (#121 P3): rho, rho u_e, rho u_eta, rho u_e u_eta of each convection cell, averages 11 to 10 + 4 WM_CONV_CELLS
   if (self%has_wall_model .and. any(self%bc%wall_modelled .and. self%bc%wm_rstress)) self%wm_avg_nv = 6_I4P + 5_I4P * WM_CONV_CELLS
   if (self%has_wm_filter) then
      allocate(self%wm_avg_x(self%wm_avg_nv,2,self%nj,self%nk,self%nb), source=0._R8P)
      allocate(self%wm_avg_y(self%wm_avg_nv,self%ni,2,self%nk,self%nb), source=0._R8P)
      allocate(self%wm_avg_z(self%wm_avg_nv,self%ni,self%nj,2,self%nb), source=0._R8P)
   else
      allocate(self%wm_avg_x(self%wm_avg_nv,1,1,1,1), self%wm_avg_y(self%wm_avg_nv,1,1,1,1), self%wm_avg_z(self%wm_avg_nv,1,1,1,1), source=0._R8P)
   endif
   call self%check_gravity
   call self%check_planetary
   call self%check_hevi
   call self%sinks%load_from_file(file_parameters=file_parameters, model=self%physics%model,                        &
                                  self_gravity=self%physics%gravity%self_gravity,                                   &
                                  domain_emin=self%adam%grid%domain_emin, domain_emax=self%adam%grid%domain_emax, &
                                  ngc=self%ngc)
   if (self%sinks%is_active) print '(A)', self%sinks%description()
   if (self%turbulence%is_active) print '(A)', self%turbulence%description()
   call self%check_barotropic
   call self%check_runtime_amr
   call self%build_amr_marker_list
   call self%check_divb_flux
   call self%check_ngc_number
   call self%allocate_common
   call self%io_initialize
   if (self%units%is_active) call self%units%save_units(basename=trim(self%io%output_basename), names=self%output_names())
   if (self%adam%tree%iu_ref_levels > 0) &
      call self%adam%refine_uniform(refinement_levels=self%adam%tree%iu_ref_levels, do_mpi_redistribute=.true., &
                                    do_blocks_reorder=.false., q=self%q)
   endassociate
   ! the post-step flows follow the forest's field step (lie, the field first): SELAH owns the composition, the forest
   ! takes exactly one field step of the whole dt per step, which the composition must match (#134 D4)
   call self%flows%initialize(SCHEME_LIE, first=OPERATOR_FIELD)
   nfield = 0_I4P
   do m=1, self%flows%substeps()
      if (self%flows%substep_operator(m) == OPERATOR_FIELD) nfield = nfield + 1_I4P
   enddo
   if (nfield /= 1_I4P .or. self%flows%substep_operator(1) /= OPERATOR_FIELD .or. &
       self%flows%substep_fraction(1) /= 1._R8P) &
      call mpih%error_stop(msg=': the post-step flows need a composition with one field step of the whole dt, first')
   if (verbose_) call mpih%print_message('flume_common_object%initialize finish')
   endsubroutine initialize

   function output_factors(self, names) result(factor)
   !< Return the output factors of written variables (1 with code output units, issue #49 N2c).
   class(flume_common_object), intent(in) :: self      !< The equation.
   type(string),               intent(in) :: names(1:) !< Variables names.
   real(R8P), allocatable                 :: factor(:) !< Output factors.
   integer(I4P)                           :: v         !< Counter.

   allocate(factor(size(names, dim=1)))
   do v=1, size(names, dim=1)
      factor(v) = self%units%variable_output(names(v)%chars())
   enddo
   endfunction output_factors

   function output_names(self) result(names)
   !< Return the names of every variable FLUME may write: conservative, residuals, auxiliary and, for MHD, derived.
   class(flume_common_object), intent(in) :: self     !< The equation.
   type(string), allocatable              :: names(:) !< Variables names.
   integer(I4P)                           :: n, v     !< Names number, counter.

   n = size(self%q_name) + size(self%dq_name) + size(self%q_aux_name)
   if (.not.is_hydrodynamic(self%physics%model)) n = n + size(MHD_DERIVED_NAME)
   allocate(names(n))
   n = 0
   do v=1, size(self%q_name)
      n = n + 1 ; names(n) = self%q_name(v)
   enddo
   do v=1, size(self%dq_name)
      n = n + 1 ; names(n) = self%dq_name(v)
   enddo
   do v=1, size(self%q_aux_name)
      n = n + 1 ; names(n) = self%q_aux_name(v)
   enddo
   if (.not.is_hydrodynamic(self%physics%model)) then
      do v=1, size(MHD_DERIVED_NAME)
         n = n + 1 ; names(n) = trim(MHD_DERIVED_NAME(v))
      enddo
   endif
   endfunction output_names

   function null_freeze(self) result(freeze)
   !< Return, per direction, the conservative variable whose residual a null direction freezes (0: none).
   !<
   !< Euler: the momentum along the null direction (CHASE semantics, issue #35, section 3.4). MHD: none, the 1-D MHD
   !< Riemann problems evolve the transverse momentum and field through the fluxes of the active directions (issue #41,
   !< M2-P3). Host data passed to the model-independent flux difference: no model branch in the kernels.
   class(flume_common_object), intent(in) :: self      !< The equation.
   integer(I4P)                           :: freeze(3) !< Frozen variable of each direction (0: none).
   integer(I4P)                           :: d         !< Direction counter.

   freeze = 0_I4P
   select case(self%physics%model)
   case(MODEL_EULER, MODEL_EULER_DE, MODEL_EULER_PS, MODEL_EULER_DE_PS, MODEL_EULER_ISO, MODEL_EULER_BARO)
      do d=1, 3
         if (self%adam%grid%null_xyz(d)) freeze(d) = IQ_RU + d - 1
      enddo
   case(MODEL_MHD, MODEL_MHD_GLM, MODEL_MHD_EGLM, MODEL_MHD_ISO, MODEL_MHD_GLM_ISO, MODEL_MHD_BARO, MODEL_MHD_GLM_BARO)
   case default
      call mpih%error_stop(msg=': no null-direction rule for physical model "'//self%physics%physical_model//'"')
   endselect
   endfunction null_freeze

   subroutine report_divb(self, norms)
   !< Reduce the div(B) norms of this rank over all ranks, save the div(B) history row and apply the monitor (issue #41,
   !< D-10; on the normalised D_flux since issue #68 G1): `max h|D_flux| / max|B| > [mhd].(divb_tol)` (> 0) is fatal with
   !< `divb_error`, otherwise a warning logged by rank 0 each time the measure exceeds the largest one reported so far.
   !< The D_flux norms come with `[diagnostics] divb_flux`, which `divb_tol > 0` requires (`check_divb_flux`).
   class(flume_common_object), intent(inout) :: self     !< The equation.
   real(R8P),                  intent(in)    :: norms(:) !< This rank's max|div B|, sum |div B| dV, seam-local
                                                         !< max|div B|; with divb_flux (issue #68 A2) then max|D_flux|,
                                                         !< sum |D_flux| dV, seam-local max|D_flux|, max h|D_flux|, max|B|.
   real(R8P)                                 :: g(8)     !< Global norms.
   real(R8P), allocatable                    :: row(:)   !< History row, output units.
   real(R8P)                                 :: measure  !< Monitored measure, max h|D_flux| / max|B|.

   g = 0._R8P
   g(1:size(norms)) = norms
   call MPI_ALLREDUCE(MPI_IN_PLACE, g(1), 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, g(2), 1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, g(3), 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)
   row = [g(1)*self%units%variable_output('divb'), g(2)*self%units%variable_output('bmag')*self%units%length_output()**2,&
          g(3)*self%units%variable_output('divb')]
   if (size(norms) == 8) then
      call MPI_ALLREDUCE(MPI_IN_PLACE, g(4), 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)
      call MPI_ALLREDUCE(MPI_IN_PLACE, g(5), 1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
      call MPI_ALLREDUCE(MPI_IN_PLACE, g(6:8), 3, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)
      ! the scale-free column: max h|D_flux| over max|B| (both in code units, so the ratio needs no conversion)
      row = [row, g(4)*self%units%variable_output('divb'),                                                    &
             g(5)*self%units%variable_output('bmag')*self%units%length_output()**2,                           &
             g(6)*self%units%variable_output('divb'), merge(g(7)/g(8), 0._R8P, g(8) > 0._R8P)]
   endif
   call self%diagnostics%save_divb_row(it=self%time%it, time=self%time%time*self%units%time_output(), norms=row)
   if (.not.(self%physics%mhd%divb_tol > 0._R8P .and. size(norms) == 8)) return
   measure = merge(g(7)/g(8), 0._R8P, g(8) > 0._R8P)
   if (.not.(measure > self%physics%mhd%divb_tol)) return
   if (self%physics%mhd%divb_error) &
      call mpih%error_stop(msg=': max h|D_flux|/max|B| = '//trim(str(measure))//' > [mhd].(divb_tol) = '// &
                               trim(str(self%physics%mhd%divb_tol))//' at step '//trim(str(self%time%it))// &
                               ' ([mhd].(divb_error) = .true.)')
   if (measure > self%divb_reported) then
      self%divb_reported = measure
      if (mpih%myrank == 0) print '(A)', mpih%myrankstr//'warning: max h|D_flux|/max|B| = '//trim(str(measure))// &
                                         ' > [mhd].(divb_tol) = '//trim(str(self%physics%mhd%divb_tol))//' at step '// &
                                         trim(str(self%time%it))
   endif
   endsubroutine report_divb

   pure function wall_temperature_bound(self) result(t_wall)
   !< Return the hottest isothermal wall temperature that the diffusive time step bound must cover (issue #65, P2): 0
   !< without isothermal walls, and with constant laws (the coefficients then do not depend on the temperature).
   class(flume_common_object), intent(in) :: self   !< The equation.
   real(R8P)                              :: t_wall !< Hottest isothermal wall temperature, 0 if none.
   real(R8P)                              :: tref, suth   !< Reference temperature, Sutherland constant (0: power law).
   real(R8P)                              :: om(2)  !< Exponents of the laws.

   t_wall = 0._R8P
   call self%physics%dissipation%laws(tref=tref, suth=suth, omega_mu=om(1), omega_k=om(2))
   if (all(om == 0._R8P)) return
   if (any(self%bc%bc_type == BC_WALL_ISOTHERMAL)) &
      t_wall = maxval(self%bc%wall_temperature, mask=self%bc%bc_type == BC_WALL_ISOTHERMAL)
   endfunction wall_temperature_bound

   subroutine log_dt_limit(self, lambda_hyp, lambda_dif, re_cell_min)
   !< Log, once per run (rank 0, all ranks reduce), whether the time step is limited by the hyperbolic or by the diffusive
   !< part of `dt = CFL / max(lambda_hyp + lambda_dif)` (issue #65, D-M4-3), with the minimum cell Reynolds number.
   class(flume_common_object), intent(in) :: self        !< The equation.
   real(R8P),                  intent(in) :: lambda_hyp  !< Maximum of the hyperbolic part of this rank.
   real(R8P),                  intent(in) :: lambda_dif  !< Maximum of the diffusive part of this rank.
   real(R8P),                  intent(in) :: re_cell_min !< Minimum cell Reynolds number of this rank.
   real(R8P)                              :: g(3)        !< Reduced values: lambda_hyp, lambda_dif, -re_cell_min.
   character(:), allocatable              :: regime      !< Dominant limit.

   g = [lambda_hyp, lambda_dif, -re_cell_min]
   call MPI_ALLREDUCE(MPI_IN_PLACE, g, 3, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)
   regime = 'hyperbolic' ; if (g(2) > g(1)) regime = 'diffusive'
   if (mpih%myrank == 0) print '(A)', mpih%myrankstr//'dissipative dt limit (issue #65): max hyperbolic part '// &
                                      trim(str(g(1)))//', max diffusive part '//trim(str(g(2)))//               &
                                      ', minimum cell Reynolds number '//trim(str(-g(3)))//', dt is '//regime//  &
                                      '-limited'
   endsubroutine log_dt_limit

   subroutine report_glm_speed(self, speed_max)
   !< Check the GLM cleaning speed against the fastest wave (issue #41, section 3.5, D-9): `max(|u_d| + c_{f,d}) > c_h`
   !< is fatal with `[mhd].(glm_ch_check) = error`, otherwise a warning logged by rank 0 each time the speed exceeds the
   !< largest one reported so far (GLM stays stable, dt includes c_h, but the cleaning is slower than the fastest wave).
   class(flume_common_object), intent(inout) :: self      !< The equation.
   real(R8P),                  intent(in)    :: speed_max !< Fastest wave speed of this rank.
   real(R8P)                                 :: speed     !< Fastest wave speed of all ranks.

   speed = speed_max
   call MPI_ALLREDUCE(MPI_IN_PLACE, speed, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)
   if (.not.(speed > self%physics%mhd%glm_ch)) return
   if (self%physics%mhd%glm_ch_check == GLM_CH_CHECK_ERROR) &
      call mpih%error_stop(msg=': max(|u| + c_f) = '//trim(str(speed))//' > [mhd].(glm_ch) = '//            &
                               trim(str(self%physics%mhd%glm_ch))//' at step '//trim(str(self%time%it))// &
                               ' ([mhd].(glm_ch_check) = error)')
   if (speed > self%glm_speed_reported) then
      self%glm_speed_reported = speed
      if (mpih%myrank == 0) print '(A)', mpih%myrankstr//'warning: max(|u| + c_f) = '//trim(str(speed))//            &
                                         ' > [mhd].(glm_ch) = '//trim(str(self%physics%mhd%glm_ch))//' at step '// &
                                         trim(str(self%time%it))//': the cleaning is slower than the fastest wave'
   endif
   endsubroutine report_glm_speed

   function nonfinite_total(self, n_local) result(n_total)
   !< Return the number of non-finite values of the committed state over every rank (issue #45).
   class(flume_common_object), intent(in) :: self    !< The equation.
   integer(I8P),               intent(in) :: n_local !< Non-finite values number of this rank.
   integer(I8P)                           :: n_total !< Non-finite values number of all ranks.

   n_total = n_local
   call MPI_ALLREDUCE(MPI_IN_PLACE, n_total, 1, MPI_INTEGER8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   endfunction nonfinite_total

   subroutine stop_nonfinite(self, n_total)
   !< Stop the run on a non-finite (NaN or infinite) committed state (issue #45), reporting on every rank the first
   !< non-finite value of the host `q` (the caller has made it current): block Morton code, cell centre, variable. Every
   !< rank calls it after the reduction, so the stop is collective (the first `error_stop` aborts the others, #43).
   class(flume_common_object), intent(in) :: self                   !< The equation.
   integer(I8P),               intent(in) :: n_total                !< Non-finite values number of all ranks.
   integer(I8P), parameter                :: EXPONENT_MASK=2047_I8P !< The 11 exponent bits of a binary64.
   character(:), allocatable              :: site                   !< First non-finite value of this rank.
   integer(I4P)                           :: b, i, j, k, v          !< Counters.

   site = 'none on this rank'
   search: do b=1, self%blocks_number
      do k=1, self%nk
         do j=1, self%nj
            do i=1, self%ni
               do v=1, self%physics%nv
                  if (iand(ishft(transfer(self%q(v,i,j,k,b), 0_I8P), -52), EXPONENT_MASK) == EXPONENT_MASK) then
                     site = 'first at block code '//trim(str(self%adam%field%code(b)))//', cell ('//            &
                            trim(str(i))//', '//trim(str(j))//', '//trim(str(k))//') centre ('//                    &
                            trim(str(self%adam%field%x_cell(i,b)))//', '//trim(str(self%adam%field%y_cell(j,b)))// &
                            ', '//trim(str(self%adam%field%z_cell(k,b)))//'), variable '//self%q_name(v)%chars()
                     exit search
                  endif
               enddo
            enddo
         enddo
      enddo
   enddo search
   call mpih%error_stop(msg=': '//trim(str(n_total))//' non-finite (NaN or infinite) values in the state at step '// &
                            trim(str(self%time%it))//'; '//site)
   endsubroutine stop_nonfinite

   subroutine load_restart_files(self, t, time)
   !< Load restart files.
   class(flume_common_object), intent(inout) :: self !< The equation.
   integer(I4P),               intent(out)   :: t    !< Time iteration.
   real(R8P),                  intent(out)   :: time !< Time.

   call self%units%check_restart(basename=self%io%restart_basename)
   call self%adam%load_restart_files(basename=self%io%restart_basename, t=t, time=time, q=self%q)
   if (self%sinks%is_active) call self%sinks%load_restart(basename=self%io%restart_basename)
   if (self%has_wm_filter) call self%load_wm_filter(basename=self%io%restart_basename)
   call self%bc%df%load_state(basename=self%io%restart_basename)
   call self%adam%make_comm_local_maps_ghost_bc
   endsubroutine load_restart_files

   subroutine load_wm_filter(self, basename)
   !< Load the wall-model input filter averages of this rank from `<basename>-proc<rank>.wmf` (issue #119), so a restart continues the
   !< run bit for bit. The blocks must be the restart's own, in the same order (checked by their Morton codes: fatal otherwise). A checkpoint
   !< without the file (written before the averages were saved, or by a run without the filter) restarts the averages from the next sample.
   class(flume_common_object), intent(inout) :: self         !< The equation.
   character(*),               intent(in)    :: basename     !< Restart files basename.
   character(:), allocatable                 :: filename     !< File name.
   integer(I4P)                              :: unit, ios, b !< File unit, I/O status, counter.
   integer(I4P)                              :: n(4), fresh  !< Blocks number and block sizes, fresh flag.
   integer(I8P)                              :: code         !< Morton code of a block.
   integer(I8P)                              :: bytes        !< File size.
   logical                                   :: is_present   !< File presence.

   filename = trim(adjustl(basename))//'-proc'//trim(strz(mpih%myrank, 6))//'.wmf'
   inquire(file=filename, exist=is_present)
   if (.not.is_present) then
      call mpih%print_message('warning: '//filename//' is missing: the wall-model input filter restarts from the next sample')
      self%wm_filter_fresh = .true.
      return
   endif
   open(newunit=unit, file=filename, form='unformatted', access='stream', action='read', iostat=ios)
   if (ios == 0) read(unit, iostat=ios) n, fresh
   if (ios /= 0) call mpih%error_stop(msg=': cannot read '//filename)
   if (any(n /= [self%blocks_number, self%ni, self%nj, self%nk])) &
      call mpih%error_stop(msg=': '//filename//' holds '//trim(str(n(1), .true.))//' blocks of '//trim(str(n(2:4), .true.))// &
                               ' cells, the restart '//trim(str(self%blocks_number, .true.))//' of '//                       &
                               trim(str([self%ni, self%nj, self%nk], .true.)))
   ! the layout: 6 averages per face since #121 S4d (5 before): a file of another size restarts the averages, never read misaligned
   inquire(file=filename, size=bytes)
   if (bytes /= 20_I8P + int(n(1), I8P) * (8_I8P + 8_I8P * size(self%wm_avg_x, 1, I8P) * &
                (2_I8P * n(3) * n(4) + 2_I8P * n(2) * n(4) + 2_I8P * n(2) * n(3)))) then
      close(unit)
      call mpih%print_message('warning: '//filename//' has another layout (written before the pressure-gradient filter): the wall-model '// &
                              'input filter restarts from the next sample')
      self%wm_filter_fresh = .true.
      return
   endif
   do b=1, n(1)
      read(unit, iostat=ios) code
      if (ios == 0 .and. code /= self%adam%field%code(b)) &
         call mpih%error_stop(msg=': '//filename//', block '//trim(str(b, .true.))//' is not the restart''s (Morton code)')
      if (ios == 0) read(unit, iostat=ios) self%wm_avg_x(:,:,:,:,b), self%wm_avg_y(:,:,:,:,b), self%wm_avg_z(:,:,:,:,b)
      if (ios /= 0) call mpih%error_stop(msg=': cannot read block '//trim(str(b, .true.))//' of '//filename)
   enddo
   close(unit)
   self%wm_filter_fresh = fresh /= 0_I4P
   call self%wm_filter_to_device
   endsubroutine load_wm_filter

   subroutine save_wm_filter(self, basename)
   !< Save the wall-model input filter averages of this rank to `<basename>-proc<rank>.wmf` (issue #119): every rank writes its file, with
   !< zero blocks if it owns none (as `save_blocks`), the Morton code of each block before its averages.
   class(flume_common_object), intent(inout) :: self     !< The equation.
   character(*),               intent(in)    :: basename !< Restart files basename.
   integer(I4P)                              :: unit, b  !< File unit, counter.

   call self%wm_filter_to_host
   open(newunit=unit, file=trim(adjustl(basename))//'-proc'//trim(strz(mpih%myrank, 6))//'.wmf', form='unformatted', &
        access='stream', status='replace', action='write')
   write(unit) self%blocks_number, self%ni, self%nj, self%nk, merge(1_I4P, 0_I4P, self%wm_filter_fresh)
   do b=1, self%blocks_number
      write(unit) self%adam%field%code(b)
      write(unit) self%wm_avg_x(:,:,:,:,b), self%wm_avg_y(:,:,:,:,b), self%wm_avg_z(:,:,:,:,b)
   enddo
   close(unit)
   endsubroutine save_wm_filter

   subroutine wm_filter_to_host(self)
   !< Bring the wall-model filter averages to the host arrays: there already on the CPU backend (FNL overrides it).
   class(flume_common_object), intent(inout) :: self !< The equation.
   endsubroutine wm_filter_to_host

   subroutine wm_filter_to_device(self)
   !< Send the host wall-model filter averages where the backend reads them: nothing to do on the CPU backend (FNL overrides it).
   class(flume_common_object), intent(inout) :: self !< The equation.
   endsubroutine wm_filter_to_device

   subroutine advance_inflow_df(self)
   !< Move the digital-filter inflow on by the step `time%dt` (issue #119, T3.7): once per step, before the first stage, on
   !< every rank alike (the forest's step is global); then the backend refreshes its ghost rows.
   class(flume_common_object), intent(inout) :: self !< The equation.

   if (self%bc%df%is_active) then
      call self%bc%df%advance(dt=self%time%dt)
      call self%inflow_df_to_device
   endif
   call self%advance_inflow_rr ! issue #121, S5: the step hook of the recycling inflow too
   endsubroutine advance_inflow_df

   subroutine advance_inflow_rr(self)
   !< Rebuild the recycling inflow's plane from the committed state (issue #121, S5): once per step, before the first stage, on
   !< every rank alike (the plane's allreduce is collective); the backend gathers this rank's plane cells. The ghost rows are
   !< listed from the plane where the backend lists the digital filter's (the CPU at every boundary fill, FNL when it copies
   !< them to the device), so they follow the map. Nothing without the face.
   class(flume_common_object), intent(inout) :: self  !< The equation.
   real(R8P), allocatable                    :: q_rec(:,:) !< This rank's plane cells, conservative [5, nrec].

   if (.not.self%bc%rr%is_active) return
   if (.not.allocated(self%adam%maps%local_map_bc_crown)) return
   call self%bc%rr%list_recycle_cells(nb=self%blocks_number, nc=[self%ni, self%nj, self%nk], ngc=self%ngc,          &
                                      x_cell=self%adam%field%x_cell, y_cell=self%adam%field%y_cell,                  &
                                      z_cell=self%adam%field%z_cell, dxyz=self%adam%field%dxyz)
   allocate(q_rec(5, self%bc%rr%nrec))
   call self%inflow_rr_gather(q_rec)
   call self%bc%rr%build_plane(q_rec=q_rec)
   call self%inflow_rr_to_device
   endsubroutine advance_inflow_rr

   subroutine inflow_rr_gather(self, q_rec)
   !< Gather the recycling plane's cells of this rank (`bc%rr%rec_cells`) from the committed state: the host field on the CPU
   !< backend (FNL overrides it: from the device).
   class(flume_common_object), intent(inout) :: self       !< The equation.
   real(R8P),                  intent(inout) :: q_rec(:,:) !< Conservative state of the cells [5, nrec].
   integer(I4P)                              :: m          !< Counter.

   do m=1, self%bc%rr%nrec
      associate(c=>self%bc%rr%rec_cells(:,m))
      q_rec(:,m) = self%q(1:5,c(1),c(2),c(3),c(4))
      endassociate
   enddo
   endsubroutine inflow_rr_gather

   subroutine inflow_rr_to_device(self)
   !< List the recycling inflow's ghost rows and send them where the backend reads them: nothing on the CPU backend, which lists
   !< and writes them at every boundary fill (FNL overrides it).
   class(flume_common_object), intent(inout) :: self !< The equation.
   endsubroutine inflow_rr_to_device

   subroutine inflow_df_to_device(self)
   !< Send the inflow ghost rows where the backend reads them: nothing on the CPU backend, which lists them at every boundary
   !< fill (FNL overrides it).
   class(flume_common_object), intent(inout) :: self !< The equation.
   endsubroutine inflow_df_to_device

   subroutine save_solid_loads(self)
   !< Save the wall pressure and the loads of every FOSSIL solid with `[solid_N] loads = .true.` (issue #170, step 4.3),
   !< at the field output (`[IO] it_save`), from the saved state (ghosts and boundary conditions filled): the pressure at
   !< FOSSIL's load samples (one per facet or segment, `ib_object%fossil_loads`), the force and the moment (about the
   !< origin) of the gauge pressure `p - loads_p_ref` over the samples inside the domain. Rank 0 appends a row to
   !< `<output_basename>-solid_<N>_loads.dat` (`it`, `time`, `Fx Fy Fz`, `Mx My Mz`, the wetted area; 2-D: per unit
   !< depth) and writes `<output_basename>-solid_<N>-<it>.csv`, one line per sample: `x, y, z, nx, ny, nz` (outward),
   !< the area weight, `p`, `found` (1 inside the domain). Code units. Gamma-law hydrodynamic models only (checked at
   !< initialization): `p = (gamma - 1) (E - rho |u|^2 / 2)`.
   class(flume_common_object), intent(inout) :: self              !< The equation.
   real(R8P),    allocatable                 :: p(:,:,:,:)        !< Cell pressure, ghosts included.
   real(R8P),    allocatable                 :: wall_p(:), points(:,:), normal(:,:) !< Samples.
   logical,      allocatable                 :: found(:)          !< Samples inside the domain.
   real(R8P)                                 :: force(3), moment(3), area, wscale !< Loads, weight scale.
   character(:), allocatable                 :: base              !< File basename.
   integer(I4P)                              :: s, b, i, j, k, n, u !< Counters, unit.
   logical                                   :: is_present        !< File presence.

   if (.not. allocated(self%ib%fossil)) return
   if (.not. any(self%ib%fossil%loads)) return
   associate(ngc=>self%ngc, ni=>self%ni, nj=>self%nj, nk=>self%nk, q=>self%q, g=>self%physics%gamma)
   allocate(p(1-ngc:ni+ngc, 1-ngc:nj+ngc, 1-ngc:nk+ngc, max(1_I4P, self%blocks_number)))
   do b=1, self%blocks_number
      do k=1-ngc, nk+ngc
         do j=1-ngc, nj+ngc
            do i=1-ngc, ni+ngc
               p(i,j,k,b) = (g - 1._R8P) * (q(IQ_RE,i,j,k,b) - 0.5_R8P * (q(IQ_RU,i,j,k,b)**2 + q(IQ_RV,i,j,k,b)**2 + &
                                                                       q(IQ_RW,i,j,k,b)**2) / q(IQ_R,i,j,k,b))
            enddo
         enddo
      enddo
   enddo
   endassociate
   do s=1, size(self%ib%fossil)
      if (.not. self%ib%fossil(s)%loads) cycle
      call self%ib%fossil_loads(field=self%adam%field, grid=self%adam%grid, solid=s, pressure=p,                     &
                                p_ref=self%ib%fossil(s)%loads_p_ref, force=force, moment=moment, area=area,          &
                                wall_p=wall_p, points=points, normal=normal, found=found)
      if (mpih%myrank /= 0) cycle
      base = trim(self%io%output_basename)//'-solid_'//trim(str(s, .true.))
      inquire(file=base//'_loads.dat', exist=is_present)
      if (is_present .and. self%time%it > 0_I4P) then
         open(newunit=u, file=base//'_loads.dat', status='old', position='append', action='write')
      else
         open(newunit=u, file=base//'_loads.dat', status='replace', action='write')
         write(u, '(A,ES24.16)') '# FOSSIL solid '//trim(str(s, .true.))//' loads (issue #170): gauge pressure p - ', &
                                 self%ib%fossil(s)%loads_p_ref
         write(u, '(A)') 'VARIABLES="it" "time" "Fx" "Fy" "Fz" "Mx" "My" "Mz" "area"'
      endif
      write(u, '(I0,*(1X,ES24.16))') self%time%it, self%time%time, force, moment, area
      close(u)
      wscale = self%ib%fossil(s)%scale**merge(1, 2, trim(adjustl(self%ib%definition(s))) == 'curve')
      open(newunit=u, file=base//'-'//trim(strz(self%time%it, 9))//'.csv', status='replace', action='write')
      write(u, '(A)') 'x,y,z,nx,ny,nz,weight,p,found'
      do n=1, size(wall_p)
         write(u, '(8(ES24.16,","),I1)') points(:,n), normal(:,n), self%ib%fossil(s)%samples%weight(n) * wscale, &
                                         wall_p(n), merge(1, 0, found(n))
      enddo
      close(u)
   enddo
   endsubroutine save_solid_loads

   subroutine save_wall_history(self)
   !< Save the wall-model history on its cadence (`[diagnostics] wall_history_save`, issue #119, T3.7): for every modelled face, the wall shear stress along
   !< `wall_history_axis` and the wall heat flux (`k dT/dy` at the wall, positive when the gas is hotter), area-averaged over the face cells in
   !< `wall_history_bins` bins along that axis, to `<output_basename>-wall_<face>_history.dat` (code units; `it`, `time`, the bins' stress, then their
   !< heat flux). The model is evaluated on the committed state at its sample, as `overwrite_wall_fluxes` takes it without the input filter: with
   !< `wall_model_filter` the stress applied differs from this one by the filter's lag. The same host code on every backend.
   class(flume_common_object), intent(inout) :: self                  !< The equation.
   character(8), parameter                   :: FACE_NAME(6)=['x_min', 'x_max', 'y_min', 'y_max', 'z_min', 'z_max']
   real(R8P), allocatable                    :: acc(:,:)              !< Per bin: stress times area, heat flux times area, area [3, bins].
   real(R8P)                                 :: tref, suth, omega_mu, omega_k, mu0, cp, h, w, us, ts, ps, rs, tau, q, area, lo, len !< Work.
   real(R8P)                                 :: u(3), p1(5), p2(5), xyz(3), px, g(2), cc(WM_CONV_CELLS), rc(WM_CONV_CELLS) !< Work.
   real(R8P)                                 :: v1(3), ev(3), taum    !< Viscosity coupling: the first cell's wall-parallel velocity, direction, magnitude.
   real(R8P), allocatable                    :: av(:)                 !< The averages of a face column.
   integer(I4P)                              :: f, d, a, side, n, m, b, i, j, k, c(3), o1, o2, ib, nbins, t1, t2, t, oo, nc, ab !< Counters.
   integer(I4P)                              :: lb(3), ub(3)          !< Face cell ranges.
   logical                                   :: is_present            !< File presence.

   if (.not.self%has_wall_model) return
   if (.not.self%time%is_to_save(cadence=self%diagnostics%wall_history_save)) return
   call self%wall_history_to_host
   if (any(self%bc%wall_modelled .and. self%bc%wm_pg_filter > 0._R8P)) call self%wm_filter_to_host
   call self%physics%dissipation%laws(tref=tref, suth=suth, omega_mu=omega_mu, omega_k=omega_k)
   mu0 = self%physics%dissipation%mu
   cp = self%physics%gamma * (self%physics%R / (self%physics%gamma - 1._R8P))
   nbins = self%diagnostics%wall_history_bins
   a = self%diagnostics%wall_history_axis
   lo = self%adam%grid%domain_emin(a)
   len = self%adam%grid%domain_emax(a) - lo
   allocate(acc(3, nbins), av(self%wm_avg_nv))
   do f=1, 6
      if (.not.self%bc%wall_modelled(f)) cycle
      d = (f + 1_I4P) / 2_I4P
      if (a == d) call mpih%error_stop(msg=': [diagnostics].(wall_history_axis) is the normal of the modelled face '//trim(FACE_NAME(f)))
      side = 2_I4P - mod(f, 2_I4P)
      t1 = merge(2_I4P, 1_I4P, d == 1_I4P) ; t2 = 6_I4P - d - t1
      ub = [self%ni, self%nj, self%nk]
      n = ub(d)
      acc = 0._R8P
      do b=1, self%blocks_number
         if (self%wm_faces(b,f) == 0_I4P) cycle
         call sample_cells(hwm=self%bc%wm_height(f), dx=self%adam%field%dxyz(d,b), n=n, m=m, w=w, h=h)
         lb = 1_I4P ; ub = [self%ni, self%nj, self%nk]
         lb(d) = 0_I4P ; ub(d) = 0_I4P
         area = self%adam%field%dxyz(t1,b) * self%adam%field%dxyz(t2,b)
         do k=lb(3), ub(3)
            do j=lb(2), ub(2)
               do i=lb(1), ub(1)
                  c = [i, j, k]
                  ! the cell m counted from the wall and the next one, as overwrite_wall_fluxes samples them
                  o1 = merge(m, n + 1_I4P - m, side == 1_I4P) ; o2 = merge(m + 1_I4P, n - m, side == 1_I4P)
                  c(d) = o1
                  p1 = primitive(c, b)
                  c(d) = o2
                  p2 = p1
                  if (w > 0._R8P) p2 = primitive(c, b)
                  p1 = p1 + w * (p2 - p1)
                  u = p1(2:4) ; u(d) = 0._R8P
                  us = sqrt(dot_product(u, u))
                  rs = p1(1) ; ps = p1(5) ; ts = ps / (self%physics%R * rs)
                  if (self%bc%wm_pressure(f)) then
                     ! the pressure gradient along u, as overwrite_wall_fluxes samples it (central differences of the wall-parallel neighbours)
                     px = 0._R8P
                     do t=1, 3
                        if (t == d .or. self%adam%grid%null_xyz(t) .or. .not.(us > 0._R8P)) cycle
                        do oo=1, merge(2_I4P, 1_I4P, w > 0._R8P)
                           c = [i, j, k] ; c(d) = merge(o1, o2, oo == 1_I4P)
                           c(t) = c(t) + 1_I4P ; p2 = primitive(c, b) ; g(oo) = p2(5)
                           c(t) = c(t) - 2_I4P ; p2 = primitive(c, b) ; g(oo) = (g(oo) - p2(5)) / (2._R8P * self%adam%field%dxyz(t,b))
                        enddo
                        if (w > 0._R8P) g(1) = g(1) + w * (g(2) - g(1))
                        px = px + g(1) * u(t)
                     enddo
                     if (us > 0._R8P) px = px / us
                     if (self%bc%wm_pg_filter(f) > 0._R8P) then ! the filtered gradient the face flux takes (the filter's own state, side 1 low)
                        select case(d)
                        case(1) ; px = self%wm_avg_x(6,side,j,k,b)
                        case(2) ; px = self%wm_avg_y(6,i,side,k,b)
                        case(3) ; px = self%wm_avg_z(6,i,j,side,b)
                        endselect
                     endif
                     if (self%bc%wm_conv(f)) then ! the filtered convection the face flux takes (its filter is required), cells 1 to nc
                        nc = min(m + merge(1_I4P, 0_I4P, w > 0._R8P), WM_CONV_CELLS)
                        cc = 0._R8P ; rc = 0._R8P
                        select case(d)
                        case(1) ; cc(1:nc) = self%wm_avg_x(7:6+nc,side,j,k,b) ; if (self%bc%wm_rstress(f)) av = self%wm_avg_x(:,side,j,k,b)
                        case(2) ; cc(1:nc) = self%wm_avg_y(7:6+nc,i,side,k,b) ; if (self%bc%wm_rstress(f)) av = self%wm_avg_y(:,i,side,k,b)
                        case(3) ; cc(1:nc) = self%wm_avg_z(7:6+nc,i,j,side,b) ; if (self%bc%wm_rstress(f)) av = self%wm_avg_z(:,i,j,side,b)
                        endselect
                        if (self%bc%wm_rstress(f)) then ! the filtered resolved shear stress, <rho u_e u_eta> - <rho u_e> <rho u_eta> / <rho>
                           do oo=1, nc
                              ab = 6_I4P + WM_CONV_CELLS + 4_I4P * (oo - 1_I4P)
                              if (av(ab+1) > 0._R8P) rc(oo) = av(ab+4) - av(ab+2) * av(ab+3) / av(ab+1)
                           enddo
                        endif
                        call wall_model_solve_convective(h=h, us=us, ts=ts, ps=ps, tw=self%bc%wall_temperature(f), px=px, nc=nc, &
                                                         dyc=self%adam%field%dxyz(d,b), cc=cc, rc=rc, ftau=self%bc%wm_ftau(f), R=self%physics%R, cp=cp, &
                                                         pr=self%physics%dissipation%prandtl, mu0=mu0, tref=tref, suth=suth, omega_mu=omega_mu, &
                                                         tau=tau, q=q, semilocal=self%bc%wm_semilocal(f))
                     else
                        call wall_model_solve_pressure(h=h, us=us, ts=ts, ps=ps, tw=self%bc%wall_temperature(f), px=px, R=self%physics%R, cp=cp, &
                                                       pr=self%physics%dissipation%prandtl, mu0=mu0, tref=tref, suth=suth, omega_mu=omega_mu, &
                                                       tau=tau, q=q, semilocal=self%bc%wm_semilocal(f), ypg=self%bc%wm_ypg(f))
                     endif
                  elseif (self%bc%wm_inverse(f)) then
                     call wall_model_solve_inverse(h=h, us=us, ts=ts, ps=ps, tw=self%bc%wall_temperature(f), ue=self%bc%wm_edge_u(f), &
                                                   te=self%bc%wm_edge_t(f), R=self%physics%R, cp=cp, pr=self%physics%dissipation%prandtl, mu0=mu0, &
                                                   tref=tref, suth=suth, omega_mu=omega_mu, tau=tau, q=q)
                  else
                     call wall_model_solve(h=h, us=us, ts=ts, ps=ps, tw=self%bc%wall_temperature(f), R=self%physics%R, cp=cp, &
                                           pr=self%physics%dissipation%prandtl, mu0=mu0, tref=tref, suth=suth, omega_mu=omega_mu, tau=tau, q=q, &
                                           semilocal=self%bc%wm_semilocal(f))
                  endif
                  if (self%bc%wm_vcoupling(f)) then ! the stress the viscosity coupling applies (#126), along the first cell's velocity: its component
                     c = [i, j, k] ; c(d) = merge(1_I4P, n, side == 1_I4P)
                     p2 = primitive(c, b)
                     v1 = p2(2:4) ; v1(d) = 0._R8P
                     call wall_coupling_viscosity(tau=tau, v1=v1(1), v2=v1(2), v3=v1(3), dy=self%adam%field%dxyz(d,b), &
                                                  muw=mu0 * temperature_law(t=self%bc%wall_temperature(f), tref=tref, suth=suth, omega=omega_mu), &
                                                  t1=ev(1), t2=ev(2), t3=ev(3), taum=taum)
                     tau = taum * ev(a)
                  elseif (us > 0._R8P) then
                     tau = tau * u(a) / us ! the component along the axis: the drag of a flow along +axis is positive
                  endif
                  xyz = [self%adam%field%x_cell(i,b), self%adam%field%y_cell(j,b), self%adam%field%z_cell(k,b)]
                  ib = min(nbins, max(1_I4P, int((xyz(a) - lo) / len * real(nbins, R8P), I4P) + 1_I4P))
                  acc(:,ib) = acc(:,ib) + [tau * area, q * area, area]
               enddo
            enddo
         enddo
      enddo
      call MPI_ALLREDUCE(MPI_IN_PLACE, acc, size(acc), MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
      if (mpih%myrank /= 0) cycle
      if (self%diagnostics%wall_unit(f) == 0_I4P) then
         inquire(file=trim(self%io%output_basename)//'-wall_'//trim(FACE_NAME(f))//'_history.dat', exist=is_present)
         if (self%io%restart .and. is_present) then
            open(newunit=self%diagnostics%wall_unit(f), file=trim(self%io%output_basename)//'-wall_'//trim(FACE_NAME(f))//'_history.dat', &
                 status='old', position='append', action='write')
         else
            open(newunit=self%diagnostics%wall_unit(f), file=trim(self%io%output_basename)//'-wall_'//trim(FACE_NAME(f))//'_history.dat', &
                 status='replace', action='write')
            write(self%diagnostics%wall_unit(f), '(A,I0,A,I0,A,ES24.16,A,ES24.16)') '# wall model on face '//trim(FACE_NAME(f))//', axis ', a, &
               ', bins ', nbins, ' of equal width from ', lo, ' to ', lo + len
            write(self%diagnostics%wall_unit(f), '(A)') 'VARIABLES="it" "time" "tau(bins)" "q(bins)"'
         endif
      endif
      where (acc(3,:) > 0._R8P)
         acc(1,:) = acc(1,:) / acc(3,:)
         acc(2,:) = acc(2,:) / acc(3,:)
      endwhere
      write(self%diagnostics%wall_unit(f), '(I0,*(1X,ES24.16))') self%time%it, self%time%time, acc(1,:), acc(2,:)
      flush(self%diagnostics%wall_unit(f))
   enddo
   contains
      function primitive(cc, bb) result(p)
      !< Density, velocity and pressure of the committed state at a cell (gamma-law Euler: the wall model's only model).
      integer(I4P), intent(in) :: cc(3), bb !< Cell, block.
      real(R8P)                :: p(5)      !< Primitive state.

      p(1) = self%q(IQ_R,cc(1),cc(2),cc(3),bb)
      p(2:4) = self%q(IQ_RU:IQ_RW,cc(1),cc(2),cc(3),bb) / p(1)
      p(5) = (self%physics%gamma - 1._R8P) * (self%q(IQ_RE,cc(1),cc(2),cc(3),bb) - 0.5_R8P * p(1) * dot_product(p(2:4), p(2:4)))
      endfunction primitive
   endsubroutine save_wall_history

   subroutine wall_history_to_host(self)
   !< Bring the committed state to the host for the wall-model history: there already on the CPU backend (FNL overrides it).
   class(flume_common_object), intent(inout) :: self !< The equation.
   endsubroutine wall_history_to_host

   subroutine reflux_cell_check(self, flux_register, q0, q1)
   !< Check, cell by cell, the end-of-step reflux this realm applied on this rank (`[numerics] reflux_check`, issue #172).
   !<
   !< `q0` and `q1` are the interior states before and after the reflux, `(nv, ni, nj, nk, blocks_number)`. For every
   !< register face whose coarse side this realm and this rank own, the owed mismatch is `F_coarse - F_fine_sum` with
   !< the reflux policies of the application (EGLM leaves B out; `troubled` corrects only the flagged face cells), and
   !< `reflux_cell_residuals` (flux register library) compares every interior cell's applied correction `V (q1 - q0)`
   !< with the sum its faces owe it, `sgn dt A delta`, `dt` the step the update used. A cell passes when its residual
   !< is within 8 units of round-off, `eps (V max(|q0|, |q1|) + sum |owed|)`; a cell no face owes anything must not change
   !< at all. The log reports per step (rank 0, over the ranks) the face cells, the coarse cells they correct (those with
   !< 2 and 3 faces apart), the largest residual in round-off units and the unexpected cells; a failing cell stops the
   !< run, its rank printing the step, the variable, the block and cell, the applied and owed corrections and the
   !< register faces (index and face cell) that owe it. The global conservation check cannot see an error that moves a
   !< correction from one cell to another; this one does.
   class(flume_common_object),  intent(in) :: self          !< The equation.
   class(flux_register_object), intent(in) :: flux_register !< Forest's flux register.
   real(R8P),                   intent(in) :: q0(:,:,:,:,:) !< Interior state before the reflux.
   real(R8P),                   intent(in) :: q1(:,:,:,:,:) !< Interior state after the reflux.
   real(R8P),    parameter    :: ULP_MAX = 8._R8P          !< Largest residual accepted, in units of round-off.
   integer(I4P), allocatable  :: fid(:), fb(:), fax(:), fsg(:), fc(:) !< Owned faces: register index, block, axis, side, cells.
   real(R8P),    allocatable  :: d(:,:,:)                  !< Owed mismatch (nv, face cells, owned faces).
   real(R8P),    allocatable  :: expected(:,:,:,:,:), expected_abs(:,:,:,:,:), residual(:,:,:,:,:) !< Per cell.
   integer(I4P), allocatable  :: ncon(:,:,:,:)             !< Contributions per cell.
   integer(I4P)               :: nf, maxc, f, ff, c, b, i, j, k, v, nb, axis, sgn, ijk(3) !< Counters.
   integer(I8P)               :: counts(5)                 !< Face cells, cells with 1, 2, 3+ faces, unexpected cells.
   real(R8P)                  :: ulp, worst, worst_all     !< Residual in round-off units: a cell, this rank, all ranks.
   integer(I4P)               :: wv, wb, wi, wj, wk        !< Worst cell.
   logical                    :: unexpected                !< The worst cell is one no face owes anything.
   real(R8P)                  :: vol, bound                !< Cell volume, round-off bound.
   integer(I4P)               :: ierr                      !< MPI error.

   nb = size(q0, 5)
   nf = 0_I4P ; maxc = 1_I4P
   do f=1, flux_register%nfaces
      associate(face=>flux_register%face(f))
      if (face%coarse_realm /= self%realm_index .or. face%coarse_rank /= mpih%myrank) cycle
      if (.not.(allocated(face%F_coarse) .and. allocated(face%F_fine_sum))) cycle
      nf = nf + 1_I4P ; maxc = max(maxc, face%nface_cells)
      endassociate
   enddo
   allocate(fid(nf), fb(nf), fax(nf), fsg(nf), fc(nf), d(self%nv,maxc,max(nf,1_I4P)))
   d = 0._R8P
   ff = 0_I4P
   do f=1, flux_register%nfaces
      associate(face=>flux_register%face(f))
      if (face%coarse_realm /= self%realm_index .or. face%coarse_rank /= mpih%myrank) cycle
      if (.not.(allocated(face%F_coarse) .and. allocated(face%F_fine_sum))) cycle
      ff = ff + 1_I4P
      fid(ff) = f ; fb(ff) = face%coarse_block ; fc(ff) = face%nface_cells
      call face_axis_sign(face_code=face%coarse_face, axis=fax(ff), sgn=fsg(ff))
      d(:,1:fc(ff),ff) = face%F_coarse(1:self%nv,1:fc(ff),1) - face%F_fine_sum(1:self%nv,1:fc(ff),1)
      if (allocated(self%seam_e)) then
         if (allocated(self%seam_e(f)%d)) d(:,1:fc(ff),ff) = d(:,1:fc(ff),ff) - self%seam_e(f)%d(1:self%nv,1:fc(ff))
      endif
      if (self%physics%model == MODEL_MHD_EGLM) d(IQ_BX:IQ_BZ,1:fc(ff),ff) = 0._R8P
      if (self%numerics%reflux_policy == REFLUX_POLICY_TROUBLED) then
         do c=1, fc(ff)
            if (.not.face%troubled(c)) d(:,c,ff) = 0._R8P
         enddo
      endif
      endassociate
   enddo
   allocate(expected, expected_abs, residual, mold=q0)
   allocate(ncon(self%ni,self%nj,self%nk,nb))
   call reflux_cell_residuals(nv=self%nv, n=[self%ni, self%nj, self%nk], nb=nb, nf=nf, f_block=fb, f_axis=fax, f_sgn=fsg, &
                              f_cells=fc, delta=d, dt=self%time%dt, dxyz=self%adam%field%dxyz(:,1:nb), q0=q0, q1=q1,       &
                              expected=expected, expected_abs=expected_abs, residual=residual, contributions=ncon)
   counts = 0_I8P
   counts(1) = sum(int(fc, I8P))
   worst = 0._R8P ; wv = 0 ; wb = 0 ; wi = 0 ; wj = 0 ; wk = 0 ; unexpected = .false.
   do b=1, nb
      vol = self%adam%field%dxyz(1,b) * self%adam%field%dxyz(2,b) * self%adam%field%dxyz(3,b)
      do k=1, self%nk
         do j=1, self%nj
            do i=1, self%ni
               if (ncon(i,j,k,b) > 0_I4P) counts(1+min(ncon(i,j,k,b), 3_I4P)) = counts(1+min(ncon(i,j,k,b), 3_I4P)) + 1_I8P
               if (ncon(i,j,k,b) == 0_I4P .and. any(residual(:,i,j,k,b) /= 0._R8P)) counts(5) = counts(5) + 1_I8P
               do v=1, self%nv
                  if (ncon(i,j,k,b) == 0_I4P) then
                     ulp = merge(huge(1._R8P), 0._R8P, residual(v,i,j,k,b) /= 0._R8P)
                  else
                     bound = epsilon(1._R8P) * (vol * max(abs(q0(v,i,j,k,b)), abs(q1(v,i,j,k,b))) + expected_abs(v,i,j,k,b))
                     ulp = abs(residual(v,i,j,k,b)) / max(bound, tiny(1._R8P))
                  endif
                  if (ulp > worst) then
                     worst = ulp ; wv = v ; wb = b ; wi = i ; wj = j ; wk = k ; unexpected = ncon(i,j,k,b) == 0_I4P
                  endif
               enddo
            enddo
         enddo
      enddo
   enddo
   call MPI_ALLREDUCE(MPI_IN_PLACE, counts, 5, MPI_INTEGER8, MPI_SUM, MPI_COMM_WORLD, ierr)
   call MPI_ALLREDUCE(worst, worst_all, 1, MPI_DOUBLE_PRECISION, MPI_MAX, MPI_COMM_WORLD, ierr)
   if (mpih%myrank == 0) print '(A)', mpih%myrankstr//'reflux cell check: step '//trim(str(self%time%it, .true.))//', '// &
      trim(str(counts(1), .true.))//' face cells into '//trim(str(counts(2)+counts(3)+counts(4), .true.))//              &
      ' coarse cells ('//trim(str(counts(3), .true.))//' with 2 faces, '//trim(str(counts(4), .true.))//' with 3), '//  &
      'largest residual '//trim(str(min(worst_all, 1.e30_R8P)))//' round-off units, '//trim(str(counts(5), .true.))//   &
      ' unexpected cells'
   if (worst > ULP_MAX) then
      print '(A)', mpih%myrankstr//'reflux cell check FAILED at step '//trim(str(self%time%it, .true.))//': variable '// &
         trim(str(wv, .true.))//', block '//trim(str(wb, .true.))//' cell ('//trim(str(wi, .true.))//','//              &
         trim(str(wj, .true.))//','//trim(str(wk, .true.))//'), applied '//trim(str(residual(wv,wi,wj,wk,wb) +           &
         expected(wv,wi,wj,wk,wb)))//', owed '//trim(str(expected(wv,wi,wj,wk,wb)))//                                     &
         trim(merge(' (no face owes this cell anything)', '                                  ', unexpected))
      do ff=1, nf
         do c=1, fc(ff)
            call reflux_cell_destination_local(fax(ff), fsg(ff), c, ijk)
            if (fb(ff) == wb .and. all(ijk == [wi, wj, wk])) &
               print '(A)', mpih%myrankstr//'   owed by register face '//trim(str(fid(ff), .true.))//', face cell '// &
                            trim(str(c, .true.))//': '//trim(str(real(fsg(ff), R8P) * d(wv,c,ff)))//' x dt A'
         enddo
      enddo
   endif
   if (worst_all > ULP_MAX) call mpih%error_stop(msg=': reflux cell check failed at step '//trim(str(self%time%it, .true.))// &
                                                     ' (see the rank messages above; issue #172)')
   contains
      subroutine reflux_cell_destination_local(axis_, sgn_, c_, ijk_)
      !< The library's destination of a face cell, for the report.
      integer(I4P), intent(in)  :: axis_, sgn_, c_ !< Face axis, side, cell.
      integer(I4P), intent(out) :: ijk_(3)         !< Destination.
      call reflux_cell_destination(axis=axis_, sgn=sgn_, n=[self%ni, self%nj, self%nk], c=c_, ijk=ijk_)
      endsubroutine reflux_cell_destination_local
   endsubroutine reflux_cell_check

   subroutine save_restart_files(self)
   !< Save restart files.
   class(flume_common_object), intent(inout) :: self !< The equation.

   call mpih%barrier(tictoc=.true.)
   call mpih%print_message('save restart files t: '//trim(str(self%time%it, .true.))//', time: '// &
                           trim(str(self%time%time, .true.)))
   call self%adam%save_restart_files(basename=self%io%restart_basename, t=self%time%it, time=self%time%time, q=self%q)
   call self%units%save_restart(basename=self%io%restart_basename)
   if (self%sinks%is_active) call self%sinks%save_restart(basename=self%io%restart_basename)
   if (self%has_wm_filter) call self%save_wm_filter(basename=self%io%restart_basename)
   call self%bc%df%save_state(basename=self%io%restart_basename)
   call self%save_xh5f(output_basename=self%io%restart_basename)
   call mpih%barrier(tictoc=.true.)
   endsubroutine save_restart_files

   subroutine save_xh5f(self, output_basename, with_ghost)
   !< Save fields in XH5F format: `q` always, `dq` when `[IO].(save_residual_fields)`, the auxiliary variables (computed
   !< from the saved `q`, ghost cells included) when `[IO].(save_auxiliary_fields)`, the shock and smoothness sensors when
   !< `[numerics].(hybrid_sensor_diagnostics)`. With `[reference] output_units =
   !< dimensional` every field, the grid and the time are multiplied by their output factors (a scaled copy of each block,
   !< the state itself is untouched).
   class(flume_common_object), intent(inout)        :: self             !< The equation.
   character(*),               intent(in), optional :: output_basename  !< Output basename.
   logical,                    intent(in), optional :: with_ghost       !< Flag to save ghost cells.
   character(:), allocatable                        :: output_basename_ !< Output basename, local var.
   logical                                          :: with_ghost_      !< Flag to save ghost cells, local var.
   type(xh5f_file_object)                           :: xh5f             !< XH5F file handler.
   integer(I4P)                                     :: ngc              !< Ghost cells saved.
   integer(I4P)                                     :: ijk(2,3)         !< Blocks extents.
   integer(I8P)                                     :: nijk(3)          !< Blocks dimensions.
   character(:), allocatable                        :: bn               !< Block name.
   real(R8P),    allocatable                        :: derived(:,:,:,:) !< MHD derived fields of one block.
   type(string)                                     :: derived_name(4)  !< MHD derived fields names.
   logical                                          :: with_derived     !< Save the MHD derived fields.
   real(R8P),    allocatable                        :: factor_q(:)      !< Output factors of q.
   real(R8P),    allocatable                        :: factor_dq(:)     !< Output factors of dq.
   real(R8P),    allocatable                        :: factor_aux(:)    !< Output factors of q_aux.
   real(R8P),    allocatable                        :: factor_derived(:) !< Output factors of the MHD derived fields.
   real(R8P),    allocatable                        :: sensor(:,:,:,:)  !< Sensor fields of one block (issue #165).
   real(R8P),    allocatable                        :: rho_eq_b(:,:,:)  !< Analytic equilibrium density of one block at t=0 (#186, 2.2).
   type(string)                                     :: sensor_name_(NV_SENSOR) !< Sensor fields names.
   real(R8P)                                        :: factor_sensor(NV_SENSOR) !< Output factors of the sensor fields, 1: no dimension.
   real(R8P)                                        :: rmu(2)           !< Inverse range of density and pressure over the realm.
   type(string), allocatable                        :: fields(:)        !< Names of the fields of every block, as saved.
   character(24)                                    :: seconds          !< Wall time of the save.
   integer(I4P)                                     :: b, v             !< Counters.

   call mpih%barrier(tictoc=.true.)
   call mpih%print_message('save HDF5 files t: '//trim(str(self%time%it, .true.))//', time: '// &
                           trim(str(self%time%time, .true.)))
   output_basename_ = trim(self%io%output_basename)//'-'//trim(strz(self%time%it, 9))
   if (present(output_basename)) output_basename_ = trim(output_basename)
   with_ghost_ = .false. ; if (present(with_ghost)) with_ghost_ = with_ghost
   ngc = 0_I4P ; if (with_ghost_) ngc = self%adam%grid%ngc
   associate(ni=>self%adam%grid%ni, nj=>self%adam%grid%nj, nk=>self%adam%grid%nk)
   ijk(:,1) = [1-ngc, ni+ngc]
   ijk(:,2) = [1-ngc, nj+ngc]
   ijk(:,3) = [1-ngc, nk+ngc]
   nijk = [ijk(2,1)-ijk(1,1)+1, ijk(2,2)-ijk(1,2)+1, ijk(2,3)-ijk(1,3)+1]
   endassociate
   if (with_ghost_) call self%fill_null_ghosts_host
   if (self%save_auxiliary_fields .or. self%numerics%hybrid_sensor_diagnostics) call self%compute_q_aux_host
   with_derived = self%save_auxiliary_fields .and. .not.is_hydrodynamic(self%physics%model)
   if (with_derived) then
      allocate(derived(4,1-self%ngc:self%ni+self%ngc,1-self%ngc:self%nj+self%ngc,1-self%ngc:self%nk+self%ngc))
      do v=1, 4
         derived_name(v) = trim(MHD_DERIVED_NAME(v))
      enddo
      factor_derived = self%output_factors(derived_name)
   endif
   factor_q   = self%output_factors(self%q_name)
   factor_dq  = self%output_factors(self%dq_name)
   factor_aux = self%output_factors(self%q_aux_name)
   if (self%numerics%hybrid_sensor_diagnostics) call prepare_sensors
   ! the fields of every block, in the order save_block writes them: a file shared by all the ranks declares them first (#185)
   call self%append_names_xh5f(fields, self%q_name(1:size(self%q, dim=1)))
   if (self%io%save_residual_fields) call self%append_names_xh5f(fields, self%dq_name(1:size(self%dq, dim=1)))
   if (self%save_auxiliary_fields) call self%append_names_xh5f(fields, self%q_aux_name(1:size(self%q_aux, dim=1)))
   if (with_derived) call self%append_names_xh5f(fields, derived_name)
   if (self%numerics%hybrid_sensor_diagnostics) call self%append_names_xh5f(fields, sensor_name_)
   call self%open_file_xh5f(basename=trim(output_basename_), xh5f=xh5f, t=self%time%it, nijk=nijk, fields=fields, &
                            ngc_saved=ngc, length_scale=self%units%length_output())
   call set_gas_metadata
   do b=1, self%adam%field%blocks_number
      bn = self%block_name_xh5f(b)
      call self%open_block_xh5f(xh5f=xh5f, b=b, nijk=nijk, t=self%time%it, time=self%time%time*self%units%time_output(), &
                                length_scale=self%units%length_output(), ngc_saved=ngc)
      call save_block(q=self%q(:,:,:,:,b), q_name=self%q_name, factor=factor_q)
      if (self%io%save_residual_fields) call save_block(q=self%dq(:,:,:,:,b), q_name=self%dq_name, factor=factor_dq)
      if (self%save_auxiliary_fields) call save_block(q=self%q_aux(:,:,:,:,b), q_name=self%q_aux_name, factor=factor_aux)
      if (with_derived) then
         call self%compute_mhd_derived(b=b, derived=derived)
         call save_block(q=derived, q_name=derived_name, factor=factor_derived)
      endif
      if (self%numerics%hybrid_sensor_diagnostics) then
         if (self%physics%gravity%is_balanced) then
            if (allocated(self%rho_eq) .and. self%rho_eq_valid) then
               call compute_sensor_fields(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                             &
                                          dxyz=self%adam%field%dxyz(:,b), is_null=self%adam%grid%null_xyz,              &
                                          floor=self%numerics%hybrid_floor, jump_max=self%numerics%hybrid_jump,         &
                                          rmu=rmu, qa=self%q_aux(:,:,:,:,b), s=sensor, rho_eq=self%rho_eq(:,:,:,b))
            else
               call fill_analytic_rho_eq(b_=b)
               call compute_sensor_fields(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                             &
                                          dxyz=self%adam%field%dxyz(:,b), is_null=self%adam%grid%null_xyz,              &
                                          floor=self%numerics%hybrid_floor, jump_max=self%numerics%hybrid_jump,         &
                                          rmu=rmu, qa=self%q_aux(:,:,:,:,b), s=sensor, rho_eq=rho_eq_b)
            endif
         else
            call compute_sensor_fields(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, dxyz=self%adam%field%dxyz(:,b), &
                                       is_null=self%adam%grid%null_xyz, floor=self%numerics%hybrid_floor,                &
                                       jump_max=self%numerics%hybrid_jump, rmu=rmu, qa=self%q_aux(:,:,:,:,b), s=sensor)
         endif
         call save_block(q=sensor, q_name=sensor_name_, factor=factor_sensor)
      endif
      call self%close_block_xh5f(xh5f=xh5f)
   enddo
   call self%close_file_xh5f(xh5f=xh5f)
   call mpih%barrier(tictoc=.true.)
   ! the wall time of the save, from the barrier before the first file is opened to the one after the last is closed: the
   ! cost of a checkpoint in either layout, one file per rank or one for all ([IO] shared_file, issue #185, 3.2)
   write(seconds, '(F0.4)') mpih%tictoc_timing()
   call mpih%print_message('saved HDF5 files in '//trim(seconds)//' s', root_only=.true.)
   contains
      subroutine prepare_sensors
      !< Reduce the ranges of the density and of the pressure over the realm, and name the sensor fields (issue #165).
      real(R8P)    :: lo(2), hi(2) !< Smallest and largest density and pressure.
      integer(I4P) :: b_, v_       !< Counters.

      lo = huge(1._R8P) ; hi = -huge(1._R8P)
      do b_=1, self%adam%field%blocks_number
         call sensor_range(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, qa=self%q_aux(:,:,:,:,b_), lo=lo, hi=hi)
      enddo
      call MPI_ALLREDUCE(MPI_IN_PLACE, lo, 2, MPI_REAL8, MPI_MIN, MPI_COMM_WORLD, mpih%error)
      call MPI_ALLREDUCE(MPI_IN_PLACE, hi, 2, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)
      rmu = sensor_inverse_range(lo=lo, hi=hi)
      do v_=1, NV_SENSOR
         sensor_name_(v_) = trim(SENSOR_NAME(v_))
      enddo
      factor_sensor = 1._R8P
      allocate(sensor(NV_SENSOR,1-self%ngc:self%ni+self%ngc,1-self%ngc:self%nj+self%ngc,1-self%ngc:self%nk+self%ngc))
      if (self%physics%gravity%is_balanced .and. .not.(allocated(self%rho_eq) .and. self%rho_eq_valid)) &
         allocate(rho_eq_b(1-self%ngc:self%ni+self%ngc,1-self%ngc:self%nj+self%ngc,1-self%ngc:self%nk+self%ngc))
      endsubroutine prepare_sensors

      subroutine fill_analytic_rho_eq(b_)
      !< Evaluate the analytic hydrostatic equilibrium density of block `b_` before the first step's refresh (#186, 2.2).
      integer(I4P), intent(in) :: b_      !< Block index.
      real(R8P)                :: prim(8) !< Primitive equilibrium state.
      integer(I4P)             :: i_, j_, k_ !< Counters.

      rho_eq_b = 0._R8P
      do k_=1-self%ngc, self%nk+self%ngc
         do j_=1-self%ngc, self%nj+self%ngc
            do i_=1-self%ngc, self%ni+self%ngc
               if ((self%adam%grid%null_xyz(1) .and. (i_ < 1 .or. i_ > self%ni)) .or. &
                   (self%adam%grid%null_xyz(2) .and. (j_ < 1 .or. j_ > self%nj)) .or. &
                   (self%adam%grid%null_xyz(3) .and. (k_ < 1 .or. k_ > self%nk))) cycle
               call self%ic%atmosphere_state(center=[self%adam%field%x_cell(i_,b_), self%adam%field%y_cell(j_,b_), &
                                                     self%adam%field%z_cell(k_,b_)], prim=prim)
               rho_eq_b(i_,j_,k_) = prim(1)
            enddo
         enddo
      enddo
      endsubroutine fill_analytic_rho_eq

      subroutine save_block(q, q_name, factor)
      !< Save the variables of one block, multiplied by their output factors (as they are with code output units).
      real(R8P),    intent(in) :: q(1:,1:,1:,1:) !< Variables of the block [nv,ni,nj,nk], ghost cells included.
      type(string), intent(in) :: q_name(1:)     !< Variables names [nv].
      real(R8P),    intent(in) :: factor(1:)     !< Output factors [nv].
      real(R8P), allocatable   :: q_out(:,:,:,:) !< Variables in output units.
      integer(I4P)             :: v_             !< Counter.

      if (.not.self%units%dimensional_output) then
         call self%io%save_field(xh5f=xh5f, grid=self%adam%grid, block_name=bn, ijk=ijk, nijk=nijk, q=q, q_name=q_name)
         return
      endif
      q_out = q
      do v_=1, size(q_out, dim=1)
         q_out(v_,:,:,:) = q_out(v_,:,:,:) * factor(v_)
      enddo
      call self%io%save_field(xh5f=xh5f, grid=self%adam%grid, block_name=bn, ijk=ijk, nijk=nijk, q=q_out, q_name=q_name)
      endsubroutine save_block

      subroutine set_gas_metadata
      !< Give the header of the file its units and the constants of the gas, these in the units of the file: `gamma` and `R` of
      !< the ideal gas (`T = p / (rho R)`), `sound_speed` of the other equations of state, which have no gamma. The units are
      !< `code`, or `input` with `output_units = dimensional`: FLUME knows the references, not the name of their units.
      character(5) :: unit_ !< Units of time and length.

      unit_ = 'code' ; if (self%units%dimensional_output) unit_ = 'input'
      call xh5f%set_metadata(time_unit=unit_, length_unit=unit_)
      if (self%physics%eos == EOS_IDEAL) then
         call xh5f%set_metadata(constant_name=['gamma', 'R    '], &
                                constant_value=[self%physics%gamma, &
                                                self%physics%R * merge(self%units%gas_constant, 1._R8P, &
                                                                       self%units%dimensional_output)])
      else
         call xh5f%set_metadata(constant_name=['sound_speed'], &
                                constant_value=[self%physics%sound_speed * self%units%variable_output('a')])
      endif
      endsubroutine set_gas_metadata
   endsubroutine save_xh5f

   subroutine set_wall_model_faces(self)
   !< Flag the block faces on a `wall-modelled` domain face; at the start and after each step, so after a regrid (T3.6). Sized by the block capacity.
   class(flume_common_object), intent(inout) :: self    !< The equation.
   type(tree_node_object), pointer           :: node    !< A node.
   integer(I4P)                              :: b, f    !< Counters.

   if (.not.allocated(self%wm_faces)) allocate(self%wm_faces(self%nb,6))
   if (.not.allocated(self%ns_faces)) allocate(self%ns_faces(self%nb,6))
   self%wm_faces = 0_I4P
   self%ns_faces = 0_I4P
   do b=1, self%blocks_number
      node => self%adam%tree%node(code=self%adam%field%code(b))
      do f=1, 6
         if (node%neighbor(f)%ntype /= NODE_BOUNDARY_CONDITION .or. self%adam%maps%seam_face(f)) cycle ! a forest seam is no wall
         if (self%bc%wall_modelled(f)) self%wm_faces(b,f) = 1_I4P
         if (self%has_noslip .and. any(self%bc%bc_type(f) == [BC_WALL_NOSLIP, BC_WALL_ISOTHERMAL])) self%ns_faces(b,f) = 1_I4P
      enddo
   enddo
   endsubroutine set_wall_model_faces

   subroutine set_hybrid_faces(self)
   !< Flag the block faces whose ghost cells are not a same-level copy (issue #119, T2.4): a 2:1 seam, a physical face, a forest seam. The
   !< central stencil must not read them. A flag acts along the normal of its face only: a seam along y must not change a flux along x, or
   !< the two blocks of an x interface could disagree on its one flux. `hybrid_has_faces`: some block in the realm has one, so that the
   !< sensor is exchanged, its ghost cells then exact copies (a ghost computed locally reads edge ghosts near a seam, which two blocks fill
   !< differently). Sized by the block capacity, as `divb_seam`.
   class(flume_common_object), intent(inout) :: self    !< The equation.
   type(tree_node_object), pointer           :: node    !< A node.
   integer(I4P)                              :: b, f, d !< Counters.

   if (.not.allocated(self%hybrid_faces)) allocate(self%hybrid_faces(self%nb,6))
   self%hybrid_faces = 0_I4P
   self%hybrid_has_faces = .false. ! whatever `hybrid_skin` relaxes: the sensor must stay single-valued
   do b=1, self%blocks_number
      node => self%adam%tree%node(code=self%adam%field%code(b))
      do f=1, 6
         d = (f + 1_I4P) / 2_I4P
         if (self%adam%grid%null_xyz(d)) cycle
         if (node%neighbor(f)%ntype == NODE_STANDARD) cycle
         self%hybrid_has_faces = .true.
         if (node%neighbor(f)%ntype == NODE_BOUNDARY_CONDITION) then
            if (self%numerics%hybrid_skin_bcs) self%hybrid_faces(b,f) = 1_I4P
         else
            if (self%numerics%hybrid_skin_seams) self%hybrid_faces(b,f) = 1_I4P
         endif
      enddo
   enddo
   call MPI_ALLREDUCE(MPI_IN_PLACE, self%hybrid_has_faces, 1, MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, mpih%error)
   endsubroutine set_hybrid_faces

   subroutine set_divb_seam(self)
   !< Set the seam faces flags of the div(B) history (issue #41, D-10): a block face is a seam face when the forest
   !< registered it in the flux register (a 2:1 AMR or inter-realm seam, `inter_realm_face_register_index /= 0`).
   !< Sized by the block capacity `nb`, as every block-indexed device array: on a rank that owns no block
   !< (`blocks_number = 0`) a `blocks_number`-sized array is empty and its device copy (FNL) a zero-byte allocation, which
   !< the device allocator returns as a null pointer and FUNDAL reports as failed (issue #82). The rows past
   !< `blocks_number` stay 0 and are never read.
   class(flume_common_object), intent(inout) :: self !< The equation.

   if (allocated(self%divb_seam)) deallocate(self%divb_seam)
   allocate(self%divb_seam(self%nb,6))
   self%divb_seam = 0_I4P
   if (.not.allocated(self%adam%maps%inter_realm_face_register_index)) return
   if (size(self%adam%maps%inter_realm_face_register_index, dim=1) < self%blocks_number) return
   where (self%adam%maps%inter_realm_face_register_index(1:self%blocks_number,1:6) /= 0_I4P) self%divb_seam = 1_I4P
   endsubroutine set_divb_seam

   subroutine set_potential(self)
   !< Set the gravitational potential of the current grid, ghost cells included (issue #81, M8-P1). With
   !< `[gravity] potential = linear` it is `Phi = -g . x` at the cell centres, the constant field written as a potential;
   !< with `self_gravity` (M8-P3) the Poisson solver is set up on the current grid and Phi is solved from the host state
   !< `q`: on a uniform grid the FFT solver (periodic or isolated), on an AMR grid (leaves at more than one level, P5b)
   !< the multigrid solver, its coarsest level solved by the FFT solver of the backend, periodic or isolated (the
   !< symmetric James step, issue #87: every leaf on the domain boundary at the coarsest level, which a regrid that
   !< refines a boundary block breaks, fatal in the solver's initialize, D-87-4); without a potential the array is a
   !< one-cell placeholder (the kernels take it and do not read it). Sized by the block capacity `nb`, as the other
   !< block arrays; call it after the initial grid and after every regrid.
   class(flume_common_object), intent(inout) :: self    !< The equation.
   integer(I4P)                              :: b, i, j, k !< Counters.
   integer(I4P)                              :: path    !< ELISHA's path for the Poisson solve (issue #136).

   if (allocated(self%phi_grav)) deallocate(self%phi_grav)
   if (.not.self%physics%gravity%has_potential) then
      allocate(self%phi_grav(0:0,0:0,0:0,1:1))
      self%phi_grav = 0._R8P
      return
   endif
   if (self%physics%gravity%self_gravity) then
      allocate(self%phi_grav(1-self%ngc:self%ni+self%ngc,1-self%ngc:self%nj+self%ngc,1-self%ngc:self%nk+self%ngc, &
                             1:self%nb))
      self%phi_grav = 0._R8P
      select case(self%physics%gravity%poisson_solver)
      case(POISSON_SOLVER_FFT)       ; path = ELISHA_PATH_SPECTRAL
      case(POISSON_SOLVER_MULTIGRID) ; path = ELISHA_PATH_HIERARCHICAL
      case default                   ; path = ELISHA_PATH_AUTO
      endselect
      call self%elliptic%setup(grid=self%adam%grid, field=self%adam%field, isolated=self%physics%gravity%isolated, &
                               path=path, option_name='[gravity].(poisson_solver)')
      call self%solve_potential(q=self%q)
      return
   endif
   associate(ngc=>self%ngc, g=>self%physics%gravity%g, x=>self%adam%field%x_cell, y=>self%adam%field%y_cell, &
             z=>self%adam%field%z_cell)
   allocate(self%phi_grav(1-ngc:self%ni+ngc,1-ngc:self%nj+ngc,1-ngc:self%nk+ngc,1:self%nb))
   self%phi_grav = 0._R8P
   do b=1, self%blocks_number
      do k=1-ngc, self%nk+ngc
         do j=1-ngc, self%nj+ngc
            do i=1-ngc, self%ni+ngc
               self%phi_grav(i,j,k,b) = -(g(1) * x(i,b) + g(2) * y(j,b) + g(3) * z(k,b))
            enddo
         enddo
      enddo
   enddo
   endassociate
   endsubroutine set_potential

   subroutine solve_potential(self, q, energy)
   !< Solve the self-gravity potential of the host state `q` (issue #81, M8-P3): `L_h Phi = 4 pi G (rho - mean rho)`,
   !< every ghost layer filled (the FFT solver's wrap, or the multigrid's ghost fill on AMR), the wall time kept in
   !< `poisson_wall`; optionally the energy `sum_cells rho Phi dV` (every rank). The FNL backend solves from the device
   !< state with `solve_potential_gpu`, through `solve_potential_packed`.
   class(flume_common_object), intent(inout)         :: self   !< The equation.
   real(R8P),                  intent(in)            :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< State.
   real(R8P),                  intent(out), optional :: energy !< sum_cells rho Phi dV.
   real(R8P)                                         :: t0     !< Wall clock at the start.

   t0 = MPI_WTIME()
   if (self%sinks%is_active) then
      if (self%sinks%n > 0_I4P) then
         ! sinks (issue #94, D-M12-2): the solver sees the gas density plus the sinks' CIC mass, through the packed path
         block
            real(R8P), allocatable :: buf(:) !< Packed density.
            integer(I4P)           :: b, i, j, k, c !< Counters.
            allocate(buf(self%ni*self%nj*self%nk*self%adam%field%blocks_number))
            c = 0_I4P
            do b=1, self%adam%field%blocks_number
               do k=1, self%nk
                  do j=1, self%nj
                     do i=1, self%ni
                        c = c + 1_I4P
                        buf(c) = q(IQ_R,i,j,k,b)
                     enddo
                  enddo
               enddo
            enddo
            call self%solve_potential_packed(buf=buf, energy=energy)
         endblock
         self%poisson_wall = MPI_WTIME() - t0
         return
      endif
   endif
   call self%elliptic%solve(field=self%adam%field, q=q, iv=IQ_R, factor=self%physics%gravity%four_pi_g, &
                            phi=self%phi_grav, energy=energy)
   self%poisson_wall = MPI_WTIME() - t0
   endsubroutine solve_potential

   subroutine solve_potential_packed(self, buf, energy)
   !< Solve the self-gravity potential from the packed interior density of the active blocks (block-major, `i`
   !< fastest), into `phi_grav` with every ghost filled (issue #81): the FNL backend's host step. Optionally the energy
   !< `sum_cells rho Phi dV` (every rank).
   class(flume_common_object), intent(inout)         :: self   !< The equation.
   real(R8P),                  intent(in)            :: buf(1:) !< Packed density.
   real(R8P),                  intent(out), optional :: energy !< sum_cells rho Phi dV.
   real(R8P), allocatable                            :: buf_sinks(:) !< Packed density with the sinks' mass.

   if (self%sinks%is_active) then
      if (self%sinks%n > 0_I4P) then
         ! the sinks' CIC mass joins the source (issue #94): the energy is then that of gas and sinks together
         allocate(buf_sinks(size(buf))) ! explicit: no reallocation on assignment (see create_sinks)
         buf_sinks(:) = buf(:)
         call self%deposit_sinks(buf=buf_sinks)
         call self%elliptic%solve_packed(field=self%adam%field, buf=buf_sinks, factor=self%physics%gravity%four_pi_g, &
                                         phi=self%phi_grav, energy=energy)
         return
      endif
   endif
   call self%elliptic%solve_packed(field=self%adam%field, buf=buf, factor=self%physics%gravity%four_pi_g, &
                                   phi=self%phi_grav, energy=energy)
   endsubroutine solve_potential_packed

   subroutine sink_stencil(self, point, npt, pts, w, h)
   !< Return the CIC stencil of a point (issue #94): up to 8 target points (cell centres of the level of the block that
   !< holds the point) and their weights, and the cell spacing there. Computed from the replicated tree, so every rank
   !< obtains the same stencil; a null direction takes the point itself with weight 1, a periodic one wraps, a closed one
   !< clamps the targets to the first interior centre (the weight stays in the domain: the deposit conserves mass).
   class(flume_common_object), intent(inout) :: self      !< The equation.
   real(R8P),                  intent(in)    :: point(3)  !< Point.
   integer(I4P),               intent(out)   :: npt       !< Target points number.
   real(R8P),                  intent(out)   :: pts(3,8)  !< Target points.
   real(R8P),                  intent(out)   :: w(8)      !< Weights.
   real(R8P),                  intent(out)   :: h(3)      !< Cell spacing at the point.
   real(R8P)                                 :: c(3,2)    !< Target abscissae per direction.
   real(R8P)                                 :: wd(3,2)   !< Weights per direction.
   integer(I4P)                              :: nd(3)     !< Targets per direction.
   real(R8P)                                 :: sd, f, extent !< Index coordinate, fraction, domain extent.
   integer(I4P)                              :: l, d, i, j, k !< Level, counters.

   associate(grid=>self%adam%grid)
   l = self%adam%tree%level(code=self%adam%tree%get_closest_block(grid=grid, point=point))
   h = grid%block_dxyz(:,l) / real([self%ni, self%nj, self%nk], R8P)
   do d=1, 3
      if (grid%null_xyz(d)) then
         nd(d) = 1_I4P ; c(d,1) = point(d) ; wd(d,1) = 1._R8P
         cycle
      endif
      nd(d) = 2_I4P
      sd = (point(d) - grid%domain_emin(d)) / h(d) - 0.5_R8P
      f = sd - real(floor(sd), R8P)
      c(d,1) = grid%domain_emin(d) + (real(floor(sd), R8P) + 0.5_R8P) * h(d)
      c(d,2) = c(d,1) + h(d)
      wd(d,:) = [1._R8P - f, f]
      extent = grid%domain_emax(d) - grid%domain_emin(d)
      do i=1, 2
         if (grid%is_ijk_periodic(d)) then
            if (c(d,i) < grid%domain_emin(d)) c(d,i) = c(d,i) + extent
            if (c(d,i) > grid%domain_emax(d)) c(d,i) = c(d,i) - extent
         else
            c(d,i) = min(max(c(d,i), grid%domain_emin(d) + 0.5_R8P * h(d)), grid%domain_emax(d) - 0.5_R8P * h(d))
         endif
      enddo
   enddo
   endassociate
   npt = 0_I4P
   do k=1, nd(3)
      do j=1, nd(2)
         do i=1, nd(1)
            npt = npt + 1_I4P
            pts(:,npt) = [c(1,i), c(2,j), c(3,k)]
            w(npt) = wd(1,i) * wd(2,j) * wd(3,k)
         enddo
      enddo
   enddo
   endsubroutine sink_stencil

   subroutine deposit_sinks(self, buf)
   !< Add the sinks' mass to a packed density of the local blocks (issue #94, D-M12-2): each sink spreads its mass over
   !< its CIC stencil; the rank that owns a target cell adds `m w / dV` there (a null direction spreads it evenly over its
   !< cells). Every rank walks every sink and keeps its own targets, so the total deposited mass is the sinks' mass.
   class(flume_common_object), intent(inout) :: self      !< The equation.
   real(R8P),                  intent(inout) :: buf(1:)   !< Packed density, block-major, `i` fastest.
   type(tree_node_object), pointer           :: node      !< Node of a target.
   real(R8P)                                 :: pts(3,8), w(8), h(3) !< CIC stencil.
   integer(I4P)                              :: lo(3), hi(3) !< Index range of a target in its block.
   real(R8P)                                 :: dm        !< Density added per cell.
   integer(I4P)                              :: s, p, b, i, j, k, npt !< Counters.

   do s=1, self%sinks%n
      call self%sink_stencil(point=self%sinks%x(:,s), npt=npt, pts=pts, w=w, h=h)
      do p=1, npt
         node => self%adam%tree%node(code=self%adam%tree%get_closest_block(grid=self%adam%grid, point=pts(:,p)))
         if (node%myrank /= mpih%myrank) cycle
         b = int(node%block_index, I4P)
         call target_range(b=b, point=pts(:,p), lo=lo, hi=hi)
         dm = self%sinks%m(s) * w(p) / (product(self%adam%field%dxyz(:,b)) * real(product(hi - lo + 1), R8P))
         do k=lo(3), hi(3)
            do j=lo(2), hi(2)
               do i=lo(1), hi(1)
                  buf((((b - 1) * self%nk + (k - 1)) * self%nj + (j - 1)) * self%ni + i) = &
                     buf((((b - 1) * self%nk + (k - 1)) * self%nj + (j - 1)) * self%ni + i) + dm
               enddo
            enddo
         enddo
      enddo
   enddo
   contains
      subroutine target_range(b, point, lo, hi)
      !< Return the cell of a target point in block `b`; a null direction spans all its cells.
      integer(I4P), intent(in)  :: b               !< Local block.
      real(R8P),    intent(in)  :: point(3)        !< Target point.
      integer(I4P), intent(out) :: lo(3), hi(3)    !< Index range.
      integer(I4P)              :: n(3), d         !< Cells per direction, counter.

      n = [self%ni, self%nj, self%nk]
      do d=1, 3
         if (self%adam%grid%null_xyz(d)) then
            lo(d) = 1_I4P ; hi(d) = n(d)
         else
            lo(d) = min(max(ceiling((point(d) - self%adam%field%emin(d,b)) / self%adam%field%dxyz(d,b), I4P), 1_I4P), n(d))
            hi(d) = lo(d)
         endif
      enddo
      endsubroutine target_range
   endsubroutine deposit_sinks

   subroutine compute_sink_accelerations(self)
   !< Compute the mesh gravity at every sink (issue #94): the centred difference of the host potential `phi_grav` at
   !< the cells of the sink's CIC stencil, interpolated with the deposit's weights (the same CIC pair, Hockney &
   !< Eastwood: no self-force on a uniform grid); each rank sums its own cells, an MPI reduction completes the list.
   class(flume_common_object), intent(inout) :: self      !< The equation.
   type(tree_node_object), pointer           :: node      !< Node of a target.
   real(R8P)                                 :: pts(3,8), w(8), h(3) !< CIC stencil.
   real(R8P)                                 :: g(3)      !< Cell gravity.
   integer(I4P)                              :: lo(3), hi(3), n(3) !< Index range of a target, cells per direction.
   integer(I4P)                              :: s, p, b, i, j, k, d, npt !< Counters.

   if (.not.self%sinks%is_active .or. self%sinks%n == 0_I4P) return
   self%sinks%a = 0._R8P
   n = [self%ni, self%nj, self%nk]
   do s=1, self%sinks%n
      call self%sink_stencil(point=self%sinks%x(:,s), npt=npt, pts=pts, w=w, h=h)
      do p=1, npt
         node => self%adam%tree%node(code=self%adam%tree%get_closest_block(grid=self%adam%grid, point=pts(:,p)))
         if (node%myrank /= mpih%myrank) cycle
         b = int(node%block_index, I4P)
         do d=1, 3
            if (self%adam%grid%null_xyz(d)) then
               lo(d) = 1_I4P ; hi(d) = n(d)
            else
               lo(d) = min(max(ceiling((pts(d,p) - self%adam%field%emin(d,b)) / self%adam%field%dxyz(d,b), I4P), &
                               1_I4P), n(d))
               hi(d) = lo(d)
            endif
         enddo
         do k=lo(3), hi(3)
            do j=lo(2), hi(2)
               do i=lo(1), hi(1)
                  g = 0._R8P
                  associate(phi=>self%phi_grav, dx=>self%adam%field%dxyz(:,b), is_null=>self%adam%grid%null_xyz)
                  if (.not.is_null(1)) g(1) = -(phi(i+1,j,k,b) - phi(i-1,j,k,b)) / (2._R8P * dx(1))
                  if (.not.is_null(2)) g(2) = -(phi(i,j+1,k,b) - phi(i,j-1,k,b)) / (2._R8P * dx(2))
                  if (.not.is_null(3)) g(3) = -(phi(i,j,k+1,b) - phi(i,j,k-1,b)) / (2._R8P * dx(3))
                  endassociate
                  self%sinks%a(:,s) = self%sinks%a(:,s) + w(p) * g / real(product(hi - lo + 1), R8P)
               enddo
            enddo
         enddo
      enddo
   enddo
   call MPI_ALLREDUCE(MPI_IN_PLACE, self%sinks%a, 3 * self%sinks%n, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   endsubroutine compute_sink_accelerations

   subroutine set_limiter_dt(self, s)
   !< Set the forward-Euler step the positivity limiter makes admissible (#134 D4): stage s of the step takes its residual
   !< into steps of at most `stage_euler_fraction(s) dt` (SELAH, from the scheme's Shu-Osher form: f_s = max_i
   !< beta_is / alpha_is), so a stage state plus that step of its residual kept admissible keeps every later stage and
   !< the step admissible; f_s = 1 for every stage of SSP-11/22/33, 0.39 to 0.66 for SSP-54. Without a stage (a residual
   !< outside the step: the equilibrium residual, the D_flux diagnostic) the step dt.
   class(flume_common_object), intent(inout)        :: self !< The equation.
   integer(I4P),               intent(in), optional :: s    !< Stage.

   self%limiter_dt = self%time%dt
   if (present(s)) self%limiter_dt = self%ts%stage_euler_fraction(s) * self%time%dt
   endsubroutine set_limiter_dt

   subroutine refresh_sink_accelerations(self)
   !< Re-solve the self-gravity potential of the committed state and the mesh gravity at the sinks (issue #94): the CPU
   !< backend's (`solve_potential` of the host state); the FNL backend overrides it with its device state.
   class(flume_common_object), intent(inout) :: self !< The equation.

   call self%solve_potential(q=self%q)
   call self%compute_sink_accelerations
   endsubroutine refresh_sink_accelerations

   subroutine step_sinks(self, dt)
   !< Advance the sinks over `dt` by kick-drift-kick (issue #94) through SELAH (#134 D4): the stepper's Strang splitting
   !< of the velocities (partition 1, the kick v' = a) and the positions (partition 2, the drift x' = v), each an exact
   !< sub-flow, so the composition is Stoermer-Verlet with SELAH's fractions (1/2, 1, 1/2) and SELAH's update. A kick
   !< takes the accelerations of the last computation; after a drift they are recomputed at the new positions
   !< (`refresh_sink_accelerations`, the potential re-solved) before the next kick. A direction the grid does not have
   !< does not drift (its residual is 0); after a drift a periodic direction wraps and a sink outside a closed domain is
   !< fatal (`wrap_sinks`). The list is replicated on every rank and short: it is packed into a SELAH field p(6, n)
   !< (positions, velocities; device memory in a device build) and unpacked after every flow.
   class(flume_common_object), intent(inout) :: self   !< The equation.
   real(R8P),                  intent(in)    :: dt     !< Time step of the flow.
   integer(I4P), parameter :: KICK_DRIFT(2,2) = reshape([4_I4P, 6_I4P, 1_I4P, 3_I4P], [2, 2]) !< v: partition 1; x: 2.
   type(stepper)                             :: st     !< SELAH splitting stepper.
   type(box)                                 :: bx     !< The sinks, all components.
   real(R8P), pointer                        :: p(:,:) !< Packed sinks (SELAH field).
   real(R8P), pointer                        :: r(:,:) !< Residual register.
   real(R8P), allocatable                    :: ph(:,:), rh(:,:) !< Host copies of the field and of the residual.
   integer(I4P)                              :: n, k, d, ierr    !< Sinks number, counters, error status.
   logical                                   :: moved  !< The positions moved since the accelerations were computed.

   n = self%sinks%n
   if (.not.self%sinks%is_active .or. n == 0_I4P) return
   allocate(ph(6,n), rh(6,n))
   ph(1:3,:) = self%sinks%x(:,1:n) ; ph(4:6,:) = self%sinks%v(:,1:n)
   p => null()
   call dev_alloc(fptr_dev=p, lbounds=[1_I4P, 1_I4P], ubounds=[6_I4P, n], ierr=ierr)
   if (ierr /= 0) call mpih%error_stop(msg=': step_sinks: the packed sinks could not be allocated')
   call dev_memcpy_to_device(dst=p, src=ph)
   bx = box_interior(lb=[1_I4P, 1_I4P], ub=[6_I4P, n], ngc=0_I4P, components=.true.)
   call st%initialize(SCHEME_STRANG, FORM_SPLITTING, lb=[1_I4P, 1_I4P], ub=[6_I4P, n], components=.true., &
                      partitions=KICK_DRIFT)
   moved = .false.
   call st%begin_step(bx, p)
   do k=1, st%stages()
      call st%begin_stage(k, bx, dt, p)
      rh = 0._R8P
      if (st%stage_partition(k) == 1_I4P) then ! kick
         if (moved) call self%refresh_sink_accelerations
         moved = .false.
         rh(4:6,:) = self%sinks%a(:,1:n)
      else ! drift
         do d=1, 3
            if (.not.self%adam%grid%null_xyz(d)) rh(d,:) = self%sinks%v(d,1:n)
         enddo
         moved = .true.
      endif
      call st%rhs_register_view(r)
      call dev_memcpy_to_device(dst=r, src=rh)
      call st%end_stage(k, bx, dt, p)
      call dev_memcpy_from_device(dst=ph, src=p)
      self%sinks%x(:,1:n) = ph(1:3,:) ; self%sinks%v(:,1:n) = ph(4:6,:)
      if (st%stage_partition(k) == 2_I4P) then
         call self%wrap_sinks
         ph(1:3,:) = self%sinks%x(:,1:n)
         call dev_memcpy_to_device(dst=p, src=ph)
      endif
   enddo
   call st%finish_step(bx, dt, p)
   call st%destroy
   call dev_free(p)
   endsubroutine step_sinks

   subroutine wrap_sinks(self)
   !< Bring a sink that left the domain through a periodic direction back in it; a sink outside a closed domain is fatal
   !< (no outflow for sinks, issue #94).
   class(flume_common_object), intent(inout) :: self   !< The equation.
   real(R8P)                                 :: extent !< Domain extent.
   integer(I4P)                              :: s, d   !< Counters.

   if (.not.self%sinks%is_active .or. self%sinks%n == 0_I4P) return
   associate(grid=>self%adam%grid)
   do s=1, self%sinks%n
      do d=1, 3
         if (grid%null_xyz(d)) cycle
         extent = grid%domain_emax(d) - grid%domain_emin(d)
         if (grid%is_ijk_periodic(d)) then
            if (self%sinks%x(d,s) < grid%domain_emin(d)) self%sinks%x(d,s) = self%sinks%x(d,s) + extent
            if (self%sinks%x(d,s) >= grid%domain_emax(d)) self%sinks%x(d,s) = self%sinks%x(d,s) - extent
         elseif (self%sinks%x(d,s) < grid%domain_emin(d) .or. self%sinks%x(d,s) > grid%domain_emax(d)) then
            call mpih%error_stop(msg=': sink '//trim(str(s, .true.))//' left the domain at step '// &
                                     trim(str(self%time%it, .true.))//' (no outflow for sinks, issue #94)')
         endif
      enddo
   enddo
   endassociate
   endsubroutine wrap_sinks

   function sink_accretion_radius(self, point) result(r_acc)
   !< Return the accretion radius at a point: `accretion_radius_cells` cells of the level of the block that holds it (the
   !< smallest active spacing), the same on every rank (issue #94). With runtime regridding (`[amr] frequency > 0`) it is
   !< in cells of the finest level allowed (`[amr] max_level`), fixed for the run (Federrath et al. 2010, section 2.1):
   !< the sinks form there only (`create_sinks`) and their neighbourhood stays there (`mark_runtime`).
   class(flume_common_object), intent(inout) :: self     !< The equation.
   real(R8P),                  intent(in)    :: point(3) !< Point.
   real(R8P)                                 :: r_acc    !< Accretion radius.
   real(R8P)                                 :: pts(3,8), w(8), h(3) !< CIC stencil (its spacing only).
   integer(I4P)                              :: npt      !< Stencil size.

   if (self%amr%frequency > 0_I4P) then
      h = self%adam%grid%block_dxyz(:,self%adam%tree%max_level) / real([self%ni, self%nj, self%nk], R8P)
      r_acc = self%sinks%r_acc_cells * minval(h, mask=.not.self%adam%grid%null_xyz)
      return
   endif
   call self%sink_stencil(point=point, npt=npt, pts=pts, w=w, h=h)
   r_acc = self%sinks%r_acc_cells * minval(h, mask=.not.self%adam%grid%null_xyz)
   endfunction sink_accretion_radius

   pure function sink_separation(grid, a, b) result(dx)
   !< Return `b - a`, the minimum image along the periodic directions and 0 along the null ones (issue #94).
   type(grid_object), intent(in) :: grid  !< The grid.
   real(R8P),         intent(in) :: a(3)  !< First point.
   real(R8P),         intent(in) :: b(3)  !< Second point.
   real(R8P)                     :: dx(3) !< Separation.
   real(R8P)                     :: extent !< Domain extent.
   integer(I4P)                  :: d     !< Counter.

   dx = b - a
   do d=1, 3
      if (grid%null_xyz(d)) then
         dx(d) = 0._R8P
      elseif (grid%is_ijk_periodic(d)) then
         extent = grid%domain_emax(d) - grid%domain_emin(d)
         dx(d) = dx(d) - extent * anint(dx(d) / extent)
      endif
   enddo
   endfunction sink_separation

   subroutine accrete_sinks(self)
   !< Threshold accretion of the committed host state (issue #94, D-M12-4): the cells within an accretion radius of a
   !< sink (`sink_accretion_cells`) are gathered from `q`, accreted (`accrete_cells`) and written back. The FNL backend
   !< does the same with its device state (`accrete_sinks_gpu`), so both run the same arithmetic.
   class(flume_common_object), intent(inout) :: self      !< The equation.
   integer(I4P), allocatable                 :: cells(:,:) !< Cells (i, j, k, b) [4, n].
   real(R8P), allocatable                    :: values(:,:) !< Their conservative variables [nv, n].
   integer(I4P)                              :: c          !< Counter.

   if (.not.self%sinks%is_active .or. self%sinks%n == 0_I4P) return
   call self%sink_accretion_cells(cells=cells)
   allocate(values(self%physics%nv, size(cells, dim=2)))
   do c=1, size(cells, dim=2)
      values(:,c) = self%q(:,cells(1,c),cells(2,c),cells(3,c),cells(4,c))
   enddo
   call self%accrete_cells(cells=cells, values=values)
   do c=1, size(cells, dim=2)
      self%q(:,cells(1,c),cells(2,c),cells(3,c),cells(4,c)) = values(:,c)
   enddo
   endsubroutine accrete_sinks

   subroutine sink_accretion_cells(self, cells)
   !< Return the interior cells of this rank within an accretion radius of some sink, blocks then `k`, `j`, `i` (issue
   !< #94): the cells `accrete_cells` reads.
   class(flume_common_object), intent(inout) :: self       !< The equation.
   integer(I4P), allocatable, intent(out)    :: cells(:,:) !< Cells (i, j, k, b) [4, n].
   real(R8P), allocatable                    :: r_acc(:)   !< Accretion radius of each sink.
   real(R8P)                                 :: xc(3)      !< Cell centre.
   integer(I4P)                              :: b, i, j, k, sk, n, nc !< Counters, cells counted.
   logical                                   :: near       !< Within a radius.

   allocate(r_acc(self%sinks%n))
   do sk=1, self%sinks%n
      r_acc(sk) = self%sink_accretion_radius(point=self%sinks%x(:,sk))
   enddo
   associate(field=>self%adam%field)
   do n=0, 1 ! count, then fill
      if (n == 1) allocate(cells(4, nc))
      nc = 0_I4P
      do b=1, field%blocks_number
         do k=1, self%nk
            do j=1, self%nj
               do i=1, self%ni
                  xc = [field%x_cell(i,b), field%y_cell(j,b), field%z_cell(k,b)]
                  near = .false.
                  do sk=1, self%sinks%n
                     if (sqrt(sum(sink_separation(grid=self%adam%grid, a=self%sinks%x(:,sk), b=xc)**2)) <= r_acc(sk)) &
                        near = .true.
                  enddo
                  if (.not.near) cycle
                  nc = nc + 1_I4P
                  if (n == 1) cells(:,nc) = [i, j, k, b]
               enddo
            enddo
         enddo
      enddo
   enddo
   endassociate
   endsubroutine sink_accretion_cells

   subroutine accrete_cells(self, cells, values)
   !< Threshold accretion on gathered cells (issue #94, D-M12-4; Federrath et al. 2010, section 2.3). A cell within the
   !< accretion radius of a sink gives up the mass above `rho_thr = pi c_s^2 / (4 G r_acc^2)` (`c_s^2 = dP/drho` of
   !< the cell) if that gas is bound to the sink and falls in (`0.5 |u - v_s|^2 - G m_s / r < 0`, `(u - v_s) . (x - x_s)
   !< < 0`); the cell that holds the sink, and every cell of a sink formed this step, are accreted without the checks. A
   !< cell within several radii gives its gas to the most bound sink. The cell keeps its specific values: every
   !< conservative variable is scaled by `rho_thr / rho` (velocity, specific energy and passive scalars unchanged), the
   !< dual-energy entropy rebuilt from the scaled energy. Each sink gains the mass and the momentum given up and moves to
   !< the centre of mass, from MPI-reduced sums: mass and momentum are conserved exactly. A sink formed this step that
   !< accreted nothing is removed.
   class(flume_common_object), intent(inout) :: self         !< The equation.
   integer(I4P),               intent(in)    :: cells(1:,1:) !< Cells (i, j, k, b) [4, n].
   real(R8P),                  intent(inout) :: values(1:,1:) !< Their conservative variables [nv, n].
   real(R8P), allocatable                    :: r_acc(:)     !< Accretion radius of each sink.
   real(R8P), allocatable                    :: sums(:,:)    !< Per sink: mass, momentum (3), mass times displacement (3).
   real(R8P)                                 :: xc(3), dx(3), dv(3), u(3) !< Cell centre, separation, relative velocity.
   real(R8P)                                 :: rho, e, cs2, rho_thr, r, eb, eb_best, dm, f, dvol !< Cell quantities.
   real(R8P)                                 :: thr_best     !< Threshold of the chosen sink.
   real(R8P), parameter                      :: PI=acos(-1._R8P) !< Pi.
   integer(I4P)                              :: b, i, j, k, c, sk, best !< Counters, chosen sink.
   logical                                   :: holds        !< The cell holds the sink.

   allocate(r_acc(self%sinks%n), sums(7,self%sinks%n))
   do sk=1, self%sinks%n
      r_acc(sk) = self%sink_accretion_radius(point=self%sinks%x(:,sk))
   enddo
   sums = 0._R8P
   associate(gamma=>self%physics%gamma, grav=>self%physics%gravity%grav_const, field=>self%adam%field)
   do c=1, size(cells, dim=2)
      i = cells(1,c) ; j = cells(2,c) ; k = cells(3,c) ; b = cells(4,c)
      dvol = product(field%dxyz(:,b))
      xc = [field%x_cell(i,b), field%y_cell(j,b), field%z_cell(k,b)]
      rho = values(IQ_R,c)
      u = values(IQ_RU:IQ_RW,c) / rho
      e = values(IQ_RE,c) - 0.5_R8P * rho * sum(u**2)
      cs2 = self%physics%eos_sound_speed2(rho=rho, e=e) ! dP/drho (issue #100, D-M13-4)
      best = 0_I4P ; eb_best = huge(1._R8P) ; thr_best = 0._R8P
      do sk=1, self%sinks%n
         dx = sink_separation(grid=self%adam%grid, a=self%sinks%x(:,sk), b=xc)
         r = sqrt(sum(dx**2))
         if (r > r_acc(sk)) cycle
         rho_thr = PI * cs2 / (4._R8P * grav * r_acc(sk)**2)
         if (.not.(rho > rho_thr)) cycle
         dv = u - self%sinks%v(:,sk)
         holds = all(abs(dx) <= 0.5_R8P * field%dxyz(:,b) .or. self%adam%grid%null_xyz)
         if (self%sinks%is_new(sk) .or. holds) then
            eb = -huge(1._R8P) ! unchecked: it takes the cell
         else
            eb = 0.5_R8P * sum(dv**2) - grav * self%sinks%m(sk) / r
            if (.not.(eb < 0._R8P .and. sum(dv * dx) < 0._R8P)) cycle
         endif
         if (eb < eb_best) then
            best = sk ; eb_best = eb ; thr_best = rho_thr
         endif
      enddo
      if (best == 0_I4P) cycle
      dx = sink_separation(grid=self%adam%grid, a=self%sinks%x(:,best), b=xc)
      dm = (rho - thr_best) * dvol
      sums(1,best) = sums(1,best) + dm
      sums(2:4,best) = sums(2:4,best) + dm * u
      sums(5:7,best) = sums(5:7,best) + dm * dx
      f = thr_best / rho
      values(:,c) = f * values(:,c)
      if (has_entropy(self%physics%model)) &
         values(IQ_S,c) = (gamma - 1._R8P) * (f * e) * values(IQ_R,c)**(1._R8P - gamma)
   enddo
   endassociate
   call MPI_ALLREDUCE(MPI_IN_PLACE, sums, 7 * self%sinks%n, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   do sk=self%sinks%n, 1, -1
      if (self%sinks%m(sk) + sums(1,sk) > 0._R8P) then
         self%sinks%v(:,sk) = (self%sinks%m(sk) * self%sinks%v(:,sk) + sums(2:4,sk)) / (self%sinks%m(sk) + sums(1,sk))
         self%sinks%x(:,sk) = self%sinks%x(:,sk) + sums(5:7,sk) / (self%sinks%m(sk) + sums(1,sk))
         self%sinks%m(sk) = self%sinks%m(sk) + sums(1,sk)
         call self%wrap_sinks ! a periodic position that left the domain
         self%sinks%is_new(sk) = .false.
      else ! a sink formed this step that accreted nothing
         call self%sinks%remove(s=sk)
      endif
   enddo
   endsubroutine accrete_cells

   subroutine create_sinks(self)
   !< Form sinks from the committed host state (issue #94, D-M12-3; Federrath et al. 2010, section 2.2), on cells of the
   !< finest level present (with runtime regridding, of the finest level allowed): the density above the threshold of
   !< the accretion radius, no sink within that radius, and on the control volume (the cells within the radius, read
   !< through the ghost cells: `accretion_radius_cells <= ngc`) a minimum of the potential at the cell (ties allowed), a
   !< flow converging along every principal axis (the symmetric velocity gradient negative definite, Sylvester's
   !< criterion), Jeans instability (`|E_grav| > 2 E_th`) and boundedness
   !< (`E_grav + E_th + E_kin < 0`, the kinetic energy relative to the centre of mass), `E_grav` summed over the pairs of
   !< cells. The candidates of every rank are gathered and taken deepest potential first, one per accretion radius, so
   !< every rank forms the same sinks; a new sink has no mass and takes the gas above the threshold at its first
   !< accretion (`accrete_sinks`, unchecked). The host ghost cells of `q` and the potential must be current.
   class(flume_common_object), intent(inout) :: self       !< The equation.
   real(R8P), allocatable                    :: cand(:,:)  !< Candidates of this rank: centre (3), potential.
   integer(I4P)                              :: ncand      !< Candidates of this rank.
   logical, allocatable                      :: taken(:)   !< Candidates of every rank already examined.
   real(R8P), allocatable                    :: all_cand(:,:) !< Candidates of every rank.
   integer(I4P), allocatable                 :: counts(:), displs(:) !< MPI gather layout.
   real(R8P)                                 :: xc(3), u(3), rho, e, cs2, rho_thr, r_acc, h(3) !< Cell quantities.
   real(R8P)                                 :: grad(3,3)  !< Velocity gradient, grad(a,b) = d u_a / d x_b.
   integer(I4P)                              :: lmax, ierr, nc, c, b, i, j, k, sk, n_new !< Finest level, counters.
   logical                                   :: ok         !< The candidate passes.
   real(R8P), parameter                      :: PI=acos(-1._R8P) !< Pi.

   if (.not.self%sinks%is_active .or. .not.self%sinks%creation) return
   lmax = 0_I4P
   do b=1, self%adam%field%blocks_number
      lmax = max(lmax, self%adam%tree%level(code=self%adam%field%code(b)))
   enddo
   call MPI_ALLREDUCE(MPI_IN_PLACE, lmax, 1, MPI_INTEGER, MPI_MAX, MPI_COMM_WORLD, ierr)
   ! runtime regridding: only on the finest level allowed (a sink formed on a coarser level would have its neighbourhood
   ! refined at the next regrid: the infall onto it prolongated, its accretion radius halved)
   if (self%amr%frequency > 0_I4P) lmax = self%adam%tree%max_level
   ! no reallocation on assignment in this procedure: under nvfortran it intermittently failed to grow the candidate
   ! list (a run after another found every candidate and formed no sink); the list has room for every interior cell
   allocate(cand(4, self%ni * self%nj * self%nk * max(self%adam%field%blocks_number, 1_I4P)))
   ncand = 0_I4P
   associate(q=>self%q, grav=>self%physics%gravity%grav_const, field=>self%adam%field, &
             phi=>self%phi_grav, is_null=>self%adam%grid%null_xyz)
   do b=1, field%blocks_number
      if (self%adam%tree%level(code=field%code(b)) /= lmax) cycle
      h = field%dxyz(:,b)
      r_acc = self%sinks%r_acc_cells * minval(h, mask=.not.is_null)
      do k=1, self%nk
         do j=1, self%nj
            do i=1, self%ni
               rho = q(IQ_R,i,j,k,b)
               u = q(IQ_RU:IQ_RW,i,j,k,b) / rho
               e = q(IQ_RE,i,j,k,b) - 0.5_R8P * rho * sum(u**2)
               cs2 = self%physics%eos_sound_speed2(rho=rho, e=e) ! dP/drho (issue #100, D-M13-4)
               rho_thr = PI * cs2 / (4._R8P * grav * r_acc**2)
               if (.not.(rho > rho_thr)) cycle
               xc = [field%x_cell(i,b), field%y_cell(j,b), field%z_cell(k,b)]
               ok = .true.
               do sk=1, self%sinks%n
                  if (sqrt(sum(sink_separation(grid=self%adam%grid, a=self%sinks%x(:,sk), b=xc)**2)) <= r_acc) ok = .false.
               enddo
               if (.not.ok) cycle
               if (.not.potential_minimum(b=b, i=i, j=j, k=k, r_acc=r_acc)) cycle
               call velocity_gradient(b=b, i=i, j=j, k=k, grad=grad)
               if (.not.negative_definite(0.5_R8P * (grad + transpose(grad)))) cycle
               if (.not.collapsing(b=b, i=i, j=j, k=k, r_acc=r_acc)) cycle
               ncand = ncand + 1_I4P
               cand(:,ncand) = [xc, phi(i,j,k,b)]
            enddo
         enddo
      enddo
   enddo
   endassociate
   ! every rank's candidates, then the same selection everywhere: deepest potential first, one per accretion radius
   allocate(counts(mpih%procs_number), displs(mpih%procs_number))
   nc = 4_I4P * ncand
   call MPI_ALLGATHER(nc, 1, MPI_INTEGER, counts, 1, MPI_INTEGER, MPI_COMM_WORLD, ierr)
   displs(1) = 0_I4P
   do c=2, mpih%procs_number
      displs(c) = displs(c-1) + counts(c-1)
   enddo
   allocate(all_cand(4, sum(counts) / 4_I4P))
   call MPI_ALLGATHERV(cand, nc, MPI_REAL8, all_cand, counts, displs, MPI_REAL8, MPI_COMM_WORLD, ierr)
   n_new = 0_I4P
   allocate(taken(size(all_cand, dim=2)))
   taken = .false.
   do while (.not.all(taken))
      c = minloc(all_cand(4,:), mask=.not.taken, dim=1)
      taken(c) = .true.
      xc = all_cand(1:3,c)
      r_acc = self%sink_accretion_radius(point=xc)
      ok = .true.
      do sk=1, self%sinks%n
         if (sqrt(sum(sink_separation(grid=self%adam%grid, a=self%sinks%x(:,sk), b=xc)**2)) <= r_acc) ok = .false.
      enddo
      if (ok) then
         call self%sinks%append(m=0._R8P, x=xc, v=[0._R8P, 0._R8P, 0._R8P])
         n_new = n_new + 1_I4P
      endif
   enddo
   self%sinks%formed = self%sinks%formed + n_new
   if (n_new > 0_I4P .and. mpih%myrank == 0) &
      print '(A)', 'sinks: '//trim(str(n_new, .true.))//' formed at step '//trim(str(self%time%it, .true.))// &
                   ', '//trim(str(self%sinks%n, .true.))//' in all'
   contains

      function potential_minimum(b, i, j, k, r_acc) result(is_min)
      !< Return true if the cell's potential is not above that of any other cell of its control volume (a tie, e.g. the
      !< 8 cells around a symmetric centre, passes on every tied cell: the selection keeps one per accretion radius).
      integer(I4P), intent(in) :: b, i, j, k !< Cell.
      real(R8P),    intent(in) :: r_acc      !< Accretion radius.
      logical                  :: is_min     !< Minimum, ties allowed.
      integer(I4P)             :: o(3), m(3), di, dj, dk !< Offsets.

      is_min = .true.
      m = merge(0_I4P, self%ngc, self%adam%grid%null_xyz)
      do dk=-m(3), m(3)
         do dj=-m(2), m(2)
            do di=-m(1), m(1)
               o = [di, dj, dk]
               if (all(o == 0_I4P)) cycle
               if (sqrt(sum((real(o, R8P) * self%adam%field%dxyz(:,b))**2)) > r_acc) cycle
               if (self%phi_grav(i,j,k,b) > self%phi_grav(i+di,j+dj,k+dk,b)) is_min = .false.
            enddo
         enddo
      enddo
      endfunction potential_minimum

      subroutine velocity_gradient(b, i, j, k, grad)
      !< Return the centred velocity gradient at a cell, `grad(a,b) = d u_a / d x_b` (0 along a null direction).
      integer(I4P), intent(in)  :: b, i, j, k !< Cell.
      real(R8P),    intent(out) :: grad(3,3)  !< Velocity gradient.
      integer(I4P)              :: d, e1(3)   !< Counter, unit step.

      grad = 0._R8P
      do d=1, 3
         if (self%adam%grid%null_xyz(d)) cycle
         e1 = 0_I4P ; e1(d) = 1_I4P
         associate(q=>self%q)
         grad(:,d) = (q(IQ_RU:IQ_RW,i+e1(1),j+e1(2),k+e1(3),b) / q(IQ_R,i+e1(1),j+e1(2),k+e1(3),b) - &
                      q(IQ_RU:IQ_RW,i-e1(1),j-e1(2),k-e1(3),b) / q(IQ_R,i-e1(1),j-e1(2),k-e1(3),b)) / &
                     (2._R8P * self%adam%field%dxyz(d,b))
         endassociate
      enddo
      endsubroutine velocity_gradient

      function negative_definite(sym) result(is_neg)
      !< Return true if the symmetric tensor is negative definite on the active directions (Sylvester's criterion on
      !< its opposite: every leading principal minor positive).
      real(R8P), intent(in) :: sym(3,3) !< Symmetric tensor.
      logical               :: is_neg   !< Negative definite.
      real(R8P)             :: a(3,3)   !< Opposite restricted to the active directions.
      integer(I4P)          :: n, d, idx(3) !< Active directions number, counter, their indexes.

      n = 0_I4P
      do d=1, 3
         if (self%adam%grid%null_xyz(d)) cycle
         n = n + 1_I4P ; idx(n) = d
      enddo
      a = 0._R8P
      a(1:n,1:n) = -sym(idx(1:n),idx(1:n))
      is_neg = a(1,1) > 0._R8P
      if (n >= 2) is_neg = is_neg .and. (a(1,1) * a(2,2) - a(1,2) * a(2,1) > 0._R8P)
      if (n == 3) is_neg = is_neg .and. (a(1,1) * (a(2,2) * a(3,3) - a(2,3) * a(3,2)) -               &
                                         a(1,2) * (a(2,1) * a(3,3) - a(2,3) * a(3,1)) +               &
                                         a(1,3) * (a(2,1) * a(3,2) - a(2,2) * a(3,1)) > 0._R8P)
      endfunction negative_definite

      function collapsing(b, i, j, k, r_acc) result(is_collapsing)
      !< Return true if the control volume is Jeans-unstable and bound: `|E_grav| > 2 E_th` and `E_grav + E_th + E_kin <
      !< 0`, `E_grav` the sum over the pairs of its cells, `E_kin` relative to its centre of mass. `E_th` is the internal
      !< energy of the ideal gas, and for a barotropic gas (issue #100, P4), which has none, the virial thermal term
      !< `3/2 int P dV` (`2 E_th = 3 int P dV`, the two equal at gamma = 5/3).
      integer(I4P), intent(in) :: b, i, j, k !< Cell.
      real(R8P),    intent(in) :: r_acc      !< Accretion radius.
      logical                  :: is_collapsing !< Jeans-unstable and bound.
      real(R8P), allocatable   :: mc(:), xcv(:,:), ucv(:,:) !< Masses, centres, velocities of the cells (room for
                                                            !< the whole (2 ngc + 1)^3 box: no reallocation, see above).
      real(R8P)                :: eth, ekin, egrav, mtot, ucm(3), dvol !< Energies, mass, centre-of-mass velocity.
      integer(I4P)             :: o(3), m(3), di, dj, dk, a1, a2, nn !< Offsets, counters.

      m = merge(0_I4P, self%ngc, self%adam%grid%null_xyz)
      allocate(mc(product(2_I4P * m + 1_I4P)), xcv(3,product(2_I4P * m + 1_I4P)), ucv(3,product(2_I4P * m + 1_I4P)))
      nn = 0_I4P
      eth = 0._R8P
      dvol = product(self%adam%field%dxyz(:,b))
      associate(q=>self%q, field=>self%adam%field)
      do dk=-m(3), m(3)
         do dj=-m(2), m(2)
            do di=-m(1), m(1)
               o = [di, dj, dk]
               if (sqrt(sum((real(o, R8P) * field%dxyz(:,b))**2)) > r_acc) cycle
               nn = nn + 1_I4P
               mc(nn) = q(IQ_R,i+di,j+dj,k+dk,b) * dvol
               xcv(:,nn) = real(o, R8P) * field%dxyz(:,b)
               ucv(:,nn) = q(IQ_RU:IQ_RW,i+di,j+dj,k+dk,b) / q(IQ_R,i+di,j+dj,k+dk,b)
               if (has_inert_energy(self%physics%model)) then
                  eth = eth + 1.5_R8P * self%physics%eos_pressure(rho=q(IQ_R,i+di,j+dj,k+dk,b), e=0._R8P) * dvol
               else
                  eth = eth + (q(IQ_RE,i+di,j+dj,k+dk,b) - 0.5_R8P * sum(q(IQ_RU:IQ_RW,i+di,j+dj,k+dk,b)**2) / &
                               q(IQ_R,i+di,j+dj,k+dk,b)) * dvol
               endif
            enddo
         enddo
      enddo
      endassociate
      mtot = sum(mc(1:nn))
      do a1=1, 3
         ucm(a1) = sum(mc(1:nn) * ucv(a1,1:nn)) / mtot
      enddo
      ekin = 0._R8P
      do a1=1, nn
         ekin = ekin + 0.5_R8P * mc(a1) * sum((ucv(:,a1) - ucm)**2)
      enddo
      egrav = 0._R8P
      do a1=1, nn - 1
         do a2=a1 + 1, nn
            egrav = egrav - self%physics%gravity%grav_const * mc(a1) * mc(a2) / sqrt(sum((xcv(:,a1) - xcv(:,a2))**2))
         enddo
      enddo
      is_collapsing = abs(egrav) > 2._R8P * eth .and. egrav + eth + ekin < 0._R8P
      endfunction collapsing
   endsubroutine create_sinks

   subroutine merge_sinks(self)
   !< Merge two sinks within an accretion radius that are bound and converging (`0.5 mu |dv|^2 - G m1 m2 / d < 0`,
   !< `dv . dx < 0`; Federrath et al. 2010): the pair becomes one sink at its centre of mass with its mass and momentum
   !< (issue #94). The list is replicated: every rank merges the same pairs.
   class(flume_common_object), intent(inout) :: self    !< The equation.
   real(R8P)                                 :: dx(3), dv(3), d, mu, mt, r_acc !< Pair quantities.
   integer(I4P)                              :: s1, s2  !< Counters.
   logical                                   :: merged  !< A pair merged in this sweep.

   if (.not.self%sinks%is_active .or. .not.self%sinks%merging) return
   merged = .true.
   do while (merged)
      merged = .false.
      pairs: do s1=1, self%sinks%n - 1
         do s2=s1 + 1, self%sinks%n
            dx = sink_separation(grid=self%adam%grid, a=self%sinks%x(:,s1), b=self%sinks%x(:,s2))
            d = sqrt(sum(dx**2))
            r_acc = max(self%sink_accretion_radius(point=self%sinks%x(:,s1)), &
                        self%sink_accretion_radius(point=self%sinks%x(:,s2)))
            if (d > r_acc) cycle
            dv = self%sinks%v(:,s2) - self%sinks%v(:,s1)
            mt = self%sinks%m(s1) + self%sinks%m(s2)
            mu = self%sinks%m(s1) * self%sinks%m(s2) / mt
            if (.not.(0.5_R8P * mu * sum(dv**2) - self%physics%gravity%grav_const * self%sinks%m(s1) * &
                      self%sinks%m(s2) / max(d, tiny(1._R8P)) < 0._R8P .and. sum(dv * dx) < 0._R8P)) cycle
            self%sinks%v(:,s1) = (self%sinks%m(s1) * self%sinks%v(:,s1) + self%sinks%m(s2) * self%sinks%v(:,s2)) / mt
            ! the acceleration of the merged sink: the mass-weighted mean, where the pair's mutual pulls cancel (the old
            ! one of s1 points at the sink it absorbed, and the next half kick would turn it into momentum)
            self%sinks%a(:,s1) = (self%sinks%m(s1) * self%sinks%a(:,s1) + self%sinks%m(s2) * self%sinks%a(:,s2)) / mt
            self%sinks%x(:,s1) = self%sinks%x(:,s1) + self%sinks%m(s2) / mt * dx
            self%sinks%m(s1) = mt
            call self%sinks%remove(s=s2)
            self%sinks%merged = self%sinks%merged + 1_I4P
            if (mpih%myrank == 0) print '(A)', 'sinks: '//trim(str(s2, .true.))//' merged into '// &
                                               trim(str(s1, .true.))//' at step '//trim(str(self%time%it, .true.))
            merged = .true.
            exit pairs
         enddo
      enddo pairs
   enddo
   call self%wrap_sinks ! a periodic position that left the domain
   endsubroutine merge_sinks

   function sinks_dt_limit(self) result(dt)
   !< Return the time step limit of the sinks (issue #94): a sink moves at most half a cell of its level per step, and
   !< the gas a cell away, pulled by `a = G m / h^2` (the mesh force peaks at about a cell), at most half a cell from
   !< rest, `dt <= 0.5 sqrt(h / a) = 0.5 sqrt(h^3 / (G m))` (the acceleration limit of Federrath et al. 2010: a cold dense
   !< medium has a CFL step far longer than the fall onto a sink, and the self-gravity source is not limited by the CFL
   !< condition). `huge` without sinks. The list is replicated: every rank returns the same limit.
   class(flume_common_object), intent(inout) :: self !< The equation.
   real(R8P)                                 :: dt   !< Time step limit.
   real(R8P)                                 :: pts(3,8), w(8), h(3), speed !< CIC stencil, sink speed.
   real(R8P)                                 :: hmin, pull !< Smallest spacing, pull a cell away.
   integer(I4P)                              :: s, npt !< Counter, stencil size.

   dt = huge(1._R8P)
   if (.not.self%sinks%is_active) return
   do s=1, self%sinks%n
      call self%sink_stencil(point=self%sinks%x(:,s), npt=npt, pts=pts, w=w, h=h)
      hmin = minval(h, mask=.not.self%adam%grid%null_xyz)
      speed = sqrt(sum(self%sinks%v(:,s)**2))
      if (speed > 0._R8P) dt = min(dt, 0.5_R8P * hmin / speed)
      pull = self%physics%gravity%grav_const * self%sinks%m(s) / hmin**2
      if (pull > 0._R8P) dt = min(dt, 0.5_R8P * sqrt(hmin / pull))
   enddo
   endfunction sinks_dt_limit

   subroutine set_glm_damping(self)
   !< Set the GLM damping once the grid exists (issue #41, section 3.5): the minimum cell spacing of the realm over the
   !< active directions (MPI-reduced) is the `min-cell` damping length. With runtime regridding (`[amr] frequency > 0`,
   !< issue #74) it is the spacing of the finest level allowed (`[amr] max_level`), fixed for the run whatever the grid
   !< holds. A no-op without GLM.
   class(flume_common_object), intent(inout) :: self     !< The equation.
   real(R8P)                                 :: min_cell !< Minimum cell spacing.
   integer(I4P)                              :: b, d     !< Counters.

   if (.not.self%physics%mhd%has_glm) return
   min_cell = huge(1._R8P)
   do b=1, self%blocks_number
      do d=1, 3
         if (self%adam%grid%null_xyz(d)) cycle
         if (self%amr%frequency > 0_I4P) then
            ! runtime regridding: the spacing of this block at the finest level allowed, so the length does not follow
            ! the grid (D-M5-9: a damping rate that changed at every regrid would change the scheme with the grid)
            min_cell = min(min_cell, self%adam%field%dxyz(d,b) / &
                                     2._R8P**(self%adam%tree%max_level - self%adam%tree%level(self%adam%field%code(b))))
         else
            min_cell = min(min_cell, self%adam%field%dxyz(d,b))
         endif
      enddo
   enddo
   call MPI_ALLREDUCE(MPI_IN_PLACE, min_cell, 1, MPI_REAL8, MPI_MIN, MPI_COMM_WORLD, mpih%error)
   call self%physics%mhd%set_glm_damping(min_cell=min_cell)
   endsubroutine set_glm_damping

   subroutine save_slices(self)
   !< Save the slices (library `slices_object`, `[slices]` / `[slice_N]`) of the conservative variables on their
   !< cadence; the caller has refreshed the ghost cells of the host `q` (the interpolation stencils read them).
   class(flume_common_object), intent(inout) :: self    !< The equation.
   character(len=8), allocatable             :: name(:) !< Variables names.
   integer(I4P)                              :: v       !< Counter.

   if (.not.self%slices%is_to_save(it=self%time%it, it_max=self%time%it_max, time=self%time%time, &
                                   time_max=self%time%time_max)) return
   allocate(name(size(self%q_name)))
   do v=1, size(self%q_name)
      name(v) = self%q_name(v)%chars()
   enddo
   call self%slices%save_mat(basename=self%io%output_basename, it=self%time%it, it_max=self%time%it_max, &
                             time=self%time%time, time_max=self%time%time_max, adam=self%adam, q=self%q, q_name=name, &
                             length_scale=self%units%length_output(), q_scale=self%output_factors(self%q_name))
   endsubroutine save_slices

   ! forest methods
   subroutine coupling_descriptor_forest(self, scheme_time, rk_scheme, nv)
   !< Return the realm coupling descriptor checked by the forest for stage-coincident admissibility.
   class(flume_common_object), intent(in)  :: self        !< The equation.
   character(:), allocatable,  intent(out) :: scheme_time !< Time-integration family tag.
   character(:), allocatable,  intent(out) :: rk_scheme   !< Within-family scheme tag.
   integer(I4P),               intent(out) :: nv          !< Number of conserved variables on this realm.

   scheme_time = SCHEME_TIME_TAG
   rk_scheme   = trim(self%ts%scheme)
   nv          = self%physics%nv
   endsubroutine coupling_descriptor_forest

   ! public procedures
   pure function ib_cut_spacing(phi_c, phi_m, phi_p, ds) result(ds_cut)
   !< Return the spacing of a fluid cell along one direction, shortened where the solid surface crosses its stencil
   !< (CHASE semantics, issue #35 D-9).
   !<
   !< When the fluid cell (`phi_c < 0`) has one neighbour inside the solid (`phi_m phi_p < 0`), the surface lies at the
   !< distance `delta = -phi_c / (phi_s - phi_c) ds` from the cell centre towards the solid neighbour `s`, and the
   !< spacing becomes `ds / 2 + delta`; otherwise it is `ds`. `phi_s > 0 > phi_c` there, so `phi_s - phi_c > 0` needs no
   !< guard: CHASE added an absolute `1e-12`, a length that broke the scaling covariance of the scheme (issue #49).
   real(R8P), intent(in) :: phi_c  !< Distance function of the cell (negative in the fluid).
   real(R8P), intent(in) :: phi_m  !< Distance function of the minus neighbour.
   real(R8P), intent(in) :: phi_p  !< Distance function of the plus neighbour.
   real(R8P), intent(in) :: ds     !< Spacing.
   real(R8P)             :: ds_cut !< Spacing, cut by the surface.
   !$acc routine seq
   !$omp declare target

   ds_cut = ds
   if (phi_c < 0._R8P .and. phi_m * phi_p < 0._R8P) then
      if (phi_p > 0._R8P) then
         ds_cut = 0.5_R8P * ds - phi_c / (phi_p - phi_c) * ds
      else
         ds_cut = 0.5_R8P * ds - phi_c / (phi_m - phi_c) * ds
      endif
   endif
   endfunction ib_cut_spacing

   pure function refinement_by_spacing(dc, delta) result(refinement)
   !< Return the refinement query of a block of spacing `dc` against the admissible spacing `delta`: refine when too
   !< coarse, derefine when its parent (spacing doubled) would still be admissible, untouched otherwise.
   real(R8P), intent(in) :: dc         !< Block spacing.
   real(R8P), intent(in) :: delta      !< Admissible spacing.
   integer(I4P)          :: refinement !< Refinement query.

   if (dc > delta) then
      refinement = TO_BE_REFINED
   elseif (2._R8P * dc <= delta) then
      refinement = TO_BE_DEREFINED
   else
      refinement = TO_NOT_TOUCH
   endif
   endfunction refinement_by_spacing

   pure subroutine seam_skin_cell(axis, sgn, ni, nj, nk, c, i, j, k)
   !< Return the interior cell `(i, j, k)` of skin cell `c` on the face of normal `axis` and side `sgn` (register order,
   !< inner tangential axis fastest). Shared by the host and device reflux applications.
   integer(I4P), intent(in)  :: axis       !< Face normal axis, 1..3.
   integer(I4P), intent(in)  :: sgn        !< Face side, +1 maximum, -1 minimum.
   integer(I4P), intent(in)  :: ni, nj, nk !< Grid dimensions.
   integer(I4P), intent(in)  :: c          !< Skin cell index.
   integer(I4P), intent(out) :: i, j, k    !< Interior cell (0 on a malformed axis).
   !$acc routine seq
   !$omp declare target

   select case(axis)
   case(1_I4P)
      i = merge(ni, 1_I4P, sgn > 0_I4P) ; j = 1_I4P + mod(c - 1_I4P, nj) ; k = 1_I4P + (c - 1_I4P) / nj
   case(2_I4P)
      i = 1_I4P + mod(c - 1_I4P, ni) ; j = merge(nj, 1_I4P, sgn > 0_I4P) ; k = 1_I4P + (c - 1_I4P) / ni
   case(3_I4P)
      i = 1_I4P + mod(c - 1_I4P, ni) ; j = 1_I4P + (c - 1_I4P) / ni ; k = merge(nk, 1_I4P, sgn > 0_I4P)
   case default
      i = 0_I4P ; j = 0_I4P ; k = 0_I4P
   endselect
   endsubroutine seam_skin_cell

   pure function reflux_positivity_theta(nv, q, d, mag_w, psi_w, cs2_inert) result(theta)
   !< Largest fraction `theta` in [0, 1] of the end-of-step reflux correction `d` that keeps the coarse cell `q`
   !< admissible (issue #88): the density and the internal energy of `q + theta d` stay at least
   !< `POSITIVITY_LIMITER_KAPPA` times those of `q`, the positivity limiter's relative floor. The correction is applied
   !< after the stages, where the limiter has already acted, so without this a near-vacuum coarse cell at a 2:1 seam can
   !< be driven to a negative internal energy. The internal energy
   !< `E - |m|^2 / (2 rho) - mag_w |B|^2 / 2 - psi_w psi^2 / 2` (`mag_w` 1 for MHD, `psi_w` 1 for EGLM, as the models'
   !< `internal_energy`) is concave in `theta`, so the admissible fractions are an interval holding 0, whose end the
   !< bisection finds. 1 when the full correction is admissible, and for a cell that is not admissible to begin with
   !< (left to the scheme). A barotropic gas (`cs2_inert > 0`, issue #100 P4) has no internal energy: the density and
   !< the kinetic chord of the cell limiter take its place, `rho W - |m|^2 / (2 rho)` with `W = (4 |u|^2 + c^2) / 2` of
   !< `q` (`c^2 = cs2_inert`), which bounds the speed of the corrected cell by about `sqrt(4 |u|^2 + c^2)`.
   integer(I4P), intent(in) :: nv        !< Variables number.
   real(R8P),    intent(in) :: q(nv)     !< Coarse cell state before the correction.
   real(R8P),    intent(in) :: d(nv)     !< Full correction (scale times the flux mismatch).
   real(R8P),    intent(in) :: mag_w     !< Weight of the magnetic energy (1 MHD, 0 Euler).
   real(R8P),    intent(in) :: psi_w     !< Weight of psi^2/2 in the total energy (1 EGLM, 0 otherwise).
   real(R8P),    intent(in) :: cs2_inert !< Barotropic gas: the reference c^2 of the kinetic chord (0 otherwise).
   real(R8P)                :: theta     !< Admissible fraction of the correction.
   real(R8P)                :: w         !< Kinetic chord's specific energy (0: not a barotropic gas).
   real(R8P)                :: e0        !< Internal energy before the correction.
   real(R8P)                :: lo, hi    !< Bisection bracket.
   integer(I4P)             :: it        !< Bisection counter.
   !$acc routine seq
   !$omp declare target

   theta = 1._R8P
   if (q(IQ_R) <= 0._R8P) return
   w = 0._R8P
   if (cs2_inert > 0._R8P) w = 0.5_R8P * (4._R8P * (q(IQ_RU)**2 + q(IQ_RU+1)**2 + q(IQ_RU+2)**2) / q(IQ_R)**2 + cs2_inert)
   e0 = reflux_internal_energy(nv, q, mag_w, psi_w, w)
   if (e0 <= 0._R8P) return
   if (q(IQ_R) + d(IQ_R) >= POSITIVITY_LIMITER_KAPPA * q(IQ_R)) then
      if (reflux_internal_energy_at(nv, q, d, 1._R8P, mag_w, psi_w, w) >= POSITIVITY_LIMITER_KAPPA * e0) return
   endif
   hi = 1._R8P
   if (d(IQ_R) < 0._R8P) hi = min(1._R8P, (1._R8P - POSITIVITY_LIMITER_KAPPA) * q(IQ_R) / (-d(IQ_R)))
   lo = 0._R8P
   if (reflux_internal_energy_at(nv, q, d, hi, mag_w, psi_w, w) >= POSITIVITY_LIMITER_KAPPA * e0) then
      lo = hi
   else
      do it=1, 50
         theta = 0.5_R8P * (lo + hi)
         if (reflux_internal_energy_at(nv, q, d, theta, mag_w, psi_w, w) >= POSITIVITY_LIMITER_KAPPA * e0) then
            lo = theta
         else
            hi = theta
         endif
      enddo
   endif
   theta = lo
   endfunction reflux_positivity_theta

   pure function reflux_internal_energy(nv, q, mag_w, psi_w, w) result(e)
   !< Internal energy per unit volume of a state, any model by the weights of `reflux_positivity_theta`; for a
   !< barotropic gas (`w > 0`, issue #100) the kinetic chord's `rho w - |m|^2 / (2 rho)` in its place.
   integer(I4P), intent(in) :: nv    !< Variables number.
   real(R8P),    intent(in) :: q(nv) !< Conservative variables.
   real(R8P),    intent(in) :: mag_w !< Weight of the magnetic energy.
   real(R8P),    intent(in) :: psi_w !< Weight of psi^2/2.
   real(R8P),    intent(in) :: w     !< Barotropic gas: the kinetic chord's specific energy (0 otherwise).
   real(R8P)                :: e     !< Internal energy.
   !$acc routine seq
   !$omp declare target

   if (w > 0._R8P) then
      e = q(IQ_R) * w - 0.5_R8P * (q(IQ_RU)**2 + q(IQ_RU+1)**2 + q(IQ_RU+2)**2) / q(IQ_R)
      return
   endif
   e = q(IQ_RE) - 0.5_R8P * (q(IQ_RU)**2 + q(IQ_RU+1)**2 + q(IQ_RU+2)**2) / q(IQ_R)
   if (mag_w > 0._R8P) e = e - 0.5_R8P * mag_w * (q(IQ_BX)**2 + q(IQ_BY)**2 + q(IQ_BZ)**2)
   if (psi_w > 0._R8P) e = e - 0.5_R8P * psi_w * q(IQ_PSI)**2
   endfunction reflux_internal_energy

   pure function reflux_internal_energy_at(nv, q, d, t, mag_w, psi_w, w) result(e)
   !< `reflux_internal_energy` of the corrected state `q + t d`, whose components are read one by one: passed as an
   !< array expression (`q + t * d`), the corrected state is a device heap temporary (malloc/free per call), and a local
   !< copy of extent `nv` would be an automatic array, a heap array too (issue #184). The same operations, component by
   !< component.
   integer(I4P), intent(in) :: nv            !< Variables number.
   real(R8P),    intent(in) :: q(nv)         !< Conservative variables before the correction.
   real(R8P),    intent(in) :: d(nv)         !< Full correction.
   real(R8P),    intent(in) :: t             !< Fraction of the correction.
   real(R8P),    intent(in) :: mag_w         !< Weight of the magnetic energy.
   real(R8P),    intent(in) :: psi_w         !< Weight of psi^2/2.
   real(R8P),    intent(in) :: w             !< Barotropic gas: the kinetic chord's specific energy (0 otherwise).
   real(R8P)                :: e             !< Internal energy.
   real(R8P)                :: r, m1, m2, m3 !< Density and momentum of the corrected state.
   !$acc routine seq
   !$omp declare target

   r  = q(IQ_R)    + t * d(IQ_R)
   m1 = q(IQ_RU)   + t * d(IQ_RU)
   m2 = q(IQ_RU+1) + t * d(IQ_RU+1)
   m3 = q(IQ_RU+2) + t * d(IQ_RU+2)
   if (w > 0._R8P) then
      e = r * w - 0.5_R8P * (m1**2 + m2**2 + m3**2) / r
      return
   endif
   e = (q(IQ_RE) + t * d(IQ_RE)) - 0.5_R8P * (m1**2 + m2**2 + m3**2) / r
   if (mag_w > 0._R8P) e = e - 0.5_R8P * mag_w * ((q(IQ_BX) + t * d(IQ_BX))**2 + (q(IQ_BY) + t * d(IQ_BY))**2 + &
                                                  (q(IQ_BZ) + t * d(IQ_BZ))**2)
   if (psi_w > 0._R8P) e = e - 0.5_R8P * psi_w * (q(IQ_PSI) + t * d(IQ_PSI))**2
   endfunction reflux_internal_energy_at

   ! private methods
   subroutine check_slices(self)
   !< Check the interpolation type of every slice: the library interpolation leaves the value undefined for an unknown
   !< type, so an unknown one is fatal here.
   class(flume_common_object), intent(in) :: self !< The equation.
   integer(I4P)                           :: s    !< Counter.

   do s=1, self%slices%slices_number
      select case(trim(self%slices%slice(s)%itype))
      case('trilinear', 'inverse_distance')
      case default
         call mpih%error_stop(msg=': unknown [slice_'//trim(str(s, .true.))//'].(itype) "'// &
                                  trim(self%slices%slice(s)%itype)//'"; expected one of trilinear, inverse_distance')
      endselect
   enddo
   endsubroutine check_slices

   subroutine compute_mhd_derived(self, b, derived)
   !< Compute the MHD derived output fields of block `b` (issue #41, section 9) from the host `q` and `q_aux`: total
   !< pressure `pt = p + |B|^2 / 2`, plasma beta `2 p / |B|^2` (`huge` where `B = 0`), `|B|` (every cell), and `div B`
   !< (interior cells, zero on the ghost cells) by the centred finite difference of the div(B) history (the library
   !< derivative, half stencil `[fdv]`, null directions weighted zero). The caller has refreshed the ghost cells.
   class(flume_common_object), intent(in)  :: self                            !< The equation.
   integer(I4P),               intent(in)  :: b                               !< Block index.
   real(R8P),                  intent(out) :: derived(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:) !< pt, beta, bmag, divb.
   real(R8P)                               :: b2                              !< |B|^2.
   real(R8P)                               :: w(3)                            !< Direction weights: 1 active, 0 null.
   real(R8P)                               :: db(3)                           !< dBx/dx, dBy/dy, dBz/dz.
   real(R8P)                               :: st(-S_MAX:S_MAX)                !< Contiguous stencil of one field.
   integer(I4P)                            :: hs                              !< Finite difference half stencil.
   integer(I4P)                            :: i, j, k                         !< Counters.

   hs = self%fdv_half_stencils(1)
   w = merge(0._R8P, 1._R8P, self%adam%grid%null_xyz)
   derived = 0._R8P
   do k=1-self%ngc, self%nk+self%ngc
      do j=1-self%ngc, self%nj+self%ngc
         do i=1-self%ngc, self%ni+self%ngc
            b2 = self%q_aux(IA_BX,i,j,k,b)**2 + self%q_aux(IA_BY,i,j,k,b)**2 + self%q_aux(IA_BZ,i,j,k,b)**2
            derived(1,i,j,k) = self%q_aux(IA_P,i,j,k,b) + 0.5_R8P * b2
            derived(2,i,j,k) = huge(1._R8P)
            if (b2 > 0._R8P) derived(2,i,j,k) = 2._R8P * self%q_aux(IA_P,i,j,k,b) / b2
            derived(3,i,j,k) = sqrt(b2)
         enddo
      enddo
   enddo
   do k=1, self%nk
      do j=1, self%nj
         do i=1, self%ni
            st(-hs:hs) = self%q(IQ_BX,i-hs:i+hs,j,k,b)
            call gideon_fd_d1_c(order=2*hs, q=st(-hs:hs), ds=self%adam%field%dxyz(1,b), d=db(1))
            st(-hs:hs) = self%q(IQ_BY,i,j-hs:j+hs,k,b)
            call gideon_fd_d1_c(order=2*hs, q=st(-hs:hs), ds=self%adam%field%dxyz(2,b), d=db(2))
            st(-hs:hs) = self%q(IQ_BZ,i,j,k-hs:k+hs,b)
            call gideon_fd_d1_c(order=2*hs, q=st(-hs:hs), ds=self%adam%field%dxyz(3,b), d=db(3))
            derived(4,i,j,k) = w(1) * db(1) + w(2) * db(2) + w(3) * db(3)
         enddo
      enddo
   enddo
   endsubroutine compute_mhd_derived

   subroutine fill_null_ghosts_host(self)
   !< Fill the ghost cells of the host `q` beyond a null axis with the cell at the face along that axis, for the HDF5
   !< output written with its ghosts (issue #146). No boundary condition fills them since #146: no result depends on
   !< them, and they would show stale values. This is what the extrapolation condition, every null face's, wrote there.
   !< The axes are filled in order, so a ghost beyond two of them takes its in-plane ghost's value; a null axis' ghost
   !< between two blocks takes the face cell, equal to the neighbour's along an axis no flux crosses.
   class(flume_common_object), intent(inout) :: self !< The equation.
   integer(I4P)                              :: b, g !< Counters.

   if (.not.any(self%adam%grid%null_xyz)) return
   associate(ngc=>self%ngc, ni=>self%ni, nj=>self%nj, nk=>self%nk, null=>self%adam%grid%null_xyz)
   do b=1, self%blocks_number
      do g=1, ngc
         if (null(1)) then
            self%q(:,1-g, :,:,b) = self%q(:,1, :,:,b)
            self%q(:,ni+g,:,:,b) = self%q(:,ni,:,:,b)
         endif
      enddo
      do g=1, ngc
         if (null(2)) then
            self%q(:,:,1-g, :,b) = self%q(:,:,1, :,b)
            self%q(:,:,nj+g,:,b) = self%q(:,:,nj,:,b)
         endif
      enddo
      do g=1, ngc
         if (null(3)) then
            self%q(:,:,:,1-g, b) = self%q(:,:,:,1, b)
            self%q(:,:,:,nk+g,b) = self%q(:,:,:,nk,b)
         endif
      enddo
   enddo
   endassociate
   endsubroutine fill_null_ghosts_host

   subroutine compute_q_aux_host(self)
   !< Compute the auxiliary variables of the host `q` on every cell, ghost cells included (output and AMR marking only:
   !< the backends compute their own auxiliary variables in the space operator). The model is selected outside the loops.
   class(flume_common_object), intent(inout) :: self       !< The equation.
   integer(I4P)                              :: b, i, j, k !< Counters.

   select case(self%physics%model)
   case(MODEL_EULER)
      do b=1, self%blocks_number
         do k=1-self%ngc, self%nk+self%ngc
            do j=1-self%ngc, self%nj+self%ngc
               do i=1-self%ngc, self%ni+self%ngc
                  call conservative_to_auxiliary(gamma=self%physics%gamma, R=self%physics%R, q=self%q(:,i,j,k,b), &
                                                 qa=self%q_aux(:,i,j,k,b))
               enddo
            enddo
         enddo
      enddo
   case(MODEL_EULER_ISO) ! issue #100 & #186: the EOS parameter is c0^2, plus optional passive scalars
      do b=1, self%blocks_number
         do k=1-self%ngc, self%nk+self%ngc
            do j=1-self%ngc, self%nj+self%ngc
               do i=1-self%ngc, self%ni+self%ngc
                  call conservative_to_auxiliary_iso(gamma=self%physics%eos_arg, R=self%physics%R,     &
                                                     q=self%q(1:NV_EULER,i,j,k,b), qa=self%q_aux(1:NV_AUX,i,j,k,b))
                  if (self%physics%passive_scalars > 0_I4P) &
                     self%q_aux(IA_S:IA_S+NS_MAX-1,i,j,k,b) = &
                        self%q(NV_EULER+1:NV_EULER+NS_MAX,i,j,k,b) / self%q(IQ_R,i,j,k,b)
               enddo
            enddo
         enddo
      enddo
   case(MODEL_EULER_BARO) ! issue #100, P3 & #186: the EOS parameter is the barotropic table id, plus optional passive scalars
      do b=1, self%blocks_number
         do k=1-self%ngc, self%nk+self%ngc
            do j=1-self%ngc, self%nj+self%ngc
               do i=1-self%ngc, self%ni+self%ngc
                  call conservative_to_auxiliary_baro(gamma=self%physics%eos_arg, R=self%physics%R,    &
                                                      q=self%q(1:NV_EULER,i,j,k,b), qa=self%q_aux(1:NV_AUX,i,j,k,b))
                  if (self%physics%passive_scalars > 0_I4P) &
                     self%q_aux(IA_S:IA_S+NS_MAX-1,i,j,k,b) = &
                        self%q(NV_EULER+1:NV_EULER+NS_MAX,i,j,k,b) / self%q(IQ_R,i,j,k,b)
               enddo
            enddo
         enddo
      enddo
   case(MODEL_EULER_DE)
      do b=1, self%blocks_number
         do k=1-self%ngc, self%nk+self%ngc
            do j=1-self%ngc, self%nj+self%ngc
               do i=1-self%ngc, self%ni+self%ngc
                  call conservative_to_auxiliary_de(gamma=self%physics%gamma, R=self%physics%R, q=self%q(:,i,j,k,b), &
                                                    qa=self%q_aux(:,i,j,k,b))
               enddo
            enddo
         enddo
      enddo
   case(MODEL_EULER_PS)
      do b=1, self%blocks_number
         do k=1-self%ngc, self%nk+self%ngc
            do j=1-self%ngc, self%nj+self%ngc
               do i=1-self%ngc, self%ni+self%ngc
                  call conservative_to_auxiliary_ps(gamma=self%physics%gamma, R=self%physics%R, q=self%q(:,i,j,k,b), &
                                                    qa=self%q_aux(:,i,j,k,b))
               enddo
            enddo
         enddo
      enddo
   case(MODEL_EULER_DE_PS)
      do b=1, self%blocks_number
         do k=1-self%ngc, self%nk+self%ngc
            do j=1-self%ngc, self%nj+self%ngc
               do i=1-self%ngc, self%ni+self%ngc
                  call conservative_to_auxiliary_de_ps(gamma=self%physics%gamma, R=self%physics%R, q=self%q(:,i,j,k,b), &
                                                       qa=self%q_aux(:,i,j,k,b))
               enddo
            enddo
         enddo
      enddo
   case(MODEL_MHD, MODEL_MHD_GLM)
      do b=1, self%blocks_number
         do k=1-self%ngc, self%nk+self%ngc
            do j=1-self%ngc, self%nj+self%ngc
               do i=1-self%ngc, self%ni+self%ngc
                  call mhd_conservative_to_auxiliary(gamma=self%physics%gamma, R=self%physics%R, q=self%q(:,i,j,k,b), &
                                                     qa=self%q_aux(:,i,j,k,b))
               enddo
            enddo
         enddo
      enddo
   case(MODEL_MHD_ISO, MODEL_MHD_GLM_ISO) ! issue #100, P5
      do b=1, self%blocks_number
         do k=1-self%ngc, self%nk+self%ngc
            do j=1-self%ngc, self%nj+self%ngc
               do i=1-self%ngc, self%ni+self%ngc
                  call mhd_conservative_to_auxiliary_iso(gamma=self%physics%eos_arg, R=self%physics%R, q=self%q(:,i,j,k,b), &
                                                     qa=self%q_aux(:,i,j,k,b))
               enddo
            enddo
         enddo
      enddo
   case(MODEL_MHD_BARO, MODEL_MHD_GLM_BARO) ! issue #100, P5
      do b=1, self%blocks_number
         do k=1-self%ngc, self%nk+self%ngc
            do j=1-self%ngc, self%nj+self%ngc
               do i=1-self%ngc, self%ni+self%ngc
                  call mhd_conservative_to_auxiliary_baro(gamma=self%physics%eos_arg, R=self%physics%R, q=self%q(:,i,j,k,b), &
                                                     qa=self%q_aux(:,i,j,k,b))
               enddo
            enddo
         enddo
      enddo
   case(MODEL_MHD_EGLM)
      do b=1, self%blocks_number
         do k=1-self%ngc, self%nk+self%ngc
            do j=1-self%ngc, self%nj+self%ngc
               do i=1-self%ngc, self%ni+self%ngc
                  call mhd_eglm_conservative_to_auxiliary(gamma=self%physics%gamma, R=self%physics%R,             &
                                                          q=self%q(:,i,j,k,b), qa=self%q_aux(:,i,j,k,b))
               enddo
            enddo
         enddo
      enddo
   case default
      call mpih%error_stop(msg=': no host auxiliary variables for physical model "'//self%physics%physical_model//'"')
   endselect
   endsubroutine compute_q_aux_host

   function block_spacing(self, b, delta_type) result(dc)
   !< Return the spacing of block `b` by the AMR delta criterion: `x`, `y`, `z`, or `max` over the active directions.
   class(flume_common_object), intent(in) :: self       !< The equation.
   integer(I4P),               intent(in) :: b          !< Block index.
   character(*),               intent(in) :: delta_type !< Delta criterion.
   real(R8P)                              :: dc         !< Block spacing.

   dc = 0._R8P
   select case(delta_type)
   case(AMR_DELTA_T_X)
      dc = self%adam%field%dxyz(1,b)
   case(AMR_DELTA_T_Y)
      dc = self%adam%field%dxyz(2,b)
   case(AMR_DELTA_T_Z)
      dc = self%adam%field%dxyz(3,b)
   case(AMR_DELTA_T_MAX)
      dc = maxval(self%adam%field%dxyz(:,b), mask=.not.self%adam%grid%null_xyz)
   case default
      call mpih%error_stop(msg=': unknown AMR marker delta_type "'//delta_type//'"; expected one of '// &
                               AMR_DELTA_T_X//', '//AMR_DELTA_T_Y//', '//AMR_DELTA_T_Z//', '//AMR_DELTA_T_MAX)
   endselect
   endfunction block_spacing

   subroutine check_ngc_number(self)
   !< Check the ghost cells number against the WENO stencil half-width (`weno-riemann`: at least 2, the correction reads
   !< cells i-1 ... i+2), and with gravity one more (the face beyond each block end, issue #73, M7-G2a).
   class(flume_common_object), intent(in) :: self !< The equation.
   integer(I4P)                           :: ns   !< Ghost cells needed by the gravity source.

   if (self%weno%S > self%ngc) &
      call mpih%error_stop(msg=': [grid].(ngc)='//trim(str(self%ngc))//' is smaller than the WENO stencil half-width '// &
                               trim(str(self%weno%S)))
   if (self%numerics%scheme_space == SCHEME_SPACE_WENO_RIEMANN .and. self%ngc < 2_I4P) &
      call mpih%error_stop(msg=': [grid].(ngc)='//trim(str(self%ngc))//' is smaller than 2, the stencil of the '// &
                               'weno-riemann face flux correction')
   if (self%physics%dissipation%has_hyperviscosity .and. self%ngc < 2_I4P) &
      call mpih%error_stop(msg=': [grid].(ngc)='//trim(str(self%ngc))//' is smaller than 2, the stencil of '// &
                               '[physics].(hyperviscosity) (issue #186)')
   ! issue #73, M7-G2a: the fourth-order gravity energy source reads the face beyond each block end, one cell further
   ! (a barotropic gas has no energy source: issue #100, P4; vertical HEVI handles g_z inside 1..nk without z-ghosts: #186 3.3)
   if (self%physics%gravity%is_active .and. .not.has_inert_energy(self%physics%model) .and. &
       .not.(self%physics%hevi%is_active .and. all(self%physics%gravity%g(1:2) == 0._R8P))) then
      if (self%numerics%scheme_space == SCHEME_SPACE_WENO_RIEMANN) then
         ns = max(self%weno%S, 2_I4P) + 1_I4P
      elseif (self%numerics%is_hybrid) then
         ns = max(self%weno%S, 3_I4P) + 1_I4P
      else
         ns = self%weno%S + 1_I4P
      endif
      if (self%ngc < ns) &
         call mpih%error_stop(msg=': [grid].(ngc)='//trim(str(self%ngc))//' is smaller than '//trim(str(ns))// &
                                  ', the stencil of the fourth-order gravity energy source (the face beyond each '// &
                                  'block end, issue #73): set ngc >= '//trim(str(ns)))
   endif
   endsubroutine check_ngc_number

   subroutine check_positivity_limiter(self)
   !< Refuse the positivity limiter (issue #47, D-9, D-10) where it cannot work: with the mixed GLM (psi changes B_n
   !< outside the energy, so no backbone is admissible, M3-P0), with a Runge-Kutta scheme that is not SSP (the limiter
   !< makes each forward-Euler step of size dt admissible, and only an SSP scheme is a convex combination of such steps,
   !< all of size at most dt), and with immersed solids (the cut-cell flux difference is not the backbone's). The backends
   !< refuse it on multi-realm runs (the inter-realm seam carries no limiting factor).
   class(flume_common_object), intent(in) :: self !< The equation.

   if (self%numerics%positivity_limiter /= POSITIVITY_LIMITER_CELL) return
   if (has_mixed_glm(self%physics%model)) &
      call mpih%error_stop(msg=': [numerics].(positivity_limiter)=cell is refused with [mhd].(divergence_control)=glm: '//&
                               'use eglm (issue #47, D-10)')
   ! SELAH's admissibility (#134 D4): every stage a convex combination of forward-Euler steps, C > 0
   if (.not.(self%ts%ssp_coefficient() > 0._R8P)) &
      call mpih%error_stop(msg=': [numerics].(positivity_limiter)=cell needs an SSP Runge-Kutta scheme, not '// &
                               '[runge_kutta].(scheme)='//self%ts%scheme)
   ! immersed solids are accepted (#170 part 2): each stage extends and inverts the solid cells before its fluxes
   ! (compute_residuals_*), so the limiter's backbone and cell factors see admissible states there as everywhere; a flat
   ! base's convex corner needs it, the inviscid expansion behind the base running towards vacuum
   if (any(self%bc%bc_type == BC_WALL_NOSLIP .or. self%bc%bc_type == BC_WALL_ISOTHERMAL)) &
      call mpih%error_stop(msg=': [numerics].(positivity_limiter)=cell is refused with no-slip walls: its flux blend would reopen the closed wall faces '// &
                               '(a mass leak, issue #119)')
   ! issue #65, D-M4-5: the first-order backbone with a central dissipative flux is not admissible without the modified
   ! bound of Zhang (2017, J. Comput. Phys. 328) and a further time step condition, neither of which is implemented
   if (self%physics%dissipation%is_active .or. self%physics%dissipation%has_hyperviscosity) &
      call mpih%error_stop(msg=': [numerics].(positivity_limiter)=cell is refused with dissipative terms ([physics] '// &
                               'viscosity, conductivity, resistivity, hyperviscosity or their numbers): the limiter '// &
                               'does not bound a diffusive or biharmonic term (issue #65, D-M4-5)')
   endsubroutine check_positivity_limiter

   subroutine check_barotropic(self)
   !< Refuse, with a barotropic gas (issue #100), what is not defined for it yet: immersed solids (their ghost states
   !< rebuild the energy) and the IC types whose density needs gamma. Dissipation and cooling are refused with the
   !< physics, `[reference]` by its own layer (it runs first), the no-slip and hydrostatic walls with the boundary
   !< conditions. The positivity limiter is defined (P4): the models' `internal_energy` is the density, so it keeps
   !< the density above its relative floor (a density-only limiter).
   class(flume_common_object), intent(in) :: self !< The equation.

   if (.not.has_inert_energy(self%physics%model)) return
   if (self%ib%solids_number > 0_I4P) &
      call mpih%error_stop(msg=': immersed solids are refused with [eos].(type)='//self%physics%eos//' (issue #100)')
   if (.not.self%ic%is_barotropic_safe()) &
      call mpih%error_stop(msg=': [initial_conditions].(type)='//self%ic%ic_type//' is not defined for '// &
                               '[eos].(type)='//self%physics%eos//' (issue #100)')
   endsubroutine check_barotropic

   subroutine check_gravity(self)
   !< Refuse the external gravity (issue #73, M7-G1) where its sources are not defined: a component along a null
   !< direction (the energy source comes from the face mass fluxes, which a null direction does not have, so the
   !< momentum would gain kinetic energy that the energy does not) and immersed solids (the flux difference there uses
   !< the spacing cut by the surface, the energy source does not).
   class(flume_common_object), intent(in) :: self !< The equation.
   integer(I4P)                           :: d    !< Counter.

   if (.not.self%physics%gravity%is_active) return
   do d=1, 3
      if (self%adam%grid%null_xyz(d) .and. self%physics%gravity%g(d) /= 0._R8P) &
         call mpih%error_stop(msg=': [gravity] has a component along the null direction '//'xyz'(d:d)// &
                                  ', where the energy source has no face (issue #73)')
   enddo
   if (self%ib%solids_number > 0_I4P) &
      call mpih%error_stop(msg=': [gravity] is not supported with immersed solids yet (issue #73)')
   ! self-gravity with runtime AMR (issue #81, P5c): every regrid sets the solver up again (set_potential), the multigrid
   ! on an AMR grid; isolated boundaries (issue #87) stop the run at a regrid that refines a block on the domain
   ! boundary (the solver's initialize, D-87-4)
   ! the well-balanced mode (M7-G2b) subtracts the residual of a stored equilibrium, whose reflux correction is fixed:
   ! a reflux that changes its cells per step (policy troubled) cannot be subtracted
   if (self%physics%gravity%is_balanced .and. self%numerics%reflux_policy == REFLUX_POLICY_TROUBLED) &
      call mpih%error_stop(msg=': [gravity].(equilibrium) = atmosphere is refused with [numerics].(reflux_policy) = '// &
                               'troubled (the reflux cells change per step; the equilibrium residual is fixed)')
   endsubroutine check_gravity

   subroutine check_planetary(self)
   !< Refuse `[planetary]` combinations that are not defined: inactive x or y directions (the polar chart and horizontal
   !< Coriolis act in the x-y plane), MHD models (magnetic induction metric terms are out of scope), immersed solids
   !< under `metric = conformal`, and `reflux_check` under `metric = conformal` (whose coarse cells scale reflux by m_map).
   class(flume_common_object), intent(inout) :: self !< The equation.

   if (.not.self%physics%planetary%is_active) return
   if (self%adam%grid%null_xyz(1) .or. self%adam%grid%null_xyz(2)) &
      call mpih%error_stop(msg=': [planetary] requires active x and y directions (null_x = null_y = .false., issue #186)')
   if (.not.is_hydrodynamic(self%physics%model)) &
      call mpih%error_stop(msg=': [planetary] is defined for hydrodynamic models only (issue #186)')
   if (self%physics%planetary%is_conformal .and. self%ib%solids_number > 0_I4P) &
      call mpih%error_stop(msg=': [planetary].(metric) = conformal is refused with immersed solids (issue #186)')
   if (self%physics%planetary%is_conformal .and. self%numerics%reflux_check) &
      call mpih%error_stop(msg=': [numerics].(reflux_check) is refused with [planetary].(metric) = conformal (issue #186)')
   if (self%physics%planetary%is_balanced) then
      if (self%physics%gravity%is_balanced) &
         call mpih%error_stop(msg=': [planetary].(equilibrium) and [gravity].(equilibrium) cannot both be active')
      if (self%numerics%reflux_policy == REFLUX_POLICY_TROUBLED) &
         call mpih%error_stop(msg=': [planetary].(equilibrium) = lake-at-rest is refused with '// &
                                  '[numerics].(reflux_policy) = troubled (issue #186)')
      if (self%ic%ic_type /= 'lake-at-rest') &
         call mpih%error_stop(msg=': [planetary].(equilibrium) = lake-at-rest requires '// &
                                  '[initial_conditions].(type) = lake-at-rest (issue #186)')
   endif
   if (self%physics%planetary%has_sponge) &
      call self%ic%build_planetary_sponge(domain_emin=self%adam%grid%domain_emin, &
                                          domain_emax=self%adam%grid%domain_emax, &
                                          planetary=self%physics%planetary)
   endsubroutine check_planetary

   subroutine check_hevi(self)
   !< Validate the `[hevi]` vertical HEVI-IMEX column contract (issue #186, 3.3, `D3 = A`): ideal-gas `euler` (optional
   !< passive scalars), active `z` axis with `4 <= nk <= HEVI_NK_MAX`, closed vertical walls (`wall-inviscid` or
   !< `hydrostatic`), full-height single-block vertical columns (`ratio /= 8` when refined), no immersed solids or
   !< self-gravity, and `[hevi]` geometry initialized from `[grid]` domain vertical bounds.
   class(flume_common_object), intent(inout) :: self !< The equation.
   real(R8P)                                 :: lz
   integer(I4P)                              :: b

   if (.not.self%physics%hevi%is_active) return
   if (self%physics%model /= MODEL_EULER .and. self%physics%model /= MODEL_EULER_PS) &
      call mpih%error_stop(msg=': [hevi] requires [physics].(physical_model) = euler with ideal EOS (issue #186, 3.3)')
   if (self%adam%grid%null_xyz(3)) &
      call mpih%error_stop(msg=': [hevi] requires an active z direction ([grid].(null_z) = .false., issue #186, 3.3)')
   if (self%nk < 4_I4P .or. self%nk > HEVI_NK_MAX) &
      call mpih%error_stop(msg=': [hevi] requires [grid].(nk) in 4..'//trim(str(HEVI_NK_MAX, .true.))// &
                               ', got '//trim(str(self%nk, .true.)))
   if (self%ib%solids_number > 0_I4P) &
      call mpih%error_stop(msg=': [hevi] is refused with immersed solids (issue #186, 3.3)')
   if (self%physics%gravity%self_gravity) &
      call mpih%error_stop(msg=': [hevi] is refused with [gravity].(self_gravity) = .true. (issue #186, 3.3)')
   if (.not.all(self%bc%bc_type(5:6) == BC_WALL_INVISCID .or. self%bc%bc_type(5:6) == BC_HYDROSTATIC)) &
      call mpih%error_stop(msg=': [hevi] requires [bc_z_min] and [bc_z_max] to be wall-inviscid or hydrostatic')
   if (self%adam%tree%ratio == 8_I4P .and. (self%adam%tree%iu_ref_levels > 0_I4P .or. self%amr%markers_number > 0_I4P)) &
      call mpih%error_stop(msg=': [hevi] requires full-height vertical columns ([amr].(ratio) = 4 or 2, not octree 8)')
   lz = self%adam%grid%domain_emax(3) - self%adam%grid%domain_emin(3)
   do b = 1, self%blocks_number
      if (abs(self%adam%field%dxyz(3, b) * real(self%nk, R8P) - lz) > 1.0e-10_R8P * lz) &
         call mpih%error_stop(msg=': [hevi] requires every block to span [emin_z, emax_z] in one vertical column')
   enddo
   call self%physics%hevi%setup_geometry(emin_z=self%adam%grid%domain_emin(3), emax_z=self%adam%grid%domain_emax(3), &
                                         gravity_balanced=self%physics%gravity%is_balanced)
   endsubroutine check_hevi

   subroutine log_gravity_regime(self)
   !< Log once (rank 0, at the first step; every rank reduces) how stiff gravity is (issue #73, D-M7-6): `|g| dt` against
   !< the signal speed bound `CFL h_min / dt` (`dt = CFL / lambda_max` and `lambda_max >= c_max / h_min`), so the ratio
   !< `|g| dt^2 / (CFL h_min)` is at least the velocity gravity adds in a step over the fastest wave speed. No time step
   !< limit is imposed: a ratio near 1 or above says gravity, not the waves, should set dt.
   class(flume_common_object), intent(in) :: self  !< The equation.
   real(R8P)                              :: h(1)  !< Smallest active spacing over the blocks and the ranks.
   real(R8P)                              :: gnorm !< |g|.
   integer(I4P)                           :: b     !< Counter.

   if (.not.self%physics%gravity%is_active .or. self%time%it /= 1_I4P) return
   h = huge(1._R8P)
   do b=1, self%blocks_number
      h(1) = min(h(1), minval(self%adam%field%dxyz(:,b), mask=.not.self%adam%grid%null_xyz))
   enddo
   call MPI_ALLREDUCE(MPI_IN_PLACE, h, 1, MPI_REAL8, MPI_MIN, MPI_COMM_WORLD, mpih%error)
   gnorm = norm2(self%physics%gravity%g)
   if (mpih%myrank == 0) print '(A)', mpih%myrankstr//'gravity regime (issue #73): |g| '//trim(str(gnorm))// &
                                      ', |g| dt '//trim(str(gnorm * self%time%dt))//', |g| dt^2 / (CFL h_min) '// &
                                      trim(str(gnorm * self%time%dt**2 / (self%time%CFL * h(1))))//             &
                                      ' (the velocity gravity adds in a step over the signal speed bound)'
   call self%log_self_gravity
   endsubroutine log_gravity_regime

   subroutine log_self_gravity(self)
   !< Log once, with `log_gravity_regime`, the self-gravity regime (issue #81): the free-fall time of the densest cell,
   !< `t_ff = sqrt(3 pi / (32 G rho_max))`, against dt (a warning above `t_ff / 10`: the collapse would be under-resolved in
   !< time), and the wall time of the last Poisson solve.
   class(flume_common_object), intent(in) :: self     !< The equation.
   real(R8P)                              :: rmax(1)  !< Largest density over the blocks and the ranks.
   real(R8P)                              :: t_ff     !< Free-fall time.
   real(R8P), parameter                   :: PI=acos(-1._R8P) !< Pi.
   character(:), allocatable              :: solver   !< The solver in use, on AMR.

   if (.not.self%physics%gravity%self_gravity) return
   solver = ''
   if (self%elliptic%is_multigrid()) solver = ', multigrid solver, '//trim(str(self%poisson_iterations(), .true.))// &
                                            ' FCG iterations'
   rmax = 0._R8P
   if (self%blocks_number > 0) rmax(1) = maxval(self%q(IQ_R,1:self%ni,1:self%nj,1:self%nk,1:self%blocks_number))
   call MPI_ALLREDUCE(MPI_IN_PLACE, rmax, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)
   t_ff = sqrt(3._R8P * PI / (32._R8P * self%physics%gravity%grav_const * rmax(1)))
   if (mpih%myrank == 0) then
      print '(A)', mpih%myrankstr//'self-gravity (issue #81): G '//trim(str(self%physics%gravity%grav_const))// &
                   ', rho_max '//trim(str(rmax(1)))//', t_ff '//trim(str(t_ff))//', dt / t_ff '//            &
                   trim(str(self%time%dt / t_ff))//', Poisson solve '//trim(str(self%poisson_wall))//' s'//solver
      if (self%time%dt > 0.1_R8P * t_ff) print '(A)', mpih%myrankstr//'warning: dt > t_ff / 10, the collapse is '// &
                                                      'under-resolved in time'
   endif
   endsubroutine log_self_gravity

   function poisson_iterations(self) result(iterations)
   !< FCG iterations of the last multigrid solve (0 without the multigrid solver).
   class(flume_common_object), intent(in) :: self       !< The equation.
   integer(I4P)                           :: iterations !< Iterations.

   iterations = 0_I4P
   iterations = self%elliptic%iterations()
   endfunction poisson_iterations

   subroutine check_silw(self)
   !< Resolve the wall closure and refuse what the sharp closure (`[solids] closure = silw`, issue #178 3.1) does not
   !< handle yet: models other than `euler` and the dissipative terms (the time step and the walls of a viscous run: #178
   !< phase 6), walls other than the Euler slip wall (`wall = slip`; the no-slip walls are #178 phase 6), the
   !< integrators with which the 5th-order upwind interior is already unstable (forward Euler and SSP-22: the stability
   !< lab of #178 2.2, decision D9); both backends run it (the FNL one since #178 4.1). Without the key (`auto`, 3.4) the
   !< closure is the sharp one where none of these applies, the legacy one elsewhere, with a note naming the reason; an
   !< explicit `silw` on any of them stops the run.
   class(flume_common_object), intent(inout) :: self   !< The equation.
   character(:), allocatable                 :: reason !< What the sharp closure does not handle here ('' if nothing).

   if (self%ib%solids_number < 1_I4P) return
   ! the isothermal no-slip wall (#178 6.1) exists in the sharp closure only, with every wall isothermal, the dissipative
   ! terms on and the constant transport laws (the closure's equations take mu and kappa constant)
   if (any(self%ib%bc_type == BCS_ISOTHERMAL)) then
      if (self%ib%closure == 'legacy') &
         call mpih%error_stop(msg=': [solid_N].(wall) = no-slip-isothermal needs the sharp closure ([solids].(closure) '// &
                                  '= silw or the default; #178 6.1)')
      if (.not.all(self%ib%bc_type == BCS_ISOTHERMAL)) &
         call mpih%error_stop(msg=': [solid_N].(wall) = no-slip-isothermal cannot be mixed with other walls (#178 6.1)')
      if (.not.(self%physics%dissipation%has_viscosity .and. self%physics%dissipation%has_conduction)) &
         call mpih%error_stop(msg=': [solid_N].(wall) = no-slip-isothermal needs the viscosity and the conductivity '// &
                                  '([physics]; #178 6.1)')
      if (self%physics%dissipation%viscosity_law /= VISCOSITY_LAW_CONSTANT) &
         call mpih%error_stop(msg=': [solid_N].(wall) = no-slip-isothermal takes the constant viscosity law only '// &
                                  '(the closure has mu and kappa constant; #178 6.1)')
   endif
   if (self%ib%closure == 'legacy') return
   reason = ''
   if (self%physics%model /= MODEL_EULER) then
      reason = 'it requires [physics].(physical_model) = euler (#178)'
   elseif (self%physics%dissipation%is_active .and. .not.all(self%ib%bc_type == BCS_ISOTHERMAL)) then
      reason = 'it supports the inviscid Euler equations only, but with isothermal no-slip walls (#178 6.1)'
   elseif (any(self%ib%bc_type /= 2_I4P .and. self%ib%bc_type /= BCS_ISOTHERMAL)) then
      reason = 'it supports the Euler slip wall ([solid_N].(wall) = slip) and the isothermal no-slip wall only'
   elseif (any(trim(self%ts%scheme) == [character(len=20) :: RK_1, RK_2, RK_SSP_11, RK_SSP_22])) then
      reason = 'it refuses [runge_kutta].(scheme) = '//trim(self%ts%scheme)// &
               ': the 5th-order upwind interior is unstable with it (#178 2.2); use runge-kutta-ssp-33 or -54'
   endif
   if (self%ib%closure == 'auto') then
      if (len(reason) == 0) then
         self%ib%closure = 'silw'
         self%silw_auto = .true.
         if (mpih%myrank == 0) print '(A)', mpih%myrankstr//'[solids] closure: silw (the default, #178 3.4)'
      else
         self%ib%closure = 'legacy'
         if (mpih%myrank == 0) print '(A)', mpih%myrankstr//'note: [solids] closure: legacy (the default where the '// &
                                            'sharp closure does not run: '//reason//')'
      endif
   elseif (len(reason) > 0) then
      call mpih%error_stop(msg=': [solids].(closure) = silw: '//reason)
   endif
   if (self%ib%closure == 'legacy' .and. any(self%ib%bc_type == BCS_ISOTHERMAL)) &
      call mpih%error_stop(msg=': [solid_N].(wall) = no-slip-isothermal: the sharp closure does not run here ('// &
                               reason//'); the legacy closure has no isothermal wall (#178 6.1)')
   endsubroutine check_silw

   subroutine silw_check_points(self)
   !< At the first stage (collective; #178 3.4): under the default closure, a point set with ghost points the sharp
   !< closure cannot fill (no unique foot point, no full-rank cloud within its largest radius, a cloud node on another
   !< level: the domain faces truncate the clouds of the Taylor-Maccoll cone's tip) makes the run take `legacy`, with a
   !< note; an explicit `closure = silw` has stopped at the build instead. The later builds (regrids) are strict.
   class(flume_common_object), intent(inout) :: self    !< The equation.
   integer(I8P)                              :: bad(3)  !< Ambiguous, rank-deficient, off-level, over the ranks.

   self%silw_checked = .true.
   if (.not.(self%silw_auto .and. self%ib%closure == 'silw')) return
   bad = int([self%ib_points%n_ambiguous, self%ib_points%n_rank_deficient, self%ib_points%n_level], I8P)
   call MPI_ALLREDUCE(MPI_IN_PLACE, bad, 3, MPI_INTEGER8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   if (sum(bad) == 0_I8P) return
   if (any(self%ib%bc_type == BCS_ISOTHERMAL)) &
      call mpih%error_stop(msg=': [solid_N].(wall) = no-slip-isothermal: the sharp closure cannot fill '// &
                               trim(str(sum(bad), .true.))//' ghost points, and the legacy closure has no isothermal '// &
                               'wall (#178 6.1)')
   self%ib%closure = 'legacy'
   if (mpih%myrank == 0) print '(A)', mpih%myrankstr//'note: [solids] closure: legacy (the default: the sharp closure '// &
      'cannot fill '//trim(str(bad(1), .true.))//' ghost points without a unique foot point, '//trim(str(bad(2), .true.))// &
      ' without a full-rank cloud, '//trim(str(bad(3), .true.))//' cloud nodes on another level; #178 3.4)'
   endsubroutine silw_check_points

   subroutine silw_fill(self, q, values)
   !< Fill the ghost points of the immersed solids with the sharp closure (issue #178 3.1), on the interior cells of q
   !< (the caller publishes them with the ghost exchange): `silw_euler_ghost` on each ghost point's cloud (local cells
   !< and the remote ones gathered from their ranks). A ghost point whose extrapolated wall state is inadmissible gets
   !< its degree-0 state with m.n = 0 (counted in `silw_fallbacks`); a fill where `hybrid` took the nonlinear weights is
   !< counted in `silw_switches`. Collective (the gather). Two passes (#64 section 5.3): every ghost value is computed
   !< into `gp_val` first, then scattered into q, so no fill reads another's result whatever the order of the ghost
   !< points (the clouds hold fluid cells only, so on the CPU the result is the one-pass one bit for bit; the device
   !< port fills all ghost points at once, where a one-pass scatter would race, MFC #1901).
   !<
   !< With `ADAM_SILW_SWITCH_STEPS` set to a comma-separated list of steps, the first fill of each listed step writes
   !< `silw-switches-<step>-proc<rank>.txt` in the working directory: per ghost point the centre of its cell, whether
   !< the hybrid took the nonlinear weights and whether the closure applied (a diagnostic for the figures of #178 3.9;
   !< nothing changes in the solution). With `values` the fill is the conservation monitors' (#178 5.3, on the
   !< committed state): the ghost values are returned there, q is left alone, and it counts nothing and writes no report.
   class(flume_common_object), intent(inout) :: self !< The equation.
   real(R8P),                  intent(inout) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< State.
   real(R8P), allocatable, intent(out), optional :: values(:,:) !< The monitors' fill: the ghost values [5, ghost points].
   logical                                   :: mon         !< The monitors' fill.
   real(R8P), allocatable                    :: buffer(:,:) !< Remote nodes' values.
   real(R8P), allocatable                    :: qn(:,:)     !< One cloud's states.
   real(R8P), allocatable                    :: gp_val(:,:) !< The ghost values, before their scatter.
   real(R8P)                                 :: qg(5), theta, a !< Ghost state, blend, auxiliary spacing.
   logical                                   :: ok          !< The closure applied.
   logical                                   :: switched    !< The hybrid weights switched to the nonlinear ones.
   integer(I4P)                              :: mode        !< Extrapolation weights.
   integer(I4P)                              :: g, c, m     !< Counters, cloud size.
   logical                                   :: report      !< This fill is written.
   integer(I4P)                              :: u           !< Report unit.
   character(512)                            :: v           !< Environment value.
   integer(I4P)                              :: st, k       !< Status, counter.

   if (.not.allocated(self%silw_report_steps)) then
      call get_environment_variable('ADAM_SILW_SWITCH_STEPS', v, status=st)
      if (st == 0 .and. len_trim(v) > 0) then
         allocate(self%silw_report_steps(count([(v(k:k) == ',', k=1, len_trim(v))]) + 1))
         read(v, *) self%silw_report_steps
      else
         allocate(self%silw_report_steps(0))
      endif
   endif
   report = any(self%silw_report_steps == self%time%it) .and. self%silw_report_done /= self%time%it
   mon = present(values)
   report = report .and. .not.mon
   if (report) then
      open(newunit=u, file='silw-switches-'//trim(strz(self%time%it, 9))//'-proc'//trim(strz(mpih%myrank, 6))//'.txt', &
           status='replace', action='write')
      write(u, '(A)') '# x y z switched closure-applied (step '//trim(str(self%time%it, .true.))//')'
   endif
   select case(trim(self%ib%silw_extrapolation))
   case('linear')
      mode = SILW_EXTRAP_LINEAR
   case('mr-weno')
      mode = SILW_EXTRAP_MR_WENO
   case default
      mode = SILW_EXTRAP_HYBRID
   endselect
   associate(p=>self%ib_points)
   call p%gather(q=q, buffer=buffer)
   allocate(gp_val(5,p%ngp))
   do g=1, p%ngp
      if (p%gp_solid(g) < 1) cycle
      m = p%cl_off(g+1) - p%cl_off(g)
      if (allocated(qn)) then
         if (size(qn, dim=2) < m) deallocate(qn)
      endif
      if (.not.allocated(qn)) allocate(qn(5,max(m, 128)))
      do c=p%cl_off(g), p%cl_off(g+1)-1
         if (p%cl_slot(c) == 0) then
            qn(:,c-p%cl_off(g)+1) = q(1:5,p%cl_cell(1,c),p%cl_cell(2,c),p%cl_cell(3,c),p%cl_cell(4,c))
         else
            qn(:,c-p%cl_off(g)+1) = buffer(1:5,p%cl_slot(c))
         endif
      enddo
      a = p%alpha * sqrt(sum(self%adam%field%dxyz(:,p%gp_cell(4,g))**2, mask=.not.self%adam%grid%null_xyz))
      if (self%ib%bc_type(p%gp_solid(g)) == BCS_ISOTHERMAL) then ! the isothermal no-slip wall (#178 6.1)
         call ns_point(g=g, m=m, qn=qn(:,1:m), qg=qg, ok=ok)
         switched = .false.
      else
         call silw_euler_ghost(gamma=self%physics%gamma, n=p%gp_normal(:,g), t1=p%gp_tangent(:,1,g),          &
                               t2=p%gp_tangent(:,2,g), h=p%gp_h(g), a=a, d=p%gp_dist(g), m=m, qn=qn(:,1:m),    &
                               w=p%cl_w(:,p%cl_off(g):p%cl_off(g+1)-1), mode=mode, qg=qg, theta=theta, ok=ok,     &
                               switched=switched)
      endif
      if (.not.mon) then
         if (.not.ok) self%silw_fallbacks = self%silw_fallbacks + 1_I8P
         if (switched) self%silw_switches = self%silw_switches + 1_I8P
      endif
      gp_val(:,g) = qg
      if (report) write(u, '(3ES16.8,2I2)') self%adam%field%x_cell(p%gp_cell(1,g),p%gp_cell(4,g)),                  &
                                           self%adam%field%y_cell(p%gp_cell(2,g),p%gp_cell(4,g)),                  &
                                           self%adam%field%z_cell(p%gp_cell(3,g),p%gp_cell(4,g)),                  &
                                           merge(1, 0, switched), merge(1, 0, ok)
   enddo
   if (mon) then ! the monitors': no scatter
      call move_alloc(gp_val, values)
   else
      do g=1, p%ngp ! the second pass: the scatter
         if (p%gp_solid(g) < 1) cycle
         q(1:5,p%gp_cell(1,g),p%gp_cell(2,g),p%gp_cell(3,g),p%gp_cell(4,g)) = gp_val(:,g)
      enddo
   endif
   endassociate
   if (report) then
      close(u)
      self%silw_report_done = self%time%it
   endif
   contains
      subroutine ns_point(g, m, qn, qg, ok)
      !< The ghost state of ghost point g at an isothermal no-slip wall (#178 6.1, `adam_flume_silw_ns_library`): the
      !< cloud's primitive states in the wall's frame, (rho, u.n, u.t1, u.t2, T = p / (rho R)), fitted by the point sets'
      !< functionals (the value at P_a, its gradient and second derivatives in (n, t1, t2)), then the closure's U*(0..2)
      !< and the Taylor value at the ghost point's distance; the blend's spacing is the block's diagonal. An
      !< inadmissible extrapolated state, or ghost value, takes the wall state (the degree-0 density, the wall's velocity
      !< and temperature): `ok = .false.`.
      integer(I4P), intent(in)  :: g        !< Ghost point.
      integer(I4P), intent(in)  :: m        !< Cloud size.
      real(R8P),    intent(in)  :: qn(:,:)  !< Cloud states (conservative) [5, m].
      real(R8P),    intent(out) :: qg(5)    !< Ghost state (conservative).
      logical,      intent(out) :: ok       !< The closure applied.
      real(R8P)                 :: ue(5), gr(5,3), hs(5,6), u0(5), u1(5), u2(5), ug(5) !< Fit, closure, ghost.
      real(R8P)                 :: un(5), rq0, vel(3), zero3(3), hdiag, rgas, gam !< Node, degree-0 density, helpers.
      integer(I4P)              :: c, o                     !< Counters.
      logical                   :: ok0                      !< Admissible wall state.

      associate(pp=>self%ib_points)
      gam = self%physics%gamma ; rgas = self%physics%R ; zero3 = 0._R8P
      ue = 0._R8P ; gr = 0._R8P ; hs = 0._R8P ; rq0 = 0._R8P
      o = pp%cl_off(g) - 1
      do c=1, m
         ! the node's primitive state in the wall's frame
         vel = qn(2:4,c) / qn(1,c)
         un(1) = qn(1,c)
         un(2) = dot_product(vel, pp%gp_normal(:,g))
         un(3) = dot_product(vel, pp%gp_tangent(:,1,g))
         un(4) = dot_product(vel, pp%gp_tangent(:,2,g))
         un(5) = (gam - 1._R8P) * (qn(5,c) - 0.5_R8P * qn(1,c) * dot_product(vel, vel)) / (qn(1,c) * rgas)
         ue = ue + pp%cl_w(FUN_P0,o+c) * un
         rq0 = rq0 + pp%cl_w(FUN_Q0,o+c) * un(1)
         gr(:,1) = gr(:,1) + pp%cl_wv(FUNV_DN,o+c) * un
         gr(:,2) = gr(:,2) + pp%cl_w(FUN_DT1,o+c) * un
         gr(:,3) = gr(:,3) + pp%cl_w(FUN_DT2,o+c) * un
         hs(:,HXX) = hs(:,HXX) + pp%cl_wv(FUNV_NN,o+c) * un
         hs(:,HYY) = hs(:,HYY) + pp%cl_wv(FUNV_T1T1,o+c) * un
         hs(:,HZZ) = hs(:,HZZ) + pp%cl_wv(FUNV_T2T2,o+c) * un
         hs(:,HXY) = hs(:,HXY) + pp%cl_wv(FUNV_NT1,o+c) * un
         hs(:,HXZ) = hs(:,HXZ) + pp%cl_wv(FUNV_NT2,o+c) * un
         hs(:,HYZ) = hs(:,HYZ) + pp%cl_wv(FUNV_T1T2,o+c) * un
      enddo
      hdiag = sqrt(sum(self%adam%field%dxyz(:,pp%gp_cell(4,g))**2, mask=.not.self%adam%grid%null_xyz))
      call ns_isothermal_wall(gamma=gam, rgas=rgas, mu=self%physics%dissipation%mu, kappa=self%physics%dissipation%k, &
                              h=hdiag, ue=ue, g=gr, hs=hs, ub=zero3, dubdt=zero3,                                     &
                              tb=self%ib%wall_temperature(pp%gp_solid(g)), dtbdt=0._R8P, u0=u0, u1=u1, u2=u2, ok=ok0)
      ok = ok0
      if (ok0) call ns_ghost_primitive(u0=u0, u1=u1, u2=u2, d=pp%gp_dist(g), ug=ug, ok=ok)
      if (.not.ok) then ! the wall state: the degree-0 density, the wall's velocity and temperature
         ug = 0._R8P ; ug(1) = max(rq0, tiny(1._R8P)) ; ug(5) = self%ib%wall_temperature(pp%gp_solid(g))
      endif
      ! back to the conservative state
      vel = ug(2) * pp%gp_normal(:,g) + ug(3) * pp%gp_tangent(:,1,g) + ug(4) * pp%gp_tangent(:,2,g)
      qg(1) = ug(1)
      qg(2:4) = ug(1) * vel
      qg(5) = ug(1) * rgas * ug(5) / (gam - 1._R8P) + 0.5_R8P * ug(1) * dot_product(vel, vel)
      endassociate
      endsubroutine ns_point
   endsubroutine silw_fill

   subroutine check_dissipation(self)
   !< Refuse the dissipative terms where they are not computed (issue #65): immersed solids, whose walls are inviscid
   !< (the eikonal inversion mirrors the normal velocity only), and the 4th-order fluxes without the 3 ghost cells they
   !< read (the 2nd-order ones read 1). The viscous and heat fluxes exist for every model (P2, P3), the Ohmic ones for
   !< MHD (P3; resistivity on Euler is refused by the dissipation object).
   class(flume_common_object), intent(in) :: self !< The equation.

   if (.not.self%physics%dissipation%is_active) return
   ! immersed solids: only the isothermal no-slip walls of the sharp closure (#178 6.1, check_silw) see the viscous terms
   if (self%ib%solids_number > 0_I4P) then
      if (.not.all(self%ib%bc_type == BCS_ISOTHERMAL)) &
         call mpih%error_stop(msg=': the dissipative terms are supported with immersed solids only when every wall is '// &
                                  'no-slip-isothermal (the sharp closure, #178 6.1); the other walls are inviscid')
   endif
   if (self%numerics%dissipative_order == 4_I4P .and. self%ngc < 3_I4P) &
      call mpih%error_stop(msg=': [numerics].(dissipative_order)=4 needs [grid].(ngc) >= 3, got '//trim(str(self%ngc)))
   if (self%turbulence%is_active) then
      if (self%physics%model /= MODEL_EULER .and. self%physics%model /= MODEL_EULER_DE) &
         call mpih%error_stop(msg=': [turbulence].(sgs_model) requires [physics].(physical_model) = euler or euler-de')
      if (self%ngc < 3_I4P) call mpih%error_stop(msg=': [turbulence].(sgs_model) needs [grid].(ngc) >= 3, &
            got '//trim(str(self%ngc)))
   endif
   endsubroutine check_dissipation

   subroutine check_hybrid(self)
   !< Refuse what `scheme_space = hybrid-kep-weno` does not handle (issue #119, T2): Euler only, 6 cells of stencil.
   class(flume_common_object), intent(in) :: self !< The equation.

   if (self%numerics%hybrid_sensor_diagnostics .and. (self%physics%model /= MODEL_EULER .or. self%ngc < 3_I4P)) &
      call mpih%error_stop(msg=': [numerics].(hybrid_sensor_diagnostics) requires [physics].(physical_model) = euler and [grid].(ngc) >= 3')
   if (.not.self%numerics%is_hybrid) return
   if (self%physics%model /= MODEL_EULER) &
      call mpih%error_stop(msg=': [numerics].(scheme_space)=hybrid-kep-weno requires [physics].(physical_model) = euler')
   if (self%ngc < 3_I4P) call mpih%error_stop(msg=': [numerics].(scheme_space)=hybrid-kep-weno needs [grid].(ngc) >= 3')
   if (self%numerics%positivity_limiter == POSITIVITY_LIMITER_CELL .or. self%ib%solids_number > 0_I4P) &
      call mpih%error_stop(msg=': [numerics].(scheme_space)=hybrid-kep-weno refuses the positivity limiter and immersed solids')
   endsubroutine check_hybrid

   subroutine check_rsw_ec6(self)
   !< Refuse what `scheme_space = rsw-ec6` does not handle (issue #186, 2.1): shallow-water barotropic Euler
   !< (`[eos] type = barotropic, exponents = 2`) only, `ngc >= 3` (6-point stencil `-2..3`), no positivity limiter,
   !< and no immersed solids.
   class(flume_common_object), intent(in) :: self !< The equation.
   integer(I4P)                           :: id   !< Barotropic EOS table id.

   if (.not.self%numerics%is_rsw_ec6) return
   if (self%physics%model /= MODEL_EULER_BARO) &
      call mpih%error_stop(msg=': [numerics].(scheme_space)=rsw-ec6 requires [physics].(physical_model)=euler and '// &
                               '[eos].(type)=barotropic with exponents = 2 (issue #186, 2.1)')
   id = nint(self%physics%eos_arg, I4P)
   if (eos_tables_segments(id) /= 1_I4P .or. abs(eos_tables_exponents(1,id) - 2._R8P) > 1.e-12_R8P) &
      call mpih%error_stop(msg=': [numerics].(scheme_space)=rsw-ec6 requires single-segment quadratic shallow-water '// &
                               '[eos].(exponents) = 2 (issue #186, 2.1)')
   if (self%ngc < 3_I4P) &
      call mpih%error_stop(msg=': [numerics].(scheme_space)=rsw-ec6 needs [grid].(ngc) >= 3 (issue #186, 2.1)')
   if (self%numerics%positivity_limiter == POSITIVITY_LIMITER_CELL .or. self%ib%solids_number > 0_I4P) &
      call mpih%error_stop(msg=': [numerics].(scheme_space)=rsw-ec6 refuses the positivity limiter and immersed solids')
   endsubroutine check_rsw_ec6

   subroutine check_runtime_amr(self)
   !< Check `[amr] frequency`, the runtime regrid cadence (issue #74, M5): 0 disables runtime regridding (the AMR of the
   !< initial condition only, as before M5), n > 0 regrids every n steps with the markers of `[amr_marker_N]`
   !< (`mark_runtime`). A negative value is an input error, and so are runtime regridding without markers, a Loehner
   !< marker reading more ghost layers than the stencil has (`buffer <= ngc - 1`) and an STL geometry marker.
   !<
   !< `[amr] regrid_prolongation` defaults to `conservative` in FLUME (owner decision D-M5-2): a regrid then keeps the
   !< conserved integrals; the library default, `linear`, is kept only when the input asks for it, and so is
   !< `conservative-state` (one limit for the whole state, for collapsing self-gravitating flows, issue #88).
   class(flume_common_object), intent(inout) :: self     !< The equation.
   integer(I4P)                              :: i_marker !< Counter.

   if (.not.self%amr%regrid_prolongation_given) self%amr%regrid_prolongation = AMR_PROLONGATION_CONSERVATIVE
   if (mpih%myrank == 0) print '(A)', 'flume: [amr] regrid_prolongation = '//prolongation_name(self%amr%regrid_prolongation)
   if (self%amr%frequency < 0_I4P) &
      call mpih%error_stop(msg=': [amr].(frequency) must be 0 (no runtime regridding) or positive (regrid every n '// &
                               'steps), got '//trim(str(self%amr%frequency)))
   do i_marker=1, self%amr%markers_number
      associate(m=>self%amr%markers(i_marker))
      if (m%mode == AMR_LOHNER .and. m%buffer > self%adam%grid%ngc - 1_I4P) &
         call mpih%error_stop(msg=': [amr_marker_'//trim(str(i_marker, .true.))//'].(buffer)='//trim(str(m%buffer, .true.))//&
                                  ' exceeds [grid].(ngc) - 1 = '//trim(str(self%adam%grid%ngc - 1_I4P, .true.))//         &
                                  ' (the estimator reads one cell beyond the buffer)')
      ! a registered criterion (issue #110): the program registers before `initialize`, so a name nobody registered is
      ! reported here, whatever the cadence, not at the first regrid
      if (m%mode == AMR_USER) call check_criterion_registered(name=m%criterion, sname='amr_marker_'//trim(str(i_marker, .true.)))
      if (m%mode == AMR_JEANS .and. .not.self%physics%gravity%self_gravity) &
         call mpih%error_stop(msg=': [amr_marker_'//trim(str(i_marker, .true.))//'] is a Jeans marker (mode 5): it '// &
                                  'needs [gravity].(self_gravity) = .true. (the Jeans length depends on G)')
      if (m%mode == AMR_KOLMOGOROV .and. .not.self%physics%dissipation%has_viscosity) &
         call mpih%error_stop(msg=': [amr_marker_'//trim(str(i_marker, .true.))//'] is a Kolmogorov marker (mode 7): '// &
                                  'it needs a viscosity ([physics].(viscosity) or (reynolds)): eta = (nu^3/eps)^(1/4)')
      endassociate
   enddo
   if (self%amr%frequency == 0_I4P) return
   if (self%amr%markers_number == 0_I4P) &
      call mpih%error_stop(msg=': [amr].(frequency)='//trim(str(self%amr%frequency, .true.))//' asks for runtime '// &
                               'regridding, but [amr].(markers_number) = 0: nothing would mark a block')
   contains
      subroutine check_criterion_registered(name, sname)
      !< Stop if no criterion was registered under `name` (issue #110).
      character(*), intent(in)  :: name  !< Criterion name.
      character(*), intent(in)  :: sname !< Marker section, for the message.
      character(:), allocatable :: known !< Registered names.
      integer(I4P)              :: c     !< Counter.

      known = ''
      if (allocated(self%amr_criteria)) then
         do c=1, size(self%amr_criteria)
            if (self%amr_criteria(c)%ptr%name == name) return
            known = known//' '//self%amr_criteria(c)%ptr%name
         enddo
      endif
      call mpih%error_stop(msg=': ['//sname//'] name = "'//name//'" is not a registered criterion (registered:'// &
                               known//'); the program registers it with register_amr_criterion before the run')
      endsubroutine check_criterion_registered
   endsubroutine check_runtime_amr

   subroutine build_amr_marker_list(self)
   !< Build `amr_marker_list`, the criteria of the `[amr_marker_N]` sections in input order (issue #110, P4.2): a built-in
   !< marker becomes its FLUME criterion (box, solid, gradient, Loehner, Jeans, Kolmogorov), holding its section's
   !< parameters; `mode = 6` points to the criterion the program registered under that name (`check_runtime_amr` has
   !< checked it exists). A marker FLUME does not implement stops the run here, at initialisation: total variation
   !< (`mode = 3`), an STL geometry, an unknown mode or geometry kind.
   class(flume_common_object), intent(inout) :: self      !< The equation.
   class(amr_criterion_object), pointer      :: criterion !< The criterion of a section.
   character(:), allocatable                 :: sname     !< Section name.
   integer(I4P)                              :: i_marker  !< Counter.
   integer(I4P)                              :: c         !< Counter.

   if (allocated(self%amr_marker_list)) deallocate(self%amr_marker_list)
   allocate(self%amr_marker_list(self%amr%markers_number))
   do i_marker=1, self%amr%markers_number
      sname = 'amr_marker_'//trim(str(i_marker, .true.))
      associate(m=>self%amr%markers(i_marker))
      criterion => null()
      select case(m%mode)
      case(AMR_GEO)
         select case(m%geo_type)
         case(AMR_GEO_PRIMITIVE_BOX)
            allocate(flume_box_marker :: criterion)
         case(AMR_GEO_SOLID)
            allocate(flume_solid_marker :: criterion)
         case(AMR_GEO_STL)
            if (.not. self%ib%is_fossil(m%solid)) &
               call mpih%error_stop(msg=': ['//sname//'] geo_type = stl marks a FOSSIL solid: [solid_'// &
                                        trim(str(m%solid, .true.))//'] is not one (definition = stl or curve)')
            allocate(flume_fossil_marker :: criterion)
         case default
            call mpih%error_stop(msg=': ['//sname//'] unknown geo_type '//trim(str(m%geo_type)))
         endselect
      case(AMR_GRAD)
         allocate(flume_gradient_marker :: criterion)
      case(AMR_TV)
         call mpih%error_stop(msg=': ['//sname//'] mode = 3 (total variation) is not implemented in FLUME; the '// &
                                  'gradient (2) and Loehner (4) markers are')
      case(AMR_LOHNER)
         allocate(flume_lohner_marker :: criterion)
      case(AMR_JEANS)
         allocate(flume_jeans_marker :: criterion)
      case(AMR_KOLMOGOROV)
         allocate(flume_kolmogorov_marker :: criterion)
      case(AMR_USER)
         if (allocated(self%amr_criteria)) then
            do c=1, size(self%amr_criteria)
               if (self%amr_criteria(c)%ptr%name == m%criterion) criterion => self%amr_criteria(c)%ptr
            enddo
         endif
      case default
         call mpih%error_stop(msg=': ['//sname//'] mode '//trim(str(m%mode))//' is not supported by FLUME')
      endselect
      if (.not.associated(criterion)) &
         call mpih%error_stop(msg=': ['//sname//'] name = "'//m%criterion//'" is not a registered criterion')
      ! the built-ins: their parameters, their name, and whether they act at the initial AMR
      select type(criterion)
      type is(flume_box_marker)
         criterion%m = m ; criterion%name = sname ; criterion%runtime_only = .false.
      class is(flume_sweep_marker)
         criterion%m = m ; criterion%name = sname
         select type(criterion)
         type is(flume_lohner_marker)
            criterion%runtime_only = .true.
         class default
            criterion%runtime_only = .false.
         endselect
      endselect
      self%amr_marker_list(i_marker)%ptr => criterion
      endassociate
   enddo
   endsubroutine build_amr_marker_list

   subroutine check_divb_flux(self)
   !< Check `[diagnostics] divb_flux` (issue #68 A2): D_flux is the divergence of the interface field the cleaning acts
   !< on, read from the psi face fluxes, so it needs GLM or EGLM; its residual evaluation runs on the idle RK stage
   !< buffers (the committed state copied into the first, the residual into the second), so it needs two stages.
   class(flume_common_object), intent(inout) :: self !< The equation.

   if (self%physics%mhd%divb_tol > 0._R8P .and. .not.self%diagnostics%divb_flux) &
      call mpih%error_stop(msg=': [mhd].(divb_tol) > 0 monitors the normalised D_flux, max h|D_flux|/max|B| (issue '// &
                               '#68 G1): set [diagnostics].(divb_flux) = .true. (and divergence_control = glm or eglm)')
   if (.not.self%diagnostics%divb_flux) return
   if (.not.has_mixed_glm(self%physics%model) .and. self%physics%model /= MODEL_MHD_EGLM) &
      call mpih%error_stop(msg=': [diagnostics].(divb_flux) needs [mhd].(divergence_control) = glm or eglm: D_flux '// &
                               'is read from the psi face fluxes')
   ! every SELAH form has at least two registers, scratch between steps: any scheme hosts D_flux (#132 rule 3, #128 D1)
   endsubroutine check_divb_flux

   function runtime_amr_forest(self) result(yes)
   !< Return whether this realm regrids during the run: `[amr] frequency > 0` (issue #74).
   class(flume_common_object), intent(in) :: self !< The equation.
   logical                                :: yes  !< True if the realm regrids during the run.

   yes = self%amr%frequency > 0_I4P
   endfunction runtime_amr_forest

   subroutine check_weno_scheme(self)
   !< Refuse the scale-invariant weights on primitive variables (the centred WENO names are refused by `weno_object`
   !< itself, issue #139 D6; the flux splitting calls the upwind kernels only, issue #47): their
   !< descaler is the magnitude of each field, and a velocity or a magnetic field component crossing zero has none of
   !< its own, so the weights would lose accuracy on smooth data (issue #49; the characteristic and conservative variables
   !< take the magnitude of the projected state). Also refuse `teno-6` flux splitting on MHD models (whose split-flux
   !< helpers populate 5 points; MHD `weno-riemann` supports both `teno-5` and `teno-6`, issue #186, 2.3).
   class(flume_common_object), intent(in) :: self !< The equation.

   if (self%weno%weights == WENO_WEIGHTS_SI .and. self%numerics%scheme_space == SCHEME_SPACE_WENO_RIEMANN .and. &
       self%numerics%reconstruction_variables == RECON_PRIMITIVE)                                                &
      call mpih%error_stop(msg=': [weno].(weights)=si is not available with [numerics].(reconstruction_variables)='// &
                               'primitive: use characteristic variables, or the default weights js')
   if ((self%weno%scheme == WENO_TENO_5 .or. self%weno%scheme == WENO_TENO_6) .and. &
       self%numerics%scheme_space == SCHEME_SPACE_WENO .and. .not.is_hydrodynamic(self%physics%model)) &
      call mpih%error_stop(msg=': [weno].(scheme)=teno-5/teno-6 with [numerics].(scheme_space)=weno is '// &
                               'implemented for hydrodynamic Euler models only (issue #186, 2.3); use '//  &
                               'scheme_space = weno-riemann')
   endsubroutine check_weno_scheme

   subroutine initialize_riemann_scheme(self)
   !< Check the Riemann solver against the physical model (`weno-riemann` only, issue #47; low-Mach HLLC variants added
   !< in issue #186, 2.3): the Euler models take `llf`, `hll`, `hllc`, `hllc-thornber`, `hllc-apc`; the MHD models
   !< `llf`, `hll`, `hlld`. Low-Mach `hllc-thornber` and `hllc-apc` scale down HLLC's `O(rho a Delta u)` normal-momentum
   !< dissipation by `z = O(Ma)` and therefore require `reconstruction_variables = primitive` (characteristic projection
   !< couples `O(Ma)` velocity stencil switches into `O(Ma^2)` pressure jumps that standard HLLC cancels acoustically).
   class(flume_common_object), intent(inout) :: self !< The equation.
   logical                                   :: ok   !< Model/solver pair accepted.

   if (self%numerics%scheme_space /= SCHEME_SPACE_WENO_RIEMANN) return
   select case(self%physics%model)
   case(MODEL_EULER, MODEL_EULER_DE, MODEL_EULER_PS, MODEL_EULER_DE_PS, MODEL_EULER_ISO, MODEL_EULER_BARO)
      ok = any(self%numerics%riemann_solver == [character(13) :: RIEMANN_SOLVER_LLF, RIEMANN_SOLVER_HLL,           &
                                                                 RIEMANN_SOLVER_HLLC, RIEMANN_SOLVER_HLLC_THORNBER, &
                                                                 RIEMANN_SOLVER_HLLC_APC])
   case default
      ok = any(self%numerics%riemann_solver == [character(4) :: RIEMANN_SOLVER_LLF, RIEMANN_SOLVER_HLL, RIEMANN_SOLVER_HLLD])
   endselect
   if (.not.ok) call mpih%error_stop(msg=': [numerics].(riemann_solver)='//self%numerics%riemann_solver//' is not '// &
                                         'available for [physics].(physical_model)='//self%physics%physical_model)
   if ((self%numerics%riemann_solver == RIEMANN_SOLVER_HLLC_THORNBER .or. &
        self%numerics%riemann_solver == RIEMANN_SOLVER_HLLC_APC) .and.    &
       self%numerics%reconstruction_variables /= RECON_PRIMITIVE)         &
      call mpih%error_stop(msg=': [numerics].(riemann_solver)='//self%numerics%riemann_solver//' requires '// &
                               '[numerics].(reconstruction_variables)=primitive (characteristic projection '// &
                               'couples O(Ma) velocity jumps into O(Ma^2) pressure, issue #186, 2.3)')
   endsubroutine initialize_riemann_scheme

   subroutine io_initialize(self)
   !< Build the variables names from the physical model (the same predicate that decided nv).
   class(flume_common_object), intent(inout) :: self !< The equation.
   integer(I4P)                              :: v    !< Counter.

   allocate(self%q_name(1:self%physics%nv), self%dq_name(1:self%physics%nv), self%q_aux_name(1:self%physics%nv_aux))
   self%q_name(1) = 'r'
   self%q_name(2) = 'ru'
   self%q_name(3) = 'rv'
   self%q_name(4) = 'rw'
   self%q_name(5) = 'rE'
   self%q_aux_name(1) = 'rho'
   self%q_aux_name(2) = 'u'
   self%q_aux_name(3) = 'v'
   self%q_aux_name(4) = 'w'
   self%q_aux_name(5) = 'p'
   self%q_aux_name(6) = 'T'
   self%q_aux_name(7) = 'H'
   self%q_aux_name(8) = 'a'
   select case(self%physics%model)
   case(MODEL_EULER_DE) ! the advected entropy rho s and its specific value s = p / rho^gamma (issue #91)
      self%q_name(IQ_S) = 'rs'
      self%q_aux_name(IA_S) = 's'
   case(MODEL_EULER_ISO, MODEL_EULER_BARO) ! issue #186, 1.2: optional passive scalars on barotropic/isothermal Euler
      if (self%physics%passive_scalars > 0_I4P) then
         do v=1, NS_MAX
            self%q_name(self%physics%nv-NS_MAX+v) = 'rs'//trim(str(v, .true.))
            self%q_aux_name(self%physics%nv_aux-NS_MAX+v) = 's'//trim(str(v, .true.))
         enddo
      endif
   case(MODEL_EULER_PS, MODEL_EULER_DE_PS) ! the passive scalars rho s_k and their specific values s_k (issue #92)
      if (self%physics%model == MODEL_EULER_DE_PS) then
         self%q_name(IQ_S) = 'rs'
         self%q_aux_name(IA_S) = 's'
      endif
      do v=1, NS_MAX
         self%q_name(self%physics%nv-NS_MAX+v) = 'rs'//trim(str(v, .true.))
         self%q_aux_name(self%physics%nv_aux-NS_MAX+v) = 's'//trim(str(v, .true.))
      enddo
   case(MODEL_MHD, MODEL_MHD_GLM, MODEL_MHD_EGLM, MODEL_MHD_ISO, MODEL_MHD_GLM_ISO, MODEL_MHD_BARO, MODEL_MHD_GLM_BARO)
      self%q_name(6) = 'bx'
      self%q_name(7) = 'by'
      self%q_name(8) = 'bz'
      if (has_mixed_glm(self%physics%model) .or. self%physics%model == MODEL_MHD_EGLM) self%q_name(9) = 'psi'
      ! the auxiliary copies of B share the XH5F file with the conservative bx, by, bz: distinct names
      self%q_aux_name(9)  = 'Bx'
      self%q_aux_name(10) = 'By'
      self%q_aux_name(11) = 'Bz'
   endselect
   do v=1, self%physics%nv
      self%dq_name(v) = 'dq_'//self%q_name(v)%chars()
   enddo
   endsubroutine io_initialize
endmodule adam_flume_common_object
