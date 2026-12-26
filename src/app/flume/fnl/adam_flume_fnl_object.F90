!< ADAM, FLUME FNL (OpenACC / OpenMP offload) backend object.

#include "fundal.H"

module adam_flume_fnl_object
!< ADAM, FLUME FNL (OpenACC / OpenMP offload) backend object.
!<
!< Implements the forest contract on the device. The state lives on the device for the whole run in the transposed
!< layout `(b, i, j, k, v)`; full-field device-to-host copies happen only on save steps. The FNL helpers (field, IB,
!< RK, WENO) are per-realm components initialized after the common initialization from the realm's own objects;
!< the process context (`mpih`, the single handler, and the device binding) is initialized once per process.
!< Space operator: characteristic (or conservative) WENO flux splitting, face fluxes then flux difference (issue #35,
!< section 3.4); the per-face physics is the shared `adam_flume_euler_library`, so only the kernels are FNL-specific.

! ADAM classes, libraries, parameters
use :: adam_flux_register_object, only : face_tangential_ratios, flux_register_object, SEAM_KIND_INTRA_REALM_AMR
use :: adam_flume_cooling_object, only : flume_cooling_object
use :: adam_flume_bc_object,      only : BC_DOUBLE_MACH
use :: adam_flume_parameters,     only : COOLING_NODES_MAX, IQ_BX, IQ_PSI, IQ_R, IQ_RE, IQ_RU, IQ_RV
use :: adam_flume_planetary_library, only : PLANETARY_NCOEF, planetary_metric_point
use :: adam_maps_object,          only : CADENCE_END_OF_STEP, face_axis_sign
use :: adam_parameters,           only : BC_SEAM, FEC_TO_DELTA
use :: adam_realm_object,         only : realm_object, realm_pointer
use :: adam_flume_fnl_forcing_kernels, only : add_wall_mu_t_dev, close_wall_fluxes_dev, overwrite_wall_fluxes_dev, add_uniform_momentum_dev, sum_momentum_dev, &
                                              zero_mu_t_dev
use :: adam_flume_fnl_hybrid_kernels, only : compute_hybrid_sensor_dev, compute_hybrid_sensor_perturbation_dev, &
                                             copy_equilibrium_density_dev, mask_mu_t_dev, overwrite_central_fluxes_dev
use :: adam_flume_fnl_hevi_kernels,   only : hevi_build_equilibrium_dev, hevi_eval_columns_dev, hevi_solve_columns_dev
use :: adam_flume_fnl_polar_diag_kernels, only : add_hevi_storm_heating_dev, polar_diag_dft_dev, &
                                                 polar_diag_eddy_dev, polar_diag_sample_rings_dev
use :: adam_flume_fnl_rsw_kernels,    only : compute_rsw_ec6_face_fluxes_dev
use :: adam_fnl_turbulence_kernels, only : compute_mu_t_sigma_dev, compute_mu_t_vreman_dev, compute_mu_t_wale_dev
use :: adam_turbulence_object,    only : SGS_SIGMA_MODEL, SGS_VREMAN_MODEL, SGS_WALE_MODEL
use :: adam_seam_exchange,        only : seam_fill_all
use :: adam_stepper_object,       only : LAYOUT_V_LAST
! ADAM FNL classes, libraries
use :: adam_fnl_field_kernels,    only : compute_normL2_residuals_dev, pack_blocks_transposed_dev, pack_seam_rows_dev, &
                                         seam_ghosts_to_state_dev, unpack_blocks_transposed_dev, unpack_seam_rows_dev
use :: adam_fnl_field_object,     only : field_fnl_object
use :: adam_fnl_maps_object,      only : maps_fnl_object
use :: adam_fnl_ib_object,        only : ib_fnl_object
use :: adam_fnl_ib_points_object, only : ib_points_fnl_object
! ADAM singleton objects
use :: adam_fnl_device,          only : bind_device
use :: adam_mpih_global,          only : mpih
use :: adam_ib_silw_library,       only : SILW_EXTRAP_HYBRID, SILW_EXTRAP_LINEAR, SILW_EXTRAP_MR_WENO
! FLUME modules
use :: adam_ib_object,                 only : BCS_ISOTHERMAL
use :: adam_flume_fnl_silw_kernels,    only : SILW_LANES, SILW_NSUM, SILW_NWORK, silw_accumulate_dev,                 &
                                         silw_characteristic_dev, silw_close_dev, silw_domain_outflow_dev, silw_sum_dev, &
                                         silw_scatter_dev, silw_wall_extrapolate_dev, silw_wall_mass_dev
use :: adam_flume_common_library,      only : flume_common_object, regrid_phases_t, flume_seam_sync_object,        &
                                              seam_face_cells,                                                         &
                                              REFLUX_POLICY_TROUBLED, IA_R, IA_U, IA_P, FLUX_CORRECTION_SENSOR_TAU,     &
                                              REFLUX_CADENCE_STAGE,                                                     &
                                              seam_weno5_sensor,                                                        &
                                              seam_fine_to_coarse, seam_skin_cell, seam_skin_index,                    &
                                              MODEL_EULER, MODEL_EULER_DE, MODEL_EULER_PS, MODEL_EULER_DE_PS,           &
                                              MODEL_EULER_ISO, MODEL_EULER_BARO,                                         &
                                              is_hydrodynamic, has_inert_energy, has_entropy, MODEL_MHD, MODEL_MHD_EGLM, &
                                              MODEL_MHD_GLM, POSITIVITY_LIMITER_CELL,                                &
                                              MODEL_MHD_ISO, MODEL_MHD_BARO, MODEL_MHD_GLM_ISO, MODEL_MHD_GLM_BARO,     &
                                              has_mixed_glm,                                                            &
                                              RECON_CHARACTERISTIC, RIEMANN_SOLVER_HLL, RIEMANN_SOLVER_HLLC,            &
                                              RIEMANN_SOLVER_HLLC_APC, RIEMANN_SOLVER_HLLC_THORNBER,                    &
                                              RIEMANN_SOLVER_HLLD, RIEMANN_SOLVER_LLF, riemann_hllc_kind,               &
                                              SCHEME_SPACE_WENO, SCHEME_SPACE_WENO_RIEMANN,                             &
                                              POLAR_NEDDY, POLAR_NFLD, POLAR_NSAMP, POLAR_NZM, polar_diag_finalize_zmean
use :: adam_flume_fnl_euler_hll_kernels,  only : &
                                                   add_gravity_edge_correction_euler_hll_dev=>add_gravity_edge_correction_dev, &
                                                   compute_riemann_face_fluxes_euler_hll_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_euler_hllc_kernels, only : &
                                                   add_gravity_edge_correction_euler_hllc_dev=>add_gravity_edge_correction_dev, &
                                                   compute_riemann_face_fluxes_euler_hllc_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_euler_llf_kernels,  only : &
                                                   add_gravity_edge_correction_euler_llf_dev=>add_gravity_edge_correction_dev, &
                                                   compute_riemann_face_fluxes_euler_llf_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_euler_ps_hll_kernels,  only : &
                                                   add_gravity_edge_correction_euler_ps_hll_dev=>add_gravity_edge_correction_dev, &
                                                   compute_riemann_face_fluxes_euler_ps_hll_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_euler_ps_hllc_kernels, only : &
                                                   add_gravity_edge_correction_euler_ps_hllc_dev=>add_gravity_edge_correction_dev, &
                                                   compute_riemann_face_fluxes_euler_ps_hllc_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_euler_ps_llf_kernels,  only : &
                                                   add_gravity_edge_correction_euler_ps_llf_dev=>add_gravity_edge_correction_dev, &
                                                   compute_riemann_face_fluxes_euler_ps_llf_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_euler_de_ps_hll_kernels,  only : &
      add_gravity_edge_correction_euler_de_ps_hll_dev=>add_gravity_edge_correction_dev, &
      compute_riemann_face_fluxes_euler_de_ps_hll_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_euler_de_ps_hllc_kernels, only : &
      add_gravity_edge_correction_euler_de_ps_hllc_dev=>add_gravity_edge_correction_dev, &
      compute_riemann_face_fluxes_euler_de_ps_hllc_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_euler_de_ps_llf_kernels,  only : &
      add_gravity_edge_correction_euler_de_ps_llf_dev=>add_gravity_edge_correction_dev, &
      compute_riemann_face_fluxes_euler_de_ps_llf_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_euler_de_hll_kernels,  only : &
                                                   add_gravity_edge_correction_euler_de_hll_dev=>add_gravity_edge_correction_dev, &
                                                   compute_riemann_face_fluxes_euler_de_hll_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_euler_de_hllc_kernels, only : &
                                                   add_gravity_edge_correction_euler_de_hllc_dev=>add_gravity_edge_correction_dev, &
                                                   compute_riemann_face_fluxes_euler_de_hllc_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_euler_de_llf_kernels,  only : &
                                                   add_gravity_edge_correction_euler_de_llf_dev=>add_gravity_edge_correction_dev, &
                                                   compute_riemann_face_fluxes_euler_de_llf_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_mhd_hll_kernels,          only : &
                                                   add_gravity_edge_correction_mhd_hll_dev=>add_gravity_edge_correction_dev, &
                                                   compute_riemann_face_fluxes_mhd_hll_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_mhd_iso_hll_kernels,          only : &
                                                   add_gravity_edge_correction_mhd_iso_hll_dev=>add_gravity_edge_correction_dev, &
                                                   compute_riemann_face_fluxes_mhd_iso_hll_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_mhd_baro_hll_kernels,          only : &
                                                   add_gravity_edge_correction_mhd_baro_hll_dev=>add_gravity_edge_correction_dev, &
                                                   compute_riemann_face_fluxes_mhd_baro_hll_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_mhd_hlld_kernels,         only : &
                                                   add_gravity_edge_correction_mhd_hlld_dev=>add_gravity_edge_correction_dev, &
                                                   compute_riemann_face_fluxes_mhd_hlld_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_mhd_iso_hlld_kernels,         only : &
                                                   add_gravity_edge_correction_mhd_iso_hlld_dev=>add_gravity_edge_correction_dev, &
                                                   compute_riemann_face_fluxes_mhd_iso_hlld_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_mhd_baro_hlld_kernels,         only : &
                                                   add_gravity_edge_correction_mhd_baro_hlld_dev=>add_gravity_edge_correction_dev, &
                                                   compute_riemann_face_fluxes_mhd_baro_hlld_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_mhd_llf_kernels,          only : &
                                                   add_gravity_edge_correction_mhd_llf_dev=>add_gravity_edge_correction_dev, &
                                                   compute_riemann_face_fluxes_mhd_llf_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_mhd_iso_llf_kernels,          only : &
                                                   add_gravity_edge_correction_mhd_iso_llf_dev=>add_gravity_edge_correction_dev, &
                                                   compute_riemann_face_fluxes_mhd_iso_llf_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_mhd_baro_llf_kernels,          only : &
                                                   add_gravity_edge_correction_mhd_baro_llf_dev=>add_gravity_edge_correction_dev, &
                                                   compute_riemann_face_fluxes_mhd_baro_llf_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_mhd_glm_hll_kernels,      only : &
                                                   add_gravity_edge_correction_mhd_glm_hll_dev=>add_gravity_edge_correction_dev, &
                                                   compute_riemann_face_fluxes_mhd_glm_hll_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_mhd_glm_iso_hll_kernels,      only : &
      add_gravity_edge_correction_mhd_glm_iso_hll_dev=>add_gravity_edge_correction_dev, &
                                                   compute_riemann_face_fluxes_mhd_glm_iso_hll_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_mhd_glm_baro_hll_kernels,      only : &
      add_gravity_edge_correction_mhd_glm_baro_hll_dev=>add_gravity_edge_correction_dev, &
                                                   compute_riemann_face_fluxes_mhd_glm_baro_hll_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_mhd_glm_hlld_kernels,     only : &
                                                   add_gravity_edge_correction_mhd_glm_hlld_dev=>add_gravity_edge_correction_dev, &
                                                   compute_riemann_face_fluxes_mhd_glm_hlld_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_mhd_glm_iso_hlld_kernels,     only : &
      add_gravity_edge_correction_mhd_glm_iso_hlld_dev=>add_gravity_edge_correction_dev, &
                                                   compute_riemann_face_fluxes_mhd_glm_iso_hlld_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_mhd_glm_baro_hlld_kernels,     only : &
      add_gravity_edge_correction_mhd_glm_baro_hlld_dev=>add_gravity_edge_correction_dev, &
      compute_riemann_face_fluxes_mhd_glm_baro_hlld_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_mhd_glm_llf_kernels,      only : &
                                                   add_gravity_edge_correction_mhd_glm_llf_dev=>add_gravity_edge_correction_dev, &
                                                   compute_riemann_face_fluxes_mhd_glm_llf_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_mhd_glm_iso_llf_kernels,      only : &
      add_gravity_edge_correction_mhd_glm_iso_llf_dev=>add_gravity_edge_correction_dev, &
                                                   compute_riemann_face_fluxes_mhd_glm_iso_llf_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_mhd_glm_baro_llf_kernels,      only : &
      add_gravity_edge_correction_mhd_glm_baro_llf_dev=>add_gravity_edge_correction_dev, &
                                                   compute_riemann_face_fluxes_mhd_glm_baro_llf_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_mhd_eglm_hll_kernels,     only : &
                                                   add_gravity_edge_correction_mhd_eglm_hll_dev=>add_gravity_edge_correction_dev, &
                                                   compute_riemann_face_fluxes_mhd_eglm_hll_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_mhd_eglm_hlld_kernels,    only : &
                                                   add_gravity_edge_correction_mhd_eglm_hlld_dev=>add_gravity_edge_correction_dev, &
                                                   compute_riemann_face_fluxes_mhd_eglm_hlld_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_mhd_eglm_llf_kernels,     only : &
                                                   add_gravity_edge_correction_mhd_eglm_llf_dev=>add_gravity_edge_correction_dev, &
                                                   compute_riemann_face_fluxes_mhd_eglm_llf_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_dissipation_kernels, only : add_dissipative_fluxes_o2_dev, add_dissipative_fluxes_o4_dev, &
                                                   add_sgs_fluxes_o2_dev, add_sgs_fluxes_o4_dev, compute_lambda_sgs_dev, &
                                                         compute_sgs_dissipation_dev, &
                                                   compute_turbulence_integrals_dev, &
                                              add_resistive_fluxes_o2_dev, add_resistive_fluxes_o4_dev
use :: adam_flume_eos_tables_library, only : eos_tables_breaks, eos_tables_exponents, eos_tables_k, eos_tables_segments
use :: adam_flume_fnl_euler_iso_kernels, only : blend_inadmissible_ghosts_euler_iso_dev=>blend_inadmissible_ghosts_dev, &
                                              compute_conservation_euler_iso_dev=>compute_conservation_dev,            &
                                              compute_face_fluxes_euler_iso_dev=>compute_face_fluxes_dev,              &
                                              compute_lambda_max_euler_iso_dev=>compute_lambda_max_dev,                &
                                              blend_positivity_fluxes_euler_iso_dev=>blend_positivity_fluxes_dev, &
                                              compute_backbone_fluxes_euler_iso_host=>compute_backbone_fluxes_host, &
                                              compute_seam_positivity_factors_euler_iso_host=>                             &
                                                 compute_seam_positivity_factors_host, &
                                              compute_positivity_factors_euler_iso_dev=>compute_positivity_factors_dev, &
                                              compute_q_aux_euler_iso_dev=>compute_q_aux_dev,                          &
                                              count_nonfinite_euler_iso_dev=>count_nonfinite_dev
use :: adam_flume_fnl_euler_baro_kernels, only : blend_inadmissible_ghosts_euler_baro_dev=>blend_inadmissible_ghosts_dev, &
                                              compute_conservation_euler_baro_dev=>compute_conservation_dev,            &
                                              compute_face_fluxes_euler_baro_dev=>compute_face_fluxes_dev,              &
                                              compute_lambda_max_euler_baro_dev=>compute_lambda_max_dev,                &
                                              blend_positivity_fluxes_euler_baro_dev=>blend_positivity_fluxes_dev, &
                                              compute_backbone_fluxes_euler_baro_host=>compute_backbone_fluxes_host, &
                                              compute_seam_positivity_factors_euler_baro_host=>                             &
                                                 compute_seam_positivity_factors_host, &
                                              compute_positivity_factors_euler_baro_dev=>compute_positivity_factors_dev, &
                                              compute_q_aux_euler_baro_dev=>compute_q_aux_dev,                          &
                                              count_nonfinite_euler_baro_dev=>count_nonfinite_dev
use :: adam_flume_fnl_euler_iso_hll_kernels,  only : &
      compute_riemann_face_fluxes_euler_iso_hll_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_euler_baro_hll_kernels,  only : &
      compute_riemann_face_fluxes_euler_baro_hll_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_euler_iso_hllc_kernels, only : &
      compute_riemann_face_fluxes_euler_iso_hllc_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_euler_baro_hllc_kernels, only : &
      compute_riemann_face_fluxes_euler_baro_hllc_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_euler_iso_llf_kernels,  only : &
      compute_riemann_face_fluxes_euler_iso_llf_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_euler_baro_llf_kernels,  only : &
      compute_riemann_face_fluxes_euler_baro_llf_dev=>compute_riemann_face_fluxes_dev
use :: adam_flume_fnl_euler_kernels,   only : blend_inadmissible_ghosts_euler_dev=>blend_inadmissible_ghosts_dev,      &
                                              blend_positivity_fluxes_euler_dev=>blend_positivity_fluxes_dev,          &
                                              compute_backbone_fluxes_euler_host=>compute_backbone_fluxes_host,        &
                                              compute_seam_positivity_factors_euler_host=>                             &
                                                 compute_seam_positivity_factors_host,                                &
                                              compute_conservation_euler_dev=>compute_conservation_dev,                &
                                              compute_positivity_factors_euler_dev=>compute_positivity_factors_dev,    &
                                              compute_face_fluxes_euler_dev=>compute_face_fluxes_dev,                  &
                                              compute_face_fluxes_hybrid_euler_dev=>compute_face_fluxes_hybrid_dev,    &
                                              add_gravity_edge_correction_euler_dev=>add_gravity_edge_correction_dev,  &
                                              add_gravity_edge_correction_hybrid_euler_dev=>                           &
                                                 add_gravity_edge_correction_hybrid_dev,                               &
                                              compute_lambda_max_euler_dev=>compute_lambda_max_dev,                    &
                                              compute_lambda_max_dissipative_euler_dev=>                               &
                                                 compute_lambda_max_dissipative_dev,                                   &
                                              compute_q_aux_euler_dev=>compute_q_aux_dev,                              &
                                              count_nonfinite_euler_dev=>count_nonfinite_dev
use :: adam_flume_fnl_euler_ps_kernels, only : blend_inadmissible_ghosts_euler_ps_dev=>blend_inadmissible_ghosts_dev,      &
                                              blend_positivity_fluxes_euler_ps_dev=>blend_positivity_fluxes_dev,          &
                                              compute_backbone_fluxes_euler_ps_host=>compute_backbone_fluxes_host,        &
                                              compute_seam_positivity_factors_euler_ps_host=>                             &
                                                 compute_seam_positivity_factors_host,                                &
                                              compute_conservation_euler_ps_dev=>compute_conservation_dev,                &
                                              compute_positivity_factors_euler_ps_dev=>compute_positivity_factors_dev,    &
                                              compute_face_fluxes_euler_ps_dev=>compute_face_fluxes_dev,                  &
                                              add_gravity_edge_correction_euler_ps_dev=>add_gravity_edge_correction_dev,  &
                                              compute_lambda_max_euler_ps_dev=>compute_lambda_max_dev,                    &
                                              compute_lambda_max_dissipative_euler_ps_dev=>                               &
                                                 compute_lambda_max_dissipative_dev,                                   &
                                              compute_q_aux_euler_ps_dev=>compute_q_aux_dev,                              &
                                              count_nonfinite_euler_ps_dev=>count_nonfinite_dev
use :: adam_flume_fnl_euler_de_ps_kernels, only : blend_inadmissible_ghosts_euler_de_ps_dev=>blend_inadmissible_ghosts_dev,      &
                                              blend_positivity_fluxes_euler_de_ps_dev=>blend_positivity_fluxes_dev,          &
                                              compute_backbone_fluxes_euler_de_ps_host=>compute_backbone_fluxes_host,        &
                                              compute_seam_positivity_factors_euler_de_ps_host=>                             &
                                                 compute_seam_positivity_factors_host,                                &
                                              compute_conservation_euler_de_ps_dev=>compute_conservation_dev,                &
                                              compute_positivity_factors_euler_de_ps_dev=>compute_positivity_factors_dev,    &
                                              compute_face_fluxes_euler_de_ps_dev=>compute_face_fluxes_dev,                  &
                                              add_gravity_edge_correction_euler_de_ps_dev=>add_gravity_edge_correction_dev,  &
                                              compute_lambda_max_euler_de_ps_dev=>compute_lambda_max_dev,                    &
                                              compute_lambda_max_dissipative_euler_de_ps_dev=>                               &
                                                 compute_lambda_max_dissipative_dev,                                   &
                                              compute_q_aux_euler_de_ps_dev=>compute_q_aux_dev,                              &
                                              count_nonfinite_euler_de_ps_dev=>count_nonfinite_dev
use :: adam_flume_fnl_euler_de_kernels, only : blend_inadmissible_ghosts_euler_de_dev=>blend_inadmissible_ghosts_dev,      &
                                              blend_positivity_fluxes_euler_de_dev=>blend_positivity_fluxes_dev,          &
                                              compute_backbone_fluxes_euler_de_host=>compute_backbone_fluxes_host,        &
                                              compute_seam_positivity_factors_euler_de_host=>                             &
                                                 compute_seam_positivity_factors_host,                                &
                                              compute_conservation_euler_de_dev=>compute_conservation_dev,                &
                                              compute_positivity_factors_euler_de_dev=>compute_positivity_factors_dev,    &
                                              compute_face_fluxes_euler_de_dev=>compute_face_fluxes_dev,                  &
                                              add_gravity_edge_correction_euler_de_dev=>add_gravity_edge_correction_dev,  &
                                              compute_lambda_max_euler_de_dev=>compute_lambda_max_dev,                    &
                                              compute_lambda_max_dissipative_euler_de_dev=>                               &
                                                 compute_lambda_max_dissipative_dev,                                   &
                                              compute_q_aux_euler_de_dev=>compute_q_aux_dev,                              &
                                              count_nonfinite_euler_de_dev=>count_nonfinite_dev, &
                                              sync_dual_energy_dev
use :: adam_flume_fnl_mhd_kernels,     only : apply_floors_mhd_dev=>apply_floors_dev,                           &
                                              blend_inadmissible_ghosts_mhd_dev=>blend_inadmissible_ghosts_dev,       &
                                              blend_positivity_fluxes_mhd_dev=>blend_positivity_fluxes_dev,           &
                                              compute_backbone_fluxes_mhd_host=>compute_backbone_fluxes_host,         &
                                              compute_seam_positivity_factors_mhd_host=>                              &
                                                 compute_seam_positivity_factors_host,                               &
                                              compute_positivity_factors_mhd_dev=>compute_positivity_factors_dev,     &
                                              compute_divb_norms_mhd_dev=>compute_divb_norms_dev,                     &
                                              compute_conservation_mhd_dev=>compute_conservation_dev,                 &
                                              compute_face_fluxes_mhd_dev=>compute_face_fluxes_dev,                   &
                                              add_gravity_edge_correction_mhd_dev=>add_gravity_edge_correction_dev,   &
                                              compute_lambda_max_mhd_dev=>compute_lambda_max_dev,                     &
                                              compute_lambda_max_dissipative_mhd_dev=>compute_lambda_max_dissipative_dev, &
                                              compute_q_aux_mhd_dev=>compute_q_aux_dev,                               &
                                              count_nonfinite_mhd_dev=>count_nonfinite_dev
use :: adam_flume_fnl_mhd_iso_kernels,     only : apply_floors_mhd_iso_dev=>apply_floors_dev,                           &
                                              blend_inadmissible_ghosts_mhd_iso_dev=>blend_inadmissible_ghosts_dev,       &
                                              blend_positivity_fluxes_mhd_iso_dev=>blend_positivity_fluxes_dev,           &
                                              compute_backbone_fluxes_mhd_iso_host=>compute_backbone_fluxes_host,         &
                                              compute_seam_positivity_factors_mhd_iso_host=>                              &
                                                 compute_seam_positivity_factors_host,                               &
                                              compute_positivity_factors_mhd_iso_dev=>compute_positivity_factors_dev,     &
                                              compute_divb_norms_mhd_iso_dev=>compute_divb_norms_dev,                     &
                                              compute_conservation_mhd_iso_dev=>compute_conservation_dev,                 &
                                              compute_face_fluxes_mhd_iso_dev=>compute_face_fluxes_dev,                   &
                                              add_gravity_edge_correction_mhd_iso_dev=>add_gravity_edge_correction_dev,   &
                                              compute_lambda_max_mhd_iso_dev=>compute_lambda_max_dev,                     &
                                              compute_lambda_max_dissipative_mhd_iso_dev=>compute_lambda_max_dissipative_dev, &
                                              compute_q_aux_mhd_iso_dev=>compute_q_aux_dev,                               &
                                              count_nonfinite_mhd_iso_dev=>count_nonfinite_dev
use :: adam_flume_fnl_mhd_baro_kernels,     only : apply_floors_mhd_baro_dev=>apply_floors_dev,                           &
                                              blend_inadmissible_ghosts_mhd_baro_dev=>blend_inadmissible_ghosts_dev,       &
                                              blend_positivity_fluxes_mhd_baro_dev=>blend_positivity_fluxes_dev,           &
                                              compute_backbone_fluxes_mhd_baro_host=>compute_backbone_fluxes_host,         &
                                              compute_seam_positivity_factors_mhd_baro_host=>                              &
                                                 compute_seam_positivity_factors_host,                               &
                                              compute_positivity_factors_mhd_baro_dev=>compute_positivity_factors_dev,     &
                                              compute_divb_norms_mhd_baro_dev=>compute_divb_norms_dev,                     &
                                              compute_conservation_mhd_baro_dev=>compute_conservation_dev,                 &
                                              compute_face_fluxes_mhd_baro_dev=>compute_face_fluxes_dev,                   &
                                              add_gravity_edge_correction_mhd_baro_dev=>add_gravity_edge_correction_dev,   &
                                              compute_lambda_max_mhd_baro_dev=>compute_lambda_max_dev,                     &
                                              compute_lambda_max_dissipative_mhd_baro_dev=>compute_lambda_max_dissipative_dev, &
                                              compute_q_aux_mhd_baro_dev=>compute_q_aux_dev,                               &
                                              count_nonfinite_mhd_baro_dev=>count_nonfinite_dev
use :: adam_flume_fnl_mhd_eglm_kernels, only : add_eglm_sources_dev, add_eglm_sources_limited_dev,                  &
                                               add_glm_damping_eglm_dev=>add_glm_damping_dev,                         &
                                               blend_inadmissible_ghosts_mhd_eglm_dev=>blend_inadmissible_ghosts_dev, &
                                               blend_positivity_fluxes_mhd_eglm_dev=>blend_positivity_fluxes_dev,     &
                                               compute_backbone_fluxes_mhd_eglm_host=>compute_backbone_fluxes_host,   &
                                               compute_seam_positivity_factors_mhd_eglm_host=>                        &
                                                  compute_seam_positivity_factors_host,                              &
                                               compute_positivity_factors_mhd_eglm_dev=>                              &
                                               compute_positivity_factors_dev,                                        &
                                               apply_floors_mhd_eglm_dev=>apply_floors_dev,                           &
                                               compute_divb_norms_mhd_eglm_dev=>compute_divb_norms_dev,               &
                                               compute_conservation_mhd_eglm_dev=>compute_conservation_dev,           &
                                               compute_face_fluxes_mhd_eglm_dev=>compute_face_fluxes_dev,             &
                                               add_gravity_edge_correction_mhd_eglm_dev=>add_gravity_edge_correction_dev, &
                                               compute_lambda_max_mhd_eglm_dev=>compute_lambda_max_dev,               &
                                               compute_lambda_max_dissipative_mhd_eglm_dev=>compute_lambda_max_dissipative_dev, &
                                               compute_q_aux_mhd_eglm_dev=>compute_q_aux_dev,                         &
                                               compute_speed_max_mhd_eglm_dev=>compute_speed_max_dev,                 &
                                               count_nonfinite_mhd_eglm_dev=>count_nonfinite_dev
use :: adam_flume_fnl_mhd_glm_kernels, only : add_glm_damping_dev, apply_floors_mhd_glm_dev=>apply_floors_dev,  &
                                              blend_inadmissible_ghosts_mhd_glm_dev=>blend_inadmissible_ghosts_dev,   &
                                              compute_divb_norms_mhd_glm_dev=>compute_divb_norms_dev,                 &
                                              compute_conservation_mhd_glm_dev=>compute_conservation_dev,             &
                                              compute_face_fluxes_mhd_glm_dev=>compute_face_fluxes_dev,               &
                                              add_gravity_edge_correction_mhd_glm_dev=>add_gravity_edge_correction_dev, &
                                              compute_lambda_max_mhd_glm_dev=>compute_lambda_max_dev,                 &
                                              compute_lambda_max_dissipative_mhd_glm_dev=>compute_lambda_max_dissipative_dev, &
                                              compute_q_aux_mhd_glm_dev=>compute_q_aux_dev,                           &
                                              compute_speed_max_mhd_glm_dev=>compute_speed_max_dev,                   &
                                              count_nonfinite_mhd_glm_dev=>count_nonfinite_dev
use :: adam_flume_fnl_mhd_glm_iso_kernels, only : apply_floors_mhd_glm_iso_dev=>apply_floors_dev,  &
                                              blend_inadmissible_ghosts_mhd_glm_iso_dev=>blend_inadmissible_ghosts_dev,   &
                                              compute_divb_norms_mhd_glm_iso_dev=>compute_divb_norms_dev,                 &
                                              compute_conservation_mhd_glm_iso_dev=>compute_conservation_dev,             &
                                              compute_face_fluxes_mhd_glm_iso_dev=>compute_face_fluxes_dev,               &
                                              add_gravity_edge_correction_mhd_glm_iso_dev=>add_gravity_edge_correction_dev, &
                                              compute_lambda_max_mhd_glm_iso_dev=>compute_lambda_max_dev,                 &
                                              compute_lambda_max_dissipative_mhd_glm_iso_dev=>compute_lambda_max_dissipative_dev, &
                                              compute_q_aux_mhd_glm_iso_dev=>compute_q_aux_dev,                           &
                                              compute_speed_max_mhd_glm_iso_dev=>compute_speed_max_dev,                   &
                                              count_nonfinite_mhd_glm_iso_dev=>count_nonfinite_dev
use :: adam_flume_fnl_mhd_glm_baro_kernels, only : apply_floors_mhd_glm_baro_dev=>apply_floors_dev,  &
                                              blend_inadmissible_ghosts_mhd_glm_baro_dev=>blend_inadmissible_ghosts_dev,   &
                                              compute_divb_norms_mhd_glm_baro_dev=>compute_divb_norms_dev,                 &
                                              compute_conservation_mhd_glm_baro_dev=>compute_conservation_dev,             &
                                              compute_face_fluxes_mhd_glm_baro_dev=>compute_face_fluxes_dev,               &
                                              add_gravity_edge_correction_mhd_glm_baro_dev=>add_gravity_edge_correction_dev, &
                                              compute_lambda_max_mhd_glm_baro_dev=>compute_lambda_max_dev,                 &
                                              compute_lambda_max_dissipative_mhd_glm_baro_dev=>compute_lambda_max_dissipative_dev, &
                                              compute_q_aux_mhd_glm_baro_dev=>compute_q_aux_dev,                           &
                                              compute_speed_max_mhd_glm_baro_dev=>compute_speed_max_dev,                   &
                                              count_nonfinite_mhd_glm_baro_dev=>count_nonfinite_dev
use :: adam_flume_fnl_kernels,         only : apply_cooling_dev, apply_cooling_entropy_dev,                            &
                                              compute_cooling_time_min_dev,                                            &
                                              apply_reflux_face_dev, compute_dflux_norms_dev, copy_state_dev,          &
                                              compute_flux_difference_dev, compute_flux_difference_ib_dev,             &
                                              add_gravity_sources_dev, add_potential_sources_dev,                      &
                                              add_gravity_limited_correction_dev, clear_inert_energy_dev,              &
                                              compute_gravity_correction_faces_dev, subtract_equilibrium_residual_dev, &
                                              fill_seam_copy_dev, gather_seam_cells_dev,                               &
                                              gather_seam_faces_dev, gather_seam_stencils_dev, pack_seam_skins_dev,    &
                                              pack_density_dev, unpack_potential_dev,                                  &
                                              scatter_seam_cells_dev, scatter_seam_faces_dev,                          &
                                              poison_ghosts_dev, set_boundary_conditions_dev, set_inflow_df_dev,       &
                                              scale_conformal_scalar_fluxes_dev, compute_conformal_flux_difference_dev, &
                                              add_planetary_coriolis_dev, add_planetary_basal_source_dev,              &
                                              add_planetary_sponge_dev, add_hyperviscosity_dev,                        &
                                              apply_planetary_cayley_dev,                                              &
                                              compute_conservation_conformal_dev,                                      &
                                              compute_conservation_inert_scalars_dev, compute_inert_scalars_aux_dev,   &
                                              compute_inert_scalar_fluxes_dev, count_nonfinite_inert_scalars_dev,      &
                                              sanitize_inert_scalar_ghosts_dev
! third party modules
use :: fundal,                    only : dev_alloc, dev_assign_to_device, dev_free, dev_memcpy_from_device,     &
                                         dev_memcpy_to_device, dev_memory_total, mydev
use :: mpi
use :: penf,                      only : I4P, I8P, R8P, str
use :: selah,                     only : OPERATOR_FLOW

implicit none
private
public :: flume_fnl_object

type, extends(flume_common_object) :: flume_fnl_object
   !< FLUME FNL backend object.
   ! FNL helpers
   type(field_fnl_object) :: field_fnl                    !< Field helper (coordinates, maps, ghost exchange).
   type(ib_fnl_object)    :: ib_fnl                       !< Immersed boundary helper.
   type(ib_points_fnl_object) :: ib_points_fnl            !< Device twin of the sharp closure's point sets (#178 4.1).
   real(R8P), pointer :: silw_part_gpu(:,:,:) => null() !< The fill's lane sums [SILW_NSUM, SILW_LANES, ngp] (#178,
                                                        !< the fill's device cost): 6.8 kB per ghost point.
   real(R8P), pointer :: silw_work_gpu(:,:) => null()   !< The fill's finish, its work [SILW_NWORK, ngp] (#178 night
                                                        !< i178-finish-ncu).
   type(maps_fnl_object)  :: ib_maps_fnl                  !< Device copy of ib_maps, the eikonal sweeps' ghost maps (#156 L2).
   integer(I4P)           :: ib_maps_fnl_generation=0_I4P !< The ib_maps build the device copy holds (0: none).
   ! device data
   real(R8P), pointer     :: q_gpu(:,:,:,:,:)=>null()     !< Conservative variables [nb, i, j, k, nv].
   real(R8P), pointer     :: dq_gpu(:,:,:,:,:)=>null()    !< Residuals [nb, i, j, k, nv].
   real(R8P), pointer     :: q_aux_gpu(:,:,:,:,:)=>null() !< Auxiliary variables [nb, i, j, k, nv_aux].
   integer(I4P), pointer  :: hybrid_faces_gpu(:,:)=>null() !< Hybrid scheme: block faces it must not read across [nb, 6].
   integer(I4P), pointer  :: wm_faces_gpu(:,:)=>null()     !< Wall model: block faces [nb, 6].
   integer(I4P), pointer  :: ns_faces_gpu(:,:)=>null()     !< No-slip walls: block faces [nb, 6].
   real(R8P), pointer     :: wm_avg_x_gpu(:,:,:,:,:)=>null() !< Wall model input filter, x faces [nb, 2, nj, nk, 6] (one element without a filter).
   real(R8P), pointer     :: wm_avg_y_gpu(:,:,:,:,:)=>null() !< The same, y faces [nb, ni, 2, nk, 6].
   real(R8P), pointer     :: wm_avg_z_gpu(:,:,:,:,:)=>null() !< The same, z faces [nb, ni, nj, 2, 6].
   real(R8P), pointer     :: psi_gpu(:,:,:,:,:)=>null()   !< Hybrid sensor [nb, i, j, k, 1] (one component, #175 3.2).
   real(R8P), pointer     :: rho_eq_gpu(:,:,:,:,:)=>null() !< Hydrostatic equilibrium density [nb, i, j, k, 1] (#186, 2.2).
   real(R8P), pointer     :: mu_t_gpu(:,:,:,:,:)=>null()  !< Eddy viscosity [nb, i, j, k, 1], with a subgrid-scale model.
   real(R8P), pointer     :: flx_f_gpu(:,:,:,:,:)=>null() !< X-face fluxes [nb, 0:ni, 1:nj, 1:nk, nv].
   real(R8P), pointer     :: fly_f_gpu(:,:,:,:,:)=>null() !< Y-face fluxes [nb, 1:ni, 0:nj, 1:nk, nv].
   real(R8P), pointer     :: flz_f_gpu(:,:,:,:,:)=>null() !< Z-face fluxes [nb, 1:ni, 1:nj, 0:nk, nv].
   real(R8P), pointer     :: gcor_gpu(:,:,:,:,:)=>null()  !< Fourth-order correction of the gravity energy source
                                                          !< (issue #73, M7-G2a) [nb, i, j, k, 1]; zero without gravity.
   real(R8P), pointer     :: phi_grav_gpu(:,:,:,:,:)=>null() !< Gravitational potential (issue #81) [nb, i, j, k, 1]; a
                                                             !< one-element placeholder without a potential.
   real(R8P), pointer     :: dq_e_gpu(:,:,:,:,:)=>null()  !< Residual of the hydrostatic equilibrium (issue #73, M7-G2b)
                                                          !< [nb, i, j, k, nv]; well-balanced only.
   logical                :: equilibrium_stale=.true.     !< dq_e_gpu describes another grid (init, regrid).
   logical                :: equilibrium_computing=.false. !< dq_e_gpu is being computed: no subtraction.
   type(flume_seam_sync_object) :: seam                   !< Per-stage seam flux synchronisation of the limiter (issue #50).
   real(R8P), pointer     :: lam_gpu(:,:,:,:,:)=>null()   !< Positivity limiter cell factors (component 1, q-shaped for
                                                          !< the ghost exchange) [nb, i, j, k, nv]; with the limiter.
   real(R8P), pointer     :: q_inflow_gpu(:,:)=>null()    !< Conservative inflow state of each face [nv, 6].
   real(R8P), pointer     :: hevi_dp_eq_gpu(:,:,:,:)=>null() !< Vertical HEVI face pressure jumps [nb, ni, nj, nk].
   real(R8P), pointer     :: hevi_s_eq_gpu(:,:,:,:)=>null()  !< Vertical HEVI cell momentum defect [nb, ni, nj, nk].
   real(R8P), pointer     :: hevi_t_eq_gpu(:,:,:,:)=>null()  !< Vertical HEVI local equilibrium T [nb, ni, nj, nk].
   integer(I4P), pointer  :: pd_ring_blk_gpu(:,:,:)=>null()  !< Polar diagnostics: unique local block per ring node (#186, 4.1).
   real(R8P), pointer     :: pd_x_pt_gpu(:,:)=>null()        !< Polar diagnostics: ring x coordinates [n_theta, nr].
   real(R8P), pointer     :: pd_y_pt_gpu(:,:)=>null()        !< Polar diagnostics: ring y coordinates [n_theta, nr].
   real(R8P), pointer     :: pd_ct_pt_gpu(:)=>null()         !< Polar diagnostics: chart cos(theta_n) [n_theta].
   real(R8P), pointer     :: pd_st_pt_gpu(:)=>null()         !< Polar diagnostics: chart sin(theta_n) [n_theta].
   real(R8P), pointer     :: pd_z_lev_gpu(:)=>null()         !< Polar diagnostics: vertical planes [nz].
   real(R8P), pointer     :: pd_cos_gpu(:,:)=>null()         !< Polar diagnostics: cos(m lambda_n) [n_theta, 0:m_max].
   real(R8P), pointer     :: pd_sin_gpu(:,:)=>null()         !< Polar diagnostics: sin(m lambda_n) [n_theta, 0:m_max].
   real(R8P), pointer     :: pd_ring_q_gpu(:,:,:,:)=>null()  !< Polar diagnostics: sampled ring values [7, n_theta, nr, nz].
   real(R8P), pointer     :: pd_spec_gpu(:,:,:,:,:)=>null()  !< Polar diagnostics: ring Fourier modes [2, 4, 0:m_max, nr, nz].
   real(R8P), pointer     :: pd_zmean_gpu(:,:,:)=>null()     !< Polar diagnostics: ring zonal means [6, nr, nz].
   real(R8P), pointer     :: pd_eddy_gpu(:,:,:)=>null()      !< Polar diagnostics: ring eddy covariances [7, nr, nz].
   integer(I4P), pointer  :: df_rows_gpu(:,:)=>null()     !< Digital-filter inflow: block and cell of each ghost row [4, rows] (#119).
   real(R8P), pointer     :: df_q_gpu(:,:)=>null()        !< Digital-filter inflow: state of each ghost row [5, rows] (#119).
   integer(I4P), pointer  :: rr_rows_gpu(:,:)=>null()     !< Recycling inflow: block and cell of each ghost row [4, rows] (#121, S5).
   real(R8P), pointer     :: rr_q_gpu(:,:)=>null()        !< Recycling inflow: state of each ghost row [5, rows] (#121, S5).
   real(R8P), pointer     :: wall_sign_gpu(:,:)=>null()   !< Wall mirror sign per variable and direction [nv, 3].
   integer(I4P), pointer  :: divb_seam_gpu(:,:)=>null()   !< Seam faces flags of the div(B) history [nb, 6].
   integer(I4P), pointer  :: bc_rows_gpu(:,:)=>null()     !< BC crown map rows grouped by pass [rows, ngc] (#90 F-A').
   integer(I4P), allocatable :: bc_pass_range(:,:,:)      !< First, last entry of each pass in bc_rows_gpu [2, 3, ngc].
   integer(I4P), allocatable :: skin_faces(:,:)           !< Register faces [3, n]: block, fec, column - 1 (#90 F-B).
   integer(I4P), pointer  :: skin_faces_gpu(:,:)=>null()  !< Device copy of skin_faces.
   real(R8P),    pointer  :: skins_gpu(:,:)=>null()       !< Packed skins of the register faces [nv, columns].
   ! host staging
   real(R8P), allocatable :: buf_5D_R8P(:,:,:,:,:)        !< Transposed copy buffer, extent identical to q_gpu.
   integer(I4P)           :: db5(2,5)=0_I4P               !< Device bounds of the transposed copies.
   integer(I4P)           :: hb5(2,5)=0_I4P               !< Host bounds of the transposed copies.
   ! dispatch
   procedure(compute_residuals_dev_interface), pass(self), pointer :: compute_residuals_dev=>null() !< Space operator.
   procedure(integrate_dev_interface),         pass(self), pointer :: integrate_dev=>null()         !< Time operator.
   contains
      ! public methods
      procedure, pass(self) :: accumulate_seam_fluxes  !< Accumulate the weighted seam face fluxes of one stage.
      procedure, pass(self) :: reflux_stage            !< The per-stage reflux (issue #81, P5c).
      procedure, pass(self) :: flag_troubled_seam_cells !< Flag the troubled seam face cells of one stage (#68 E1).
      procedure, pass(self) :: add_dissipative_fluxes_dev !< Add the dissipative face fluxes on the device (issue #65).
      procedure, pass(self) :: apply_floors            !< Apply the MHD positivity floors of a stage.
      procedure, pass(self) :: allocate_gpu            !< Allocate device data.
      procedure, pass(self) :: check_glm_ch            !< Check the GLM c_h against the fastest wave.
      procedure, pass(self) :: compute_conservation    !< Compute and save the conservation integrals.
      procedure, pass(self) :: compute_divb_history    !< Compute and save the div(B) norms (MHD).
      procedure, pass(self) :: compute_turbulence_history !< Compute and save the turbulence history (issue #119).
      procedure, pass(self) :: compute_polar_diagnostics !< Compute and save in-situ GPU polar FFT/PV/budget (#186, 4.1).
      procedure, pass(self) :: apply_forcing           !< Hold the bulk momentum of a channel (issue #119, T3.1).
      procedure, pass(self) :: update_hybrid_sensor    !< Compute the sensor, single-valued on the ghost cells (issue #119, T2).
      procedure, pass(self) :: overwrite_hybrid_fluxes !< Central flux where the sensor allows it (issue #119, T2).
      procedure, pass(self) :: update_wall_model_faces !< Flag the block faces of the wall model (issue #119, T3.3).
      procedure, pass(self) :: overwrite_wall_model_fluxes !< The wall-face fluxes of the wall model (issue #119, T3.3).
      procedure, pass(self) :: close_noslip_fluxes     !< Close the inviscid fluxes through no-slip wall faces (the #65 mass leak).
      procedure, pass(self) :: update_hybrid_faces     !< Flag the block faces of the sensor (issue #119, T2.4).
      procedure, pass(self) :: compute_mu_t            !< Compute the eddy viscosity of the model (issue #119).
      procedure, pass(self) :: update_sgs_lambda       !< Update the time step limit of the eddy viscosity (issue #119).
      procedure, pass(self) :: compute_dflux_norms     !< Compute the D_flux norms of the committed state (#68 A2).
      procedure, pass(self) :: compute_q_aux           !< Compute the auxiliary variables.
      procedure, pass(self) :: compute_gravity_correction !< Compute the fourth-order gravity energy correction.
      procedure, pass(self) :: refresh_equilibrium_residual !< Recompute the equilibrium residual if stale.
      procedure, pass(self) :: solve_hevi_stage        !< Solve or evaluate the vertical HEVI stage on device (#186).
      procedure, pass(self) :: check_nonfinite         !< Stop on a non-finite committed state.
      procedure, pass(self) :: sync_dual_energy        !< Synchronise the total energy and the entropy (issue #91).
      procedure, pass(self) :: apply_cooling           !< Radiative cooling of the committed state (issue #93).
      procedure, pass(self) :: apply_planetary_cayley  !< Half-step Cayley Coriolis rotation (issue #186).
      procedure, pass(self) :: refresh_sink_accelerations => refresh_sink_accelerations_fnl !< The device potential (#94).
      procedure, pass(self) :: cooling_time_min        !< Shortest cooling time of the committed state (issue #93).
      procedure, pass(self) :: accrete_sinks_gpu       !< Threshold accretion of the committed device state (issue #94).
      procedure, pass(self) :: copy_cpu_gpu            !< Copy state and topology from host to device.
      procedure, pass(self) :: copy_gpu_cpu            !< Copy state from device to host.
      procedure, pass(self) :: wm_filter_to_host       !< Copy the wall-model filter averages from the device to the host arrays (issue #119).
      procedure, pass(self) :: wm_filter_to_device     !< Copy the host wall-model filter averages to the device (issue #119).
      procedure, pass(self) :: inflow_df_to_device     !< Copy the digital-filter inflow ghost rows to the device (issue #119).
      procedure, pass(self) :: inflow_rr_gather        !< Gather the recycling plane's cells from the device (issue #121, S5).
      procedure, pass(self) :: inflow_rr_to_device     !< Copy the recycling inflow ghost rows to the device (issue #121, S5).
      procedure, pass(self) :: wall_history_to_host    !< Copy the state to the host for the wall-model history (issue #119).
      procedure, pass(self) :: copy_phi_gpu            !< Copy the immersed solids distance function to the device.
      procedure, pass(self) :: silw_fill_gpu           !< Fill the ghost points with the sharp closure (#178 4.1).
      procedure, pass(self) :: ib_monitor_stage_gpu    !< Add a stage's fluxes to the monitors (#178 5.1).
      procedure, pass(self) :: ib_monitor_save_gpu     !< The monitors' row from the device state (#178 5.1).
      procedure, pass(self) :: silw_mask_phi           !< The device array of the solid-cell mask (#178 4.1).
      procedure, pass(self) :: silw_mask_slot          !< The slot of the solid-cell mask, 0 without it (#178 4.1).
      procedure, pass(self) :: refresh_potential       !< Set the gravitational potential and copy it to the device.
      procedure, pass(self) :: copy_potential_gpu      !< Copy the gravitational potential to the device.
      procedure, pass(self) :: solve_potential_gpu     !< Solve the self-gravity potential of a device state.
      procedure, pass(self) :: destroy                 !< Free device and host data.
      procedure, pass(self) :: initialize_flume        !< Initialize the FNL backend.
      procedure, pass(self) :: limit_positivity_dev    !< Apply the positivity limiter to the stage face fluxes.
      procedure, pass(self) :: seam_ghosts_to_state    !< Copy the end_of_step seam ghosts into the stage state (#132).
      procedure, pass(self) :: seam_lists              !< Host lists of the seam skin cells and faces (issue #50).
      procedure, pass(self) :: seam_sync_blend_dev     !< Set the seam face fluxes with the seam factors (issue #50).
      procedure, pass(self) :: seam_sync_factors_dev   !< Recompute the seam cells' factors (issue #50).
      procedure, pass(self) :: seam_sync_fluxes_dev    !< Publish the donor states and the fine means (issue #50).
      procedure, pass(self) :: seam_sync_theta_dev     !< Compute the seam factors (issue #50).
      procedure, pass(self) :: save_residuals          !< Save residuals history.
      procedure, pass(self) :: save_simulation_data    !< Save fields, restart and diagnostics on their cadence.
      procedure, pass(self) :: set_boundary_conditions !< Set boundary conditions on the device crown maps.
      procedure, pass(self) :: build_bc_pass_rows      !< Group the BC crown map rows by pass (issue #90).
      procedure, pass(self) :: update_ghost            !< Update ghost cells: local, MPI, boundary conditions.
      ! forest methods
      procedure, pass(self) :: advance_one_step_forest      !< Advance one full step (fast path).
      procedure, pass(self) :: after_topology_build_forest  !< Copy the forest-built seam and BC maps to the device.
      procedure, pass(self) :: apply_reflux_to_stage_forest !< Apply the reflux correction.
      procedure, pass(self) :: begin_stage_forest           !< Begin an integrator stage (staged path).
      procedure, pass(self) :: close_step_forest            !< Close a step (staged path).
      procedure, pass(self) :: compute_local_dt_forest      !< Compute the local stability-limited time step.
      procedure, pass(self) :: end_stage_forest             !< End an integrator stage (staged path).
      procedure, pass(self) :: fill_seam_from_peer_forest   !< Fill inter-realm seam ghosts from a peer.
      procedure, pass(self) :: pack_seam_cells_forest       !< Pack own cells of the cross-rank seam send rows.
      procedure, pass(self) :: unpack_seam_cells_forest     !< Unpack the cross-rank seam receive rows into own ghosts.
      procedure, pass(self) :: finalize_forest              !< Finalize the realm.
      procedure, pass(self) :: finalize_mpi_forest          !< Finalize the FNL MPI handler.
      procedure, pass(self) :: initialize_process_context   !< Initialize the FNL and CPU MPI handlers, once per process.
      procedure, pass(self) :: initialize_app_forest        !< Template hook: the backend.
      procedure, pass(self) :: restart_state_forest         !< Template hook: the state from the restart files.
      procedure, pass(self) :: amr_update_initial_forest    !< Template hook: one initial regrid.
      procedure, pass(self) :: rebalance_initial_forest     !< Template hook: the static rebalance (issue #123).
      procedure, pass(self) :: post_initial_state_forest    !< Template hook: device, ghosts, output files, t0 output.
      procedure, pass(self) :: is_done_forest               !< Return true if the realm is done.
      procedure, pass(self) :: open_step_forest             !< Open a step (staged path).
      procedure, pass(self) :: post_step_forest             !< Post-step IO and diagnostics.
      procedure, pass(self) :: regrid_forest                !< Regrid on the [amr] frequency cadence (issue #74).
      procedure, pass(self) :: regrid_begin_forest          !< Regrid phase: begin (issue #110).
      procedure, pass(self) :: regrid_mark_forest           !< Regrid phase: mark one sweep (issue #110).
      procedure, pass(self) :: regrid_apply_forest          !< Regrid phase: adapt to the tree marks (issue #110).
      procedure, pass(self) :: regrid_end_forest            !< Regrid phase: refresh the new state (issue #110).
      procedure, pass(self) :: stages_per_step_forest       !< Return the integrator stages per step.
endtype flume_fnl_object

abstract interface
   subroutine compute_residuals_dev_interface(self, q_gpu, dq_gpu, s, flux_register)
   !< Compute the residuals on the device, space operator; ghost cells of `q_gpu` are filled inside.
   import :: flume_fnl_object, flux_register_object, I4P, R8P
   class(flume_fnl_object),     intent(inout)           :: self              !< The equation.
   real(R8P),                   intent(inout)           :: q_gpu(1:,         &
                                                                 1-self%ngc:,&
                                                                 1-self%ngc:,&
                                                                 1-self%ngc:,&
                                                                 1:)         !< Conservative variables.
   real(R8P),                   intent(inout)           :: dq_gpu(1:,         &
                                                                  1-self%ngc:,&
                                                                  1-self%ngc:,&
                                                                  1-self%ngc:,&
                                                                  1:)         !< Residuals.
   integer(I4P),                intent(in),    optional :: s                 !< Runge-Kutta stage.
   class(flux_register_object), intent(inout), optional :: flux_register     !< Forest's flux register for reflux.
   endsubroutine compute_residuals_dev_interface

   subroutine integrate_dev_interface(self)
   !< Integrate one time step on the device, time operator.
   import :: flume_fnl_object
   class(flume_fnl_object), intent(inout) :: self !< The equation.
   endsubroutine integrate_dev_interface
endinterface

contains
   ! public methods
   subroutine accumulate_seam_fluxes(self, s, flux_register, weight, with_gravity_work)
   !< Accumulate the seam face fluxes of stage `s`, weighted by its SSP coefficient, into the forest's flux register.
   !<
   !< The register is host-side: the skins of all the seam faces of the rank are packed on the device in one launch and
   !< copied to the host in one transfer, then each is routed by the shared `accumulate_seam_skin`, as on the CPU.
   class(flume_fnl_object),     intent(inout)        :: self          !< The equation.
   integer(I4P),                intent(in)           :: s             !< Runge-Kutta stage.
   class(flux_register_object), intent(inout)        :: flux_register !< Forest's flux register.
   real(R8P),                   intent(in), optional :: weight        !< Weight replacing beta(s) (D_flux, #68 A2).
   logical,                     intent(in), optional :: with_gravity_work !< Add the seam gravity work (default:
                                                                  !< without `weight`; issue #81).
   logical                                           :: gw            !< Add the seam gravity work.
   real(R8P)                                         :: w             !< Accumulation weight.
   real(R8P), allocatable                            :: skins(:,:)    !< Host skins of all the register faces.
   integer(I4P), allocatable                         :: faces(:,:)    !< Register faces [3, n]: block, fec, column - 1.
   integer(I4P)                                      :: b, fec, f, n  !< Block, face, register face counters.
   integer(I4P)                                      :: cells, cols   !< Skin cells of a face, columns of all.
   integer(I4P)                                      :: ierr          !< Error status.

   w = self%ts%stage_weight(s) ; if (present(weight)) w = weight
   gw = .not.present(weight) ; if (present(with_gravity_work)) gw = with_gravity_work
   if (.not.allocated(self%adam%maps%inter_realm_face_register_index)) return
   ! One pack and one copy for all the register faces of the rank (issue #90, F-B), instead of a device allocation, a
   ! launch, a blocking copy and a free per face and stage: the faces, in the block-then-face order of the per-face
   ! loop, are listed with the first column of their skin; the list, its device copy and the device skins persist and
   ! are rebuilt only when the faces change (a regrid, a new topology). The host then routes each face's skin as before.
   n = count(self%adam%maps%inter_realm_face_register_index(1:self%blocks_number,:) /= 0_I4P)
   allocate(faces(3, n)) ; f = 0_I4P ; cols = 0_I4P
   do b=1, self%blocks_number
      do fec=1, 6
         if (self%adam%maps%inter_realm_face_register_index(b, fec) == 0_I4P) cycle
         f = f + 1_I4P
         faces(:, f) = [b, fec, cols]
         cols = cols + skin_cells(fec)
      enddo
   enddo
   if (n == 0_I4P) return
   if (.not.allocated(self%skin_faces)) then
      call update_skin_buffers
   elseif (any(shape(self%skin_faces) /= shape(faces))) then
      call update_skin_buffers
   elseif (any(self%skin_faces /= faces)) then
      call update_skin_buffers
   endif
   call pack_seam_skins_dev(n_faces=n, max_cells=max(self%nj*self%nk, self%ni*self%nk, self%ni*self%nj),         &
                            faces_gpu=self%skin_faces_gpu, ni=self%ni, nj=self%nj, nk=self%nk, nv=self%nv,      &
                            flx_f_gpu=self%flx_f_gpu, fly_f_gpu=self%fly_f_gpu, flz_f_gpu=self%flz_f_gpu,       &
                            skins_gpu=self%skins_gpu)
   allocate(skins(self%nv, cols))
   call dev_memcpy_from_device(dst=skins, src=self%skins_gpu)
   do f=1, n
      b = faces(1, f) ; fec = faces(2, f) ; cells = skin_cells(fec)
      ! the seam gravity work of self-gravity (issue #81, P5b): in the step and stage registers, not in the
      ! one-evaluation D_flux diagnostic
      if (gw) call self%add_seam_gravity_work(flux_register=flux_register, b=b, fec=fec, &
                                              skin=skins(:, faces(3, f)+1:faces(3, f)+cells))
      call self%accumulate_seam_skin(flux_register=flux_register, b=b, fec=fec, weight=w, &
                                     skin=skins(:, faces(3, f)+1:faces(3, f)+cells))
   enddo
   contains
      pure function skin_cells(fec_) result(c)
      !< Skin cells of a face of a block: the two tangential axes.
      integer(I4P), intent(in) :: fec_ !< Face (1..6).
      integer(I4P)             :: c    !< Cells.

      select case(fec_)
      case(1_I4P, 2_I4P)
         c = self%nj * self%nk
      case(3_I4P, 4_I4P)
         c = self%ni * self%nk
      case default
         c = self%ni * self%nj
      endselect
      endfunction skin_cells

      subroutine update_skin_buffers
      !< Store the face list, refresh its device copy and resize the device skins.
      if (associated(self%skin_faces_gpu)) then
         call dev_free(self%skin_faces_gpu, mydev)
         nullify(self%skin_faces_gpu)
      endif
      if (associated(self%skins_gpu)) then
         call dev_free(self%skins_gpu, mydev)
         nullify(self%skins_gpu)
      endif
      self%skin_faces = faces
      call dev_assign_to_device(src=self%skin_faces, dst=self%skin_faces_gpu)
      call dev_alloc(fptr_dev=self%skins_gpu, lbounds=[1,1], ubounds=[self%nv,cols], ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate skins_gpu in accumulate_seam_fluxes')
      endsubroutine update_skin_buffers
   endsubroutine accumulate_seam_fluxes

   subroutine flag_troubled_seam_cells(self, flux_register)
   !< Flag the troubled seam face cells of one stage for the reflux policy `troubled` (issue #68 E1b), the FNL twin of
   !< the CPU flagging: the 6 cells across every owned register face cell (the coarse skin cell, two inside it, three
   !< ghosts outside) are gathered from `q_aux_gpu` to the host (density, velocity, pressure), where the same
   !< `seam_weno5_sensor` and the limiter's host seam factors (issue #50) flag them. Seam cells only: a small gather.
   class(flume_fnl_object),     intent(inout) :: self          !< The equation.
   class(flux_register_object), intent(inout) :: flux_register !< Forest's flux register.
   integer(I4P), allocatable                  :: cell(:,:)     !< Gathered cells (i, j, k, b) [4, 6 n].
   real(R8P),    allocatable                  :: qa(:,:)       !< Gathered auxiliary variables [IA_P, 6 n].
   real(R8P)                                  :: v(1:6)        !< One variable across the face.
   real(R8P)                                  :: r             !< Sensor.
   integer(I4P)                               :: var(1:3)      !< Sensed auxiliary variables.
   integer(I4P)                               :: f, c, n, iv, m !< Counters.
   integer(I4P)                               :: axis, sgn     !< Face normal axis and side.
   integer(I4P)                               :: e(1:3)        !< Outward unit step.
   integer(I4P)                               :: i, j, k       !< Coarse skin cell.
   logical                                    :: blended       !< The limiter's seam factors are available.

   if (.not.allocated(flux_register%face)) return
   m = 0_I4P
   do f=1, flux_register%nfaces
      associate(face=>flux_register%face(f))
      if (face%coarse_realm /= self%realm_index .or. face%coarse_rank /= mpih%myrank) cycle
      if (allocated(face%troubled)) m = m + 6_I4P * face%nface_cells
      endassociate
   enddo
   if (m == 0_I4P) return
   allocate(cell(4,m), qa(IA_P,m))
   m = 0_I4P
   do f=1, flux_register%nfaces
      associate(face=>flux_register%face(f))
      if (face%coarse_realm /= self%realm_index .or. face%coarse_rank /= mpih%myrank) cycle
      if (.not.allocated(face%troubled)) cycle
      call face_axis_sign(face_code=face%coarse_face, axis=axis, sgn=sgn)
      e = 0_I4P ; e(axis) = sgn
      do c=1, face%nface_cells
         call seam_skin_cell(axis=axis, sgn=sgn, ni=self%ni, nj=self%nj, nk=self%nk, c=c, i=i, j=j, k=k)
         do n=1, 6 ! the skin cell is node 3, the first ghost node 4
            m = m + 1_I4P
            cell(:,m) = [i + (n-3)*e(1), j + (n-3)*e(2), k + (n-3)*e(3), face%coarse_block]
         enddo
      enddo
      endassociate
   enddo
   call seam_gather_cells(cells=cell, nv=IA_P, ngc=self%ngc, a_gpu=self%q_aux_gpu, out=qa)
   m = 0_I4P
   do f=1, flux_register%nfaces
      associate(face=>flux_register%face(f))
      if (face%coarse_realm /= self%realm_index .or. face%coarse_rank /= mpih%myrank) cycle
      if (.not.allocated(face%troubled)) cycle
      call face_axis_sign(face_code=face%coarse_face, axis=axis, sgn=sgn)
      var = [IA_R, IA_U + axis - 1_I4P, IA_P]
      blended = .false.
      if (self%numerics%positivity_limiter == POSITIVITY_LIMITER_CELL .and. allocated(self%seam%off) .and. &
          allocated(self%seam%th)) then
         if (f <= size(self%seam%off)) blended = self%seam%off(f) >= 0_I4P
      endif
      do c=1, face%nface_cells
         if (.not.face%troubled(c)) then
            if (blended) face%troubled(c) = self%seam%th(self%seam%off(f) + c) < 1._R8P
         endif
         if (.not.face%troubled(c)) then
            r = 1._R8P
            do iv=1, 3
               v = qa(var(iv), m+1:m+6)
               r = min(r, seam_weno5_sensor(v))
            enddo
            face%troubled(c) = r < FLUX_CORRECTION_SENSOR_TAU
         endif
         m = m + 6_I4P
      enddo
      endassociate
   enddo
   endsubroutine flag_troubled_seam_cells

   subroutine add_dissipative_fluxes_dev(self)
   !< Add the dissipative face fluxes of the active directions to the inviscid ones (issue #65), from the auxiliary
   !< variables of the stage, on the device: the viscous and heat fluxes when a viscosity or a conductivity is on, the Ohmic ones
   !< (MHD) when the resistivity is; the kernel of the order is selected here, never inside the loops.
   class(flume_fnl_object), intent(inout) :: self              !< The equation.
   real(R8P)                              :: tref, suth        !< Reference temperature, Sutherland constant (0: power law).
   real(R8P)                              :: omega_mu, omega_k !< Exponents of the laws.
   procedure(add_dissipative_fluxes_o4_dev), pointer :: add_fluxes  !< Viscous kernel of the order.
   procedure(add_resistive_fluxes_o4_dev),   pointer :: add_ohmic   !< Ohmic kernel of the order.
   procedure(add_sgs_fluxes_o4_dev),      pointer :: add_sgs     !< Subgrid-scale kernel of the order.
   integer(I4P)                           :: d                 !< Direction counter.
   integer(I4P)                           :: e(3)              !< Unit step along `d`.

   call self%physics%dissipation%laws(tref=tref, suth=suth, omega_mu=omega_mu, omega_k=omega_k)
   select case(self%numerics%dissipative_order)
   case(2_I4P)
      add_fluxes => add_dissipative_fluxes_o2_dev
      add_ohmic  => add_resistive_fluxes_o2_dev
   case(4_I4P)
      add_fluxes => add_dissipative_fluxes_o4_dev
      add_ohmic  => add_resistive_fluxes_o4_dev
   case default
      call mpih%error_stop(msg=': no dissipative kernels of order '//trim(str(self%numerics%dissipative_order)))
   endselect
   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, ngc=>self%ngc, nb=>self%blocks_number, dxyz_gpu=>self%field_fnl%dxyz_gpu, &
             mu0=>self%physics%dissipation%mu, k0=>self%physics%dissipation%k, eta=>self%physics%dissipation%eta,   &
             is_null=>self%adam%grid%null_xyz, has_viscous=>self%physics%dissipation%has_viscosity .or.             &
                                                            self%physics%dissipation%has_conduction,                &
             has_ohmic=>self%physics%dissipation%has_resistivity)
   do d=1, 3
      if (is_null(d)) cycle
      e = 0_I4P ; e(d) = 1_I4P
      select case(d)
      case(1)
         if (has_viscous) call add_fluxes(d=d, di=e(1), dj=e(2), dk=e(3), ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, &
                                          mu0=mu0, k0=k0, tref=tref, suth=suth, omega_mu=omega_mu, omega_k=omega_k, dxyz_gpu=dxyz_gpu,     &
                                          is_null=is_null, q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flx_f_gpu)
         if (has_ohmic) call add_ohmic(d=d, di=e(1), dj=e(2), dk=e(3), ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,   &
                                       eta=eta, dxyz_gpu=dxyz_gpu, is_null=is_null, q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flx_f_gpu)
      case(2)
         if (has_viscous) call add_fluxes(d=d, di=e(1), dj=e(2), dk=e(3), ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, &
                                          mu0=mu0, k0=k0, tref=tref, suth=suth, omega_mu=omega_mu, omega_k=omega_k, dxyz_gpu=dxyz_gpu,     &
                                          is_null=is_null, q_aux_gpu=self%q_aux_gpu, fl_gpu=self%fly_f_gpu)
         if (has_ohmic) call add_ohmic(d=d, di=e(1), dj=e(2), dk=e(3), ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,   &
                                       eta=eta, dxyz_gpu=dxyz_gpu, is_null=is_null, q_aux_gpu=self%q_aux_gpu, fl_gpu=self%fly_f_gpu)
      case(3)
         if (has_viscous) call add_fluxes(d=d, di=e(1), dj=e(2), dk=e(3), ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, &
                                          mu0=mu0, k0=k0, tref=tref, suth=suth, omega_mu=omega_mu, omega_k=omega_k, dxyz_gpu=dxyz_gpu,     &
                                          is_null=is_null, q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flz_f_gpu)
         if (has_ohmic) call add_ohmic(d=d, di=e(1), dj=e(2), dk=e(3), ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,   &
                                       eta=eta, dxyz_gpu=dxyz_gpu, is_null=is_null, q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flz_f_gpu)
      endselect
   enddo
   endassociate
   ! issue #119, T1: the fluxes are linear in mu and k, so the subgrid-scale ones add to the molecular ones, in kernels of their own; the wall model's
   ! eddy viscosity below h takes the same path
   if (self%turbulence%is_active .or. self%has_wm_viscosity) then
      call self%compute_mu_t
      select case(self%numerics%dissipative_order)
      case(2_I4P)
         add_sgs => add_sgs_fluxes_o2_dev
      case(4_I4P)
         add_sgs => add_sgs_fluxes_o4_dev
      endselect
      associate(cp_prt=>self%physics%cp / self%turbulence%prandtl_t, ni=>self%ni, nj=>self%nj, nk=>self%nk, ngc=>self%ngc, &
                nb=>self%blocks_number, is_null=>self%adam%grid%null_xyz)
      if (.not.is_null(1)) call add_sgs(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc, &
            blocks_number=nb, &
                                        cp_prt=cp_prt, dxyz_gpu=self%field_fnl%dxyz_gpu, is_null=is_null, &
                                              q_aux_gpu=self%q_aux_gpu, &
                                        mu_t_gpu=self%mu_t_gpu, fl_gpu=self%flx_f_gpu)
      if (.not.is_null(2)) call add_sgs(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc, &
            blocks_number=nb, &
                                        cp_prt=cp_prt, dxyz_gpu=self%field_fnl%dxyz_gpu, is_null=is_null, &
                                              q_aux_gpu=self%q_aux_gpu, &
                                        mu_t_gpu=self%mu_t_gpu, fl_gpu=self%fly_f_gpu)
      if (.not.is_null(3)) call add_sgs(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc, &
            blocks_number=nb, &
                                        cp_prt=cp_prt, dxyz_gpu=self%field_fnl%dxyz_gpu, is_null=is_null, &
                                              q_aux_gpu=self%q_aux_gpu, &
                                        mu_t_gpu=self%mu_t_gpu, fl_gpu=self%flz_f_gpu)
      endassociate
   endif
   if (self%has_wall_model) call self%overwrite_wall_model_fluxes
   endsubroutine add_dissipative_fluxes_dev

   subroutine apply_floors(self, q_gpu)
   !< Apply the MHD positivity floors to the interior of a stage state, before its ghost exchange (issue #41, 3.8).
   !<
   !< Euler has no floors (return before any work). MHD: the floored cells of the stage are logged by rank 0 when any;
   !< a non-positive density or pressure with the floors disabled (both zero) is fatal, reported with the global
   !< minimum density and pressure.
   class(flume_fnl_object), intent(inout) :: self      !< The equation.
   real(R8P),               intent(inout) :: q_gpu(1:,         &
                                                    1-self%ngc:,&
                                                    1-self%ngc:,&
                                                    1-self%ngc:,&
                                                    1:)         !< Conservative variables.
   integer(I4P)                           :: counts(2) !< Floored cells, non-positive cells.
   real(R8P)                              :: mins(2)   !< Minimum density and pressure.

   select case(self%physics%model)
   case(MODEL_EULER)
      return
   case(MODEL_EULER_PS)
      return
   case(MODEL_EULER_DE_PS)
      return
   case(MODEL_EULER_DE)
      return
   case(MODEL_EULER_ISO)
      return
   case(MODEL_EULER_BARO) ! issue #100, P3
      return
   case(MODEL_MHD)
      call apply_floors_mhd_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number,    &
                                gamma=self%physics%gamma, R=self%physics%R, rho_floor=self%physics%mhd%rho_floor,   &
                                p_floor=self%physics%mhd%p_floor, q_gpu=q_gpu,        &
                                floored=counts(1), nonpositive=counts(2), rho_min=mins(1), p_min=mins(2))
   case(MODEL_MHD_ISO) ! issue #100, P5
      return ! no floors: the density is the one positive quantity (no pressure to floor)
   case(MODEL_MHD_BARO) ! issue #100, P5
      return ! no floors: the density is the one positive quantity (no pressure to floor)
   case(MODEL_MHD_GLM)
      call apply_floors_mhd_glm_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                    gamma=self%physics%gamma, R=self%physics%R, rho_floor=self%physics%mhd%rho_floor,   &
                                    p_floor=self%physics%mhd%p_floor, q_gpu=q_gpu,            &
                                    floored=counts(1), nonpositive=counts(2), rho_min=mins(1), p_min=mins(2))
   case(MODEL_MHD_GLM_ISO) ! issue #100, P5
      return ! no floors: the density is the one positive quantity (no pressure to floor)
   case(MODEL_MHD_GLM_BARO) ! issue #100, P5
      return ! no floors: the density is the one positive quantity (no pressure to floor)
   case(MODEL_MHD_EGLM)
      call apply_floors_mhd_eglm_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                    gamma=self%physics%gamma, R=self%physics%R, rho_floor=self%physics%mhd%rho_floor,   &
                                    p_floor=self%physics%mhd%p_floor, q_gpu=q_gpu,            &
                                    floored=counts(1), nonpositive=counts(2), rho_min=mins(1), p_min=mins(2))
   case default
      call mpih%error_stop(msg=': no floors for physical model "'//self%physics%physical_model//'"')
   endselect
   call MPI_ALLREDUCE(MPI_IN_PLACE, counts, 2, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, mins, 2, MPI_REAL8, MPI_MIN, MPI_COMM_WORLD, mpih%error)
   if (counts(2) > 0_I4P .and. .not.(self%physics%mhd%rho_floor > 0._R8P .or. self%physics%mhd%p_floor > 0._R8P)) &
      call mpih%error_stop(msg=': '//trim(str(counts(2)))//' cells with a non-positive density or pressure at step '// &
                               trim(str(self%time%it))//' (min rho '//trim(str(mins(1)))//', min p '//               &
                               trim(str(mins(2)))//'); the [mhd] floors rho_floor, p_floor are disabled')
   if (counts(1) > 0_I4P .and. mpih%myrank == 0) &
      print '(A)', mpih%myrankstr//'MHD floors: '//trim(str(counts(1)))//' cells floored at step '// &
                   trim(str(self%time%it))//' (min rho '//trim(str(mins(1)))//', min p '//trim(str(mins(2)))//')'
   endsubroutine apply_floors

   subroutine allocate_gpu(self)
   !< Allocate device data (every `dev_alloc` checked) and the host staging buffer.
   class(flume_fnl_object), intent(inout) :: self       !< The equation.
   integer(I4P)                           :: ierr       !< Error status.
   integer(I4P)                           :: alloc_stat !< Allocation status.
   character(999)                         :: alloc_msg  !< Allocation error message.

   ! refuse a second call without `destroy` (issue #63): FUNDAL's `dev_alloc` declares its pointer intent(out), so it
   ! cannot see an existing allocation, and a re-entry would leak every device buffer below without a diagnostic
   if (associated(self%q_gpu)) call mpih%error_stop(msg=': flume_fnl_object%allocate_gpu called twice: the '// &
                                                          'device buffers exist (call destroy first; issue #63)')
   associate(nv=>self%physics%nv, nv_aux=>self%physics%nv_aux, nb=>self%nb, ngc=>self%ngc, ni=>self%ni, nj=>self%nj, &
             nk=>self%nk)
   call dev_alloc(fptr_dev=self%q_gpu, ubounds=[nb,ni+ngc,nj+ngc,nk+ngc,nv], lbounds=[1,1-ngc,1-ngc,1-ngc,1], &
                  init_value=0._R8P, ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate q_gpu in flume_fnl_object%allocate_gpu')
   call dev_alloc(fptr_dev=self%dq_gpu, ubounds=[nb,ni+ngc,nj+ngc,nk+ngc,nv], lbounds=[1,1-ngc,1-ngc,1-ngc,1], &
                  init_value=0._R8P, ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate dq_gpu in flume_fnl_object%allocate_gpu')
   call dev_alloc(fptr_dev=self%q_aux_gpu, ubounds=[nb,ni+ngc,nj+ngc,nk+ngc,nv_aux], lbounds=[1,1-ngc,1-ngc,1-ngc,1], &
                  init_value=0._R8P, ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate q_aux_gpu in flume_fnl_object%allocate_gpu')
   if (self%numerics%is_hybrid) then
      ! one component (#175 3.2): the local ghost fill sizes itself on the array, the MPI fill takes v_count = 1
      call dev_alloc(fptr_dev=self%psi_gpu, ubounds=[nb,ni+ngc,nj+ngc,nk+ngc,1], lbounds=[1,1-ngc,1-ngc,1-ngc,1], &
                     init_value=0._R8P, ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate psi_gpu in flume_fnl_object%allocate_gpu')
      if (self%physics%gravity%is_balanced) then
         call dev_alloc(fptr_dev=self%rho_eq_gpu, ubounds=[nb,ni+ngc,nj+ngc,nk+ngc,1], lbounds=[1,1-ngc,1-ngc,1-ngc,1], &
                        init_value=0._R8P, ierr=ierr)
         if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate rho_eq_gpu in flume_fnl_object%allocate_gpu')
      endif
   endif
   if (self%turbulence%is_active .or. self%has_wm_viscosity) then
      call dev_alloc(fptr_dev=self%mu_t_gpu, ubounds=[nb,ni+ngc,nj+ngc,nk+ngc,1], lbounds=[1,1-ngc,1-ngc,1-ngc,1], &
                     init_value=0._R8P, ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate mu_t_gpu in flume_fnl_object%allocate_gpu')
   endif
   call dev_alloc(fptr_dev=self%flx_f_gpu, ubounds=[nb,ni,nj,nk,nv], lbounds=[1,0,1,1,1], init_value=0._R8P, ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate flx_f_gpu in flume_fnl_object%allocate_gpu')
   call dev_alloc(fptr_dev=self%fly_f_gpu, ubounds=[nb,ni,nj,nk,nv], lbounds=[1,1,0,1,1], init_value=0._R8P, ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate fly_f_gpu in flume_fnl_object%allocate_gpu')
   call dev_alloc(fptr_dev=self%flz_f_gpu, ubounds=[nb,ni,nj,nk,nv], lbounds=[1,1,1,0,1], init_value=0._R8P, ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate flz_f_gpu in flume_fnl_object%allocate_gpu')
   call dev_alloc(fptr_dev=self%gcor_gpu, ubounds=[nb,ni+ngc,nj+ngc,nk+ngc,1], lbounds=[1,1-ngc,1-ngc,1-ngc,1], &
                  init_value=0._R8P, ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate gcor_gpu in flume_fnl_object%allocate_gpu')
   if (self%is_equilibrium_balanced()) then
      call dev_alloc(fptr_dev=self%dq_e_gpu, ubounds=[nb,ni+ngc,nj+ngc,nk+ngc,nv], lbounds=[1,1-ngc,1-ngc,1-ngc,1], &
                     init_value=0._R8P, ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate dq_e_gpu in flume_fnl_object%allocate_gpu')
      self%equilibrium_stale = .true.
   endif
   if (self%numerics%positivity_limiter == POSITIVITY_LIMITER_CELL) then
      call dev_alloc(fptr_dev=self%lam_gpu, ubounds=[nb,ni+ngc,nj+ngc,nk+ngc,nv], lbounds=[1,1-ngc,1-ngc,1-ngc,1], &
                     init_value=1._R8P, ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate lam_gpu in flume_fnl_object%allocate_gpu')
   endif
   if (self%physics%hevi%is_active) then
      call dev_alloc(fptr_dev=self%hevi_dp_eq_gpu, ubounds=[nb,ni,nj,nk], lbounds=[1,1,1,1], init_value=0._R8P, ierr=ierr)
      if (ierr == 0_I4P) call dev_alloc(fptr_dev=self%hevi_s_eq_gpu, ubounds=[nb,ni,nj,nk], lbounds=[1,1,1,1], &
                                        init_value=0._R8P, ierr=ierr)
      if (ierr == 0_I4P) call dev_alloc(fptr_dev=self%hevi_t_eq_gpu, ubounds=[nb,ni,nj,nk], lbounds=[1,1,1,1], &
                                        init_value=0._R8P, ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate hevi_*_eq_gpu in flume_fnl_object%allocate_gpu')
   endif
   if (self%polar_diag%is_active) then
      associate(pd=>self%polar_diag)
      call dev_assign_to_device(src=pd%x_pt,  dst=self%pd_x_pt_gpu)
      call dev_assign_to_device(src=pd%y_pt,  dst=self%pd_y_pt_gpu)
      call dev_assign_to_device(src=pd%ct_pt, dst=self%pd_ct_pt_gpu)
      call dev_assign_to_device(src=pd%st_pt, dst=self%pd_st_pt_gpu)
      call dev_assign_to_device(src=pd%z_lev, dst=self%pd_z_lev_gpu)
      call dev_alloc(fptr_dev=self%pd_cos_gpu, ubounds=[pd%n_theta, pd%m_max], lbounds=[1, 0], &
                     init_value=0._R8P, ierr=ierr)
      if (ierr == 0_I4P) call dev_alloc(fptr_dev=self%pd_sin_gpu, ubounds=[pd%n_theta, pd%m_max], lbounds=[1, 0], &
                                        init_value=0._R8P, ierr=ierr)
      if (ierr == 0_I4P) call dev_alloc(fptr_dev=self%pd_ring_blk_gpu, &
                                        ubounds=[pd%n_theta, pd%nr_bins, pd%nz_bins], lbounds=[1, 1, 1], &
                                        init_value=0_I4P, ierr=ierr)
      if (ierr == 0_I4P) call dev_alloc(fptr_dev=self%pd_ring_q_gpu, &
                                        ubounds=[POLAR_NSAMP, pd%n_theta, pd%nr_bins, pd%nz_bins], &
                                        lbounds=[1, 1, 1, 1], init_value=0._R8P, ierr=ierr)
      if (ierr == 0_I4P) call dev_alloc(fptr_dev=self%pd_spec_gpu, &
                                        ubounds=[2, POLAR_NFLD, pd%m_max, pd%nr_bins, pd%nz_bins], &
                                        lbounds=[1, 1, 0, 1, 1], init_value=0._R8P, ierr=ierr)
      if (ierr == 0_I4P) call dev_alloc(fptr_dev=self%pd_zmean_gpu, &
                                        ubounds=[POLAR_NZM, pd%nr_bins, pd%nz_bins], lbounds=[1, 1, 1], &
                                        init_value=0._R8P, ierr=ierr)
      if (ierr == 0_I4P) call dev_alloc(fptr_dev=self%pd_eddy_gpu, &
                                        ubounds=[POLAR_NEDDY, pd%nr_bins, pd%nz_bins], lbounds=[1, 1, 1], &
                                        init_value=0._R8P, ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate pd_*_gpu in flume_fnl_object%allocate_gpu')
      call dev_memcpy_to_device(dst=self%pd_cos_gpu, src=pd%cos_tab)
      call dev_memcpy_to_device(dst=self%pd_sin_gpu, src=pd%sin_tab)
      endassociate
   endif
   call dev_assign_to_device(src=self%bc%q_inflow,  dst=self%q_inflow_gpu)
   call dev_assign_to_device(src=self%bc%wall_sign, dst=self%wall_sign_gpu)
   ! the wall-model input filter (#119): the averages live on the device only (a placeholder of one element per variable without a filter)
   if (self%has_wm_filter) then
      call dev_alloc(fptr_dev=self%wm_avg_x_gpu, ubounds=[nb,2,nj,nk,self%wm_avg_nv], init_value=0._R8P, ierr=ierr)
      if (ierr == 0_I4P) call dev_alloc(fptr_dev=self%wm_avg_y_gpu, ubounds=[nb,ni,2,nk,self%wm_avg_nv], init_value=0._R8P, ierr=ierr)
      if (ierr == 0_I4P) call dev_alloc(fptr_dev=self%wm_avg_z_gpu, ubounds=[nb,ni,nj,2,self%wm_avg_nv], init_value=0._R8P, ierr=ierr)
   else
      call dev_alloc(fptr_dev=self%wm_avg_x_gpu, ubounds=[1,1,1,1,self%wm_avg_nv], init_value=0._R8P, ierr=ierr)
      if (ierr == 0_I4P) call dev_alloc(fptr_dev=self%wm_avg_y_gpu, ubounds=[1,1,1,1,self%wm_avg_nv], init_value=0._R8P, ierr=ierr)
      if (ierr == 0_I4P) call dev_alloc(fptr_dev=self%wm_avg_z_gpu, ubounds=[1,1,1,1,self%wm_avg_nv], init_value=0._R8P, ierr=ierr)
   endif
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate wm_avg_*_gpu in flume_fnl_object%allocate_gpu')
   allocate(self%buf_5D_R8P(1:nb,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:nv), stat=alloc_stat, errmsg=alloc_msg)
   if (alloc_stat /= 0_I4P) call mpih%error_stop(msg=': failed to allocate buf_5D_R8P: '//trim(alloc_msg))
   self%db5(1,:) = [1 , 1-ngc , 1-ngc , 1-ngc , 1 ]
   self%db5(2,:) = [nb, ni+ngc, nj+ngc, nk+ngc, nv]
   self%hb5(1,:) = [1 , 1-ngc , 1-ngc , 1-ngc , 1 ]
   self%hb5(2,:) = [nv, ni+ngc, nj+ngc, nk+ngc, nb]
   endassociate
   endsubroutine allocate_gpu

   subroutine check_nonfinite(self)
   !< Stop the run when the committed state holds a non-finite (NaN or infinite) value (issue #45): a run could otherwise
   !< finish with NaN fields and exit 0. One device pass over the interior cells, the model selected outside the kernels;
   !< the state is copied to the host only to locate a failure.
   class(flume_fnl_object), intent(inout) :: self !< The equation.
   integer(I8P)                           :: n    !< Non-finite values number of this rank.

   select case(self%physics%model)
   case(MODEL_EULER_ISO) ! issue #100
      call count_nonfinite_euler_iso_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                     q_gpu=self%q_gpu, n=n)
      if (self%physics%passive_scalars > 0_I4P) &
         call count_nonfinite_inert_scalars_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                                blocks_number=self%blocks_number, q_gpu=self%q_gpu, n=n)
   case(MODEL_EULER_BARO) ! issue #100, P3
      call count_nonfinite_euler_baro_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                     q_gpu=self%q_gpu, n=n)
      if (self%physics%passive_scalars > 0_I4P) &
         call count_nonfinite_inert_scalars_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                                blocks_number=self%blocks_number, q_gpu=self%q_gpu, n=n)
   case(MODEL_EULER)
      call count_nonfinite_euler_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                     q_gpu=self%q_gpu, n=n)
   case(MODEL_EULER_PS)
      call count_nonfinite_euler_ps_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                     q_gpu=self%q_gpu, n=n)
   case(MODEL_EULER_DE_PS)
      call count_nonfinite_euler_de_ps_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                     q_gpu=self%q_gpu, n=n)
   case(MODEL_EULER_DE)
      call count_nonfinite_euler_de_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                     q_gpu=self%q_gpu, n=n)
   case(MODEL_MHD)
      call count_nonfinite_mhd_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                   q_gpu=self%q_gpu, n=n)
   case(MODEL_MHD_ISO) ! issue #100, P5
      call count_nonfinite_mhd_iso_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                   q_gpu=self%q_gpu, n=n)
   case(MODEL_MHD_BARO) ! issue #100, P5
      call count_nonfinite_mhd_baro_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                   q_gpu=self%q_gpu, n=n)
   case(MODEL_MHD_GLM)
      call count_nonfinite_mhd_glm_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                  &
                                       blocks_number=self%blocks_number, q_gpu=self%q_gpu, n=n)
   case(MODEL_MHD_GLM_ISO) ! issue #100, P5
      call count_nonfinite_mhd_glm_iso_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                  &
                                       blocks_number=self%blocks_number, q_gpu=self%q_gpu, n=n)
   case(MODEL_MHD_GLM_BARO) ! issue #100, P5
      call count_nonfinite_mhd_glm_baro_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                  &
                                       blocks_number=self%blocks_number, q_gpu=self%q_gpu, n=n)
   case(MODEL_MHD_EGLM)
      call count_nonfinite_mhd_eglm_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                  &
                                       blocks_number=self%blocks_number, q_gpu=self%q_gpu, n=n)
   case default
      call mpih%error_stop(msg=': no FNL kernels for physical model "'//self%physics%physical_model//'"')
   endselect
   n = self%nonfinite_total(n_local=n)
   if (n > 0_I8P) then
      call self%copy_gpu_cpu
      call self%stop_nonfinite(n_total=n)
   endif
   endsubroutine check_nonfinite

   subroutine check_glm_ch(self)
   !< Check the GLM cleaning speed against the fastest wave of the committed state (issue #41, section 3.5); a no-op
   !< without GLM.
   class(flume_fnl_object), intent(inout) :: self      !< The equation.
   real(R8P)                              :: speed_max !< Fastest wave speed of this rank.

   select case(self%physics%model)
   case(MODEL_EULER, MODEL_EULER_DE, MODEL_EULER_PS, MODEL_EULER_DE_PS, MODEL_EULER_ISO, MODEL_EULER_BARO, MODEL_MHD, &
        MODEL_MHD_ISO, MODEL_MHD_BARO)
      return
   case(MODEL_MHD_GLM)
      call compute_speed_max_mhd_glm_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                              &
                                         blocks_number=self%blocks_number, gamma=self%physics%gamma, R=self%physics%R, &
                                         is_null=self%adam%grid%null_xyz, q_gpu=self%q_gpu, speed_max=speed_max)
   case(MODEL_MHD_GLM_ISO) ! issue #100, P5
      call compute_speed_max_mhd_glm_iso_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                              &
                                         blocks_number=self%blocks_number, gamma=self%physics%eos_arg, R=self%physics%R, &
                                         is_null=self%adam%grid%null_xyz, q_gpu=self%q_gpu, speed_max=speed_max)
   case(MODEL_MHD_GLM_BARO) ! issue #100, P5
      call compute_speed_max_mhd_glm_baro_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                              &
                                         blocks_number=self%blocks_number, gamma=self%physics%eos_arg, R=self%physics%R, &
                                         is_null=self%adam%grid%null_xyz, q_gpu=self%q_gpu, speed_max=speed_max)
   case(MODEL_MHD_EGLM)
      call compute_speed_max_mhd_eglm_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                              &
                                         blocks_number=self%blocks_number, gamma=self%physics%gamma, R=self%physics%R, &
                                         is_null=self%adam%grid%null_xyz, q_gpu=self%q_gpu, speed_max=speed_max)
   case default
      call mpih%error_stop(msg=': no FNL kernels for physical model "'//self%physics%physical_model//'"')
   endselect
   call self%report_glm_speed(speed_max=speed_max)
   endsubroutine check_glm_ch

   subroutine compute_conservation(self)
   !< Compute the volume integrals of the conservative variables on the device and save them on their cadence; with
   !< self-gravity (issue #81) the row gains `W = 1/2 sum rho Phi dV` and `E + W`, Phi solved from the committed state.
   class(flume_fnl_object), intent(inout) :: self         !< The equation.
   real(R8P), allocatable                 :: integrals(:) !< Volume integrals [nv].
   real(R8P), allocatable                 :: row(:)       !< History row: the integrals, then W and E + W.
   real(R8P), allocatable                 :: factors(:)   !< Output factors of the integrals.
   real(R8P)                              :: w            !< Gravitational energy.

   if (.not.self%time%is_to_save(cadence=self%diagnostics%conservation_history_save)) return
   allocate(integrals(self%physics%nv))
   if (self%physics%planetary%is_conformal) then
      call compute_conservation_conformal_dev(nv=self%physics%nv, ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,   &
                                              blocks_number=self%blocks_number, x0=self%physics%planetary%x0,         &
                                              y0=self%physics%planetary%y0, inv_rmax2=self%physics%planetary%inv_rmax2,&
                                              cm=self%physics%planetary%cm, cdm=self%physics%planetary%cdm,           &
                                              cs=self%physics%planetary%cs, dxyz_gpu=self%field_fnl%dxyz_gpu,         &
                                              x_cell_gpu=self%field_fnl%x_cell_gpu,                                   &
                                              y_cell_gpu=self%field_fnl%y_cell_gpu, q_gpu=self%q_gpu,                 &
                                              integrals=integrals)
   else
   select case(self%physics%model)
   case(MODEL_EULER_ISO) ! issue #100
      call compute_conservation_euler_iso_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                   &
                                          blocks_number=self%blocks_number, dxyz_gpu=self%field_fnl%dxyz_gpu, &
                                          q_gpu=self%q_gpu, integrals=integrals)
      if (self%physics%passive_scalars > 0_I4P) &
         call compute_conservation_inert_scalars_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,               &
                                                     blocks_number=self%blocks_number, dxyz_gpu=self%field_fnl%dxyz_gpu, &
                                                     q_gpu=self%q_gpu, integrals=integrals)
   case(MODEL_EULER_BARO) ! issue #100, P3
      call compute_conservation_euler_baro_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                   &
                                          blocks_number=self%blocks_number, dxyz_gpu=self%field_fnl%dxyz_gpu, &
                                          q_gpu=self%q_gpu, integrals=integrals)
      if (self%physics%passive_scalars > 0_I4P) &
         call compute_conservation_inert_scalars_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,               &
                                                     blocks_number=self%blocks_number, dxyz_gpu=self%field_fnl%dxyz_gpu, &
                                                     q_gpu=self%q_gpu, integrals=integrals)
   case(MODEL_EULER)
      call compute_conservation_euler_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                   &
                                          blocks_number=self%blocks_number, dxyz_gpu=self%field_fnl%dxyz_gpu, &
                                          q_gpu=self%q_gpu, integrals=integrals)
   case(MODEL_EULER_PS)
      call compute_conservation_euler_ps_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                   &
                                          blocks_number=self%blocks_number, dxyz_gpu=self%field_fnl%dxyz_gpu, &
                                          q_gpu=self%q_gpu, integrals=integrals)
   case(MODEL_EULER_DE_PS)
      call compute_conservation_euler_de_ps_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                   &
                                          blocks_number=self%blocks_number, dxyz_gpu=self%field_fnl%dxyz_gpu, &
                                          q_gpu=self%q_gpu, integrals=integrals)
   case(MODEL_EULER_DE)
      call compute_conservation_euler_de_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                   &
                                          blocks_number=self%blocks_number, dxyz_gpu=self%field_fnl%dxyz_gpu, &
                                          q_gpu=self%q_gpu, integrals=integrals)
   case(MODEL_MHD)
      call compute_conservation_mhd_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                   &
                                        blocks_number=self%blocks_number, dxyz_gpu=self%field_fnl%dxyz_gpu, &
                                        q_gpu=self%q_gpu, integrals=integrals)
   case(MODEL_MHD_ISO) ! issue #100, P5
      call compute_conservation_mhd_iso_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                   &
                                        blocks_number=self%blocks_number, dxyz_gpu=self%field_fnl%dxyz_gpu, &
                                        q_gpu=self%q_gpu, integrals=integrals)
   case(MODEL_MHD_BARO) ! issue #100, P5
      call compute_conservation_mhd_baro_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                   &
                                        blocks_number=self%blocks_number, dxyz_gpu=self%field_fnl%dxyz_gpu, &
                                        q_gpu=self%q_gpu, integrals=integrals)
   case(MODEL_MHD_GLM)
      call compute_conservation_mhd_glm_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                   &
                                            blocks_number=self%blocks_number, dxyz_gpu=self%field_fnl%dxyz_gpu, &
                                            q_gpu=self%q_gpu, integrals=integrals)
   case(MODEL_MHD_GLM_ISO) ! issue #100, P5
      call compute_conservation_mhd_glm_iso_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                   &
                                            blocks_number=self%blocks_number, dxyz_gpu=self%field_fnl%dxyz_gpu, &
                                            q_gpu=self%q_gpu, integrals=integrals)
   case(MODEL_MHD_GLM_BARO) ! issue #100, P5
      call compute_conservation_mhd_glm_baro_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                   &
                                            blocks_number=self%blocks_number, dxyz_gpu=self%field_fnl%dxyz_gpu, &
                                            q_gpu=self%q_gpu, integrals=integrals)
   case(MODEL_MHD_EGLM)
      call compute_conservation_mhd_eglm_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                   &
                                            blocks_number=self%blocks_number, dxyz_gpu=self%field_fnl%dxyz_gpu, &
                                            q_gpu=self%q_gpu, integrals=integrals)
   case default
      call mpih%error_stop(msg=': no FNL kernels for physical model "'//self%physics%physical_model//'"')
   endselect
   endif
   call MPI_ALLREDUCE(MPI_IN_PLACE, integrals, size(integrals), MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   factors = self%output_factors(self%q_name) * self%units%length_output()**3
   row = integrals * factors
   if (self%physics%gravity%self_gravity) then
      call self%solve_potential_gpu(q_gpu=self%q_gpu, energy=w)
      w = 0.5_R8P * w
      row = [row, w * factors(IQ_RE), (integrals(IQ_RE) + w) * factors(IQ_RE)]
   endif
   if (self%physics%cooling%is_active) row = [row, self%physics%cooling%radiated * factors(IQ_RE), &
                                              (integrals(IQ_RE) + self%physics%cooling%radiated) * factors(IQ_RE)]
   if (self%sinks%is_active) then ! issue #94: the sinks' mass, momentum and kinetic energy (W above includes them)
      block
         real(R8P) :: sm, sp(3), sk
         call self%sinks%totals(mass=sm, momentum=sp, kinetic=sk)
         row = [row, sm * factors(IQ_R), sp * factors(IQ_RU), sk * factors(IQ_RE)] ! factors: per volume times L0^3
      endblock
      call self%sinks%save_history(it=self%time%it, time=self%time%time*self%units%time_output(),                   &
                                   length=self%units%length_output(), velocity=self%units%variable_output('u'),    &
                                   mass=factors(IQ_R))
   endif
   call self%diagnostics%save_conservation_row(it=self%time%it, time=self%time%time*self%units%time_output(), &
                                               integrals=row)
   endsubroutine compute_conservation

   subroutine apply_forcing(self)
   !< Hold the bulk momentum on the committed state, once per step (see `adam_flume_forcing_object`).
   class(flume_fnl_object), intent(inout) :: self    !< The equation.
   real(R8P)                              :: sums(2) !< Momentum times volume, volume.
   real(R8P)                              :: dm      !< Momentum added.

   if (.not.self%forcing%is_active) return
   call sum_momentum_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, axis=self%forcing%axis, dxyz_gpu=self%field_fnl%dxyz_gpu, q_gpu=self%q_gpu, sums=sums)
   call MPI_ALLREDUCE(MPI_IN_PLACE, sums, 2, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   dm = self%forcing%bulk_momentum - sums(1) / sums(2)
   call add_uniform_momentum_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, axis=self%forcing%axis, dm=dm, q_gpu=self%q_gpu)
   if (self%time%dt > 0._R8P) self%forcing%f = dm / self%time%dt
   if (self%time%is_to_save(cadence=self%diagnostics%conservation_history_save)) &
      call self%forcing%save_row(output_basename=self%io%output_basename, it=self%time%it, &
                                 time=self%time%time*self%units%time_output(), force=self%units%force_density_output(), is_restart=self%io%restart)
   endsubroutine apply_forcing

   subroutine update_hybrid_sensor(self)
   !< Compute the sensor; exchanged where the realm has flagged faces, its ghost cells then exact copies. The sensor has
   !< one component (#175 3.2): the local fill sizes itself on the array, the MPI fill on the state's maps skips the
   !< rows of the other variables (`v_count = 1`; the buffers keep the state's layout until the maps are built per field).
   class(flume_fnl_object), intent(inout) :: self !< The equation.

   if (self%physics%gravity%is_balanced) then
      call compute_hybrid_sensor_perturbation_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                &
                                                  blocks_number=self%blocks_number,                                &
                                                  floor=self%numerics%hybrid_floor,                                &
                                                  jump_max=self%numerics%hybrid_jump,                              &
                                                  dxyz_gpu=self%field_fnl%dxyz_gpu,                                &
                                                  is_null=self%adam%grid%null_xyz, rho_eq_gpu=self%rho_eq_gpu,     &
                                                  q_aux_gpu=self%q_aux_gpu, psi_gpu=self%psi_gpu)
   else
      call compute_hybrid_sensor_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                             &
                                     blocks_number=self%blocks_number, floor=self%numerics%hybrid_floor,           &
                                     jump_max=self%numerics%hybrid_jump, dxyz_gpu=self%field_fnl%dxyz_gpu,         &
                                     is_null=self%adam%grid%null_xyz, q_aux_gpu=self%q_aux_gpu,                    &
                                     psi_gpu=self%psi_gpu)
   endif
   if (self%hybrid_has_faces) then
      call self%field_fnl%update_ghost_local_gpu(q_gpu=self%psi_gpu, seam_guard=.false.)
      call self%field_fnl%update_ghost_mpi_gpu(comm_map_send_ptr_ghost=self%adam%maps%comm_map_send_ptr_ghost, &
                                               comm_map_recv_ptr_ghost=self%adam%maps%comm_map_recv_ptr_ghost, &
                                               q_gpu=self%psi_gpu, seam_guard=.false., v_count=1_I4P)
   endif
   endsubroutine update_hybrid_sensor

   subroutine overwrite_hybrid_fluxes(self)
   !< Replace the WENO flux by the central one where the sensor allows it (issue #119, T2); the sensor is the one
   !< computed before the face kernels of the stage (`update_hybrid_sensor` in `compute_residuals_weno_dev`, #175 3.3).
   class(flume_fnl_object), intent(inout) :: self !< The equation.

   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, ngc=>self%ngc, nb=>self%blocks_number, gamma=>self%physics%gamma, &
             thr=>self%numerics%hybrid_threshold, is_null=>self%adam%grid%null_xyz)
   if (.not.is_null(1)) call overwrite_central_fluxes_dev(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc, &
                                 blocks_number=nb, gamma=gamma, threshold=thr, faces_gpu=self%hybrid_faces_gpu, q_aux_gpu=self%q_aux_gpu, psi_gpu=self%psi_gpu, fl_gpu=self%flx_f_gpu)
   if (.not.is_null(2)) call overwrite_central_fluxes_dev(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc, &
                                 blocks_number=nb, gamma=gamma, threshold=thr, faces_gpu=self%hybrid_faces_gpu, q_aux_gpu=self%q_aux_gpu, psi_gpu=self%psi_gpu, fl_gpu=self%fly_f_gpu)
   if (.not.(is_null(3) .or. self%physics%hevi%is_active)) &
      call overwrite_central_fluxes_dev(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc, &
                                        blocks_number=nb, gamma=gamma, threshold=thr,                        &
                                        faces_gpu=self%hybrid_faces_gpu, q_aux_gpu=self%q_aux_gpu,           &
                                        psi_gpu=self%psi_gpu, fl_gpu=self%flz_f_gpu)
   endassociate
   endsubroutine overwrite_hybrid_fluxes

   subroutine update_wall_model_faces(self)
   !< Flag the block faces of the wall model (issue #119, T3.3), at the start and after each step, so after a regrid.
   class(flume_fnl_object), intent(inout) :: self !< The equation.

   if (.not.(self%has_wall_model .or. self%has_noslip)) return
   call self%set_wall_model_faces
   if (associated(self%wm_faces_gpu)) then
      call dev_free(self%wm_faces_gpu, mydev)
      nullify(self%wm_faces_gpu)
   endif
   if (associated(self%ns_faces_gpu)) then
      call dev_free(self%ns_faces_gpu, mydev)
      nullify(self%ns_faces_gpu)
   endif
   call dev_assign_to_device(src=self%wm_faces, dst=self%wm_faces_gpu)
   if (associated(self%ns_faces_gpu)) then
      call dev_free(self%ns_faces_gpu, mydev)
      nullify(self%ns_faces_gpu)
   endif
   call dev_assign_to_device(src=self%ns_faces, dst=self%ns_faces_gpu)
   endsubroutine update_wall_model_faces

   subroutine close_noslip_fluxes(self)
   !< Zero the inviscid fluxes through no-slip wall faces but the normal momentum, before the dissipative ones are added: the wall is impermeable.
   class(flume_fnl_object), intent(inout) :: self !< The equation.

   if (.not.self%adam%grid%null_xyz(1)) call close_wall_fluxes_dev(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=self%ni, nj=self%nj, nk=self%nk, nv=self%nv, &
        blocks_number=self%blocks_number, faces_gpu=self%ns_faces_gpu, fl_gpu=self%flx_f_gpu)
   if (.not.self%adam%grid%null_xyz(2)) call close_wall_fluxes_dev(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=self%ni, nj=self%nj, nk=self%nk, nv=self%nv, &
        blocks_number=self%blocks_number, faces_gpu=self%ns_faces_gpu, fl_gpu=self%fly_f_gpu)
   if (.not.self%adam%grid%null_xyz(3)) call close_wall_fluxes_dev(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=self%ni, nj=self%nj, nk=self%nk, nv=self%nv, &
        blocks_number=self%blocks_number, faces_gpu=self%ns_faces_gpu, fl_gpu=self%flz_f_gpu)
   endsubroutine close_noslip_fluxes

   subroutine overwrite_wall_model_fluxes(self)
   !< The wall-face fluxes of the wall model, after every other dissipative flux (issue #119, T3.3).
   class(flume_fnl_object), intent(inout) :: self !< The equation.
   real(R8P)                              :: tref, suth, omega_mu, omega_k, mu0 !< Laws.
   logical                                :: commit !< The input filter takes this sample: the first evaluation of a step.
   real(R8P)                              :: tf(6)  !< Filter times: none for the equilibrium residual (a steady state, no history).
   real(R8P)                              :: tp(6)  !< Pressure-gradient filter times: none for the equilibrium residual.

   call self%physics%dissipation%laws(tref=tref, suth=suth, omega_mu=omega_mu, omega_k=omega_k)
   mu0 = self%physics%dissipation%mu
   commit = self%time%it /= self%wm_filter_it .and. .not.self%equilibrium_computing
   tf = merge(0._R8P, self%bc%wm_filter, self%equilibrium_computing)
   tp = merge(0._R8P, self%bc%wm_pg_filter, self%equilibrium_computing)
   if (.not.self%adam%grid%null_xyz(1)) call overwrite_wall_fluxes_dev(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
        blocks_number=self%blocks_number, gamma=self%physics%gamma, R=self%physics%R, pr=self%physics%dissipation%prandtl, mu0=mu0, tref=tref, suth=suth, omega_mu=omega_mu, &
        faces_gpu=self%wm_faces_gpu, tw=self%bc%wall_temperature, hwm=self%bc%wm_height, sl=self%bc%wm_semilocal, &
        tf=tf, dt=self%time%dt, commit=commit, fresh=self%wm_filter_fresh, avg_gpu=self%wm_avg_x_gpu, inv=self%bc%wm_inverse, ue=self%bc%wm_edge_u, te=self%bc%wm_edge_t, pg=self%bc%wm_pressure, yp=self%bc%wm_ypg, cv=self%bc%wm_conv, rsf=self%bc%wm_rstress, tsf=self%bc%wm_ftau, vc=self%bc%wm_vcoupling, tp=tp, is_null=self%adam%grid%null_xyz, dxyz_gpu=self%field_fnl%dxyz_gpu, q_aux_gpu=self%q_aux_gpu, &
        fl_gpu=self%flx_f_gpu)
   if (.not.self%adam%grid%null_xyz(2)) call overwrite_wall_fluxes_dev(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
        blocks_number=self%blocks_number, gamma=self%physics%gamma, R=self%physics%R, pr=self%physics%dissipation%prandtl, mu0=mu0, tref=tref, suth=suth, omega_mu=omega_mu, &
        faces_gpu=self%wm_faces_gpu, tw=self%bc%wall_temperature, hwm=self%bc%wm_height, sl=self%bc%wm_semilocal, &
        tf=tf, dt=self%time%dt, commit=commit, fresh=self%wm_filter_fresh, avg_gpu=self%wm_avg_y_gpu, inv=self%bc%wm_inverse, ue=self%bc%wm_edge_u, te=self%bc%wm_edge_t, pg=self%bc%wm_pressure, yp=self%bc%wm_ypg, cv=self%bc%wm_conv, rsf=self%bc%wm_rstress, tsf=self%bc%wm_ftau, vc=self%bc%wm_vcoupling, tp=tp, is_null=self%adam%grid%null_xyz, dxyz_gpu=self%field_fnl%dxyz_gpu, q_aux_gpu=self%q_aux_gpu, &
        fl_gpu=self%fly_f_gpu)
   if (.not.self%adam%grid%null_xyz(3)) call overwrite_wall_fluxes_dev(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
        blocks_number=self%blocks_number, gamma=self%physics%gamma, R=self%physics%R, pr=self%physics%dissipation%prandtl, mu0=mu0, tref=tref, suth=suth, omega_mu=omega_mu, &
        faces_gpu=self%wm_faces_gpu, tw=self%bc%wall_temperature, hwm=self%bc%wm_height, sl=self%bc%wm_semilocal, &
        tf=tf, dt=self%time%dt, commit=commit, fresh=self%wm_filter_fresh, avg_gpu=self%wm_avg_z_gpu, inv=self%bc%wm_inverse, ue=self%bc%wm_edge_u, te=self%bc%wm_edge_t, pg=self%bc%wm_pressure, yp=self%bc%wm_ypg, cv=self%bc%wm_conv, rsf=self%bc%wm_rstress, tsf=self%bc%wm_ftau, vc=self%bc%wm_vcoupling, tp=tp, is_null=self%adam%grid%null_xyz, dxyz_gpu=self%field_fnl%dxyz_gpu, q_aux_gpu=self%q_aux_gpu, &
        fl_gpu=self%flz_f_gpu)
   if (commit) then
      self%wm_filter_it = self%time%it
      self%wm_filter_fresh = .false.
   endif
   endsubroutine overwrite_wall_model_fluxes

   subroutine update_hybrid_faces(self)
   !< Flag the block faces for the sensor (issue #119, T2.4), at the start and after each step, so after any regrid.
   class(flume_fnl_object), intent(inout) :: self !< The equation.

   if (.not.self%numerics%is_hybrid) return
   call self%set_hybrid_faces
   if (associated(self%hybrid_faces_gpu)) then
      call dev_free(self%hybrid_faces_gpu, mydev)
      nullify(self%hybrid_faces_gpu)
   endif
   call dev_assign_to_device(src=self%hybrid_faces, dst=self%hybrid_faces_gpu)
   endsubroutine update_hybrid_faces

   subroutine compute_mu_t(self)
   !< Compute the eddy viscosity from the auxiliary variables, ghost cells included in them (issue #119, T1): the kernel of the
   !< model is selected here, never inside the loops.
   class(flume_fnl_object), intent(inout) :: self !< The equation.
   integer(I4P)                           :: d    !< Direction counter.
   integer(I4P)                           :: e(3) !< Unit step along `d`.
   real(R8P)                              :: tref, suth, omega_mu, omega_k !< Viscosity and conductivity laws.

   if (.not.self%turbulence%is_active) then ! the wall model's eddy viscosity alone (#119): it raises a zero field
      call zero_mu_t_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, mu_t_gpu=self%mu_t_gpu)
   else
   select case(self%turbulence%model)
   case(SGS_VREMAN_MODEL)
      call compute_mu_t_vreman_dev(ir=IA_R, iu=IA_U, ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
            blocks_number=self%blocks_number, &
                 c=self%turbulence%constant, dxyz_gpu=self%field_fnl%dxyz_gpu, is_null=self%adam%grid%null_xyz, &
                       q_aux_gpu=self%q_aux_gpu, mu_t_gpu=self%mu_t_gpu)
   case(SGS_WALE_MODEL)
      call compute_mu_t_wale_dev(ir=IA_R, iu=IA_U, ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
            blocks_number=self%blocks_number, &
                 c=self%turbulence%constant, dxyz_gpu=self%field_fnl%dxyz_gpu, is_null=self%adam%grid%null_xyz, &
                       q_aux_gpu=self%q_aux_gpu, mu_t_gpu=self%mu_t_gpu)
   case(SGS_SIGMA_MODEL)
      call compute_mu_t_sigma_dev(ir=IA_R, iu=IA_U, ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
            blocks_number=self%blocks_number, &
                 c=self%turbulence%constant, dxyz_gpu=self%field_fnl%dxyz_gpu, is_null=self%adam%grid%null_xyz, &
                       q_aux_gpu=self%q_aux_gpu, mu_t_gpu=self%mu_t_gpu)
   endselect
   ! issue #119, T2.6: no model on flagged cells, so not on every WENO face (next to a flagged cell, on a skin); callers outside the flux path need
   ! the sensor of this state too
   if (self%numerics%is_hybrid) then
      call self%update_hybrid_sensor
      call mask_mu_t_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                         threshold=self%numerics%hybrid_threshold, is_null=self%adam%grid%null_xyz, psi_gpu=self%psi_gpu, mu_t_gpu=self%mu_t_gpu)
   endif
   endif
   ! issue #119: the wall model's eddy viscosity below h, after the hybrid mask (a drained wall cell is often flagged, and it is the one that needs it)
   if (self%has_wm_viscosity) then
      call self%physics%dissipation%laws(tref=tref, suth=suth, omega_mu=omega_mu, omega_k=omega_k)
      do d=1, 3
         if (self%adam%grid%null_xyz(d)) cycle
         e = 0_I4P ; e(d) = 1_I4P
         call add_wall_mu_t_dev(d=d, di=e(1), dj=e(2), dk=e(3), ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                gamma=self%physics%gamma, R=self%physics%R, pr=self%physics%dissipation%prandtl, mu0=self%physics%dissipation%mu, &
                                tref=tref, suth=suth, omega_mu=omega_mu, faces_gpu=self%wm_faces_gpu,                                                          &
                                ev=self%bc%wm_viscosity .and. self%bc%wall_modelled, tw=self%bc%wall_temperature, hwm=self%bc%wm_height,            &
                                sl=self%bc%wm_semilocal, inv=self%bc%wm_inverse, ue=self%bc%wm_edge_u, te=self%bc%wm_edge_t,                       &
                                is_null=self%adam%grid%null_xyz, dxyz_gpu=self%field_fnl%dxyz_gpu, q_aux_gpu=self%q_aux_gpu, mu_t_gpu=self%mu_t_gpu)
      enddo
   endif
   endsubroutine compute_mu_t

   subroutine update_sgs_lambda(self, realm)
   !< Update the local time step limit of the eddy viscosity from the committed state (issue #119, T1): `compute_local_dt_forest`
   !< cannot refresh the ghost cells, and adds this limit to its own, which over-estimates the sum of the two per cell.
   class(flume_fnl_object), intent(inout)                   :: self     !< The equation.
   type(realm_pointer),     intent(inout), optional, target :: realm(:) !< Sibling realms.

   if (.not.(self%turbulence%is_active .or. self%has_wm_viscosity)) return
   call self%update_ghost(q_gpu=self%q_gpu)
   if (present(realm)) call seam_fill_all(self=self, realm=realm)
   call self%compute_q_aux(q_gpu=self%q_gpu)
   call self%compute_mu_t
   call compute_lambda_sgs_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
         blocks_number=self%blocks_number, &
                           factor=max(4._R8P / 3._R8P, self%physics%gamma / self%turbulence%prandtl_t), &
                                 dxyz_gpu=self%field_fnl%dxyz_gpu, &
                           is_null=self%adam%grid%null_xyz, q_aux_gpu=self%q_aux_gpu, mu_t_gpu=self%mu_t_gpu, &
                                 lambda_sgs=self%sgs_lambda)
   ! the largest of all ranks: the cell maxima of the two limits lie in different cells, and their sum must not depend on the partition
   call MPI_ALLREDUCE(MPI_IN_PLACE, self%sgs_lambda, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)
   endsubroutine update_sgs_lambda

   subroutine compute_turbulence_history(self, realm)
   !< Compute and save the turbulence history of the committed state on its cadence (issue #119, T0.1): the ghost cells are
   !< refreshed first and, with sibling realms, the inter-realm seam ghosts are refilled from the peers, as for the div(B)
   !< history; the auxiliary variables are recomputed from them.
   class(flume_fnl_object), intent(inout)                   :: self         !< The equation.
   type(realm_pointer),     intent(inout), optional, target :: realm(:)     !< Sibling realms.
   real(R8P)                                                :: integrals(7) !< Integrals (K, Z, eps_s, eps_d, eps, pd, eps_sgs).
   integer(I4P)                                             :: n            !< Columns.
   real(R8P)                                                :: tref, suth   !< Reference temperature, Sutherland constant (0: power law).
   real(R8P)                                                :: omega_mu     !< Exponent of the law.
   real(R8P)                                                :: omega_k      !< Conductivity exponent (unused).
   real(R8P)                                                :: factors(7)   !< Output factors of the columns.

   if (.not.self%time%is_to_save(cadence=self%diagnostics%turbulence_history_save)) return
   if (self%ngc < 2_I4P) call mpih%error_stop(msg=': the turbulence history stencil needs 2 ghost cells')
   call self%update_ghost(q_gpu=self%q_gpu)
   if (present(realm)) call seam_fill_all(self=self, realm=realm)
   call self%compute_q_aux(q_gpu=self%q_gpu)
   call self%physics%dissipation%laws(tref=tref, suth=suth, omega_mu=omega_mu, omega_k=omega_k)
   call compute_turbulence_integrals_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                    mu0=self%physics%dissipation%mu, tref=tref, suth=suth, omega_mu=omega_mu, &
                                    dxyz_gpu=self%field_fnl%dxyz_gpu, is_null=self%adam%grid%null_xyz, q_aux_gpu=self%q_aux_gpu, &
                                    integrals=integrals(1:6))
   n = 6_I4P
   if (self%turbulence%is_active) then
      n = 7_I4P
      call self%compute_mu_t
      call compute_sgs_dissipation_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
            dxyz_gpu=self%field_fnl%dxyz_gpu, &
                                   is_null=self%adam%grid%null_xyz, q_aux_gpu=self%q_aux_gpu, mu_t_gpu=self%mu_t_gpu, &
                                         eps=integrals(7))
   endif
   call MPI_ALLREDUCE(MPI_IN_PLACE, integrals, n, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   factors = self%units%turbulence_output()
   call self%diagnostics%save_turbulence_row(it=self%time%it, time=self%time%time*self%units%time_output(), &
                                             integrals=integrals(1:n)*factors(1:n))
   endsubroutine compute_turbulence_history

   subroutine compute_polar_diagnostics(self, realm)
   !< Compute and stream in-situ GPU polar azimuthal FFT, dual-frame phase speeds, Ertel PV, and Lorenz energy-budget
   !< CSVs directly from device memory (`q_gpu`) without copying 3-D fields to the host (#186, 4.1).
   class(flume_fnl_object), intent(inout)                   :: self     !< The equation.
   type(realm_pointer),     intent(inout), optional, target :: realm(:) !< Sibling realms.
   real(R8P), allocatable                                   :: spec(:,:,:,:,:), zmean(:,:,:), eddy(:,:,:)
   integer(I4P)                                             :: n_spec, n_zm, n_ed

   if (.not.self%polar_diag%is_active) return
   if (.not.self%time%is_to_save(cadence=self%polar_diag%save_frequency)) return
   call self%update_ghost(q_gpu=self%q_gpu)
   if (present(realm)) call seam_fill_all(self=self, realm=realm)
   associate(pd=>self%polar_diag, p=>self%physics%planetary, f=>self%adam%field, ff=>self%field_fnl)
   if (pd%mapped_build /= self%adam%maps%ghost_maps_build) then
      call pd%rebuild_ring_map(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                               dxyz=f%dxyz, x_cell=f%x_cell, y_cell=f%y_cell, z_cell=f%z_cell,                     &
                               ghost_maps_build=self%adam%maps%ghost_maps_build)
      call dev_memcpy_to_device(dst=self%pd_ring_blk_gpu, src=pd%ring_blk)
   endif
   allocate(spec(2, POLAR_NFLD, 0:pd%m_max, pd%nr_bins, pd%nz_bins), &
            zmean(POLAR_NZM, pd%nr_bins, pd%nz_bins),                &
            eddy(POLAR_NEDDY, pd%nr_bins, pd%nz_bins))
   call polar_diag_sample_rings_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, n_theta=pd%n_theta,             &
                                    nr_bins=pd%nr_bins, nz_bins=pd%nz_bins, is_2d=pd%is_2d, is_rsw=pd%is_rsw,         &
                                    is_conformal=p%is_conformal, hemisphere_sign=p%hemisphere_sign,                   &
                                    gamma=self%physics%gamma, R_gas=self%physics%R, p_ref=pd%p_ref,                   &
                                    x0=p%x0, y0=p%y0, inv_rmax2=p%inv_rmax2, two_omega_sgn=p%two_omega_sgn,           &
                                    cm=p%cm, cdm=p%cdm, cs=p%cs, dxyz_gpu=ff%dxyz_gpu, x_cell_gpu=ff%x_cell_gpu,      &
                                    y_cell_gpu=ff%y_cell_gpu, z_cell_gpu=ff%z_cell_gpu,                               &
                                    ring_blk_gpu=self%pd_ring_blk_gpu, x_pt_gpu=self%pd_x_pt_gpu,                     &
                                    y_pt_gpu=self%pd_y_pt_gpu, ct_pt_gpu=self%pd_ct_pt_gpu,                           &
                                    st_pt_gpu=self%pd_st_pt_gpu, z_lev_gpu=self%pd_z_lev_gpu, q_gpu=self%q_gpu,       &
                                    ring_q_gpu=self%pd_ring_q_gpu)
   call polar_diag_dft_dev(n_theta=pd%n_theta, nr_bins=pd%nr_bins, nz_bins=pd%nz_bins, m_max=pd%m_max,                &
                           cos_tab_gpu=self%pd_cos_gpu, sin_tab_gpu=self%pd_sin_gpu, ring_q_gpu=self%pd_ring_q_gpu,   &
                           spec_gpu=self%pd_spec_gpu, zmean_gpu=self%pd_zmean_gpu)
   call dev_memcpy_from_device(dst=spec,  src=self%pd_spec_gpu)
   call dev_memcpy_from_device(dst=zmean, src=self%pd_zmean_gpu)
   n_spec = 2_I4P * POLAR_NFLD * (pd%m_max + 1_I4P) * pd%nr_bins * pd%nz_bins
   n_zm   = POLAR_NZM * pd%nr_bins * pd%nz_bins
   n_ed   = POLAR_NEDDY * pd%nr_bins * pd%nz_bins
   call MPI_ALLREDUCE(MPI_IN_PLACE, spec,  n_spec, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, zmean, n_zm,   MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call polar_diag_finalize_zmean(nr_bins=pd%nr_bins, nz_bins=pd%nz_bins, zmean=zmean)
   call dev_memcpy_to_device(dst=self%pd_zmean_gpu, src=zmean)
   call polar_diag_eddy_dev(n_theta=pd%n_theta, nr_bins=pd%nr_bins, nz_bins=pd%nz_bins,                               &
                            ring_blk_gpu=self%pd_ring_blk_gpu, ring_q_gpu=self%pd_ring_q_gpu,                         &
                            zmean_gpu=self%pd_zmean_gpu, eddy_gpu=self%pd_eddy_gpu)
   call dev_memcpy_from_device(dst=eddy, src=self%pd_eddy_gpu)
   call MPI_ALLREDUCE(MPI_IN_PLACE, eddy, n_ed, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call pd%process_and_write(it=self%time%it, time=self%time%time, gz_code=self%physics%gravity%g_uniform(3),         &
                             units=self%units, spec_global=spec, zmean_global=zmean, eddy_global=eddy)
   deallocate(spec, zmean, eddy)
   endassociate
   endsubroutine compute_polar_diagnostics

   subroutine compute_divb_history(self, realm)
   !< Compute and save the div(B) norms of the committed state on the diagnostics cadence (issue #41, D-10); a no-op
   !< for Euler. The ghost cells are refreshed first and, with sibling realms, the inter-realm seam ghosts are refilled
   !< from the peers (`update_ghost` does not fill them, issue #31): the stencils of the seam-local cells read them. The
   !< seam faces flags are rebuilt and copied to the device at every call (6 nb integers): at step 0 the forest may not
   !< have registered the seams yet.
   class(flume_fnl_object), intent(inout)                   :: self     !< The equation.
   type(realm_pointer),     intent(inout), optional, target :: realm(:) !< Sibling realms.
   real(R8P)                                                :: norms(8) !< Norms of this rank (4-8: D_flux, #68 A2).

   if (is_hydrodynamic(self%physics%model)) return
   if (.not.self%time%is_to_save(cadence=self%diagnostics%conservation_history_save)) return
   call self%update_ghost(q_gpu=self%q_gpu)
   if (present(realm)) call seam_fill_all(self=self, realm=realm) ! local and cross-rank seam rows (issue #40)
   call self%set_divb_seam
   if (associated(self%divb_seam_gpu)) then
      call dev_free(self%divb_seam_gpu, mydev)
      nullify(self%divb_seam_gpu)
   endif
   call dev_assign_to_device(src=self%divb_seam, dst=self%divb_seam_gpu)
   associate(hs=>self%fdv_half_stencils(1))
   if (hs > min(self%ngc, 3_I4P)) &
      call mpih%error_stop(msg=': the div(B) stencil ([fdv].(fdv_order)) exceeds the ghost cells or sixth order')
   select case(self%physics%model)
   case(MODEL_MHD)
      call compute_divb_norms_mhd_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                              &
                                      blocks_number=self%blocks_number, hs=hs, band=self%ngc,                        &
                                      dxyz_gpu=self%field_fnl%dxyz_gpu, is_null=self%adam%grid%null_xyz,             &
                                      seam_gpu=self%divb_seam_gpu, q_gpu=self%q_gpu, divb_max=norms(1),               &
                                      divb_l1=norms(2), divb_seam_max=norms(3))
   case(MODEL_MHD_ISO) ! issue #100, P5
      call compute_divb_norms_mhd_iso_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                              &
                                      blocks_number=self%blocks_number, hs=hs, band=self%ngc,                        &
                                      dxyz_gpu=self%field_fnl%dxyz_gpu, is_null=self%adam%grid%null_xyz,             &
                                      seam_gpu=self%divb_seam_gpu, q_gpu=self%q_gpu, divb_max=norms(1),               &
                                      divb_l1=norms(2), divb_seam_max=norms(3))
   case(MODEL_MHD_BARO) ! issue #100, P5
      call compute_divb_norms_mhd_baro_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                              &
                                      blocks_number=self%blocks_number, hs=hs, band=self%ngc,                        &
                                      dxyz_gpu=self%field_fnl%dxyz_gpu, is_null=self%adam%grid%null_xyz,             &
                                      seam_gpu=self%divb_seam_gpu, q_gpu=self%q_gpu, divb_max=norms(1),               &
                                      divb_l1=norms(2), divb_seam_max=norms(3))
   case(MODEL_MHD_GLM)
      call compute_divb_norms_mhd_glm_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                          &
                                          blocks_number=self%blocks_number, hs=hs, band=self%ngc,                    &
                                          dxyz_gpu=self%field_fnl%dxyz_gpu, is_null=self%adam%grid%null_xyz,         &
                                          seam_gpu=self%divb_seam_gpu, q_gpu=self%q_gpu, divb_max=norms(1),           &
                                          divb_l1=norms(2), divb_seam_max=norms(3))
   case(MODEL_MHD_GLM_ISO) ! issue #100, P5
      call compute_divb_norms_mhd_glm_iso_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                          &
                                          blocks_number=self%blocks_number, hs=hs, band=self%ngc,                    &
                                          dxyz_gpu=self%field_fnl%dxyz_gpu, is_null=self%adam%grid%null_xyz,         &
                                          seam_gpu=self%divb_seam_gpu, q_gpu=self%q_gpu, divb_max=norms(1),           &
                                          divb_l1=norms(2), divb_seam_max=norms(3))
   case(MODEL_MHD_GLM_BARO) ! issue #100, P5
      call compute_divb_norms_mhd_glm_baro_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                          &
                                          blocks_number=self%blocks_number, hs=hs, band=self%ngc,                    &
                                          dxyz_gpu=self%field_fnl%dxyz_gpu, is_null=self%adam%grid%null_xyz,         &
                                          seam_gpu=self%divb_seam_gpu, q_gpu=self%q_gpu, divb_max=norms(1),           &
                                          divb_l1=norms(2), divb_seam_max=norms(3))
   case(MODEL_MHD_EGLM)
      call compute_divb_norms_mhd_eglm_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                          &
                                          blocks_number=self%blocks_number, hs=hs, band=self%ngc,                    &
                                          dxyz_gpu=self%field_fnl%dxyz_gpu, is_null=self%adam%grid%null_xyz,         &
                                          seam_gpu=self%divb_seam_gpu, q_gpu=self%q_gpu, divb_max=norms(1),           &
                                          divb_l1=norms(2), divb_seam_max=norms(3))
   case default
      call mpih%error_stop(msg=': no FNL kernels for physical model "'//self%physics%physical_model//'"')
   endselect
   endassociate
   if (self%diagnostics%divb_flux) then
      call self%compute_dflux_norms(norms=norms(4:8))
      call self%report_divb(norms=norms)
   else
      call self%report_divb(norms=norms(1:3))
   endif
   endsubroutine compute_divb_history

   subroutine compute_dflux_norms(self, norms)
   !< Compute the D_flux norms of the committed state (issue #68 A2), the device twin of the CPU procedure: the
   !< committed state is copied into the idle first RK stage buffer and its residual evaluated into the second, the
   !< seam face fluxes accumulated with weight 1 into the realm's copy of the forest's flux register (host side) and
   !< completed across the ranks; the reflux correction of the coarse skin cells of the intra-realm 2:1 faces this rank
   !< owns is built on the host over the blocks in use and copied to the device, where `compute_dflux_norms_dev` reduces
   !< the norms. The caller has refreshed the ghost cells of `q_gpu` and copied the seam faces flags to the device.
   class(flume_fnl_object), intent(inout) :: self                    !< The equation.
   real(R8P),               intent(out)   :: norms(5)                !< The five norms of this rank.
   real(R8P), allocatable                 :: corr(:,:,:,:)           !< Reflux correction, host [nb_used, ni, nj, nk].
   real(R8P), pointer                     :: corr_gpu(:,:,:,:)       !< Reflux correction, device.
   real(R8P)                              :: scale                   !< psi flux per unit B_n (c_h^2 or c_h).
   integer(I4P)                           :: f, c, axis, sgn         !< Register face, skin cell, face axis and side.
   integer(I4P)                           :: i, j, k                 !< Skin cell indexes.
   integer(I4P)                           :: ierr                    !< Error status.
   real(R8P), pointer                     :: q_s(:,:,:,:,:)          !< Copy of the committed state (scratch register).
   real(R8P), pointer                     :: dq_s(:,:,:,:,:)         !< Its residual (scratch register).

   norms = 0._R8P
   if (self%blocks_number < 1_I4P) return
   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, nb=>self%blocks_number, reg=>self%flux_register_copy)
   ! the stepper's registers 1 and 2, scratch between steps (#132 rule 3)
   q_s => self%ts%scratch(1_I4P)
   dq_s => self%ts%scratch(2_I4P)
   call copy_state_dev(ni=ni, nj=nj, nk=nk, ngc=self%ngc, nv=self%nv, blocks_number=nb, src_gpu=self%q_gpu, dst_gpu=q_s)
   call reg%reset
   call self%compute_residuals_dev(q_gpu=q_s, dq_gpu=dq_s, flux_register=reg)
   if (self%numerics%reflux .and. reg%nfaces > 0_I4P) then
      call self%accumulate_seam_fluxes(s=1_I4P, flux_register=reg, weight=1._R8P)
      if (self%numerics%reflux_policy == REFLUX_POLICY_TROUBLED) call self%flag_troubled_seam_cells(flux_register=reg)
      call reg%reduce_fine_sums
   endif
   allocate(corr(nb,ni,nj,nk))
   corr = 0._R8P
   if (self%numerics%reflux .and. allocated(reg%face)) then
      do f=1, reg%nfaces
         associate(face=>reg%face(f))
         if (face%seam_kind /= SEAM_KIND_INTRA_REALM_AMR) cycle
         if (face%coarse_realm /= self%realm_index .or. face%coarse_rank /= mpih%myrank) cycle
         if (.not.(allocated(face%F_coarse) .and. allocated(face%F_fine_sum))) cycle
         call face_axis_sign(face_code=face%coarse_face, axis=axis, sgn=sgn)
         do c=1, face%nface_cells
            if (self%numerics%reflux_policy == REFLUX_POLICY_TROUBLED) then
               if (.not.face%troubled(c)) cycle ! the policy leaves this cell's flux mismatch in place (#68 E1)
            endif
            call seam_skin_cell(axis=axis, sgn=sgn, ni=ni, nj=nj, nk=nk, c=c, i=i, j=j, k=k)
            corr(face%coarse_block,i,j,k) = corr(face%coarse_block,i,j,k) +                                       &
                                            real(sgn, R8P) / self%adam%field%dxyz(axis,face%coarse_block) *       &
                                            (face%F_coarse(IQ_PSI,c,1) - face%F_fine_sum(IQ_PSI,c,1))
         enddo
         endassociate
      enddo
   endif
   call dev_alloc(fptr_dev=corr_gpu, lbounds=[1,1,1,1], ubounds=[nb,ni,nj,nk], ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate corr_gpu in compute_dflux_norms')
   call dev_memcpy_to_device(dst=corr_gpu, src=corr)
   scale = merge(self%physics%mhd%glm_ch**2, self%physics%mhd%glm_ch, has_mixed_glm(self%physics%model))
   call compute_dflux_norms_dev(ni=ni, nj=nj, nk=nk, ngc=self%ngc, blocks_number=nb, band=self%ngc, ipsi=IQ_PSI,     &
                                ibx=IQ_BX, scale=scale, dxyz_gpu=self%field_fnl%dxyz_gpu,                          &
                                is_null=self%adam%grid%null_xyz, seam_gpu=self%divb_seam_gpu, flx_gpu=self%flx_f_gpu,  &
                                fly_gpu=self%fly_f_gpu, flz_gpu=self%flz_f_gpu, corr_gpu=corr_gpu, q_gpu=self%q_gpu,   &
                                dflux_max=norms(1), dflux_l1=norms(2), dflux_seam_max=norms(3), h_dflux_max=norms(4), &
                                b_max=norms(5))
   call dev_free(corr_gpu, mydev)
   endassociate
   endsubroutine compute_dflux_norms

   subroutine compute_q_aux(self, q_gpu)
   !< Compute the auxiliary variables on the device, ghost cells included.
   class(flume_fnl_object), intent(inout) :: self              !< The equation.
   real(R8P),               intent(in)    :: q_gpu(1:,         &
                                                   1-self%ngc:,&
                                                   1-self%ngc:,&
                                                   1-self%ngc:,&
                                                   1:)         !< Conservative variables.

   select case(self%physics%model)
   case(MODEL_EULER_ISO) ! issue #100: the EOS parameter is c0^2
      call compute_q_aux_euler_iso_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                   gamma=self%physics%eos_arg, R=self%physics%R, q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu)
      if (self%physics%passive_scalars > 0_I4P) &
         call compute_inert_scalars_aux_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                            blocks_number=self%blocks_number, q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu)
   case(MODEL_EULER_BARO) ! issue #100, P3: the EOS parameter is the table id
      call compute_q_aux_euler_baro_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                   gamma=self%physics%eos_arg, R=self%physics%R, q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu)
      if (self%physics%passive_scalars > 0_I4P) &
         call compute_inert_scalars_aux_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                            blocks_number=self%blocks_number, q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu)
   case(MODEL_EULER)
      call compute_q_aux_euler_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                   gamma=self%physics%gamma, R=self%physics%R, q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu)
   case(MODEL_EULER_PS)
      call compute_q_aux_euler_ps_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                   gamma=self%physics%gamma, R=self%physics%R, q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu)
   case(MODEL_EULER_DE_PS)
      call compute_q_aux_euler_de_ps_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                   gamma=self%physics%gamma, R=self%physics%R, q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu)
   case(MODEL_EULER_DE)
      call compute_q_aux_euler_de_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                   gamma=self%physics%gamma, R=self%physics%R, q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu)
   case(MODEL_MHD)
      call compute_q_aux_mhd_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                 gamma=self%physics%gamma, R=self%physics%R, q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu)
   case(MODEL_MHD_ISO) ! issue #100, P5
      call compute_q_aux_mhd_iso_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                 gamma=self%physics%eos_arg, R=self%physics%R, q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu)
   case(MODEL_MHD_BARO) ! issue #100, P5
      call compute_q_aux_mhd_baro_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                 gamma=self%physics%eos_arg, R=self%physics%R, q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu)
   case(MODEL_MHD_GLM)
      call compute_q_aux_mhd_glm_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                           &
                                     blocks_number=self%blocks_number, gamma=self%physics%gamma, R=self%physics%R, &
                                     q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu)
   case(MODEL_MHD_GLM_ISO) ! issue #100, P5
      call compute_q_aux_mhd_glm_iso_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                           &
                                     blocks_number=self%blocks_number, gamma=self%physics%eos_arg, R=self%physics%R, &
                                     q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu)
   case(MODEL_MHD_GLM_BARO) ! issue #100, P5
      call compute_q_aux_mhd_glm_baro_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                           &
                                     blocks_number=self%blocks_number, gamma=self%physics%eos_arg, R=self%physics%R, &
                                     q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu)
   case(MODEL_MHD_EGLM)
      call compute_q_aux_mhd_eglm_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                           &
                                     blocks_number=self%blocks_number, gamma=self%physics%gamma, R=self%physics%R, &
                                     q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu)
   case default
      call mpih%error_stop(msg=': no FNL kernels for physical model "'//self%physics%physical_model//'"')
   endselect
   endsubroutine compute_q_aux

   subroutine copy_cpu_gpu(self, verbose, bounded)
   !< Copy state and topology (coordinates, maps) from host to device.
   !<
   !< `bounded` (the runtime regrid, issue #75) copies the state of the blocks in use only: the device blocks beyond
   !< `blocks_number` hold nothing the scheme reads. Otherwise the whole block capacity `nb` is copied (initialization:
   !< it also gives the unused device blocks finite values).
   class(flume_fnl_object), intent(inout)        :: self     !< The equation.
   logical,                 intent(in), optional :: verbose  !< Trigger verbose output.
   logical,                 intent(in), optional :: bounded  !< Copy the blocks in use only.
   logical                                       :: bounded_ !< Copy the blocks in use only, local variable.

   bounded_ = .false. ; if (present(bounded)) bounded_ = bounded
   if (bounded_) then
      call copy_blocks_transposed(blocks_number=self%blocks_number, ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                  nv=self%nv, a=self%q, a_gpu=self%q_gpu, to_device=.true.)
   else
      ! a buffered transposed copy needs a staging buffer of the destination's extent (issue #63; #31: otherwise the
      ! copy goes through a host temporary and fails on the device)
      if (any(shape(self%buf_5D_R8P) /= shape(self%q_gpu))) &
         call mpih%error_stop(msg=': flume_fnl_object%copy_cpu_gpu: buf_5D_R8P does not match q_gpu (issue #63)')
      call dev_memcpy_to_device(bb=self%db5, ij=[1,5], tb=self%hb5, dst=self%q_gpu, src=self%q, buf=self%buf_5D_R8P)
   endif
   call self%field_fnl%copy_cpu_gpu(field=self%adam%field, maps=self%adam%maps, verbose=verbose)
   call self%build_bc_pass_rows
   endsubroutine copy_cpu_gpu

   subroutine wm_filter_to_host(self)
   !< Copy the wall-model filter averages from the device `(b, i, j, k, v)` to the host arrays `(v, i, j, k, b)` of the checkpoint (issue #119):
   !< a whole-array copy into a host buffer of the device shape (no staging buffer of another extent, issue #31), transposed on the host.
   class(flume_fnl_object), intent(inout) :: self !< The equation.

   if (.not.self%has_wm_filter) return
   call one(self%wm_avg_x_gpu, self%wm_avg_x)
   call one(self%wm_avg_y_gpu, self%wm_avg_y)
   call one(self%wm_avg_z_gpu, self%wm_avg_z)
   contains
      subroutine one(a_gpu, a)
      !< One direction.
      real(R8P), pointer, intent(in)    :: a_gpu(:,:,:,:,:) !< Device averages (b, i, j, k, v).
      real(R8P),          intent(inout) :: a(:,:,:,:,:)     !< Host averages (v, i, j, k, b).
      real(R8P), allocatable            :: h(:,:,:,:,:)     !< Host buffer of the device shape.
      integer(I4P)                      :: v                !< Counter.

      allocate(h(size(a_gpu, 1), size(a_gpu, 2), size(a_gpu, 3), size(a_gpu, 4), size(a_gpu, 5)))
      call dev_memcpy_from_device(dst=h, src=a_gpu)
      do v=1, size(a, 1)
         a(v,:,:,:,:) = reshape(h(:,:,:,:,v), shape(a(v,:,:,:,:)), order=[4, 1, 2, 3])
      enddo
      endsubroutine one
   endsubroutine wm_filter_to_host

   subroutine wm_filter_to_device(self)
   !< Copy the host wall-model filter averages `(v, i, j, k, b)` to the device `(b, i, j, k, v)` (issue #119): transposed on the host into a
   !< buffer of the device shape, then a whole-array copy.
   class(flume_fnl_object), intent(inout) :: self !< The equation.

   if (.not.self%has_wm_filter) return
   call one(self%wm_avg_x, self%wm_avg_x_gpu)
   call one(self%wm_avg_y, self%wm_avg_y_gpu)
   call one(self%wm_avg_z, self%wm_avg_z_gpu)
   contains
      subroutine one(a, a_gpu)
      !< One direction.
      real(R8P),          intent(in)    :: a(:,:,:,:,:)     !< Host averages (v, i, j, k, b).
      real(R8P), pointer, intent(inout) :: a_gpu(:,:,:,:,:) !< Device averages (b, i, j, k, v).
      real(R8P), allocatable            :: h(:,:,:,:,:)     !< Host buffer of the device shape.
      integer(I4P)                      :: v                !< Counter.

      allocate(h(size(a_gpu, 1), size(a_gpu, 2), size(a_gpu, 3), size(a_gpu, 4), size(a_gpu, 5)))
      do v=1, size(a, 1)
         h(:,:,:,:,v) = reshape(a(v,:,:,:,:), shape(h(:,:,:,:,v)), order=[2, 3, 4, 1])
      enddo
      call dev_memcpy_to_device(dst=a_gpu, src=h)
      endsubroutine one
   endsubroutine wm_filter_to_device

   subroutine copy_gpu_cpu(self)
   !< Copy state and residuals from device to host, the blocks in use only (issue #75: the outputs, the restart files
   !< and the non-finite report read nothing beyond `blocks_number`).
   class(flume_fnl_object), intent(inout) :: self !< The equation.

   call copy_blocks_transposed(blocks_number=self%blocks_number, ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                               nv=self%nv, a=self%q, a_gpu=self%q_gpu, to_device=.false.)
   call copy_blocks_transposed(blocks_number=self%blocks_number, ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                               nv=self%nv, a=self%dq, a_gpu=self%dq_gpu, to_device=.false.)
   endsubroutine copy_gpu_cpu

   subroutine copy_phi_gpu(self)
   !< Copy the immersed solids distance function (computed on the host, the solids are static) to the device, transposed
   !< from `(s, i, j, k, b)` to `(b, i, j, k, s)`: the blocks in use only (issue #118: the copy of the whole capacity `nb`
   !< staged it through a host buffer of the capacity's size, touched every page of it, and read `phi` past the blocks in
   !< use, which the host no longer initializes); no loop reads `phi_gpu` past `blocks_number`. The runtime regrid
   !< (issue #75) used to be the only bounded copy.
   class(flume_fnl_object), intent(inout) :: self   !< The equation.
   real(R8P), allocatable                 :: aux(:) !< Auxiliary spacing per ghost point (the sharp closure).
   real(R8P), allocatable                 :: part(:,:,:) !< Zero lane sums, the device array's first copy.
   real(R8P), allocatable                 :: work(:,:)   !< Zero work of the finish, the device array's first copy.
   integer(I4P)                           :: g      !< Counter.

   if (self%ib%solids_number == 0_I4P) return
   call copy_blocks_transposed(blocks_number=self%blocks_number, ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                               nv=self%ib%solids_number+1, a=self%ib%phi, a_gpu=self%ib_fnl%phi_gpu, to_device=.true.)
   ! the FOSSIL solids' wall normals (issue #170), computed with phi, the same transposed copy
   if (allocated(self%ib%normal)) &
      call copy_blocks_transposed(blocks_number=self%blocks_number, ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                  nv=3*self%ib%solids_number, a=self%ib%normal, a_gpu=self%ib_fnl%normal_gpu,          &
                                  to_device=.true.)
   ! the sharp closure's point sets (#178 4.1), built with phi on the host (initialization, restart, every regrid)
   if (self%ib%closure == 'silw') then
      associate(p=>self%ib_points)
      allocate(aux(p%ngp))
      do g=1, p%ngp
         aux(g) = p%alpha * sqrt(sum(self%adam%field%dxyz(:,p%gp_cell(4,g))**2, mask=.not.self%adam%grid%null_xyz))
      enddo
      call self%ib_points_fnl%upload(points=p, aux_spacing=aux, nv=5_I4P)
      if (associated(self%silw_part_gpu)) then
         call dev_free(self%silw_part_gpu, mydev)
         nullify(self%silw_part_gpu)
      endif
      allocate(part(SILW_NSUM,SILW_LANES,max(p%ngp, 1_I4P)), source=0._R8P)
      call dev_assign_to_device(dst=self%silw_part_gpu, src=part)
      if (associated(self%silw_work_gpu)) then
         call dev_free(self%silw_work_gpu, mydev)
         nullify(self%silw_work_gpu)
      endif
      allocate(work(SILW_NWORK,max(p%ngp, 1_I4P)), source=0._R8P)
      call dev_assign_to_device(dst=self%silw_work_gpu, src=work)
      endassociate
   endif
   endsubroutine copy_phi_gpu

   subroutine silw_fill_gpu(self, q_gpu)
   !< Fill the ghost points with the sharp closure on the device (issue #178 4.1), the CPU's `silw_fill` (its two passes):
   !< the remote cloud nodes gathered, every ghost value computed into the point sets' `gp_val`, then scattered into the
   !< interior solid cells of q (the caller publishes them with the ghost exchange). Collective (the gather). The switch
   !< report of `ADAM_SILW_SWITCH_STEPS` is the CPU's only.
   class(flume_fnl_object), intent(inout) :: self                                           !< The equation.
   real(R8P),               intent(inout) :: q_gpu(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< State [b, i, j, k, v].
   integer(I4P)                           :: mode                                           !< Extrapolation weights.
   integer(I8P)                           :: nf, nsw                                        !< Fallbacks, switches.

   select case(trim(self%ib%silw_extrapolation))
   case('linear')
      mode = SILW_EXTRAP_LINEAR
   case('mr-weno')
      mode = SILW_EXTRAP_MR_WENO
   case default
      mode = SILW_EXTRAP_HYBRID
   endselect
   associate(p=>self%ib_points_fnl)
   call p%gather(q_gpu=q_gpu, ngc=self%ngc)
   if (p%ngp < 1_I4P) return
   ! the cloud sums spread over SILW_LANES threads per ghost point, then the finish: the lanes added and the switch, a
   ! thread per ghost point; the extrapolations, a thread per component; the ghost value, a thread per ghost point
   call silw_accumulate_dev(ngp=p%ngp, ngc=self%ngc, gamma=self%physics%gamma, gp_solid_gpu=p%gp_solid_gpu,         &
                            gp_frame_gpu=p%gp_frame_gpu, cl_off_gpu=p%cl_off_gpu, cl_cell_gpu=p%cl_cell_gpu,        &
                            cl_slot_gpu=p%cl_slot_gpu, cl_w_gpu=p%cl_w_gpu, q_gpu=q_gpu, buf_gpu=p%buf_gpu,         &
                            part_gpu=self%silw_part_gpu)
   call silw_sum_dev(ngp=p%ngp, gamma=self%physics%gamma, mode=mode, gp_solid_gpu=p%gp_solid_gpu,                    &
                     part_gpu=self%silw_part_gpu, work_gpu=self%silw_work_gpu)
   call silw_wall_extrapolate_dev(ngp=p%ngp, mode=mode, gp_solid_gpu=p%gp_solid_gpu, work_gpu=self%silw_work_gpu)
   call silw_characteristic_dev(ngp=p%ngp, gamma=self%physics%gamma, mode=mode, gp_solid_gpu=p%gp_solid_gpu,         &
                                gp_geom_gpu=p%gp_geom_gpu, work_gpu=self%silw_work_gpu)
   call silw_close_dev(ngp=p%ngp, gamma=self%physics%gamma, gp_solid_gpu=p%gp_solid_gpu, gp_frame_gpu=p%gp_frame_gpu, &
                       gp_geom_gpu=p%gp_geom_gpu, cl_off_gpu=p%cl_off_gpu, work_gpu=self%silw_work_gpu,              &
                       gp_val_gpu=p%gp_val_gpu, fallbacks=nf, switches=nsw)
   self%silw_fallbacks = self%silw_fallbacks + nf
   self%silw_switches = self%silw_switches + nsw
   call silw_scatter_dev(ngp=p%ngp, ngc=self%ngc, gp_cell_gpu=p%gp_cell_gpu, gp_solid_gpu=p%gp_solid_gpu, &
                         gp_val_gpu=p%gp_val_gpu, q_gpu=q_gpu)
   endassociate
   endsubroutine silw_fill_gpu

   subroutine ib_monitor_stage_gpu(self, s)
   !< Add stage s's wall and domain-face mass fluxes to the conservation monitors (#178 5.1), the CPU's
   !< `ib_monitor_stage` on the device fluxes (the monitors start at the residual's entry).
   class(flume_fnl_object), intent(inout) :: self                     !< The equation.
   integer(I4P),            intent(in)    :: s                        !< Runge-Kutta stage.
   logical, allocatable                   :: on_min(:,:), on_max(:,:) !< Block faces on the domain faces.
   integer(I4P), allocatable              :: on(:,:)                  !< The same [nb, 6], for the device.
   integer(I4P), pointer                  :: on_gpu(:,:) => null()    !< Device copy.
   real(R8P)                              :: outflow, w               !< Outflow, stage weight times dt.
   integer(I4P)                           :: body, b                  !< Counters.

   w = self%ts%stage_weight(s) * self%time%dt
   do body=1, self%ib%solids_number
      call silw_wall_mass_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number,      &
                              solids=self%ib%solids_number, body=body, is_null=self%adam%grid%null_xyz,                &
                              dxyz_gpu=self%field_fnl%dxyz_gpu, phi_gpu=self%ib_fnl%phi_gpu, flx_gpu=self%flx_f_gpu, &
                              fly_gpu=self%fly_f_gpu, flz_gpu=self%flz_f_gpu, outflow=outflow)
      self%ib_leak(body) = self%ib_leak(body) + w * outflow
   enddo
   call self%ib_domain_faces(on_min=on_min, on_max=on_max)
   allocate(on(size(on_min, dim=2),6), source=0_I4P)
   do b=1, size(on_min, dim=2)
      on(b,1:3) = merge(1_I4P, 0_I4P, on_min(:,b)) ; on(b,4:6) = merge(1_I4P, 0_I4P, on_max(:,b))
   enddo
   call dev_assign_to_device(dst=on_gpu, src=on)
   call silw_domain_outflow_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number,    &
                                ns=self%ib%solids_number+1_I4P, is_null=self%adam%grid%null_xyz,                       &
                                dxyz_gpu=self%field_fnl%dxyz_gpu, on_gpu=on_gpu, phi_gpu=self%ib_fnl%phi_gpu,          &
                                flx_gpu=self%flx_f_gpu, fly_gpu=self%fly_f_gpu, flz_gpu=self%flz_f_gpu, outflow=outflow)
   call dev_free(on_gpu, mydev)
   self%ib_outflow = self%ib_outflow + w * outflow
   endsubroutine ib_monitor_stage_gpu

   subroutine ib_monitor_save_gpu(self)
   !< The monitors' row (#178 5.1) from the committed device state, copied to the host (the state only).
   class(flume_fnl_object), intent(inout) :: self !< The equation.

   call copy_blocks_transposed(blocks_number=self%blocks_number, ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                               nv=self%nv, a=self%q, a_gpu=self%q_gpu, to_device=.false.)
   call self%ib_monitor_save(q=self%q)
   endsubroutine ib_monitor_save_gpu

   pure function silw_mask_slot(self) result(ns)
   !< The all-solids slot of phi that masks the solid cells out of the time step and the positivity limiter under the
   !< sharp closure (#178 3.2, D5; 4.1), 0 without it.
   class(flume_fnl_object), intent(in) :: self !< The equation.
   integer(I4P)                        :: ns   !< Slot, 0: no mask.

   ns = 0_I4P
   if (self%ib%solids_number > 0_I4P .and. self%ib%closure == 'silw') ns = self%ib%solids_number + 1_I4P
   endfunction silw_mask_slot

   function silw_mask_phi(self) result(p)
   !< The device array the kernels' mask reads: phi under the sharp closure, otherwise any device field of the same rank
   !< (q_gpu: an argument the kernels do not read with slot 0).
   class(flume_fnl_object), intent(in) :: self           !< The equation.
   real(R8P), pointer                  :: p(:,:,:,:,:)   !< Mask array.

   if (self%silw_mask_slot() > 0_I4P) then
      p => self%ib_fnl%phi_gpu
   else
      p => self%q_gpu
   endif
   endfunction silw_mask_phi

   subroutine refresh_potential(self)
   !< Set the gravitational potential of the current grid on the host (`set_potential`, issue #81) and copy it to the
   !< device, transposed from `(i, j, k, b)` to `(b, i, j, k, 1)`; the device array is reallocated to the host extent
   !< (the block capacity may change at a regrid). Without a potential both are one-element placeholders, never zero bytes
   !< (issue #82). Call it after the state is on the device and after every regrid.
   class(flume_fnl_object), intent(inout) :: self             !< The equation.

   call self%set_potential
   call self%copy_potential_gpu
   endsubroutine refresh_potential

   subroutine copy_potential_gpu(self)
   !< Copy the host gravitational potential to the device, transposed from `(i, j, k, b)` to `(b, i, j, k, 1)`; the
   !< device array is reallocated to the host extent.
   class(flume_fnl_object), intent(inout) :: self             !< The equation.
   real(R8P), allocatable                 :: buf(:,:,:,:,:)   !< Transposed staging buffer.
   integer(I4P)                           :: lb(4), ub(4)     !< Host bounds.
   integer(I4P)                           :: b, i, j, k       !< Counters.

   lb = lbound(self%phi_grav)
   ub = ubound(self%phi_grav)
   allocate(buf(lb(4):ub(4),lb(1):ub(1),lb(2):ub(2),lb(3):ub(3),1:1))
   do k=lb(3), ub(3)
      do j=lb(2), ub(2)
         do i=lb(1), ub(1)
            do b=lb(4), ub(4)
               buf(b,i,j,k,1) = self%phi_grav(i,j,k,b)
            enddo
         enddo
      enddo
   enddo
   call dev_assign_to_device(lbounds=[lb(4), lb(1), lb(2), lb(3), 1], dst=self%phi_grav_gpu, src=buf)
   endsubroutine copy_potential_gpu

   subroutine solve_potential_gpu(self, q_gpu, energy)
   !< Solve the self-gravity potential of the device state `q_gpu` (issue #81, M8-P3): a device kernel packs the
   !< interior density, which comes to the host and goes to the library solver (`solve_potential_packed`, ELISHA). On a
   !< uniform grid the solver is the distributed slab FFT on each rank's GPU (cuFFT, transposes by GPU-aware
   !< MPI_ALLTOALLV, #84 E5d); on an AMR grid the multigrid's FCG iteration and V-cycle run on the device, its
   !< right-hand side, coarsest level (cuFFT), James step and ghost-fill placement through the host (#84 E6a). The
   !< potential, every ghost layer filled, comes back to `phi_grav` and, for the active blocks only, to the device
   !< (`unpack_potential_dev`). Optionally the energy `sum_cells rho Phi dV` (every rank). The density and the potential
   !< cross the host every stage (the slab FFT gathers nothing to rank 0 since #84 E5d).
   !<
   !< Only the active blocks cross the bus: `phi_grav` is sized to the block capacity (23270 blocks against 16 in use
   !< on an A30 at 32^2), and copying it whole every stage cost 0.73 s per solve, 99.6% of the solve.
   class(flume_fnl_object), intent(inout)         :: self       !< The equation.
   real(R8P), intent(in) :: q_gpu(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Device state (b, i, j, k, v).
   real(R8P),               intent(out), optional :: energy     !< sum_cells rho Phi dV.
   real(R8P), pointer                             :: buf_gpu(:) !< Packed density, then packed potential, device.
   real(R8P), allocatable                         :: buf(:)     !< Packed density, then packed potential, host.
   real(R8P)                                      :: t0         !< Wall clock at the start.
   integer(I4P)                                   :: nb         !< Active blocks.
   integer(I4P)                                   :: n_rho      !< Packed density values.
   integer(I4P)                                   :: n_phi      !< Packed potential values, ghosts included.
   integer(I4P)                                   :: n          !< Buffer size (at least 1, never zero bytes).
   integer(I4P)                                   :: ierr       !< Error status.

   t0 = MPI_WTIME()
   nb = self%blocks_number
   n_rho = nb * self%ni * self%nj * self%nk
   n_phi = nb * (self%ni + 2 * self%ngc) * (self%nj + 2 * self%ngc) * (self%nk + 2 * self%ngc)
   n = max(n_rho, n_phi, 1_I4P)
   nullify(buf_gpu)
   call dev_alloc(fptr_dev=buf_gpu, lbounds=[1], ubounds=[n], ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate buf_gpu in solve_potential_gpu')
   if (nb > 0_I4P) call pack_density_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                         blocks_number=nb, q_gpu=q_gpu, buf_gpu=buf_gpu)
   allocate(buf(n))
   call dev_memcpy_from_device(dst=buf, src=buf_gpu)
   call self%solve_potential_packed(buf=buf(1:max(n_rho,1_I4P)), energy=energy)
   if (.not.associated(self%phi_grav_gpu)) then
      call self%copy_potential_gpu
   elseif (nb > 0_I4P) then
      buf(1:n_phi) = reshape(self%phi_grav(:,:,:,1:nb), [n_phi])
      call dev_memcpy_to_device(dst=buf_gpu, src=buf)
      call unpack_potential_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=nb, &
                                buf_gpu=buf_gpu, phi_gpu=self%phi_grav_gpu)
   endif
   call dev_free(buf_gpu, mydev)
   self%poisson_wall = MPI_WTIME() - t0
   endsubroutine solve_potential_gpu

   subroutine destroy(self)
   !< Free device and host data: own device buffers, the FNL helpers (library teardown) and the common data.
   class(flume_fnl_object), intent(inout) :: self !< The equation.

   call free_gpu(self%q_gpu)
   call free_gpu(self%dq_gpu)
   call free_gpu(self%q_aux_gpu)
   call free_gpu(self%mu_t_gpu)
   call free_gpu(self%psi_gpu)
   call free_gpu(self%rho_eq_gpu)
   call free_gpu(self%wm_avg_x_gpu)
   call free_gpu(self%wm_avg_y_gpu)
   call free_gpu(self%wm_avg_z_gpu)
   if (associated(self%wm_faces_gpu)) then
      call dev_free(self%wm_faces_gpu, mydev)
      nullify(self%wm_faces_gpu)
   endif
   if (associated(self%ns_faces_gpu)) then
      call dev_free(self%ns_faces_gpu, mydev)
      nullify(self%ns_faces_gpu)
   endif
   if (associated(self%hybrid_faces_gpu)) then
      call dev_free(self%hybrid_faces_gpu, mydev)
      nullify(self%hybrid_faces_gpu)
   endif
   call free_gpu(self%flx_f_gpu)
   call free_gpu(self%fly_f_gpu)
   call free_gpu(self%flz_f_gpu)
   call free_gpu(self%lam_gpu)
   call free_gpu(self%gcor_gpu)
   call free_gpu(self%phi_grav_gpu)
   call free_gpu(self%dq_e_gpu)
   if (associated(self%hevi_dp_eq_gpu)) then
      call dev_free(self%hevi_dp_eq_gpu, mydev)
      nullify(self%hevi_dp_eq_gpu)
   endif
   if (associated(self%hevi_s_eq_gpu)) then
      call dev_free(self%hevi_s_eq_gpu, mydev)
      nullify(self%hevi_s_eq_gpu)
   endif
   if (associated(self%hevi_t_eq_gpu)) then
      call dev_free(self%hevi_t_eq_gpu, mydev)
      nullify(self%hevi_t_eq_gpu)
   endif
   if (associated(self%pd_ring_blk_gpu)) then
      call dev_free(self%pd_ring_blk_gpu, mydev)
      nullify(self%pd_ring_blk_gpu)
   endif
   if (associated(self%pd_x_pt_gpu)) then
      call dev_free(self%pd_x_pt_gpu, mydev)
      nullify(self%pd_x_pt_gpu)
   endif
   if (associated(self%pd_y_pt_gpu)) then
      call dev_free(self%pd_y_pt_gpu, mydev)
      nullify(self%pd_y_pt_gpu)
   endif
   if (associated(self%pd_ct_pt_gpu)) then
      call dev_free(self%pd_ct_pt_gpu, mydev)
      nullify(self%pd_ct_pt_gpu)
   endif
   if (associated(self%pd_st_pt_gpu)) then
      call dev_free(self%pd_st_pt_gpu, mydev)
      nullify(self%pd_st_pt_gpu)
   endif
   if (associated(self%pd_z_lev_gpu)) then
      call dev_free(self%pd_z_lev_gpu, mydev)
      nullify(self%pd_z_lev_gpu)
   endif
   if (associated(self%pd_cos_gpu)) then
      call dev_free(self%pd_cos_gpu, mydev)
      nullify(self%pd_cos_gpu)
   endif
   if (associated(self%pd_sin_gpu)) then
      call dev_free(self%pd_sin_gpu, mydev)
      nullify(self%pd_sin_gpu)
   endif
   if (associated(self%pd_ring_q_gpu)) then
      call dev_free(self%pd_ring_q_gpu, mydev)
      nullify(self%pd_ring_q_gpu)
   endif
   call free_gpu(self%pd_spec_gpu)
   if (associated(self%pd_zmean_gpu)) then
      call dev_free(self%pd_zmean_gpu, mydev)
      nullify(self%pd_zmean_gpu)
   endif
   if (associated(self%pd_eddy_gpu)) then
      call dev_free(self%pd_eddy_gpu, mydev)
      nullify(self%pd_eddy_gpu)
   endif
   if (associated(self%q_inflow_gpu)) then
      call dev_free(self%q_inflow_gpu, mydev)
      nullify(self%q_inflow_gpu)
   endif
   call free_inflow_df_rows(self)
   call free_inflow_rr_rows(self)
   if (associated(self%wall_sign_gpu)) then
      call dev_free(self%wall_sign_gpu, mydev)
      nullify(self%wall_sign_gpu)
   endif
   if (associated(self%divb_seam_gpu)) then
      call dev_free(self%divb_seam_gpu, mydev)
      nullify(self%divb_seam_gpu)
   endif
   if (associated(self%bc_rows_gpu)) then
      call dev_free(self%bc_rows_gpu, mydev)
      nullify(self%bc_rows_gpu)
   endif
   if (allocated(self%bc_pass_range)) deallocate(self%bc_pass_range)
   if (associated(self%skin_faces_gpu)) then
      call dev_free(self%skin_faces_gpu, mydev)
      nullify(self%skin_faces_gpu)
   endif
   if (associated(self%skins_gpu)) then
      call dev_free(self%skins_gpu, mydev)
      nullify(self%skins_gpu)
   endif
   if (allocated(self%skin_faces)) deallocate(self%skin_faces)
   if (allocated(self%buf_5D_R8P)) deallocate(self%buf_5D_R8P)
   call self%ib_fnl%destroy()
   call self%ib_points_fnl%destroy()
   if (associated(self%silw_part_gpu)) then
      call dev_free(self%silw_part_gpu, mydev)
      nullify(self%silw_part_gpu)
   endif
   if (associated(self%silw_work_gpu)) then
      call dev_free(self%silw_work_gpu, mydev)
      nullify(self%silw_work_gpu)
   endif
   call self%field_fnl%destroy()
   call self%destroy_common
   nullify(self%compute_residuals_dev)
   nullify(self%integrate_dev)
   contains
      subroutine free_gpu(fptr)
      !< Free one device buffer, if allocated.
      real(R8P), pointer, intent(inout) :: fptr(:,:,:,:,:) !< Device buffer.

      if (associated(fptr)) then
         call dev_free(fptr, mydev)
         nullify(fptr)
      endif
      endsubroutine free_gpu
   endsubroutine destroy

   subroutine initialize_flume(self, filename, realms_number)
   !< Initialize the FNL backend: MPI and device (once per process), device budget, common data, FNL helpers,
   !< device data, dispatch.
   class(flume_fnl_object), intent(inout), target :: self               !< The equation.
   character(*),            intent(in)            :: filename           !< Input file name.
   integer(I4P),            intent(in), optional  :: realms_number      !< Realm count (the budget: self%memory_share).
   integer(I4P)                                   :: realms_number_     !< Realm count, local variable.
   real(R8P)                                      :: memory_avail_      !< Per-realm device budget (GB).

   realms_number_ = 1_I4P ; if (present(realms_number)) realms_number_ = max(1_I4P, realms_number)
   ! Split among the realms (the forest's share, in proportion to a block's stored cells, #146) and among the ranks bound
   ! to the same device (#96).
   memory_avail_ = real(dev_memory_total, R8P) / 1e9_R8P * self%memory_share / real(mpih%device%sharers, R8P)
   ! the time integrator is SELAH's (stepper_object, #132), on the (b, i, j, k, v) device fields
   self%selah_layout = LAYOUT_V_LAST
   call self%flume_common_object%initialize(filename=filename, memory_avail=memory_avail_, verbose=.true.)
   ! issue #178 4.1: the sharp closure runs on the device; its conservative wall fluxes (3.6, opt-in) on the CPU only
   if (self%ib%solids_number > 0_I4P .and. self%ib%closure == 'silw' .and. self%ib%silw_conservative) &
      call mpih%error_stop(msg=': [solids].(silw_conservative) = .true. runs on the CPU backend only (#178 4.1)')
   ! issue #178 6.1: the isothermal no-slip wall runs on the CPU backend; its device port is 6.5
   if (self%ib%solids_number > 0_I4P) then
      if (any(self%ib%bc_type == BCS_ISOTHERMAL)) &
         call mpih%error_stop(msg=': [solid_N].(wall) = no-slip-isothermal runs on the CPU backend only (#178 6.5)')
   endif
   ! issue #178 3.7: the double Mach faces are a CPU test fixture (time-dependent ghosts, the stage time)
   if (any(self%bc%bc_type == BC_DOUBLE_MACH)) &
      call mpih%error_stop(msg=': [bc_y_*].(type) = double-mach runs on the CPU backend only (a verification fixture)')
   ! the barotropic tables (issue #100, P3): registered on the host by the physics, read by the device kernels; the
   ! whole registry, so after the last realm every realm's table is on the device
   !$acc update device(eos_tables_segments, eos_tables_breaks, eos_tables_exponents, eos_tables_k)
   !$omp target update to(eos_tables_segments, eos_tables_breaks, eos_tables_exponents, eos_tables_k)
   if (realms_number_ > 1_I4P .and. self%units%is_active) &
      call mpih%error_stop(msg=': [reference] is not supported on multi-realm runs (each realm converts its own '// &
                                   'input and nothing yet checks that the realms share the references)')
   if (realms_number_ > 1_I4P .and. self%numerics%positivity_limiter == POSITIVITY_LIMITER_CELL) &
      call mpih%error_stop(msg=': [numerics].(positivity_limiter)=cell is not supported on multi-realm runs (the '// &
                                   'inter-realm seam faces carry no limiting factor)')
   if (realms_number_ > 1_I4P .and. self%is_equilibrium_balanced()) &
      call mpih%error_stop(msg=': well-balanced equilibrium ([gravity] or [planetary]) is not supported on '// &
                                   'multi-realm runs (the equilibrium residual would need peer realms at the seams)')
   if (realms_number_ > 1_I4P .and. self%physics%gravity%self_gravity) &
      call mpih%error_stop(msg=': [gravity].(self_gravity) is not supported on multi-realm runs (each realm would '// &
                                   'solve its own Poisson equation; issue #81)')
   if (realms_number_ > 1_I4P .and. self%numerics%reflux_cadence == REFLUX_CADENCE_STAGE) &
      call mpih%error_stop(msg=': [numerics].(reflux_cadence) = stage is not supported on multi-realm runs (the '// &
                               'per-stage reflux corrects intra-realm 2:1 faces only; issue #81)')
   if (realms_number_ > 1_I4P .and. self%physics%planetary%is_active) &
      call mpih%error_stop(msg=': [planetary] is not supported on multi-realm runs (issue #186)')
   ! ELISHA's device backends (issue #136): the cuFFT spectral solver and the OpenACC hierarchical one; set_potential
   ! sets up the one the grid needs. Without cuFFT the host solvers stay, and a mode without an FFT library stops at the
   ! first solve (ELISHA_ERR_NO_FFT), as before
#ifdef _CUFFT
   if (self%physics%gravity%self_gravity) call self%elliptic%use_device_backend
#endif
   call self%field_fnl%initialize(grid=self%adam%grid, field=self%adam%field, maps=self%adam%maps, verbose=.true.)
   call self%ib_fnl%initialize(grid=self%adam%grid, field=self%adam%field, ib=self%ib)
   call self%allocate_gpu
   select case(self%numerics%scheme_space)
   case(SCHEME_SPACE_WENO)
      self%compute_residuals_dev => compute_residuals_weno_dev
   case(SCHEME_SPACE_WENO_RIEMANN)
      self%compute_residuals_dev => compute_residuals_riemann_dev
   case default
      call mpih%error_stop(msg=': no FNL space operator for scheme_space "'//self%numerics%scheme_space//'"')
   endselect
   ! the stepper's form picks the integrator (#134 D4; IMEX first: #186 3.3)
   if (self%ts%is_imex()) then
      self%integrate_dev => integrate_rk_imex_dev
   elseif (self%ts%is_two_register()) then
      self%integrate_dev => integrate_rk_ls_dev
   elseif (self%ts%is_butcher()) then
      self%integrate_dev => integrate_rk_ssp_dev
   else
      call mpih%error_stop(msg=': no FNL time integrator for [runge_kutta].(scheme) "'//trim(self%ts%scheme)//'"')
   endif
   endsubroutine initialize_flume

   subroutine limit_positivity_dev(self, q_gpu, flux_register, s)
   !< Apply the positivity limiter to the device face fluxes of the stage (issue #47, D-9; device twin of the CPU
   !< `limit_positivity`): the model's factors kernel, the ghost exchange of the factors on the device (intra-realm copies
   !< and GPU-direct MPI only: a physical-boundary ghost keeps the factor 1 it was allocated with), the blending of the
   !< active directions; the counters are reduced over the ranks and logged. With 2:1 AMR seams the seam flux is
   !< synchronised as on the CPU (issue #50, `adam_flume_seam_sync_object`): the seam passes run on the host over the
   !< seam cells, fed by device gathers, and scatter their factors and face fluxes back.
   class(flume_fnl_object),     intent(inout)           :: self          !< The equation.
   real(R8P),                   intent(in)              :: q_gpu(1:,         &
                                                                 1-self%ngc:,&
                                                                 1-self%ngc:,&
                                                                 1-self%ngc:,&
                                                                 1:)         !< Conservative variables of the stage.
   class(flux_register_object), intent(in),    optional :: flux_register !< Forest's flux register.
   integer(I4P),                intent(in),    optional :: s             !< Stage (absent: the step dt).
   integer(I4P)                                         :: nsm           !< All-solids slot of the mask, 0: none.
   real(R8P), pointer                                   :: ibp(:,:,:,:,:) !< The mask (phi under the sharp closure).
   integer(I4P)                                         :: counts(5)     !< Inadmissible backbones, limited faces per
                                                                         !< direction, cells with a non-finite flux.
   integer(I4P), allocatable                            :: ridx(:,:)     !< Register index when the map is unallocated.
   logical                                              :: seam          !< The stage synchronises seam faces.
   integer(I4P)                                         :: d             !< Counter.
   integer(I4P)                                         :: di(3,3)       !< Unit steps of the directions.

   call self%set_limiter_dt(s=s)
   counts = 0_I4P
   nsm = self%silw_mask_slot() ! the solid cells under the sharp closure are not limited (#178 3.2, 4.1)
   ibp => self%silw_mask_phi()
   seam = .false.
   if (present(flux_register)) then
      select type(flux_register)
      type is(flux_register_object)
         if (allocated(self%adam%maps%inter_realm_face_register_index)) then
            seam = self%seam%build(flux_register=flux_register,                                         &
                                   register_index=self%adam%maps%inter_realm_face_register_index,       &
                                   blocks_number=self%blocks_number, ni=self%ni, nj=self%nj, nk=self%nk, &
                                   nv=self%physics%nv)
         else
            allocate(ridx(self%blocks_number, 6)) ; ridx = 0_I4P
            seam = self%seam%build(flux_register=flux_register, register_index=ridx,                    &
                                   blocks_number=self%blocks_number, ni=self%ni, nj=self%nj, nk=self%nk, &
                                   nv=self%physics%nv)
         endif
      endselect
   endif
   if (seam) call self%seam_sync_fluxes_dev(q_gpu=q_gpu)
   di = reshape([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, ngc=>self%ngc, nb=>self%blocks_number,                            &
             gamma=>self%physics%eos_arg, &
             ch=>self%physics%mhd%glm_ch, is_null=>self%adam%grid%null_xyz, dt=>self%limiter_dt, hs=>self%weno%S,    &
             dxyz_gpu=>self%field_fnl%dxyz_gpu, g=>self%physics%gravity%g_uniform,                              &
             has_phi=>self%physics%gravity%has_potential)
   select case(self%physics%model)
   case(MODEL_EULER)
      call compute_positivity_factors_euler_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch,    &
                                                damping=0._R8P, hs=hs, dt=dt, g=g, has_phi=has_phi, phi_gpu=self%phi_grav_gpu, &
                                                dxyz_gpu=dxyz_gpu, is_null=is_null,                                   &
                                                q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu, flx_gpu=self%flx_f_gpu,         &
                                                fly_gpu=self%fly_f_gpu, flz_gpu=self%flz_f_gpu, gc_gpu=self%gcor_gpu,  &
                                                lam_gpu=self%lam_gpu, bad=counts(1), nonfinite=counts(5), ns=nsm, ib_phi_gpu=ibp)
   case(MODEL_EULER_PS)
      call compute_positivity_factors_euler_ps_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch,    &
                                                damping=0._R8P, hs=hs, dt=dt, g=g, has_phi=has_phi, phi_gpu=self%phi_grav_gpu, &
                                                dxyz_gpu=dxyz_gpu, is_null=is_null,                                   &
                                                q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu, flx_gpu=self%flx_f_gpu,         &
                                                fly_gpu=self%fly_f_gpu, flz_gpu=self%flz_f_gpu, gc_gpu=self%gcor_gpu,  &
                                                lam_gpu=self%lam_gpu, bad=counts(1), nonfinite=counts(5), ns=nsm, ib_phi_gpu=ibp)
   case(MODEL_EULER_DE_PS)
      call compute_positivity_factors_euler_de_ps_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch,    &
                                                damping=0._R8P, hs=hs, dt=dt, g=g, has_phi=has_phi, phi_gpu=self%phi_grav_gpu, &
                                                dxyz_gpu=dxyz_gpu, is_null=is_null,                                   &
                                                q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu, flx_gpu=self%flx_f_gpu,         &
                                                fly_gpu=self%fly_f_gpu, flz_gpu=self%flz_f_gpu, gc_gpu=self%gcor_gpu,  &
                                                lam_gpu=self%lam_gpu, bad=counts(1), nonfinite=counts(5), ns=nsm, ib_phi_gpu=ibp)
   case(MODEL_EULER_DE)
      call compute_positivity_factors_euler_de_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch,    &
                                                damping=0._R8P, hs=hs, dt=dt, g=g, has_phi=has_phi, phi_gpu=self%phi_grav_gpu, &
                                                dxyz_gpu=dxyz_gpu, is_null=is_null,                                   &
                                                q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu, flx_gpu=self%flx_f_gpu,         &
                                                fly_gpu=self%fly_f_gpu, flz_gpu=self%flz_f_gpu, gc_gpu=self%gcor_gpu,  &
                                                lam_gpu=self%lam_gpu, bad=counts(1), nonfinite=counts(5), ns=nsm, ib_phi_gpu=ibp)
   case(MODEL_EULER_ISO) ! issue #100, P4: the density-only limiter (internal_energy = rho)
      call compute_positivity_factors_euler_iso_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch,    &
                                                damping=0._R8P, hs=hs, dt=dt, g=g, has_phi=has_phi, phi_gpu=self%phi_grav_gpu, &
                                                dxyz_gpu=dxyz_gpu, is_null=is_null,                                   &
                                                q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu, flx_gpu=self%flx_f_gpu,         &
                                                fly_gpu=self%fly_f_gpu, flz_gpu=self%flz_f_gpu, gc_gpu=self%gcor_gpu,  &
                                                lam_gpu=self%lam_gpu, bad=counts(1), nonfinite=counts(5), ns=nsm, ib_phi_gpu=ibp)
   case(MODEL_EULER_BARO) ! issue #100, P4: the density-only limiter (internal_energy = rho)
      call compute_positivity_factors_euler_baro_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch,    &
                                                damping=0._R8P, hs=hs, dt=dt, g=g, has_phi=has_phi, phi_gpu=self%phi_grav_gpu, &
                                                dxyz_gpu=dxyz_gpu, is_null=is_null,                                   &
                                                q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu, flx_gpu=self%flx_f_gpu,         &
                                                fly_gpu=self%fly_f_gpu, flz_gpu=self%flz_f_gpu, gc_gpu=self%gcor_gpu,  &
                                                lam_gpu=self%lam_gpu, bad=counts(1), nonfinite=counts(5), ns=nsm, ib_phi_gpu=ibp)
   case(MODEL_MHD)
      call compute_positivity_factors_mhd_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch,      &
                                              damping=0._R8P, hs=hs, dt=dt, g=g, has_phi=has_phi, phi_gpu=self%phi_grav_gpu, &
                                              dxyz_gpu=dxyz_gpu, is_null=is_null,                                     &
                                              q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu, flx_gpu=self%flx_f_gpu,           &
                                              fly_gpu=self%fly_f_gpu, flz_gpu=self%flz_f_gpu, gc_gpu=self%gcor_gpu,    &
                                              lam_gpu=self%lam_gpu, bad=counts(1), nonfinite=counts(5), ns=nsm, ib_phi_gpu=ibp)
   case(MODEL_MHD_ISO) ! issue #100, P5
      call compute_positivity_factors_mhd_iso_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch,      &
                                              damping=0._R8P, hs=hs, dt=dt, g=g, has_phi=has_phi, phi_gpu=self%phi_grav_gpu, &
                                              dxyz_gpu=dxyz_gpu, is_null=is_null,                                     &
                                              q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu, flx_gpu=self%flx_f_gpu,           &
                                              fly_gpu=self%fly_f_gpu, flz_gpu=self%flz_f_gpu, gc_gpu=self%gcor_gpu,    &
                                              lam_gpu=self%lam_gpu, bad=counts(1), nonfinite=counts(5), ns=nsm, ib_phi_gpu=ibp)
   case(MODEL_MHD_BARO) ! issue #100, P5
      call compute_positivity_factors_mhd_baro_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch,      &
                                              damping=0._R8P, hs=hs, dt=dt, g=g, has_phi=has_phi, phi_gpu=self%phi_grav_gpu, &
                                              dxyz_gpu=dxyz_gpu, is_null=is_null,                                     &
                                              q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu, flx_gpu=self%flx_f_gpu,           &
                                              fly_gpu=self%fly_f_gpu, flz_gpu=self%flz_f_gpu, gc_gpu=self%gcor_gpu,    &
                                              lam_gpu=self%lam_gpu, bad=counts(1), nonfinite=counts(5), ns=nsm, ib_phi_gpu=ibp)
   case(MODEL_MHD_EGLM)
      call compute_positivity_factors_mhd_eglm_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch, &
                                                   damping=self%physics%mhd%glm_damping, hs=hs, dt=dt, g=g,                 &
                                                   has_phi=has_phi, phi_gpu=self%phi_grav_gpu,                         &
                                                   dxyz_gpu=dxyz_gpu, is_null=is_null, q_gpu=q_gpu,                    &
                                                   q_aux_gpu=self%q_aux_gpu, flx_gpu=self%flx_f_gpu,                   &
                                                   fly_gpu=self%fly_f_gpu, flz_gpu=self%flz_f_gpu,                     &
                                                   gc_gpu=self%gcor_gpu, lam_gpu=self%lam_gpu, bad=counts(1),          &
                                                   nonfinite=counts(5), ns=nsm, ib_phi_gpu=ibp)
   case default
      call mpih%error_stop(msg=': no FNL positivity limiter for physical model "'//self%physics%physical_model//'"')
   endselect
   if (seam) call self%seam_sync_factors_dev(q_gpu=q_gpu, dbad=counts(1), dnonfinite=counts(5))
   ! lam is not the state: no seam fill guard (issue #101; its lam(1) = 0 is a legitimate limiter factor)
   call self%field_fnl%update_ghost_local_gpu(q_gpu=self%lam_gpu, seam_guard=.false.)
   call self%field_fnl%update_ghost_mpi_gpu(comm_map_send_ptr_ghost=self%adam%maps%comm_map_send_ptr_ghost, &
                                            comm_map_recv_ptr_ghost=self%adam%maps%comm_map_recv_ptr_ghost, &
                                            q_gpu=self%lam_gpu, seam_guard=.false.)
   if (seam) call self%seam_sync_theta_dev
   do d=1, 3
      if (is_null(d)) cycle
      select case(self%physics%model)
      case(MODEL_EULER)
         select case(d)
         case(1)
            call blend_positivity_fluxes_euler_dev(d=d, di=di(1,d), dj=di(2,d), dk=di(3,d), ni=ni, nj=nj, nk=nk,      &
                                                   ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch, q_gpu=q_gpu,      &
                                                   lam_gpu=self%lam_gpu, fl_gpu=self%flx_f_gpu, limited=counts(1+d))
         case(2)
            call blend_positivity_fluxes_euler_dev(d=d, di=di(1,d), dj=di(2,d), dk=di(3,d), ni=ni, nj=nj, nk=nk,      &
                                                   ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch, q_gpu=q_gpu,      &
                                                   lam_gpu=self%lam_gpu, fl_gpu=self%fly_f_gpu, limited=counts(1+d))
         case(3)
            call blend_positivity_fluxes_euler_dev(d=d, di=di(1,d), dj=di(2,d), dk=di(3,d), ni=ni, nj=nj, nk=nk,      &
                                                   ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch, q_gpu=q_gpu,      &
                                                   lam_gpu=self%lam_gpu, fl_gpu=self%flz_f_gpu, limited=counts(1+d))
         endselect
      case(MODEL_EULER_PS)
         select case(d)
         case(1)
            call blend_positivity_fluxes_euler_ps_dev(d=d, di=di(1,d), dj=di(2,d), dk=di(3,d), ni=ni, nj=nj, nk=nk,      &
                                                   ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch, q_gpu=q_gpu,      &
                                                   lam_gpu=self%lam_gpu, fl_gpu=self%flx_f_gpu, limited=counts(1+d))
         case(2)
            call blend_positivity_fluxes_euler_ps_dev(d=d, di=di(1,d), dj=di(2,d), dk=di(3,d), ni=ni, nj=nj, nk=nk,      &
                                                   ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch, q_gpu=q_gpu,      &
                                                   lam_gpu=self%lam_gpu, fl_gpu=self%fly_f_gpu, limited=counts(1+d))
         case(3)
            call blend_positivity_fluxes_euler_ps_dev(d=d, di=di(1,d), dj=di(2,d), dk=di(3,d), ni=ni, nj=nj, nk=nk,      &
                                                   ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch, q_gpu=q_gpu,      &
                                                   lam_gpu=self%lam_gpu, fl_gpu=self%flz_f_gpu, limited=counts(1+d))
         endselect
      case(MODEL_EULER_DE_PS)
         select case(d)
         case(1)
            call blend_positivity_fluxes_euler_de_ps_dev(d=d, di=di(1,d), dj=di(2,d), dk=di(3,d), ni=ni, nj=nj, nk=nk,      &
                                                   ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch, q_gpu=q_gpu,      &
                                                   lam_gpu=self%lam_gpu, fl_gpu=self%flx_f_gpu, limited=counts(1+d))
         case(2)
            call blend_positivity_fluxes_euler_de_ps_dev(d=d, di=di(1,d), dj=di(2,d), dk=di(3,d), ni=ni, nj=nj, nk=nk,      &
                                                   ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch, q_gpu=q_gpu,      &
                                                   lam_gpu=self%lam_gpu, fl_gpu=self%fly_f_gpu, limited=counts(1+d))
         case(3)
            call blend_positivity_fluxes_euler_de_ps_dev(d=d, di=di(1,d), dj=di(2,d), dk=di(3,d), ni=ni, nj=nj, nk=nk,      &
                                                   ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch, q_gpu=q_gpu,      &
                                                   lam_gpu=self%lam_gpu, fl_gpu=self%flz_f_gpu, limited=counts(1+d))
         endselect
      case(MODEL_EULER_DE)
         select case(d)
         case(1)
            call blend_positivity_fluxes_euler_de_dev(d=d, di=di(1,d), dj=di(2,d), dk=di(3,d), ni=ni, nj=nj, nk=nk,      &
                                                   ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch, q_gpu=q_gpu,      &
                                                   lam_gpu=self%lam_gpu, fl_gpu=self%flx_f_gpu, limited=counts(1+d))
         case(2)
            call blend_positivity_fluxes_euler_de_dev(d=d, di=di(1,d), dj=di(2,d), dk=di(3,d), ni=ni, nj=nj, nk=nk,      &
                                                   ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch, q_gpu=q_gpu,      &
                                                   lam_gpu=self%lam_gpu, fl_gpu=self%fly_f_gpu, limited=counts(1+d))
         case(3)
            call blend_positivity_fluxes_euler_de_dev(d=d, di=di(1,d), dj=di(2,d), dk=di(3,d), ni=ni, nj=nj, nk=nk,      &
                                                   ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch, q_gpu=q_gpu,      &
                                                   lam_gpu=self%lam_gpu, fl_gpu=self%flz_f_gpu, limited=counts(1+d))
         endselect
      case(MODEL_EULER_ISO) ! issue #100, P4: the density-only limiter (internal_energy = rho)
         select case(d)
         case(1)
            call blend_positivity_fluxes_euler_iso_dev(d=d, di=di(1,d), dj=di(2,d), dk=di(3,d), ni=ni, nj=nj, nk=nk,      &
                                                   ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch, q_gpu=q_gpu,      &
                                                   lam_gpu=self%lam_gpu, fl_gpu=self%flx_f_gpu, limited=counts(1+d))
         case(2)
            call blend_positivity_fluxes_euler_iso_dev(d=d, di=di(1,d), dj=di(2,d), dk=di(3,d), ni=ni, nj=nj, nk=nk,      &
                                                   ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch, q_gpu=q_gpu,      &
                                                   lam_gpu=self%lam_gpu, fl_gpu=self%fly_f_gpu, limited=counts(1+d))
         case(3)
            call blend_positivity_fluxes_euler_iso_dev(d=d, di=di(1,d), dj=di(2,d), dk=di(3,d), ni=ni, nj=nj, nk=nk,      &
                                                   ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch, q_gpu=q_gpu,      &
                                                   lam_gpu=self%lam_gpu, fl_gpu=self%flz_f_gpu, limited=counts(1+d))
         endselect
      case(MODEL_EULER_BARO) ! issue #100, P4: the density-only limiter (internal_energy = rho)
         select case(d)
         case(1)
            call blend_positivity_fluxes_euler_baro_dev(d=d, di=di(1,d), dj=di(2,d), dk=di(3,d), ni=ni, nj=nj, nk=nk,      &
                                                   ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch, q_gpu=q_gpu,      &
                                                   lam_gpu=self%lam_gpu, fl_gpu=self%flx_f_gpu, limited=counts(1+d))
         case(2)
            call blend_positivity_fluxes_euler_baro_dev(d=d, di=di(1,d), dj=di(2,d), dk=di(3,d), ni=ni, nj=nj, nk=nk,      &
                                                   ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch, q_gpu=q_gpu,      &
                                                   lam_gpu=self%lam_gpu, fl_gpu=self%fly_f_gpu, limited=counts(1+d))
         case(3)
            call blend_positivity_fluxes_euler_baro_dev(d=d, di=di(1,d), dj=di(2,d), dk=di(3,d), ni=ni, nj=nj, nk=nk,      &
                                                   ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch, q_gpu=q_gpu,      &
                                                   lam_gpu=self%lam_gpu, fl_gpu=self%flz_f_gpu, limited=counts(1+d))
         endselect
      case(MODEL_MHD)
         select case(d)
         case(1)
            call blend_positivity_fluxes_mhd_dev(d=d, di=di(1,d), dj=di(2,d), dk=di(3,d), ni=ni, nj=nj, nk=nk,        &
                                                 ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch, q_gpu=q_gpu,        &
                                                 lam_gpu=self%lam_gpu, fl_gpu=self%flx_f_gpu, limited=counts(1+d))
         case(2)
            call blend_positivity_fluxes_mhd_dev(d=d, di=di(1,d), dj=di(2,d), dk=di(3,d), ni=ni, nj=nj, nk=nk,        &
                                                 ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch, q_gpu=q_gpu,        &
                                                 lam_gpu=self%lam_gpu, fl_gpu=self%fly_f_gpu, limited=counts(1+d))
         case(3)
            call blend_positivity_fluxes_mhd_dev(d=d, di=di(1,d), dj=di(2,d), dk=di(3,d), ni=ni, nj=nj, nk=nk,        &
                                                 ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch, q_gpu=q_gpu,        &
                                                 lam_gpu=self%lam_gpu, fl_gpu=self%flz_f_gpu, limited=counts(1+d))
         endselect
      case(MODEL_MHD_ISO) ! issue #100, P5
         select case(d)
         case(1)
            call blend_positivity_fluxes_mhd_iso_dev(d=d, di=di(1,d), dj=di(2,d), dk=di(3,d), ni=ni, nj=nj, nk=nk,        &
                                                 ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch, q_gpu=q_gpu,        &
                                                 lam_gpu=self%lam_gpu, fl_gpu=self%flx_f_gpu, limited=counts(1+d))
         case(2)
            call blend_positivity_fluxes_mhd_iso_dev(d=d, di=di(1,d), dj=di(2,d), dk=di(3,d), ni=ni, nj=nj, nk=nk,        &
                                                 ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch, q_gpu=q_gpu,        &
                                                 lam_gpu=self%lam_gpu, fl_gpu=self%fly_f_gpu, limited=counts(1+d))
         case(3)
            call blend_positivity_fluxes_mhd_iso_dev(d=d, di=di(1,d), dj=di(2,d), dk=di(3,d), ni=ni, nj=nj, nk=nk,        &
                                                 ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch, q_gpu=q_gpu,        &
                                                 lam_gpu=self%lam_gpu, fl_gpu=self%flz_f_gpu, limited=counts(1+d))
         endselect
      case(MODEL_MHD_BARO) ! issue #100, P5
         select case(d)
         case(1)
            call blend_positivity_fluxes_mhd_baro_dev(d=d, di=di(1,d), dj=di(2,d), dk=di(3,d), ni=ni, nj=nj, nk=nk,        &
                                                 ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch, q_gpu=q_gpu,        &
                                                 lam_gpu=self%lam_gpu, fl_gpu=self%flx_f_gpu, limited=counts(1+d))
         case(2)
            call blend_positivity_fluxes_mhd_baro_dev(d=d, di=di(1,d), dj=di(2,d), dk=di(3,d), ni=ni, nj=nj, nk=nk,        &
                                                 ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch, q_gpu=q_gpu,        &
                                                 lam_gpu=self%lam_gpu, fl_gpu=self%fly_f_gpu, limited=counts(1+d))
         case(3)
            call blend_positivity_fluxes_mhd_baro_dev(d=d, di=di(1,d), dj=di(2,d), dk=di(3,d), ni=ni, nj=nj, nk=nk,        &
                                                 ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch, q_gpu=q_gpu,        &
                                                 lam_gpu=self%lam_gpu, fl_gpu=self%flz_f_gpu, limited=counts(1+d))
         endselect
      case(MODEL_MHD_EGLM)
         select case(d)
         case(1)
            call blend_positivity_fluxes_mhd_eglm_dev(d=d, di=di(1,d), dj=di(2,d), dk=di(3,d), ni=ni, nj=nj, nk=nk,   &
                                                      ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch, q_gpu=q_gpu,   &
                                                      lam_gpu=self%lam_gpu, fl_gpu=self%flx_f_gpu, limited=counts(1+d))
         case(2)
            call blend_positivity_fluxes_mhd_eglm_dev(d=d, di=di(1,d), dj=di(2,d), dk=di(3,d), ni=ni, nj=nj, nk=nk,   &
                                                      ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch, q_gpu=q_gpu,   &
                                                      lam_gpu=self%lam_gpu, fl_gpu=self%fly_f_gpu, limited=counts(1+d))
         case(3)
            call blend_positivity_fluxes_mhd_eglm_dev(d=d, di=di(1,d), dj=di(2,d), dk=di(3,d), ni=ni, nj=nj, nk=nk,   &
                                                      ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch, q_gpu=q_gpu,   &
                                                      lam_gpu=self%lam_gpu, fl_gpu=self%flz_f_gpu, limited=counts(1+d))
         endselect
      endselect
   enddo
   endassociate
   if (seam) call self%seam_sync_blend_dev
   call MPI_ALLREDUCE(MPI_IN_PLACE, counts, 5, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   if (sum(counts) > 0_I4P .and. mpih%myrank == 0) &
      print '(A)', mpih%myrankstr//'positivity limiter: '//trim(str(sum(counts(2:4))))//' faces limited, '// &
                   trim(str(counts(1)))//' inadmissible backbones at step '//trim(str(self%time%it))
   if (counts(5) > 0_I4P .and. mpih%myrank == 0) &
      print '(A)', mpih%myrankstr//'positivity limiter (non-finite): '//trim(str(counts(5)))// &
                   ' cells with a non-finite high-order flux took the backbone at step '//trim(str(self%time%it))
   endsubroutine limit_positivity_dev

   subroutine seam_lists(self, coarse, ccell, cface, cdst, fine, fcell, fface, fdst, fcc, fw)
   !< Host lists of this rank's seam skin cells (issue #50): `coarse` (or `fine`) selects the coarse (fine) seam faces;
   !< each entry has its interior cell `(i, j, k, b)`, its face `(axis, i, j, k, b)` in the flux arrays' indexing and its
   !< skin destination (`cdst`: skin cell of the coarse skins; `fdst`: compact fine store, `fcc`: the coarse skin cell
   !< covering it, `fw`: its weight in the coarse mean, 1/4, or 1/2 along the unrefined z of a quadtree, issue #46). The
   !< order is block, face, skin cell, as on the CPU.
   class(flume_fnl_object),   intent(in)  :: self                       !< The equation.
   logical,                   intent(in)  :: coarse, fine               !< Lists to build.
   integer(I4P), allocatable, intent(out) :: ccell(:,:), cface(:,:)     !< Coarse cells [4, n], faces [5, n].
   integer(I4P), allocatable, intent(out) :: cdst(:)                    !< Coarse skin destinations.
   integer(I4P), allocatable, intent(out) :: fcell(:,:), fface(:,:)     !< Fine cells [4, n], faces [5, n].
   integer(I4P), allocatable, intent(out) :: fdst(:), fcc(:)            !< Fine store slots, covering coarse skin cells.
   real(R8P),    allocatable, intent(out), optional :: fw(:)            !< Fine weights in the coarse means.
   integer(I4P)                           :: b, fec, s, c, m, nc, mc, mf !< Counters.
   integer(I4P)                           :: axis, sg, ioff, joff        !< Face axis, side, fine quadrant offsets.
   integer(I4P)                           :: ratios(2)                   !< Tangential refinement ratios (inner, outer).
   integer(I4P)                           :: i, j, k                     !< Cell indexes.

   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, idx=>self%adam%maps%inter_realm_face_register_index)
   do m=1, 2 ! count, then fill
      mc = 0 ; mf = 0
      do b=1, self%blocks_number
         do fec=1, 6
            s = idx(b, fec)
            if (s == 0_I4P) cycle
            if (self%seam%off(abs(s)) < 0_I4P) cycle
            if ((s > 0_I4P .and. .not.coarse) .or. (s < 0_I4P .and. .not.fine)) cycle
            axis = (fec + 1_I4P) / 2_I4P ; sg = merge(-1_I4P, 1_I4P, mod(fec, 2_I4P) == 1_I4P)
            ioff = 0_I4P ; joff = 0_I4P
            if (s < 0_I4P .and. allocated(self%adam%maps%amr_seam_quadrant)) then
               ioff = self%adam%maps%amr_seam_quadrant(1, b, fec) ; joff = self%adam%maps%amr_seam_quadrant(2, b, fec)
            endif
            nc = seam_face_cells(fec=fec, ni=ni, nj=nj, nk=nk)
            do c=1, nc
               call seam_skin_cell(axis=axis, sgn=sg, ni=ni, nj=nj, nk=nk, c=c, i=i, j=j, k=k)
               if (s > 0_I4P) then
                  mc = mc + 1
                  if (m == 1) cycle
                  ccell(:,mc) = [i, j, k, b]
                  cface(:,mc) = [axis, merge(merge(0_I4P, ni, sg < 0_I4P), i, axis == 1),   &
                                       merge(merge(0_I4P, nj, sg < 0_I4P), j, axis == 2),   &
                                       merge(merge(0_I4P, nk, sg < 0_I4P), k, axis == 3), b]
                  cdst(mc) = self%seam%off(s) + c
               else
                  mf = mf + 1
                  if (m == 1) cycle
                  fcell(:,mf) = [i, j, k, b]
                  fface(:,mf) = [axis, merge(merge(0_I4P, ni, sg < 0_I4P), i, axis == 1),   &
                                       merge(merge(0_I4P, nj, sg < 0_I4P), j, axis == 2),   &
                                       merge(merge(0_I4P, nk, sg < 0_I4P), k, axis == 3), b]
                  fdst(mf) = self%seam%fine_off(b, fec) + c
                  ratios = face_tangential_ratios(fec=fec, refine_ratio=self%adam%maps%refine_ratio)
                  fcc(mf) = self%seam%off(-s) + seam_fine_to_coarse(fec=fec, ni=ni, nj=nj, nk=nk, ioff=ioff, joff=joff, &
                                                                    ri=ratios(1), ro=ratios(2), c=c)
                  if (present(fw)) fw(mf) = 1._R8P / real(ratios(1) * ratios(2), R8P)
               endif
            enddo
         enddo
      enddo
      if (m == 1) allocate(ccell(4,mc), cface(5,mc), cdst(mc), fcell(4,mf), fface(5,mf), fdst(mf), fcc(mf))
      if (m == 1 .and. present(fw)) allocate(fw(mf))
   enddo
   endassociate
   endsubroutine seam_lists

   subroutine seam_sync_fluxes_dev(self, q_gpu)
   !< Seam synchronisation, first phase (issue #50; host twin of the CPU `seam_sync_fluxes`, fed by device gathers).
   class(flume_fnl_object), intent(inout) :: self                         !< The equation.
   real(R8P),               intent(in)    :: q_gpu(1:,         &
                                                     1-self%ngc:,&
                                                     1-self%ngc:,&
                                                     1-self%ngc:,&
                                                     1:)                    !< Conservative variables of the stage.
   integer(I4P), allocatable              :: ccell(:,:), cface(:,:), cdst(:) !< Coarse lists.
   integer(I4P), allocatable              :: fcell(:,:), fface(:,:), fdst(:), fcc(:) !< Fine lists.
   real(R8P),    allocatable              :: fw(:)                           !< Fine weights in the coarse means.
   real(R8P),    allocatable              :: buf(:,:), fhi(:,:)              !< Gathered states, fine face fluxes.
   real(R8P)                              :: qL(self%physics%nv,1), qR(self%physics%nv,1), fl(self%physics%nv,1) !< Face.
   integer(I4P)                           :: m                               !< Counter.

   associate(nv=>self%physics%nv)
   if (allocated(self%adam%maps%inter_realm_face_register_index)) then
      call self%seam_lists(coarse=.true., ccell=ccell, cface=cface, cdst=cdst, fine=.true., fcell=fcell, fface=fface, &
                           fdst=fdst, fcc=fcc, fw=fw)
      allocate(buf(nv,size(cdst)))
      call seam_gather_cells(cells=ccell, nv=nv, ngc=self%ngc, a_gpu=q_gpu, out=buf)
      do m=1, size(cdst)
         self%seam%qc(1:nv,cdst(m)) = buf(:,m)
      enddo
      deallocate(buf)
   endif
   call self%seam%reduce_states
   if (allocated(self%adam%maps%inter_realm_face_register_index)) then
      allocate(buf(nv,size(fdst)), fhi(nv,size(fdst)))
      call seam_gather_cells(cells=fcell, nv=nv, ngc=self%ngc, a_gpu=q_gpu, out=buf)
      call seam_gather_faces(faces=fface, nv=nv, flx_f_gpu=self%flx_f_gpu, fly_f_gpu=self%fly_f_gpu, &
                             flz_f_gpu=self%flz_f_gpu, out=fhi)
      do m=1, size(fdst)
         fl = 0._R8P
         if (fface(2+fface(1,m)-1,m) == 0_I4P) then ! the fine block's minimum face: the donor is the left state
            qL(:,1) = self%seam%qc(1:nv,fcc(m)) ; qR(:,1) = buf(:,m)
         else
            qL(:,1) = buf(:,m) ; qR(:,1) = self%seam%qc(1:nv,fcc(m))
         endif
         select case(self%physics%model)
         case(MODEL_EULER)
            call compute_backbone_fluxes_euler_host(n=1, d=fface(1,m), gamma=self%physics%gamma,              &
                                                    ch=self%physics%mhd%glm_ch, qL=qL, qR=qR, flo=fl)
         case(MODEL_EULER_PS)
            call compute_backbone_fluxes_euler_ps_host(n=1, d=fface(1,m), gamma=self%physics%gamma,              &
                                                    ch=self%physics%mhd%glm_ch, qL=qL, qR=qR, flo=fl)
         case(MODEL_EULER_DE_PS)
            call compute_backbone_fluxes_euler_de_ps_host(n=1, d=fface(1,m), gamma=self%physics%gamma,              &
                                                    ch=self%physics%mhd%glm_ch, qL=qL, qR=qR, flo=fl)
         case(MODEL_EULER_DE)
            call compute_backbone_fluxes_euler_de_host(n=1, d=fface(1,m), gamma=self%physics%gamma,              &
                                                    ch=self%physics%mhd%glm_ch, qL=qL, qR=qR, flo=fl)
         case(MODEL_EULER_ISO) ! issue #100, P4: the density-only limiter (internal_energy = rho)
            call compute_backbone_fluxes_euler_iso_host(n=1, d=fface(1,m), gamma=self%physics%eos_arg,              &
                                                    ch=self%physics%mhd%glm_ch, qL=qL, qR=qR, flo=fl)
         case(MODEL_EULER_BARO) ! issue #100, P4: the density-only limiter (internal_energy = rho)
            call compute_backbone_fluxes_euler_baro_host(n=1, d=fface(1,m), gamma=self%physics%eos_arg,              &
                                                    ch=self%physics%mhd%glm_ch, qL=qL, qR=qR, flo=fl)
         case(MODEL_MHD)
            call compute_backbone_fluxes_mhd_host(n=1, d=fface(1,m), gamma=self%physics%gamma,                &
                                                  ch=self%physics%mhd%glm_ch, qL=qL, qR=qR, flo=fl)
         case(MODEL_MHD_ISO) ! issue #100, P5
            call compute_backbone_fluxes_mhd_iso_host(n=1, d=fface(1,m), gamma=self%physics%eos_arg,                &
                                                  ch=self%physics%mhd%glm_ch, qL=qL, qR=qR, flo=fl)
         case(MODEL_MHD_BARO) ! issue #100, P5
            call compute_backbone_fluxes_mhd_baro_host(n=1, d=fface(1,m), gamma=self%physics%eos_arg,                &
                                                  ch=self%physics%mhd%glm_ch, qL=qL, qR=qR, flo=fl)
         case(MODEL_MHD_EGLM)
            call compute_backbone_fluxes_mhd_eglm_host(n=1, d=fface(1,m), gamma=self%physics%gamma,           &
                                                       ch=self%physics%mhd%glm_ch, qL=qL, qR=qR, flo=fl)
         endselect
         self%seam%fine_lo(1:nv,fdst(m)) = fl(:,1)
         self%seam%fine_hi(1:nv,fdst(m)) = fhi(:,m)
         self%seam%flo(1:nv,fcc(m)) = self%seam%flo(1:nv,fcc(m)) + fw(m) * fl(:,1)
         self%seam%fhi(1:nv,fcc(m)) = self%seam%fhi(1:nv,fcc(m)) + fw(m) * fhi(:,m)
      enddo
   endif
   endassociate
   call self%seam%reduce_fluxes
   endsubroutine seam_sync_fluxes_dev

   subroutine seam_sync_factors_dev(self, q_gpu, dbad, dnonfinite)
   !< Seam synchronisation, second phase (issue #50; host twin of the CPU `seam_sync_factors`): gather the seam cells'
   !< stencils, auxiliary variables and face fluxes, recompute their factors with the seam faces overridden on the
   !< host, scatter them to the device factors.
   class(flume_fnl_object), intent(inout) :: self                      !< The equation.
   real(R8P),               intent(in)    :: q_gpu(1:,         &
                                                     1-self%ngc:,&
                                                     1-self%ngc:,&
                                                     1-self%ngc:,&
                                                     1:)                 !< Conservative variables of the stage.
   integer(I4P),            intent(inout) :: dbad                      !< Inadmissible backbones count.
   integer(I4P),            intent(inout) :: dnonfinite                !< Non-finite cells count.
   integer(I4P), allocatable              :: cell(:,:), face(:,:)      !< Seam cells (i, j, k, b), their faces.
   logical,      allocatable              :: omask(:,:)                !< Overridden faces.
   real(R8P),    allocatable              :: olo(:,:,:), ohi(:,:,:)    !< Override fluxes.
   real(R8P),    allocatable              :: qs(:,:,:,:), qa(:,:)      !< Gathered stencils, auxiliary variables.
   real(R8P),    allocatable              :: fh(:,:), ds(:,:), lam(:,:) !< Gathered face fluxes, steps; factors.
   real(R8P),    allocatable              :: gcs(:,:)                  !< Gathered gravity energy correction.
   real(R8P),    allocatable              :: ps(:,:,:,:)               !< Gathered potential stencils (issue #81).
   logical                                :: mask(6)                   !< Seam faces of a cell.
   integer(I4P)                           :: n, m, b, i, j, k, fec, s  !< Counters.
   integer(I4P)                           :: c, db, dn                 !< Skin index, count changes.

   if (.not.allocated(self%adam%maps%inter_realm_face_register_index)) return
   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, nv=>self%physics%nv, idx=>self%adam%maps%inter_realm_face_register_index)
   do m=1, 2 ! count, then fill
      n = 0
      do b=1, self%blocks_number
         if (all(idx(b,:) == 0_I4P)) cycle
         do k=1, nk
            do j=1, nj
               do i=1, ni
                  do fec=1, 6
                     s = idx(b, fec)
                     mask(fec) = .false.
                     if (s == 0_I4P .or. self%adam%grid%null_xyz((fec + 1) / 2)) cycle
                     if (self%seam%off(abs(s)) < 0_I4P) cycle
                     select case(fec)
                     case(1) ; mask(fec) = i == 1
                     case(2) ; mask(fec) = i == ni
                     case(3) ; mask(fec) = j == 1
                     case(4) ; mask(fec) = j == nj
                     case(5) ; mask(fec) = k == 1
                     case(6) ; mask(fec) = k == nk
                     endselect
                  enddo
                  if (.not.any(mask)) cycle
                  n = n + 1
                  if (m == 1) cycle
                  cell(:,n) = [i, j, k, b]
                  omask(:,n) = mask
                  face(:,6*(n-1)+1) = [1, i-1, j, k, b] ; face(:,6*(n-1)+2) = [1, i, j, k, b]
                  face(:,6*(n-1)+3) = [2, i, j-1, k, b] ; face(:,6*(n-1)+4) = [2, i, j, k, b]
                  face(:,6*(n-1)+5) = [3, i, j, k-1, b] ; face(:,6*(n-1)+6) = [3, i, j, k, b]
                  ds(:,n) = self%adam%field%dxyz(:,b)
                  do fec=1, 6
                     if (.not.mask(fec)) cycle
                     s = idx(b, fec)
                     c = seam_skin_index(fec=fec, ni=ni, nj=nj, i=i, j=j, k=k)
                     if (s > 0_I4P) then
                        olo(:,fec,n) = self%seam%flo(1:nv,self%seam%off(s)+c)
                        ohi(:,fec,n) = self%seam%fhi(1:nv,self%seam%off(s)+c)
                     else
                        olo(:,fec,n) = self%seam%fine_lo(1:nv,self%seam%fine_off(b,fec)+c)
                        ohi(:,fec,n) = self%seam%fine_hi(1:nv,self%seam%fine_off(b,fec)+c)
                     endif
                  enddo
               enddo
            enddo
         enddo
      enddo
      if (m == 1) then
         if (n == 0) exit
         allocate(cell(4,n), face(5,6*n), omask(6,n), olo(nv,6,n), ohi(nv,6,n), ds(3,n))
         olo = 0._R8P ; ohi = 0._R8P
      endif
   enddo
   if (n > 0) then
      allocate(qs(nv,2*self%weno%S+1,3,n), qa(self%physics%nv_aux,n), fh(nv,6*n), lam(2,n), gcs(1,n), ps(1,3,3,n))
      call seam_gather_cells(cells=cell, nv=1_I4P, ngc=self%ngc, a_gpu=self%gcor_gpu, out=gcs)
      ps = 0._R8P
      if (self%physics%gravity%has_potential) &
         call seam_gather_stencils(cells=cell, nv=1_I4P, ngc=self%ngc, s=1_I4P, q_gpu=self%phi_grav_gpu, out=ps)
      call seam_gather_stencils(cells=cell, nv=nv, ngc=self%ngc, s=self%weno%S, q_gpu=q_gpu, out=qs)
      call seam_gather_cells(cells=cell, nv=self%physics%nv_aux, ngc=self%ngc, a_gpu=self%q_aux_gpu, out=qa)
      call seam_gather_faces(faces=face, nv=nv, flx_f_gpu=self%flx_f_gpu, fly_f_gpu=self%fly_f_gpu, &
                             flz_f_gpu=self%flz_f_gpu, out=fh)
      ! the EOS parameter (issue #100): gamma, or c0^2 / the table id of a barotropic gas
      associate(gamma=>self%physics%eos_arg, ch=>self%physics%mhd%glm_ch, is_null=>self%adam%grid%null_xyz, &
                dt=>self%limiter_dt, hs=>self%weno%S, g=>self%physics%gravity%g_uniform,                       &
                has_phi=>self%physics%gravity%has_potential)
      select case(self%physics%model)
      case(MODEL_EULER)
         call compute_seam_positivity_factors_euler_host(ncells=n, hs=hs, gamma=gamma, ch=ch, damping=0._R8P, dt=dt, g=g, &
                                                         has_phi=has_phi, ps=ps,                                 &
                                                         ds=ds, is_null=is_null, qs=qs, qa=qa,                     &
                                                         fh=reshape(fh, [nv, 6, n]), omask=omask, olo=olo,         &
                                                         ohi=ohi, gcs=gcs(1,:), lam=lam(1,:), lsrc=lam(2,:), &
                                                         dbad=db, dnonfinite=dn)
      case(MODEL_EULER_PS)
         call compute_seam_positivity_factors_euler_ps_host(ncells=n, hs=hs, gamma=gamma, ch=ch, damping=0._R8P, dt=dt, g=g, &
                                                         has_phi=has_phi, ps=ps,                                 &
                                                         ds=ds, is_null=is_null, qs=qs, qa=qa,                     &
                                                         fh=reshape(fh, [nv, 6, n]), omask=omask, olo=olo,         &
                                                         ohi=ohi, gcs=gcs(1,:), lam=lam(1,:), lsrc=lam(2,:), &
                                                         dbad=db, dnonfinite=dn)
      case(MODEL_EULER_DE_PS)
         call compute_seam_positivity_factors_euler_de_ps_host(ncells=n, hs=hs, gamma=gamma, ch=ch, damping=0._R8P, dt=dt, g=g, &
                                                         has_phi=has_phi, ps=ps,                                 &
                                                         ds=ds, is_null=is_null, qs=qs, qa=qa,                     &
                                                         fh=reshape(fh, [nv, 6, n]), omask=omask, olo=olo,         &
                                                         ohi=ohi, gcs=gcs(1,:), lam=lam(1,:), lsrc=lam(2,:), &
                                                         dbad=db, dnonfinite=dn)
      case(MODEL_EULER_DE)
         call compute_seam_positivity_factors_euler_de_host(ncells=n, hs=hs, gamma=gamma, ch=ch, damping=0._R8P, dt=dt, g=g, &
                                                         has_phi=has_phi, ps=ps,                                 &
                                                         ds=ds, is_null=is_null, qs=qs, qa=qa,                     &
                                                         fh=reshape(fh, [nv, 6, n]), omask=omask, olo=olo,         &
                                                         ohi=ohi, gcs=gcs(1,:), lam=lam(1,:), lsrc=lam(2,:), &
                                                         dbad=db, dnonfinite=dn)
      case(MODEL_EULER_ISO) ! issue #100, P4: the density-only limiter (internal_energy = rho)
         call compute_seam_positivity_factors_euler_iso_host(ncells=n, hs=hs, gamma=gamma, ch=ch, damping=0._R8P, dt=dt, g=g, &
                                                         has_phi=has_phi, ps=ps,                                 &
                                                         ds=ds, is_null=is_null, qs=qs, qa=qa,                     &
                                                         fh=reshape(fh, [nv, 6, n]), omask=omask, olo=olo,         &
                                                         ohi=ohi, gcs=gcs(1,:), lam=lam(1,:), lsrc=lam(2,:), &
                                                         dbad=db, dnonfinite=dn)
      case(MODEL_EULER_BARO) ! issue #100, P4: the density-only limiter (internal_energy = rho)
         call compute_seam_positivity_factors_euler_baro_host(ncells=n, hs=hs, gamma=gamma, ch=ch, damping=0._R8P, dt=dt, g=g, &
                                                         has_phi=has_phi, ps=ps,                                 &
                                                         ds=ds, is_null=is_null, qs=qs, qa=qa,                     &
                                                         fh=reshape(fh, [nv, 6, n]), omask=omask, olo=olo,         &
                                                         ohi=ohi, gcs=gcs(1,:), lam=lam(1,:), lsrc=lam(2,:), &
                                                         dbad=db, dnonfinite=dn)
      case(MODEL_MHD)
         call compute_seam_positivity_factors_mhd_host(ncells=n, hs=hs, gamma=gamma, ch=ch, damping=0._R8P, dt=dt, g=g, &
                                                       has_phi=has_phi, ps=ps,                                 &
                                                       ds=ds, is_null=is_null, qs=qs, qa=qa,                     &
                                                       fh=reshape(fh, [nv, 6, n]), omask=omask, olo=olo,         &
                                                       ohi=ohi, gcs=gcs(1,:), lam=lam(1,:), lsrc=lam(2,:), &
                                                         dbad=db, dnonfinite=dn)
      case(MODEL_MHD_ISO) ! issue #100, P5
         call compute_seam_positivity_factors_mhd_iso_host(ncells=n, hs=hs, gamma=gamma, ch=ch, damping=0._R8P, dt=dt, g=g, &
                                                       has_phi=has_phi, ps=ps,                                 &
                                                       ds=ds, is_null=is_null, qs=qs, qa=qa,                     &
                                                       fh=reshape(fh, [nv, 6, n]), omask=omask, olo=olo,         &
                                                       ohi=ohi, gcs=gcs(1,:), lam=lam(1,:), lsrc=lam(2,:), &
                                                         dbad=db, dnonfinite=dn)
      case(MODEL_MHD_BARO) ! issue #100, P5
         call compute_seam_positivity_factors_mhd_baro_host(ncells=n, hs=hs, gamma=gamma, ch=ch, damping=0._R8P, dt=dt, g=g, &
                                                       has_phi=has_phi, ps=ps,                                 &
                                                       ds=ds, is_null=is_null, qs=qs, qa=qa,                     &
                                                       fh=reshape(fh, [nv, 6, n]), omask=omask, olo=olo,         &
                                                       ohi=ohi, gcs=gcs(1,:), lam=lam(1,:), lsrc=lam(2,:), &
                                                         dbad=db, dnonfinite=dn)
      case(MODEL_MHD_EGLM)
         call compute_seam_positivity_factors_mhd_eglm_host(ncells=n, hs=hs, gamma=gamma, ch=ch,                    &
                                                            damping=self%physics%mhd%glm_damping, dt=dt, g=g, ds=ds,    &
                                                            has_phi=has_phi, ps=ps,                                     &
                                                            is_null=is_null, qs=qs, qa=qa,                         &
                                                            fh=reshape(fh, [nv, 6, n]), omask=omask, olo=olo,      &
                                                            ohi=ohi, gcs=gcs(1,:), lam=lam(1,:), lsrc=lam(2,:), &
                                                         dbad=db, dnonfinite=dn)
      endselect
      endassociate
      call seam_scatter_cells(cells=cell, nv=2_I4P, ngc=self%ngc, in=lam, a_gpu=self%lam_gpu)
      dbad = dbad + db
      dnonfinite = dnonfinite + dn
   endif
   endassociate
   endsubroutine seam_sync_factors_dev

   subroutine seam_sync_theta_dev(self)
   !< Seam synchronisation, third phase (issue #50; host twin of the CPU `seam_sync_theta`).
   class(flume_fnl_object), intent(inout) :: self                         !< The equation.
   integer(I4P), allocatable              :: ccell(:,:), cface(:,:), cdst(:) !< Coarse lists.
   integer(I4P), allocatable              :: fcell(:,:), fface(:,:), fdst(:), fcc(:) !< Fine lists.
   real(R8P),    allocatable              :: lam(:,:)                        !< Gathered factors.
   integer(I4P)                           :: m                               !< Counter.

   if (allocated(self%adam%maps%inter_realm_face_register_index)) then
      call self%seam_lists(coarse=.true., ccell=ccell, cface=cface, cdst=cdst, fine=.true., fcell=fcell, fface=fface, &
                           fdst=fdst, fcc=fcc)
      allocate(lam(1,size(fdst)))
      call seam_gather_cells(cells=fcell, nv=1_I4P, ngc=self%ngc, a_gpu=self%lam_gpu, out=lam)
      do m=1, size(fdst)
         self%seam%lmin(fcc(m)) = min(self%seam%lmin(fcc(m)), lam(1,m))
      enddo
      deallocate(lam)
   endif
   call self%seam%reduce_factors
   if (allocated(self%adam%maps%inter_realm_face_register_index)) then
      allocate(lam(1,size(cdst)))
      call seam_gather_cells(cells=ccell, nv=1_I4P, ngc=self%ngc, a_gpu=self%lam_gpu, out=lam)
      do m=1, size(cdst)
         self%seam%th(cdst(m)) = max(0._R8P, min(1._R8P, lam(1,m), self%seam%lmin(cdst(m))))
      enddo
   endif
   call self%seam%reduce_theta
   endsubroutine seam_sync_theta_dev

   subroutine seam_sync_blend_dev(self)
   !< Seam synchronisation, last phase (issue #50; host twin of the CPU `seam_sync_blend`): the seam face fluxes with
   !< the seam factor, scattered to the device face fluxes.
   class(flume_fnl_object), intent(inout) :: self                         !< The equation.
   integer(I4P), allocatable              :: ccell(:,:), cface(:,:), cdst(:) !< Coarse lists.
   integer(I4P), allocatable              :: fcell(:,:), fface(:,:), fdst(:), fcc(:) !< Fine lists.
   real(R8P),    allocatable              :: fl(:,:)                         !< Seam face fluxes.
   real(R8P)                              :: th                              !< Seam factor.
   integer(I4P)                           :: m                               !< Counter.

   if (.not.allocated(self%adam%maps%inter_realm_face_register_index)) return
   associate(nv=>self%physics%nv)
   call self%seam_lists(coarse=.true., ccell=ccell, cface=cface, cdst=cdst, fine=.true., fcell=fcell, fface=fface, &
                        fdst=fdst, fcc=fcc)
   allocate(fl(nv,size(cdst)))
   do m=1, size(cdst)
      th = self%seam%th(cdst(m))
      fl(:,m) = self%seam%flo(1:nv,cdst(m))
      if (th > 0._R8P) fl(:,m) = fl(:,m) + th * (self%seam%fhi(1:nv,cdst(m)) - fl(:,m))
   enddo
   call seam_scatter_faces(faces=cface, nv=nv, in=fl, flx_f_gpu=self%flx_f_gpu, fly_f_gpu=self%fly_f_gpu, &
                           flz_f_gpu=self%flz_f_gpu)
   deallocate(fl)
   allocate(fl(nv,size(fdst)))
   do m=1, size(fdst)
      th = self%seam%th(fcc(m))
      fl(:,m) = self%seam%fine_lo(1:nv,fdst(m))
      if (th > 0._R8P) fl(:,m) = fl(:,m) + th * (self%seam%fine_hi(1:nv,fdst(m)) - fl(:,m))
   enddo
   call seam_scatter_faces(faces=fface, nv=nv, in=fl, flx_f_gpu=self%flx_f_gpu, fly_f_gpu=self%fly_f_gpu, &
                           flz_f_gpu=self%flz_f_gpu)
   endassociate
   endsubroutine seam_sync_blend_dev

   subroutine save_residuals(self, dq)
   !< Save residuals history (L2 norm of dq on the device, MPI-reduced, rank 0 writes): of `dq` when given (the stepper's
   !< residual register inside a stage, #175 3.1), else of `dq_gpu` (the step residual).
   class(flume_fnl_object), intent(inout)        :: self                                             !< The equation.
   real(R8P),               intent(in), optional :: dq(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Residual to log.
   integer(I4P)                                  :: v                                                !< Counter.

   if (.not.self%time%is_to_save(cadence=self%io%residuals_save)) return
   if (present(dq)) then
      call compute_normL2_residuals_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, nv=self%nv, &
                                        blocks_number=self%blocks_number, dq_gpu=dq, norm=self%adam%field%residuals)
   else
      call compute_normL2_residuals_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, nv=self%nv, &
                                        blocks_number=self%blocks_number, dq_gpu=self%dq_gpu, norm=self%adam%field%residuals)
   endif
   do v=1, self%nv
      call MPI_ALLREDUCE(MPI_IN_PLACE, self%adam%field%residuals(v), 1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
      self%adam%field%residuals(v) = sqrt(self%adam%field%residuals(v)) / sqrt(real(self%ni*self%nj*self%nk, R8P))
   enddo
   if (mpih%myrank == 0) call self%io%save_residuals(it=self%time%it, time=self%time%time*self%units%time_output(), &
                                                         blocks_number=self%blocks_number,                             &
                                                         residuals=self%adam%field%residuals*                          &
                                                                   self%output_factors(self%dq_name))
   endsubroutine save_residuals

   subroutine save_simulation_data(self, realm)
   !< Save fields, restart, slices and conservation history, each on its own cadence; state copied to host only when
   !< saved.
   class(flume_fnl_object), intent(inout)                   :: self      !< The equation.
   type(realm_pointer),     intent(inout), optional, target :: realm(:)  !< Sibling realms.
   logical                                                  :: is_slices !< Slices save step.

   is_slices = self%slices%is_to_save(it=self%time%it, it_max=self%time%it_max, time=self%time%time, &
                                      time_max=self%time%time_max)
   if (self%time%is_to_save(cadence=self%io%it_save) .or. self%time%is_to_save(cadence=self%io%restart_save) .or. &
       is_slices) then
      ! the stage order: inter-realm seams first, then the intra-realm ghosts and the boundary conditions, so that the
      ! saved ghosts (edges and corners included) are those the residual stencils read; with [diagnostics]
      ! ghost_poison every ghost is NaN before the fill, so one the fill misses or reads too early shows (issue #65)
      if (self%diagnostics%ghost_poison) call poison_ghosts_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,     &
                                                               nv=self%nv, blocks_number=self%blocks_number,          &
                                                               is_null=self%adam%grid%null_xyz, q_gpu=self%q_gpu)
      if (present(realm)) call seam_fill_all(self=self, realm=realm)
      call self%update_ghost(q_gpu=self%q_gpu)
      call self%copy_gpu_cpu
      if (self%time%is_to_save(cadence=self%io%it_save)) call self%save_xh5f(with_ghost=.true.)
      if (self%time%is_to_save(cadence=self%io%it_save)) call self%save_solid_loads ! issue #170, 4.3 (nothing without the key)
      if (self%time%is_to_save(cadence=self%io%restart_save)) call self%save_restart_files
      if (is_slices) call self%save_slices
   endif
   call self%compute_conservation
   call self%save_wall_history ! issue #119, T3.7 (nothing without the key)
   endsubroutine save_simulation_data

   subroutine set_boundary_conditions(self, q_gpu)
   !< Set boundary conditions on the device crown maps: three passes (rows beyond one, two, three realm faces), crown by
   !< crown within each (see the CPU `set_boundary_conditions`, issue #65 P0).
   class(flume_fnl_object), intent(inout) :: self              !< The equation.
   real(R8P),               intent(inout) :: q_gpu(1:,         &
                                                   1-self%ngc:,&
                                                   1-self%ngc:,&
                                                   1-self%ngc:,&
                                                   1:)         !< Conservative variables.
   integer(I4P)                           :: crown             !< Crown counter.
   integer(I4P)                           :: pass              !< Pass: realm faces the rows lie beyond.
   integer(I4P)                           :: face_kind(6)      !< Kind of each realm face, BC_SEAM for a seam.
   real(R8P)                              :: psi_energy        !< 1 if the total energy holds psi^2 / 2 (EGLM).

   if (.not.associated(self%field_fnl%maps%local_map_bc_crown_gpu)) return
   if (.not.allocated(self%bc_pass_range)) call mpih%error_stop(msg=': set_boundary_conditions: the BC rows by '// &
                                                                  'pass are not built (build_bc_pass_rows)')
   psi_energy = merge(1._R8P, 0._R8P, self%physics%model == MODEL_MHD_EGLM)
   face_kind = self%bc%bc_type
   where (self%adam%maps%seam_face) face_kind = BC_SEAM
   do pass=1, 3
      ! the digital-filter inflow (issue #119, T3.7): its face ghosts after the face pass, before the edge rows read them
      if (pass == 2_I4P .and. self%bc%df%is_active .and. associated(self%df_rows_gpu)) &
         call set_inflow_df_dev(ngc=self%ngc, nrows=self%bc%df%nrows, df_rows_gpu=self%df_rows_gpu, df_q_gpu=self%df_q_gpu, &
                                q_gpu=q_gpu)
      ! the recycling inflow (issue #121, S5): the same kernel, its own rows
      if (pass == 2_I4P .and. self%bc%rr%is_active .and. associated(self%rr_rows_gpu)) &
         call set_inflow_df_dev(ngc=self%ngc, nrows=self%bc%rr%nrows, df_rows_gpu=self%rr_rows_gpu, df_q_gpu=self%rr_q_gpu, &
                                q_gpu=q_gpu)
      do crown=1, self%ngc
         if (self%bc_pass_range(2,pass,crown) < self%bc_pass_range(1,pass,crown)) cycle ! no row of this pass
         call set_boundary_conditions_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, nv=self%nv,               &
                                          nv_mhd=self%physics%nv_mhd, nv_entropy=self%physics%nv_entropy,          &
                                          crown=crown,                                                             &
                                          pass=pass, face_kind=face_kind, gamma=self%physics%gamma,                &
                                          R=self%physics%R, psi_energy=psi_energy,                                 &
                                          wall_velocity=self%bc%wall_velocity,                                     &
                                          wall_temperature=self%bc%wall_temperature,                               &
                                          nr_par=self%bc%nr_par, sg_par=self%bc%sg_par,                            &
                                          g=self%physics%gravity%g_uniform,                                        &
                                          has_phi=self%physics%gravity%has_potential, phi_gpu=self%phi_grav_gpu,   &
                                          local_map_bc_crown_gpu=self%field_fnl%maps%local_map_bc_crown_gpu,       &
                                          row_first=self%bc_pass_range(1,pass,crown),                              &
                                          row_last=self%bc_pass_range(2,pass,crown), bc_rows_gpu=self%bc_rows_gpu, &
                                          q_inflow_gpu=self%q_inflow_gpu, wall_sign_gpu=self%wall_sign_gpu,        &
                                          dxyz_gpu=self%field_fnl%dxyz_gpu, x_cell_gpu=self%field_fnl%x_cell_gpu,  &
                                          q_gpu=q_gpu)
      enddo
   enddo
   endsubroutine set_boundary_conditions

   subroutine build_bc_pass_rows(self)
   !< Group the rows of the BC crown map by pass, per crown, for `set_boundary_conditions` (issue #90, F-A'): pass p
   !< (rows beyond p realm faces: 1 faces, 2 edges, 3 corners) of crown c is `bc_rows_gpu(r1:r2,c)`, with
   !< `[r1, r2] = bc_pass_range(:,p,c)` (empty when r2 < r1), so each launch visits its own rows only. The rows are
   !< the live ones (block > 0) in map order; built from the host map, after every copy of the device map.
   class(flume_fnl_object), intent(inout) :: self                !< The equation.
   integer(I4P), allocatable              :: rows(:,:)           !< Rows by pass, per crown.
   integer(I4P)                           :: crown, pass, c, n   !< Counters.
   integer(I4P)                           :: fec                 !< Row fec.

   if (associated(self%bc_rows_gpu)) then
      call dev_free(self%bc_rows_gpu, mydev)
      nullify(self%bc_rows_gpu)
   endif
   if (allocated(self%bc_pass_range)) deallocate(self%bc_pass_range)
   if (.not.allocated(self%adam%maps%local_map_bc_crown)) return
   associate(map=>self%adam%maps%local_map_bc_crown)
   allocate(rows(max(size(map, dim=1), 1), size(map, dim=3)), source=0_I4P)
   allocate(self%bc_pass_range(2, 3, size(map, dim=3)))
   do crown=1, size(map, dim=3)
      n = 0_I4P
      do pass=1, 3
         self%bc_pass_range(1,pass,crown) = n + 1_I4P
         do c=1, size(map, dim=1)
            if (map(c,1,crown) <= 0_I8P) cycle
            fec = int(map(c,9,crown), I4P)
            if (abs(FEC_TO_DELTA(1,fec)) + abs(FEC_TO_DELTA(2,fec)) + abs(FEC_TO_DELTA(3,fec)) /= pass) cycle
            n = n + 1_I4P
            rows(n,crown) = c
         enddo
         self%bc_pass_range(2,pass,crown) = n
      enddo
   enddo
   endassociate
   call dev_assign_to_device(src=rows, dst=self%bc_rows_gpu)
   call self%inflow_df_to_device ! the digital-filter rows follow the map (issue #119, T3.7)
   call self%inflow_rr_to_device ! the recycling rows too (issue #121, S5)
   endsubroutine build_bc_pass_rows

   subroutine inflow_df_to_device(self)
   !< List the digital-filter inflow ghost rows from the host map and copy them and their states to the device (issue #119,
   !< T3.7): once per step (the states change) and after every copy of the map. The device arrays hold at least one column,
   !< so a rank without rows copies no zero-size array (issue #82).
   class(flume_fnl_object), intent(inout) :: self    !< The equation.
   integer(I4P), allocatable              :: rows(:,:) !< Rows, padded to one column.
   real(R8P),    allocatable              :: qr(:,:)   !< States, padded to one column.
   integer(I4P)                           :: n       !< Columns.

   if (.not.self%bc%df%is_active) return
   if (.not.allocated(self%adam%maps%local_map_bc_crown)) return
   call self%bc%df%build_rows(crown_map=self%adam%maps%local_map_bc_crown, x_cell=self%adam%field%x_cell, &
                              y_cell=self%adam%field%y_cell, z_cell=self%adam%field%z_cell)
   n = max(1_I4P, self%bc%df%nrows)
   allocate(rows(4, n), source=1_I4P)
   allocate(qr(5, n), source=0._R8P)
   if (self%bc%df%nrows > 0_I4P) then
      rows(:,1:self%bc%df%nrows) = self%bc%df%rows(:,1:self%bc%df%nrows)
      qr(:,1:self%bc%df%nrows) = self%bc%df%q_rows(:,1:self%bc%df%nrows)
   endif
   if (associated(self%df_rows_gpu)) then
      if (size(self%df_rows_gpu, dim=2) /= n) call free_inflow_df_rows(self)
   endif
   if (associated(self%df_rows_gpu)) then
      call dev_memcpy_to_device(dst=self%df_rows_gpu, src=rows)
      call dev_memcpy_to_device(dst=self%df_q_gpu, src=qr)
   else
      call dev_assign_to_device(src=rows, dst=self%df_rows_gpu)
      call dev_assign_to_device(src=qr, dst=self%df_q_gpu)
   endif
   endsubroutine inflow_df_to_device

   subroutine wall_history_to_host(self)
   !< Copy the committed state to the host for the wall-model history (issue #119, T3.7): the blocks in use only, the state only.
   class(flume_fnl_object), intent(inout) :: self !< The equation.

   call copy_blocks_transposed(blocks_number=self%blocks_number, ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                               nv=self%nv, a=self%q, a_gpu=self%q_gpu, to_device=.false.)
   endsubroutine wall_history_to_host

   subroutine inflow_rr_gather(self, q_rec)
   !< Gather the recycling plane's cells of this rank (`bc%rr%rec_cells`, (i, j, k, b)) from the device state (issue #121, S5).
   class(flume_fnl_object), intent(inout) :: self       !< The equation.
   real(R8P),               intent(inout) :: q_rec(:,:) !< Conservative state of the cells [5, nrec].

   if (self%bc%rr%nrec == 0_I4P) return
   call seam_gather_cells(cells=self%bc%rr%rec_cells, nv=5_I4P, ngc=self%ngc, a_gpu=self%q_gpu, out=q_rec)
   endsubroutine inflow_rr_gather

   subroutine inflow_rr_to_device(self)
   !< List the recycling inflow ghost rows from the host map and the plane of the step, and copy them and their states to the
   !< device (issue #121, S5): once per step (the plane changes) and after every copy of the map; none before the first plane.
   !< The device arrays hold at least one column, so a rank without rows copies no zero-size array (issue #82).
   class(flume_fnl_object), intent(inout) :: self      !< The equation.
   integer(I4P), allocatable              :: rows(:,:) !< Rows, padded to one column.
   real(R8P),    allocatable              :: qr(:,:)   !< States, padded to one column.
   integer(I4P)                           :: n         !< Columns.

   if (.not.self%bc%rr%is_active) return
   if (.not.self%bc%rr%has_plane) return
   if (.not.allocated(self%adam%maps%local_map_bc_crown)) return
   call self%bc%rr%build_rows(crown_map=self%adam%maps%local_map_bc_crown, x_cell=self%adam%field%x_cell, &
                              y_cell=self%adam%field%y_cell, z_cell=self%adam%field%z_cell)
   n = max(1_I4P, self%bc%rr%nrows)
   allocate(rows(4, n), source=1_I4P)
   allocate(qr(5, n), source=0._R8P)
   if (self%bc%rr%nrows > 0_I4P) then
      rows(:,1:self%bc%rr%nrows) = self%bc%rr%rows(:,1:self%bc%rr%nrows)
      qr(:,1:self%bc%rr%nrows) = self%bc%rr%q_rows(:,1:self%bc%rr%nrows)
   endif
   if (associated(self%rr_rows_gpu)) then
      if (size(self%rr_rows_gpu, dim=2) /= n) call free_inflow_rr_rows(self)
   endif
   if (associated(self%rr_rows_gpu)) then
      call dev_memcpy_to_device(dst=self%rr_rows_gpu, src=rows)
      call dev_memcpy_to_device(dst=self%rr_q_gpu, src=qr)
   else
      call dev_assign_to_device(src=rows, dst=self%rr_rows_gpu)
      call dev_assign_to_device(src=qr, dst=self%rr_q_gpu)
   endif
   endsubroutine inflow_rr_to_device

   subroutine free_inflow_rr_rows(self)
   !< Free the device recycling inflow rows.
   class(flume_fnl_object), intent(inout) :: self !< The equation.

   if (associated(self%rr_rows_gpu)) then
      call dev_free(self%rr_rows_gpu, mydev)
      nullify(self%rr_rows_gpu)
   endif
   if (associated(self%rr_q_gpu)) then
      call dev_free(self%rr_q_gpu, mydev)
      nullify(self%rr_q_gpu)
   endif
   endsubroutine free_inflow_rr_rows

   subroutine free_inflow_df_rows(self)
   !< Free the device digital-filter inflow rows.
   class(flume_fnl_object), intent(inout) :: self !< The equation.

   if (associated(self%df_rows_gpu)) then
      call dev_free(self%df_rows_gpu, mydev)
      nullify(self%df_rows_gpu)
   endif
   if (associated(self%df_q_gpu)) then
      call dev_free(self%df_q_gpu, mydev)
      nullify(self%df_q_gpu)
   endif
   endsubroutine free_inflow_df_rows

   subroutine update_ghost(self, q_gpu, ib_rows)
   !< Update ghost cells on the device: intra-realm local copies, GPU-direct MPI exchange, boundary conditions, then the
   !< positivity blend of the inadmissible face ghosts (issue #50, D2; see the CPU `update_ghost`). With `ib_rows`, the
   !< local copies and the MPI exchange fill only the ghost cells the eikonal sweeps read (`ib_maps`, #156 L2); the
   !< device copy of those maps follows their host builds.
   class(flume_fnl_object), intent(inout)        :: self              !< The equation.
   real(R8P),               intent(inout)        :: q_gpu(1:,         &
                                                          1-self%ngc:,&
                                                          1-self%ngc:,&
                                                          1-self%ngc:,&
                                                          1:)         !< Conservative variables.
   logical,                 intent(in), optional :: ib_rows           !< Only the ghost cells of the eikonal sweeps.
   integer(I4P)                                  :: blended           !< Face ghosts blended toward the interior.
   logical                                       :: ib_rows_          !< Only the ghost cells of the eikonal sweeps, local.

   ib_rows_ = .false. ; if (present(ib_rows)) ib_rows_ = ib_rows
   ! restricted maps made from an older build of the ghost maps (a map change not followed by compute_phi): the full update
   if (ib_rows_) ib_rows_ = self%ib_maps%parent_build == self%adam%maps%ghost_maps_build
   if (ib_rows_) then
      if (self%ib_maps_fnl_generation /= self%ib_maps_generation) then
         call self%ib_maps_fnl%copy_cpu_gpu(maps=self%ib_maps, nijk=[self%adam%grid%ni, self%adam%grid%nj, self%adam%grid%nk], &
                                            ngc=self%adam%grid%ngc)
         self%ib_maps_fnl_generation = self%ib_maps_generation
      endif
      call self%field_fnl%update_ghost_local_gpu_maps(maps=self%ib_maps_fnl, q_gpu=q_gpu)
      call self%field_fnl%update_ghost_mpi_gpu_maps(maps=self%ib_maps_fnl,                               &
                                                    comm_map_send_ptr_ghost=self%ib_maps%comm_map_send_ptr_ghost, &
                                                    comm_map_recv_ptr_ghost=self%ib_maps%comm_map_recv_ptr_ghost, &
                                                    q_gpu=q_gpu)
   else
      call self%field_fnl%update_ghost_local_gpu(q_gpu=q_gpu)
      call self%field_fnl%update_ghost_mpi_gpu(comm_map_send_ptr_ghost=self%adam%maps%comm_map_send_ptr_ghost, &
                                               comm_map_recv_ptr_ghost=self%adam%maps%comm_map_recv_ptr_ghost, &
                                               q_gpu=q_gpu)
   endif
   ! restricted: the boundary conditions only when a flagged cell is filled by no row; the blend only when a kept row is
   ! not a plain copy (it touches only inadmissible ghosts: the stale ones were blended when written)
   if (.not.ib_rows_ .or. self%ib_maps%restricted_uncovered) call self%set_boundary_conditions(q_gpu=q_gpu)
   if (ib_rows_ .and. .not.self%ib_maps%restricted_derived) return
   blended = 0_I4P
   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, ngc=>self%ngc, nb=>self%blocks_number, is_null=>self%adam%grid%null_xyz)
   if (has_inert_energy(self%physics%model) .and. self%physics%passive_scalars > 0_I4P) &
      call sanitize_inert_scalar_ghosts_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null, q_gpu=q_gpu)
   select case(self%physics%model)
   case(MODEL_EULER_ISO) ! issue #100
      call blend_inadmissible_ghosts_euler_iso_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null, &
                                               to_anchor=.true., q_gpu=q_gpu, blended=blended)
   case(MODEL_EULER_BARO) ! issue #100, P3
      call blend_inadmissible_ghosts_euler_baro_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null, &
                                               to_anchor=.true., q_gpu=q_gpu, blended=blended)
   case(MODEL_EULER)
      call blend_inadmissible_ghosts_euler_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null, &
                                               to_anchor=.false., q_gpu=q_gpu, blended=blended)
   case(MODEL_EULER_PS)
      call blend_inadmissible_ghosts_euler_ps_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null, &
                                               to_anchor=.false., q_gpu=q_gpu, blended=blended)
   case(MODEL_EULER_DE_PS)
      call blend_inadmissible_ghosts_euler_de_ps_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null, &
                                               to_anchor=.false., q_gpu=q_gpu, blended=blended)
   case(MODEL_EULER_DE)
      call blend_inadmissible_ghosts_euler_de_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null, &
                                               to_anchor=.false., q_gpu=q_gpu, blended=blended)
   case(MODEL_MHD)
      call blend_inadmissible_ghosts_mhd_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null, &
                                             to_anchor=.false., q_gpu=q_gpu, blended=blended)
   case(MODEL_MHD_ISO) ! issue #100, P5
      call blend_inadmissible_ghosts_mhd_iso_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null, &
                                             to_anchor=.true., q_gpu=q_gpu, blended=blended)
   case(MODEL_MHD_BARO) ! issue #100, P5
      call blend_inadmissible_ghosts_mhd_baro_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null, &
                                             to_anchor=.true., q_gpu=q_gpu, blended=blended)
   case(MODEL_MHD_GLM)
      call blend_inadmissible_ghosts_mhd_glm_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null, &
                                                 to_anchor=.false., q_gpu=q_gpu, blended=blended)
   case(MODEL_MHD_GLM_ISO) ! issue #100, P5
      call blend_inadmissible_ghosts_mhd_glm_iso_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null, &
                                                 to_anchor=.true., q_gpu=q_gpu, blended=blended)
   case(MODEL_MHD_GLM_BARO) ! issue #100, P5
      call blend_inadmissible_ghosts_mhd_glm_baro_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null, &
                                                 to_anchor=.true., q_gpu=q_gpu, blended=blended)
   case(MODEL_MHD_EGLM)
      call blend_inadmissible_ghosts_mhd_eglm_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null, &
                                                  to_anchor=.false., q_gpu=q_gpu, blended=blended)
   endselect
   endassociate
   if (blended > 0_I4P) print '(A)', mpih%myrankstr//'ghost positivity: '//trim(str(blended))// &
                                     ' inadmissible face ghosts blended toward the interior at step '//trim(str(self%time%it))
   endsubroutine update_ghost

   ! forest methods
   subroutine advance_one_step_forest(self, dt)
   !< Advance one full step of size `dt` (fast path: single realm, no AMR seam faces).
   class(flume_fnl_object), intent(inout) :: self !< The equation.
   real(R8P),               intent(in)    :: dt   !< Time step from the forest's global reduction.

   self%time%it = self%time%it + 1_I4P
   self%time%dt = dt
   if ((self%time%it_max <= 0_I4P) .and. (self%time%time + dt > self%time%time_max)) &
      self%time%dt = self%time%time_max - self%time%time
   call self%log_gravity_regime
   call self%refresh_equilibrium_residual
   call self%advance_inflow_df
   if (self%physics%planetary%is_active .and. self%physics%planetary%is_cayley) &
      call self%apply_planetary_cayley(dt_sub=0.5_R8P * self%time%dt)
   call self%integrate_dev
   self%time%time = self%time%time + self%time%dt
   call self%time%print_progress(nodes_number=self%adam%tree%nodes_number)
   endsubroutine advance_one_step_forest

   subroutine after_topology_build_forest(self)
   !< Copy the host maps the forest built after the realm initialization to the device: the inter-realm seam map and
   !< buffers (`maps%seam_local_*`) and the BC crown map, whose seam rows the forest rewrote to `BC_SEAM` (issue #37;
   !< without it the seam fill kernel reads an unset device map and the BC kernel extrapolates over the seam ghosts).
   class(flume_fnl_object), intent(inout) :: self !< The equation.

   call self%field_fnl%maps%copy_cpu_gpu(maps=self%adam%maps, nijk=[self%adam%grid%ni, self%adam%grid%nj, self%adam%grid%nk], &
                                         ngc=self%adam%grid%ngc)
   call self%build_bc_pass_rows
   endsubroutine after_topology_build_forest

   subroutine apply_reflux_to_stage_forest(self, stage, dt, flux_register)
   !< Apply the Berger-Colella reflux correction to the committed `q_gpu` (the forest calls it once per step, after
   !< `close_step_forest`, with the final stage); device twin of the CPU apply.
   !<
   !< For every register face whose coarse side this realm and this rank own, the host mismatch slab
   !< `F_coarse - F_fine_sum` (step fluxes, `sum_s beta_s F_s`) is copied to the device and added, scaled by
   !< `sgn dt / dx_coarse`, to the coarse skin cells.
   !<
   !< The scale uses the step the update used, `time%dt`: on the last step of a time-driven run the realm caps it to
   !< land on `time_max`, and the forest's `dt` argument is the uncapped value (with it the correction was off by the
   !< ratio of the two, 1.3e-9 of the mass on sod-amr; issue #37).
   class(flume_fnl_object),     intent(inout) :: self           !< The equation.
   integer(I4P),                intent(in)    :: stage          !< Integrator stage.
   real(R8P),                   intent(in)    :: dt             !< Forest time step (unused: see the scale below).
   class(flux_register_object), intent(in)    :: flux_register  !< Forest's flux register.
   real(R8P), allocatable                     :: delta(:,:)     !< Host flux mismatch (nv, cells).
   real(R8P), pointer                         :: delta_gpu(:,:) !< Device flux mismatch (nv, cells).
   integer(I4P)                               :: f              !< Face counter.
   integer(I4P)                               :: axis, sgn      !< Face normal axis and side.
   integer(I4P)                               :: ierr           !< Error status.
   integer(I4P)                               :: c              !< Face cell counter.
   integer(I4P)                               :: nflag, ncell   !< Troubled and owned face cells (#68 E1).
   logical                                    :: troubled_only  !< Reflux policy `troubled`.
   logical                                    :: limit          !< Keep the corrected cells admissible (issue #88).
   real(R8P)                                  :: mag_w, psi_w   !< Magnetic and psi energy weights of the model.
   integer(I4P)                               :: nclip, nclip_f !< Cells whose correction was limited: all, a face.
   real(R8P), allocatable                     :: q0(:,:,:,:,:)  !< Interior state before the reflux (reflux_check, #172).

   if (.not.self%numerics%reflux) return
   if (.not.flux_register%is_initialized_) return
   if (flux_register%nfaces == 0_I4P) return
   if (.not.allocated(flux_register%face)) return
   if (stage /= self%ts%stages()) return
   if (self%numerics%reflux_cadence == REFLUX_CADENCE_STAGE) return ! corrected at every stage (reflux_stage)
   if (self%numerics%reflux_check) then ! the cell-by-cell check (issue #172): the device state before the correction
      call copy_blocks_transposed(blocks_number=self%blocks_number, ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                  nv=self%nv, a=self%q, a_gpu=self%q_gpu, to_device=.false.)
      q0 = self%q(:,1:self%ni,1:self%nj,1:self%nk,1:self%blocks_number)
   endif
   troubled_only = self%numerics%reflux_policy == REFLUX_POLICY_TROUBLED
   nflag = 0_I4P
   ncell = 0_I4P
   ! with the positivity limiter (issue #88) a cell receives the largest fraction of its correction that keeps its
   ! density and internal energy above the limiter's relative floor; exactly the full correction whenever admissible
   limit = self%numerics%positivity_limiter == POSITIVITY_LIMITER_CELL
   mag_w = merge(0._R8P, 1._R8P, is_hydrodynamic(self%physics%model))
   psi_w = merge(1._R8P, 0._R8P, self%physics%model == MODEL_MHD_EGLM)
   nclip = 0_I4P
   do f=1, flux_register%nfaces
      associate(face=>flux_register%face(f))
      if (face%coarse_realm /= self%realm_index .or. face%coarse_rank /= mpih%myrank) cycle
      if (.not.(allocated(face%F_coarse) .and. allocated(face%F_fine_sum))) cycle
      call face_axis_sign(face_code=face%coarse_face, axis=axis, sgn=sgn)
      if (axis == 0_I4P) call mpih%error_stop(msg=': malformed coarse face code of register face '//trim(str(f)))
      allocate(delta(self%nv,face%nface_cells))
      delta = face%F_coarse(1:self%nv,:,1) - face%F_fine_sum(1:self%nv,:,1)
      ! the well-balanced mode (issue #73, M7-G2b): the equilibrium's own mismatch is not refluxed
      if (allocated(self%seam_e)) then
         if (allocated(self%seam_e(f)%d)) delta = delta - self%seam_e(f)%d
      endif
      ! EGLM (issue #68 G3b): B is not a conserved integral under the Derigs sources, and refluxing it breaks the
      ! cancellation of the flux-generated B_z (#78); rho, rho u, E and psi are refluxed
      if (self%physics%model == MODEL_MHD_EGLM) delta(IQ_BX:IQ_BX+2,:) = 0._R8P
      if (troubled_only) then ! reflux policy `troubled` (#68 E1): only the flagged cells are corrected
         do c=1, face%nface_cells
            ncell = ncell + 1_I4P
            if (face%troubled(c)) then
               nflag = nflag + 1_I4P
            else
               delta(:,c) = 0._R8P
            endif
         enddo
      endif
      if (self%physics%planetary%is_conformal) &
         call scale_conformal_reflux_slab(self=self, axis=axis, sgn=sgn, b=face%coarse_block, &
                                          nface_cells=face%nface_cells, delta=delta)
      call dev_alloc(fptr_dev=delta_gpu, lbounds=[1,1], ubounds=[self%nv,face%nface_cells], ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate delta_gpu in apply_reflux_to_stage_forest')
      call dev_memcpy_to_device(dst=delta_gpu, src=delta)
      call apply_reflux_face_dev(axis=axis, sgn=sgn, b=face%coarse_block, ni=self%ni, nj=self%nj, nk=self%nk,  &
                                 ngc=self%ngc, nv=self%nv, nface_cells=face%nface_cells,                       &
                                 scale=real(sgn, R8P) * self%time%dt / self%adam%field%dxyz(axis,face%coarse_block), &
                                 limit=limit, mag_w=mag_w, psi_w=psi_w, &
                                 cs2_inert=merge(self%physics%sound_speed**2, 0._R8P, has_inert_energy(self%physics%model)), &
                                 delta_gpu=delta_gpu, q_gpu=self%q_gpu,                                              &
                                 nclip=nclip_f)
      nclip = nclip + nclip_f
      call dev_free(delta_gpu, mydev)
      deallocate(delta)
      endassociate
   enddo
   if (troubled_only .and. ncell > 0_I4P) call mpih%print_message('reflux troubled: +'//trim(str(nflag, .true.))// &
                                                                      ' of +'//trim(str(ncell, .true.))//' face cells')
   if (nclip > 0_I4P) call mpih%print_message('reflux positivity: +'//trim(str(nclip, .true.))//' coarse cells '// &
                                                  'limited at step '//trim(str(self%time%it, .true.)))
   if (self%numerics%reflux_check) then ! the device state after the correction, against the one before (issue #172)
      call copy_blocks_transposed(blocks_number=self%blocks_number, ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                  nv=self%nv, a=self%q, a_gpu=self%q_gpu, to_device=.false.)
      call self%reflux_cell_check(flux_register=flux_register, q0=q0, &
                                  q1=self%q(:,1:self%ni,1:self%nj,1:self%nk,1:self%blocks_number))
   endif
   endsubroutine apply_reflux_to_stage_forest

   subroutine begin_stage_forest(self, k, K_total, dt, realm)
   !< Begin integrator stage `k` (staged path): publish the stage and compute its state.
   class(flume_fnl_object), intent(inout)                   :: self     !< The equation.
   integer(I4P),            intent(in)                      :: k        !< Stage index (1..K_total).
   integer(I4P),            intent(in)                      :: K_total  !< Forest-wide stage count for this step.
   real(R8P),               intent(in)                      :: dt       !< Time step from the forest.
   type(realm_pointer),     intent(inout), optional, target :: realm(:) !< Sibling realms (contract parity).

   self%stage_active = k
   call ts_begin_stage(self, s=k)
   if (self%ts%is_imex()) call self%solve_hevi_stage(s=k)
   ! the end_of_step seams (#132 rule 1): SELAH never writes a ghost cell, so the stage state, when it is not q itself,
   ! takes the seam ghosts of q_gpu, which hold the peer state of the step's alpha fill (#113)
   if (.not.self%ts%state_is_q(k)) call self%seam_ghosts_to_state
   endsubroutine begin_stage_forest

   subroutine close_step_forest(self, dt)
   !< Close a step (staged path): assemble q, save residuals, advance time, clear the active stage.
   class(flume_fnl_object), intent(inout) :: self !< The equation.
   real(R8P),               intent(in)    :: dt   !< Time step from the forest (the local capped value is time%dt).

   call ts_finish_step(self)
   call self%save_residuals
   self%time%time = self%time%time + self%time%dt
   call self%time%print_progress(nodes_number=self%adam%tree%nodes_number)
   self%stage_active = 0_I4P
   endsubroutine close_step_forest

   subroutine compute_local_dt_forest(self, dt_local)
   !< Compute the local stability-limited time step on the device, `dt = CFL / max(sum_d (|u_d| + a) / dx_d)`; with GLM,
   !< also `dt <= CFL / (c_h max sum_d 1 / dx_d)` (`glm_lambda`, host data, issue #41, section 3.5); with dissipative
   !< terms the diffusive part `2 nu sum_d 1 / dx_d^2` joins the cell sum (issue #65, D-M4-3, as on the CPU).
   class(flume_fnl_object), intent(in)  :: self       !< The equation.
   real(R8P),               intent(out) :: dt_local    !< Local stability-limited time step.
   real(R8P)                            :: lambda_max  !< Maximum of sum_d (|u_d| + a) / dx_d (+ the diffusive part).
   real(R8P)                            :: lambda_hyp  !< Maximum of the hyperbolic part (dissipative runs).
   real(R8P)                            :: lambda_dif  !< Maximum of the diffusive part (dissipative runs).
   real(R8P)                            :: re_cell_min !< Minimum cell Reynolds number (dissipative runs).
   real(R8P)                            :: tref, suth  !< Reference temperature, Sutherland constant (0: power law).
   real(R8P)                            :: omega_mu    !< Viscosity law exponent.
   real(R8P)                            :: omega_k     !< Conductivity law exponent.
   logical                              :: is_null_dt(3) !< Null axes for explicit dt (z excluded under 2D/3D HEVI).
   procedure(compute_lambda_max_dissipative_euler_dev), pointer :: lambda_dissipative !< Kernel of the model.

   is_null_dt = [self%adam%grid%null_xyz(1), self%adam%grid%null_xyz(2),                                        &
                 self%adam%grid%null_xyz(3) .or.                                                                &
                 (self%physics%hevi%is_active .and. .not.(self%adam%grid%null_xyz(1) .and. self%adam%grid%null_xyz(2)))]
   if (self%physics%dissipation%is_active) then
      select case(self%physics%model)
      case(MODEL_EULER)
         lambda_dissipative => compute_lambda_max_dissipative_euler_dev
      case(MODEL_EULER_PS)
         lambda_dissipative => compute_lambda_max_dissipative_euler_ps_dev
      case(MODEL_EULER_DE_PS)
         lambda_dissipative => compute_lambda_max_dissipative_euler_de_ps_dev
      case(MODEL_EULER_DE)
         lambda_dissipative => compute_lambda_max_dissipative_euler_de_dev
      case(MODEL_MHD)
         lambda_dissipative => compute_lambda_max_dissipative_mhd_dev
      case(MODEL_MHD_ISO) ! issue #100, P5
         lambda_dissipative => compute_lambda_max_dissipative_mhd_iso_dev
      case(MODEL_MHD_BARO) ! issue #100, P5
         lambda_dissipative => compute_lambda_max_dissipative_mhd_baro_dev
      case(MODEL_MHD_GLM)
         lambda_dissipative => compute_lambda_max_dissipative_mhd_glm_dev
      case(MODEL_MHD_GLM_ISO) ! issue #100, P5
         lambda_dissipative => compute_lambda_max_dissipative_mhd_glm_iso_dev
      case(MODEL_MHD_GLM_BARO) ! issue #100, P5
         lambda_dissipative => compute_lambda_max_dissipative_mhd_glm_baro_dev
      case(MODEL_MHD_EGLM)
         lambda_dissipative => compute_lambda_max_dissipative_mhd_eglm_dev
      case default
         call mpih%error_stop(msg=': no dissipative time step kernels for physical model "'// &
                                  self%physics%physical_model//'"')
      endselect
      call self%physics%dissipation%laws(tref=tref, suth=suth, omega_mu=omega_mu, omega_k=omega_k)
      call lambda_dissipative(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number,   &
                              gamma=self%physics%gamma, R=self%physics%R, cp=self%physics%cp,                       &
                              mu0=self%physics%dissipation%mu, k0=self%physics%dissipation%k,                       &
                              eta=self%physics%dissipation%eta, t_wall=self%wall_temperature_bound(), tref=tref, suth=suth,   &
                              omega_mu=omega_mu, omega_k=omega_k, dxyz_gpu=self%field_fnl%dxyz_gpu, is_null=is_null_dt,     &
                              q_gpu=self%q_gpu, lambda_max=lambda_max, lambda_hyp=lambda_hyp, lambda_dif=lambda_dif,      &
                              re_cell_min=re_cell_min)
      if (self%time%it == 0_I4P) call self%log_dt_limit(lambda_hyp=lambda_hyp, lambda_dif=lambda_dif, &
                                                         re_cell_min=re_cell_min)
      if (has_mixed_glm(self%physics%model) .or. self%physics%model == MODEL_MHD_EGLM) &
         lambda_max = max(lambda_max, self%glm_lambda())
   else
      select case(self%physics%model)
      case(MODEL_EULER_ISO) ! issue #100: the EOS parameter is c0^2
         call compute_lambda_max_euler_iso_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                              &
                                           blocks_number=self%blocks_number, gamma=self%physics%eos_arg, R=self%physics%R, &
                                           dxyz_gpu=self%field_fnl%dxyz_gpu, is_null=self%adam%grid%null_xyz,           &
                                           q_gpu=self%q_gpu, lambda_max=lambda_max)
      case(MODEL_EULER_BARO) ! issue #100, P3: the EOS parameter is the table id
         call compute_lambda_max_euler_baro_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                              &
                                           blocks_number=self%blocks_number, gamma=self%physics%eos_arg, R=self%physics%R, &
                                           dxyz_gpu=self%field_fnl%dxyz_gpu, is_null=self%adam%grid%null_xyz,           &
                                           q_gpu=self%q_gpu, lambda_max=lambda_max)
      case(MODEL_EULER) ! with the sharp closure the fluid cells only (#178 3.2, D5; 4.1)
         call compute_lambda_max_euler_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                              &
                                           blocks_number=self%blocks_number, gamma=self%physics%gamma, R=self%physics%R, &
                                           dxyz_gpu=self%field_fnl%dxyz_gpu, is_null=is_null_dt,                         &
                                           q_gpu=self%q_gpu, lambda_max=lambda_max, ns=self%silw_mask_slot(),          &
                                           ib_phi_gpu=self%silw_mask_phi())
      case(MODEL_EULER_PS)
         call compute_lambda_max_euler_ps_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                              &
                                           blocks_number=self%blocks_number, gamma=self%physics%gamma, R=self%physics%R, &
                                           dxyz_gpu=self%field_fnl%dxyz_gpu, is_null=is_null_dt,                         &
                                           q_gpu=self%q_gpu, lambda_max=lambda_max)
      case(MODEL_EULER_DE_PS)
         call compute_lambda_max_euler_de_ps_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                              &
                                           blocks_number=self%blocks_number, gamma=self%physics%gamma, R=self%physics%R, &
                                           dxyz_gpu=self%field_fnl%dxyz_gpu, is_null=self%adam%grid%null_xyz,           &
                                           q_gpu=self%q_gpu, lambda_max=lambda_max)
      case(MODEL_EULER_DE)
         call compute_lambda_max_euler_de_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                              &
                                           blocks_number=self%blocks_number, gamma=self%physics%gamma, R=self%physics%R, &
                                           dxyz_gpu=self%field_fnl%dxyz_gpu, is_null=self%adam%grid%null_xyz,           &
                                           q_gpu=self%q_gpu, lambda_max=lambda_max)
      case(MODEL_MHD)
         call compute_lambda_max_mhd_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                         gamma=self%physics%gamma, R=self%physics%R, dxyz_gpu=self%field_fnl%dxyz_gpu,       &
                                         is_null=self%adam%grid%null_xyz, q_gpu=self%q_gpu, lambda_max=lambda_max)
      case(MODEL_MHD_ISO) ! issue #100, P5
         call compute_lambda_max_mhd_iso_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                         gamma=self%physics%eos_arg, R=self%physics%R, dxyz_gpu=self%field_fnl%dxyz_gpu,       &
                                         is_null=self%adam%grid%null_xyz, q_gpu=self%q_gpu, lambda_max=lambda_max)
      case(MODEL_MHD_BARO) ! issue #100, P5
         call compute_lambda_max_mhd_baro_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                         gamma=self%physics%eos_arg, R=self%physics%R, dxyz_gpu=self%field_fnl%dxyz_gpu,       &
                                         is_null=self%adam%grid%null_xyz, q_gpu=self%q_gpu, lambda_max=lambda_max)
      case(MODEL_MHD_GLM)
         call compute_lambda_max_mhd_glm_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                              &
                                             blocks_number=self%blocks_number, gamma=self%physics%gamma, R=self%physics%R, &
                                             dxyz_gpu=self%field_fnl%dxyz_gpu, is_null=self%adam%grid%null_xyz,           &
                                             q_gpu=self%q_gpu, lambda_max=lambda_max)
         lambda_max = max(lambda_max, self%glm_lambda())
      case(MODEL_MHD_GLM_ISO) ! issue #100, P5
         call compute_lambda_max_mhd_glm_iso_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                              &
                                             blocks_number=self%blocks_number, gamma=self%physics%eos_arg, R=self%physics%R, &
                                             dxyz_gpu=self%field_fnl%dxyz_gpu, is_null=self%adam%grid%null_xyz,           &
                                             q_gpu=self%q_gpu, lambda_max=lambda_max)
         lambda_max = max(lambda_max, self%glm_lambda())
      case(MODEL_MHD_GLM_BARO) ! issue #100, P5
         call compute_lambda_max_mhd_glm_baro_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                              &
                                             blocks_number=self%blocks_number, gamma=self%physics%eos_arg, R=self%physics%R, &
                                             dxyz_gpu=self%field_fnl%dxyz_gpu, is_null=self%adam%grid%null_xyz,           &
                                             q_gpu=self%q_gpu, lambda_max=lambda_max)
         lambda_max = max(lambda_max, self%glm_lambda())
      case(MODEL_MHD_EGLM)
         call compute_lambda_max_mhd_eglm_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                              &
                                             blocks_number=self%blocks_number, gamma=self%physics%gamma, R=self%physics%R, &
                                             dxyz_gpu=self%field_fnl%dxyz_gpu, is_null=self%adam%grid%null_xyz,           &
                                             q_gpu=self%q_gpu, lambda_max=lambda_max)
         lambda_max = max(lambda_max, self%glm_lambda())
      case default
         call mpih%error_stop(msg=': no FNL kernels for physical model "'//self%physics%physical_model//'"')
      endselect
   endif
   if (self%physics%planetary%is_active) then
      if (self%physics%planetary%is_conformal) lambda_max = lambda_max * self%physics%planetary%m_map_max
      if (.not.self%physics%planetary%is_cayley) lambda_max = lambda_max + self%physics%planetary%f_max
      if (self%physics%planetary%has_sponge) lambda_max = lambda_max + self%physics%planetary%sponge_rate
   endif
   lambda_max = lambda_max + self%hyperviscosity_lambda() ! zero without [physics] hyperviscosity (issue #186, 1.2)
   lambda_max = lambda_max + self%sgs_lambda ! zero without a subgrid-scale model (issue #119, T1)
   dt_local = huge(1._R8P)
   if (lambda_max > 0._R8P) dt_local = self%time%CFL / lambda_max
   if (self%physics%cooling%is_active .and. self%physics%cooling%dt_factor > 0._R8P) &
      dt_local = min(dt_local, self%physics%cooling%dt_factor * self%cooling_time_min())
   if (self%sinks%is_active) dt_local = min(dt_local, self%sinks%dt_limit) ! issue #94
   endsubroutine compute_local_dt_forest

   subroutine end_stage_forest(self, k, K_total, dt, realm, flux_register)
   !< End integrator stage `k` (staged path): the residual of the stage state straight into the stepper's residual
   !< register (the per-stage reflux corrects it there; no copy, #175 3.1), then the stepper closes the stage.
   class(flume_fnl_object),     intent(inout)                   :: self          !< The equation.
   integer(I4P),                intent(in)                      :: k             !< Stage index (1..K_total).
   integer(I4P),                intent(in)                      :: K_total       !< Forest-wide stage count.
   real(R8P),                   intent(in)                      :: dt            !< Time step from the forest.
   type(realm_pointer),         intent(inout), optional, target :: realm(:)      !< Sibling realms (parity only).
   class(flux_register_object), intent(inout), optional         :: flux_register !< Forest's flux register.
   real(R8P), pointer                                           :: u(:,:,:,:,:)  !< State of the stage.
   real(R8P), pointer                                           :: r(:,:,:,:,:)  !< Residual register of the stage.

   if (self%ts%state_is_q(k)) then
      u => self%q_gpu
   else
      u => self%ts%stage_state()
   endif
   r => self%ts%rhs_register()
   if (self%ts%stage_uses_explicit_residual(k)) then
      if (present(flux_register)) then
         call self%compute_residuals_dev(q_gpu=u, dq_gpu=r, s=k, flux_register=flux_register)
      else
         call self%compute_residuals_dev(q_gpu=u, dq_gpu=r, s=k)
      endif
      if (present(flux_register) .and. self%numerics%reflux .and. self%numerics%reflux_cadence == REFLUX_CADENCE_STAGE) &
         call self%reflux_stage(s=k)
   endif
   if (self%ts%is_low_storage_imex() .and. k == 1_I4P .and. self%time%is_to_save(cadence=self%io%residuals_save)) &
      call copy_state_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, nv=self%nv, &
                          blocks_number=self%blocks_number, src_gpu=r, dst_gpu=self%dq_gpu)
   call ts_end_stage(self, s=k)
   endsubroutine end_stage_forest

   subroutine reflux_stage(self, s)
   !< The per-stage reflux (`[numerics] reflux_cadence = stage`, issue #81 P5c; FNL twin of the CPU `reflux_stage`): the
   !< seam fluxes of stage `s` (with the seam gravity work) into the realm's register copy with weight 1, completed
   !< across the ranks; each coarse seam face's mismatch `F_coarse - F_fine` goes to the device and corrects the stage
   !< residual `dq_gpu` by `sgn / H` (`apply_reflux_face_dev`). The end-of-step reflux is then skipped.
   class(flume_fnl_object), intent(inout) :: self           !< The equation.
   integer(I4P),            intent(in)    :: s              !< Runge-Kutta stage.
   real(R8P), allocatable                 :: delta(:,:)     !< Host flux mismatch (nv, cells).
   real(R8P), pointer                     :: delta_gpu(:,:) !< Device flux mismatch (nv, cells).
   integer(I4P)                           :: f, c           !< Face, face cell counters.
   integer(I4P)                           :: axis, sgn      !< Face normal axis and side.
   integer(I4P)                           :: ierr           !< Error status.
   integer(I4P)                           :: nclip_stage    !< Unused: the residual is not bounded (issue #88).

   associate(reg=>self%flux_register_copy)
   if (.not.reg%is_initialized_) return
   if (reg%nfaces == 0_I4P .or. .not.allocated(reg%face)) return
   call reg%reset
   call self%accumulate_seam_fluxes(s=s, flux_register=reg, weight=1._R8P, with_gravity_work=.true.)
   if (self%numerics%reflux_policy == REFLUX_POLICY_TROUBLED) call self%flag_troubled_seam_cells(flux_register=reg)
   call reg%reduce_fine_sums
   do f=1, reg%nfaces
      associate(face=>reg%face(f))
      if (face%seam_kind /= SEAM_KIND_INTRA_REALM_AMR) cycle
      if (face%coarse_realm /= self%realm_index .or. face%coarse_rank /= mpih%myrank) cycle
      if (.not.(allocated(face%F_coarse) .and. allocated(face%F_fine_sum))) cycle
      call face_axis_sign(face_code=face%coarse_face, axis=axis, sgn=sgn)
      allocate(delta(self%nv,face%nface_cells))
      delta = face%F_coarse(1:self%nv,:,1) - face%F_fine_sum(1:self%nv,:,1)
      if (allocated(self%seam_e)) then
         if (allocated(self%seam_e(f)%d)) delta = delta - self%seam_e(f)%d
      endif
      if (self%physics%model == MODEL_MHD_EGLM) delta(IQ_BX:IQ_BX+2,:) = 0._R8P
      if (self%numerics%reflux_policy == REFLUX_POLICY_TROUBLED) then
         do c=1, face%nface_cells
            if (.not.face%troubled(c)) delta(:,c) = 0._R8P
         enddo
      endif
      if (self%physics%planetary%is_conformal) &
         call scale_conformal_reflux_slab(self=self, axis=axis, sgn=sgn, b=face%coarse_block, &
                                          nface_cells=face%nface_cells, delta=delta)
      call dev_alloc(fptr_dev=delta_gpu, lbounds=[1,1], ubounds=[self%nv,face%nface_cells], ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate delta_gpu in reflux_stage')
      call dev_memcpy_to_device(dst=delta_gpu, src=delta)
      call apply_reflux_face_dev(axis=axis, sgn=sgn, b=face%coarse_block, ni=self%ni, nj=self%nj, nk=self%nk, &
                                 ngc=self%ngc, nv=self%nv, nface_cells=face%nface_cells,                      &
                                 scale=real(sgn, R8P) / self%adam%field%dxyz(axis,face%coarse_block),         &
                                 limit=.false., mag_w=0._R8P, psi_w=0._R8P, cs2_inert=0._R8P,                    &
                                 delta_gpu=delta_gpu, q_gpu=self%ts%rhs_register(), nclip=nclip_stage)
      call dev_free(delta_gpu, mydev)
      deallocate(delta)
      endassociate
   enddo
   endassociate
   endsubroutine reflux_stage

   subroutine fill_seam_from_peer_forest(self, peer, p_idx)
   !< Fill this realm's seam ghosts for peer slot `p_idx` from the peer's interior, on the active device buffers of both
   !< realms (#132 rule 2): the stepper's stage state while a stage is open and its state is not `q_gpu`, else `q_gpu`.
   class(flume_fnl_object), intent(inout)         :: self      !< The equation.
   class(realm_object),     intent(in),    target :: peer      !< Peer realm.
   integer(I4P),            intent(in)            :: p_idx     !< Peer slot.
   integer(I4P)                                   :: row_start !< First seam map row of the peer.
   integer(I4P)                                   :: row_count !< Seam map rows of the peer.
   integer(I4P)                                   :: s_self    !< Own active stage (0: committed state).
   integer(I4P)                                   :: s_peer    !< Peer active stage (0: committed state).
   real(R8P), pointer                             :: src(:,:,:,:,:) !< Peer active buffer.
   real(R8P), pointer                             :: dst(:,:,:,:,:) !< Own active buffer.

   row_start = self%adam%maps%seam_local_peer_row_start(p_idx)
   row_count = self%adam%maps%seam_local_peer_row_count(p_idx)
   s_self    = self%stage_active
   select type(peer)
   class is(flume_fnl_object)
      s_peer = peer%stage_active
      dst => self%q_gpu
      if (s_self > 0_I4P) then
         if (.not.self%ts%state_is_q(s_self)) dst => self%ts%stage_state()
      endif
      src => peer%q_gpu
      if (s_peer > 0_I4P) then
         if (.not.peer%ts%state_is_q(s_peer)) src => peer%ts%stage_state()
      endif
      associate(rows_gpu=>self%field_fnl%maps%seam_local_map_ghost_cell_gpu)
      call fill_seam_copy_dev(row_start=row_start, row_count=row_count, nv=self%nv, ngc=self%ngc, &
                              rows_gpu=rows_gpu, src_gpu=src, dst_gpu=dst)
      endassociate
   class default
      call mpih%error_stop(msg=': flume_fnl_object%fill_seam_from_peer_forest: peer realm is not a flume_fnl_object')
   endselect
   endsubroutine fill_seam_from_peer_forest

   subroutine pack_seam_cells_forest(self, p_idx, buf)
   !< Pack the ghost values of the seam send rows of peer slot `p_idx` from the active device buffer (#132 rule 2: the
   !< stepper's stage state while a stage is open and its state is not `q_gpu`, else `q_gpu`) into the host `buf`, `nv`
   !< values per row: cell copies, or the 2:1 interpolations and restrictions of a refined seam (issues #40, #52).
   class(flume_fnl_object), intent(in)  :: self       !< The equation.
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
   a => self%q_gpu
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
   class(flume_fnl_object), intent(inout) :: self       !< The equation.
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
   a => self%q_gpu
   if (self%stage_active > 0_I4P) then
      if (.not.self%ts%state_is_q(self%stage_active)) a => self%ts%stage_state()
   endif
   call unpack_seam_rows_dev(row_start=row_start, row_count=row_count, nv=self%nv, ngc=self%ngc,            &
                             rows_gpu=self%field_fnl%maps%seam_mpi_recv_cell_gpu, buf_gpu=buf_gpu, q_gpu=a)
   call dev_free(buf_gpu, mydev)
   endsubroutine unpack_seam_cells_forest

   subroutine finalize_forest(self)
   !< Finalize the realm: close the output files and free device and host data (MPI is finalized once by the forest).
   class(flume_fnl_object), intent(inout) :: self !< The equation.
   integer(I8P)                           :: n(2) !< Sharp-closure fallbacks and switches over the ranks.

   if (self%ib%solids_number > 0_I4P .and. self%ib%closure == 'silw') then ! issue #178 3.3, 4.1: as the CPU's
      n = [self%silw_fallbacks, self%silw_switches]
      call MPI_ALLREDUCE(MPI_IN_PLACE, n, 2, MPI_INTEGER8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
      if (mpih%myrank == 0) then
         print '(A,I0,A)', 'sharp closure: ', n(1), ' ghost-point fallbacks to the wall state over the run (silw_fallbacks)'
         print '(A,I0,A)', 'sharp closure: ', n(2), ' ghost-point fills with the nonlinear weights over the run '// &
                           '(silw_switches, silw_extrapolation = '//trim(self%ib%silw_extrapolation)//')'
      endif
   endif
   call self%io%close_file_residuals
   call self%diagnostics%close_file
   call self%polar_diag%close_files
   call self%destroy
   endsubroutine finalize_forest

   subroutine initialize_process_context(self, verbose)
   !< Initialize the process context once (the forest calls it before any realm, #80 P3): `mpih`, the single handler, and
   !< the binding of the rank to its device (HERALD's, then FUNDAL's `dev_init`; `bind_device`, #158).
   class(flume_fnl_object), intent(inout)        :: self    !< The equation (carries no MPI state).
   logical,           intent(in), optional :: verbose !< Trigger verbose output.

   call bind_device(verbose=verbose)
   endsubroutine initialize_process_context

   subroutine finalize_mpi_forest(self)
   !< Finalize `mpih`, and MPI with it (called once by the forest after every realm is finalized).
   class(flume_fnl_object), intent(inout) :: self !< The equation (carries no MPI state).

   call mpih%finalize
   endsubroutine finalize_mpi_forest

   ! hooks of the library initialize_forest template (#80 P3; issue #35, section 6.1): the initial state is set on the
   ! host, then pushed to the device by post_initial_state_forest
   subroutine initialize_app_forest(self, filename, realms_number)
   !< Template hook: the FNL backend.
   class(flume_fnl_object), intent(inout)        :: self          !< The equation.
   character(*),            intent(in)           :: filename      !< Input file name.
   integer(I4P),            intent(in), optional :: realms_number !< Realm count; divides the device budget.

   call self%initialize_flume(filename=filename, realms_number=realms_number)
   endsubroutine initialize_app_forest

   subroutine restart_state_forest(self)
   !< Template hook: the state from the restart files (host) and the solids distance on it.
   class(flume_fnl_object), intent(inout) :: self !< The equation.

   call mpih%print_message('restart simulation from "'//trim(self%io%restart_basename)//'" files')
   call self%load_restart_files(t=self%time%it, time=self%time%time)
   call self%compute_phi
   endsubroutine restart_state_forest

   subroutine amr_update_initial_forest(self)
   !< Template hook: one initial regrid (host).
   class(flume_fnl_object), intent(inout) :: self !< The equation.

   call self%amr_update
   endsubroutine amr_update_initial_forest

   subroutine rebalance_initial_forest(self)
   !< Template hook: a static grid is never derefined again: balance its blocks by count, sibling sets split (issue #123,
   !< key [amr] balance_static, default on); the initial conditions are imposed on the final layout after it.
   class(flume_fnl_object), intent(inout) :: self !< The equation.

   if (self%amr%frequency == 0_I4P .and. self%amr%balance_static) call self%adam%rebalance(q=self%q)
   endsubroutine rebalance_initial_forest

   subroutine post_initial_state_forest(self)
   !< Template hook: the state and the potential to the device, the sinks, ghost update, auxiliary fields, the faces of
   !< the wall model and of the hybrid scheme, the output files, the initial output, the AMR lock.
   class(flume_fnl_object), intent(inout) :: self !< The equation.

   call self%silw_check_points ! the default's fallback, before the first time step (#178 3.4)
   call self%set_glm_damping
   call self%copy_cpu_gpu(verbose=.true.)
   call self%copy_phi_gpu
   call self%refresh_potential ! the hydrostatic boundary conditions read it (issue #81)
   if (self%sinks%is_active) then ! the sinks' first kick needs their acceleration (issue #94)
      call self%compute_sink_accelerations
      self%sinks%dt_limit = self%sinks_dt_limit()
   endif
   call self%update_ghost(q_gpu=self%q_gpu)
   call self%compute_q_aux(q_gpu=self%q_gpu)
   call self%check_glm_ch
   call self%update_wall_model_faces
   call self%update_hybrid_faces
   call self%update_sgs_lambda
   call self%diagnostics%open_file(output_basename=self%io%output_basename, q_name=self%q_name,                     &
                                   is_restart=self%io%restart, with_divb=.not.is_hydrodynamic(self%physics%model), &
                                   with_self_gravity=self%physics%gravity%self_gravity,                            &
                                   with_cooling=self%physics%cooling%is_active,                                    &
                                   with_sinks=self%sinks%is_active, with_sgs=self%turbulence%is_active)
   call self%sinks%open_history(output_basename=self%io%output_basename, is_restart=self%io%restart)
   call self%polar_diag%open_files(output_basename=self%io%output_basename, is_restart=self%io%restart)
   ! a restarted run starts from a step its predecessor already saved: saving it again would duplicate the history rows
   if (.not.self%io%restart) then
      call self%compute_divb_history
      ! with sibling realms the seam ghosts do not exist yet: the stencils would read them unfilled
      if (self%realms_number <= 1_I4P) call self%compute_turbulence_history
      if (self%realms_number <= 1_I4P) call self%compute_polar_diagnostics
      call self%save_simulation_data
   endif
   call self%io%open_file_residuals(nv=self%nv, is_restart=self%io%restart)
   self%amr_locked_ = .true.
   endsubroutine post_initial_state_forest

   subroutine is_done_forest(self, done)
   !< Return true if the realm has reached its end.
   class(flume_fnl_object), intent(in)  :: self !< The equation.
   logical,                 intent(out) :: done !< True if the realm is done.

   done = self%time%is_done()
   endsubroutine is_done_forest

   subroutine open_step_forest(self, dt)
   !< Open a step (staged path): time bookkeeping and Runge-Kutta stages initialization.
   class(flume_fnl_object), intent(inout) :: self !< The equation.
   real(R8P),               intent(in)    :: dt   !< Time step from the forest.

   self%time%it = self%time%it + 1_I4P
   self%time%dt = dt
   if ((self%time%it_max <= 0_I4P) .and. (self%time%time + dt > self%time%time_max)) &
      self%time%dt = self%time%time_max - self%time%time
   call self%log_gravity_regime
   call self%refresh_equilibrium_residual
   call self%advance_inflow_df
   if (self%physics%planetary%is_active .and. self%physics%planetary%is_cayley) &
      call self%apply_planetary_cayley(dt_sub=0.5_R8P * self%time%dt)
   ! the end_of_step seams: every stage reads the peer state of the last exchange, held by the ghosts of q_gpu (#113);
   ! the stage states take them at begin_stage_forest (#132 rule 1)
   call ts_begin_step(self)
   endsubroutine open_step_forest

   subroutine seam_ghosts_to_state(self)
   !< Copy the ghosts of `q_gpu` of the end_of_step seams into the stepper's stage state (#132 rule 1, issue #113): the
   !< stage reads the peer state of the last exchange (the device twin of `adam_seam_exchange%seam_ghosts_to_state`).
   class(flume_fnl_object), intent(inout) :: self         !< The equation.
   real(R8P), pointer                     :: u(:,:,:,:,:) !< Stage state.
   integer(I4P)                           :: p            !< Peer slot.

   u => self%ts%stage_state()
   associate(maps=>self%adam%maps, maps_fnl=>self%field_fnl%maps)
   if (.not.allocated(maps%seam_local_cadence)) return
   do p=1_I4P, int(size(maps%seam_local_cadence), I4P)
      if (maps%seam_local_cadence(p) /= CADENCE_END_OF_STEP) cycle
      if (maps%seam_local_peer_row_count(p) > 0_I4P)                                                                   &
         call seam_ghosts_to_state_dev(row_start=maps%seam_local_peer_row_start(p),                                   &
                                       row_count=maps%seam_local_peer_row_count(p), nv=self%nv, ngc=self%ngc,         &
                                       cols=[3_I4P, 7_I4P, 8_I4P, 9_I4P],                                             &
                                       rows_gpu=maps_fnl%seam_local_map_ghost_cell_gpu, q_gpu=self%q_gpu, u_gpu=u)
      if (maps%seam_mpi_recv_row_count(p) > 0_I4P)                                                                     &
         call seam_ghosts_to_state_dev(row_start=maps%seam_mpi_recv_row_start(p),                                     &
                                       row_count=maps%seam_mpi_recv_row_count(p), nv=self%nv, ngc=self%ngc,           &
                                       cols=[2_I4P, 3_I4P, 4_I4P, 5_I4P],                                             &
                                       rows_gpu=maps_fnl%seam_mpi_recv_cell_gpu, q_gpu=self%q_gpu, u_gpu=u)
   enddo
   endassociate
   endsubroutine seam_ghosts_to_state

   subroutine post_step_forest(self, dt, t, it, do_save_state, do_save_residuals, do_save_restart, do_amr, realm)
   !< Post-step work: the non-finite state check, the GLM c_h check, the div(B) history (MHD), fields, restart and
   !< conservation history on their cadence.
   class(flume_fnl_object), intent(inout)                   :: self              !< The equation.
   real(R8P),               intent(in)                      :: dt                !< Time step just advanced.
   real(R8P),               intent(in)                      :: t                 !< Time after the advance.
   integer(I4P),            intent(in)                      :: it                !< Iteration after the advance.
   logical,                 intent(in),    optional         :: do_save_state     !< Unused: cadence is internal.
   logical,                 intent(in),    optional         :: do_save_residuals !< Unused: cadence is internal.
   logical,                 intent(in),    optional         :: do_save_restart   !< Unused: cadence is internal.
   logical,                 intent(in),    optional         :: do_amr            !< Unused: the forest regrids (regrid_forest).
   type(realm_pointer),     intent(inout), optional, target :: realm(:)          !< Sibling realms.
   real(R8P)                                                :: h                 !< Step of a flow.
   integer(I4P)                                             :: m                 !< Substep.

   if (has_entropy(self%physics%model)) call self%sync_dual_energy
   if (self%physics%planetary%is_active .and. self%physics%planetary%is_cayley) &
      call self%apply_planetary_cayley(dt_sub=0.5_R8P * self%time%dt)
   call self%apply_forcing
   ! the flows composed with the forest's field step by SELAH (lie, the field first: one flow of the whole dt; #134 D4)
   do m=1, self%flows%substeps()
      if (self%flows%substep_operator(m) /= OPERATOR_FLOW) cycle
      h = self%flows%substep_fraction(m) * self%time%dt ! the forest passes no dt (0)
      if (self%physics%cooling%is_active) call self%apply_cooling(dt=h)
      if (self%sinks%is_active) then
         ! sinks (issue #94): creation on a host copy of the committed state (its ghost cells refreshed on the device,
         ! the potential re-solved; the host checks of the CPU backend), accretion on the device cells within the radii,
         ! mergers, then kick-drift-kick (SELAH's Strang), the potential re-solved at the new positions
         if (self%sinks%creation) then
            call self%update_ghost(q_gpu=self%q_gpu)
            call self%copy_gpu_cpu
            call self%solve_potential_gpu(q_gpu=self%q_gpu)
            call self%create_sinks
         endif
         if (self%sinks%accretion .or. self%sinks%creation) call self%accrete_sinks_gpu
         call self%merge_sinks
         call self%step_sinks(dt=h)
         self%sinks%dt_limit = self%sinks_dt_limit()
      endif
   enddo
   call self%check_nonfinite
   call self%check_glm_ch
   call self%update_wall_model_faces
   call self%update_hybrid_faces
   call self%update_sgs_lambda(realm=realm)
   call self%compute_divb_history(realm=realm)
   call self%compute_turbulence_history(realm=realm)
   call self%compute_polar_diagnostics(realm=realm)
   if (self%ib%conservation_history .and. self%ib_monitor_started) call self%ib_monitor_save_gpu ! #178 5.1
   call self%save_simulation_data(realm=realm)
   endsubroutine post_step_forest

   subroutine sync_dual_energy(self)
   !< Synchronise the total energy and the advected entropy of the committed device state, once per step (issue #91):
   !< the device twin of the CPU `sync_dual_energy` (`sync_dual_energy_dev`, the same rule), the lifted cells and the
   !< energy added summed over the ranks and logged when nonzero.
   class(flume_fnl_object), intent(inout) :: self    !< The equation.
   real(R8P)                              :: sums(2) !< Energy added times volume, lifted cells number.

   call sync_dual_energy_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number,     &
                             gamma=self%physics%gamma, eta=self%physics%dual_energy_eta,                             &
                             dxyz_gpu=self%field_fnl%dxyz_gpu, q_gpu=self%q_gpu, sums=sums)
   call MPI_ALLREDUCE(MPI_IN_PLACE, sums, 2, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   if (sums(2) > 0._R8P .and. mpih%myrank == 0) &
      print '(A)', 'dual energy: '//trim(str(nint(sums(2), I8P)))//' cold cells lifted to their adiabat at step '// &
                   trim(str(self%time%it))//', total energy raised by '//trim(str(sums(1)))
   endsubroutine sync_dual_energy

   subroutine refresh_sink_accelerations_fnl(self)
   !< Re-solve the self-gravity potential of the committed device state and the mesh gravity at the sinks (issue #94).
   class(flume_fnl_object), intent(inout) :: self !< The equation.

   call self%solve_potential_gpu(q_gpu=self%q_gpu)
   call self%compute_sink_accelerations
   endsubroutine refresh_sink_accelerations_fnl

   subroutine apply_cooling(self, dt)
   !< Cool the committed device state over the step just advanced, once per step (issue #93): the device twin of the CPU
   !< `apply_cooling` (`apply_cooling_dev`, or `apply_cooling_entropy_dev` with the advected entropy, the same rule and
   !< the same library arithmetic); the radiated energy summed over the ranks into `cooling%radiated`.
   class(flume_fnl_object), intent(inout) :: self     !< The equation.
   real(R8P),               intent(in)    :: dt       !< Time step just advanced.
   real(R8P)                              :: radiated !< Energy radiated by this rank over the step.
   real(R8P)                              :: tables(COOLING_NODES_MAX,4) !< Node T, Lambda, alpha, Y, fixed size.

   call cooling_tables(cooling=self%physics%cooling, tables=tables)
   associate(c=>self%physics%cooling)
   if (has_entropy(self%physics%model)) then
      call apply_cooling_entropy_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                     n_nodes=c%n_nodes, t_nodes=tables(:,1), l_nodes=tables(:,2),                    &
                                     alpha=tables(:,3), y_nodes=tables(:,4), gamma=self%physics%gamma, R=self%physics%R, &
                                     dy_rate=c%dy_rate, dt=dt, dxyz_gpu=self%field_fnl%dxyz_gpu, q_gpu=self%q_gpu,   &
                                     radiated=radiated)
   else
      call apply_cooling_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number,     &
                             n_nodes=c%n_nodes, t_nodes=tables(:,1), l_nodes=tables(:,2), alpha=tables(:,3),         &
                             y_nodes=tables(:,4), gamma=self%physics%gamma, R=self%physics%R, dy_rate=c%dy_rate,     &
                             dt=dt, dxyz_gpu=self%field_fnl%dxyz_gpu, q_gpu=self%q_gpu, radiated=radiated)
   endif
   endassociate
   call MPI_ALLREDUCE(MPI_IN_PLACE, radiated, 1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   self%physics%cooling%radiated = self%physics%cooling%radiated + radiated
   endsubroutine apply_cooling

   subroutine apply_planetary_cayley(self, dt_sub)
   !< Apply exact orthogonal 2x2 Cayley rotation over `dt_sub` to `(IQ_RU, IQ_RV)` on the device (issue #186, 1.1).
   class(flume_fnl_object), intent(inout) :: self   !< The equation.
   real(R8P),               intent(in)    :: dt_sub !< Substep duration.

   associate(p=>self%physics%planetary)
   call apply_planetary_cayley_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                   dt_sub=dt_sub, x0=p%x0, y0=p%y0, inv_rmax2=p%inv_rmax2,                             &
                                   two_omega_sgn=p%two_omega_sgn, is_conformal=p%is_conformal,                         &
                                   has_sponge=p%has_sponge, r_out2=p%sp_r_out2, cm=p%cm, cdm=p%cdm, cs=p%cs,           &
                                   x_cell_gpu=self%field_fnl%x_cell_gpu, y_cell_gpu=self%field_fnl%y_cell_gpu,         &
                                   q_gpu=self%q_gpu)
   endassociate
   endsubroutine apply_planetary_cayley

   pure subroutine scale_conformal_reflux_slab(self, axis, sgn, b, nface_cells, delta)
   !< Scale a host coarse-face reflux mismatch slab `delta(1:nv, 1:nface_cells)` by `m_map^2` (scalars) and `m_map`
   !< (`IQ_RU, IQ_RV`) at each coarse skin cell center (issue #186, 1.1).
   class(flume_fnl_object), intent(in)    :: self                     !< The equation.
   integer(I4P),            intent(in)    :: axis, sgn, b, nface_cells !< Coarse face normal, side, block, cell count.
   real(R8P),               intent(inout) :: delta(1:,1:)             !< Flux mismatch [nv, nface_cells].
   real(R8P)                              :: mc, mc2, mxc, myc, fc
   integer(I4P)                           :: c, i, j, k, v

   associate(p=>self%physics%planetary, x=>self%adam%field%x_cell, y=>self%adam%field%y_cell)
   do c=1, nface_cells
      call seam_skin_cell(axis=axis, sgn=sgn, ni=self%ni, nj=self%nj, nk=self%nk, c=c, i=i, j=j, k=k)
      call planetary_metric_point(x=x(i,b), y=y(j,b), x0=p%x0, y0=p%y0, inv_rmax2=p%inv_rmax2, &
                                  two_omega_sgn=0._R8P, is_conformal=.true., cm=p%cm, cdm=p%cdm, cs=p%cs, &
                                  m_map=mc, mx=mxc, my=myc, f_cor=fc)
      mc2 = mc * mc
      do v=1, self%nv
         if (v == IQ_RU .or. v == IQ_RV) then
            delta(v,c) = delta(v,c) * mc
         else
            delta(v,c) = delta(v,c) * mc2
         endif
      enddo
   enddo
   endassociate
   endsubroutine scale_conformal_reflux_slab

   subroutine accrete_sinks_gpu(self)
   !< Threshold accretion of the committed device state (issue #94): the cells within an accretion radius of a sink are
   !< gathered from the device, accreted on the host by `accrete_cells` (the arithmetic of the CPU backend) and scattered
   !< back; a handful of cells per sink cross the bus.
   class(flume_fnl_object), intent(inout) :: self        !< The equation.
   integer(I4P), allocatable              :: cells(:,:)  !< Cells (i, j, k, b) [4, n].
   real(R8P), allocatable                 :: values(:,:) !< Their conservative variables [nv, n].

   if (.not.self%sinks%is_active .or. self%sinks%n == 0_I4P) return
   call self%sink_accretion_cells(cells=cells)
   allocate(values(self%nv, size(cells, dim=2)))
   call seam_gather_cells(cells=cells, nv=self%nv, ngc=self%ngc, a_gpu=self%q_gpu, out=values)
   call self%accrete_cells(cells=cells, values=values)
   call seam_scatter_cells(cells=cells, nv=self%nv, ngc=self%ngc, in=values, a_gpu=self%q_gpu)
   endsubroutine accrete_sinks_gpu

   function cooling_time_min(self) result(t_cool)
   !< Return the shortest cooling time of the committed device state on this rank (`compute_cooling_time_min_dev`), for
   !< the `[cooling].(dt_factor)` limiter (issue #93).
   class(flume_fnl_object), intent(in) :: self   !< The equation.
   real(R8P)                           :: t_cool !< Shortest cooling time.
   real(R8P)                           :: tables(COOLING_NODES_MAX,4) !< Node T, Lambda, alpha, Y, fixed size.

   call cooling_tables(cooling=self%physics%cooling, tables=tables)
   associate(c=>self%physics%cooling)
   call compute_cooling_time_min_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                     n_nodes=c%n_nodes, t_nodes=tables(:,1), l_nodes=tables(:,2), alpha=tables(:,3), &
                                     gamma=self%physics%gamma, R=self%physics%R, particle_mass=c%particle_mass,      &
                                     q_gpu=self%q_gpu, t_cool=t_cool)
   endassociate
   endfunction cooling_time_min

   pure subroutine cooling_tables(cooling, tables)
   !< Return the cooling tables padded to the fixed size of the device kernels (`COOLING_NODES_MAX`, issue #93): node
   !< temperatures, Lambda, exponents and evolution function in the columns, zero beyond the `n_nodes` used.
   type(flume_cooling_object), intent(in)  :: cooling                     !< Cooling.
   real(R8P),                  intent(out) :: tables(COOLING_NODES_MAX,4) !< Padded tables.

   tables = 0._R8P
   tables(1:cooling%n_nodes,1) = cooling%t_nodes
   tables(1:cooling%n_nodes,2) = cooling%l_nodes
   tables(1:cooling%n_nodes,3) = cooling%alpha
   tables(1:cooling%n_nodes,4) = cooling%y_nodes
   endsubroutine cooling_tables

   subroutine regrid_forest(self, regridded)
   !< Regrid the realm on the cadence of `[amr] frequency` (issue #74, M5-P3); the forest calls it after every step,
   !< before `post_step`, on the committed state (single realm: a multi-realm forest calls the phases itself, #110).
   !<
   !< A host round trip (D-M5-7): the regrid machinery (markers, tree, transfers, redistribution, maps) is the host
   !< library's, so each sweep refreshes the ghost cells on the device (the markers and the prolongation read them),
   !< copies `q` to the host, marks (`mark_runtime`) and regrids there (`adam_object%amr_update` with
   !< `[amr] regrid_prolongation`), and, on a changed grid, recomputes the solids' distance function and copies the
   !< state, the block coordinates, the maps (a map the new grid no longer has is freed on the device, issue #74 G6) and
   !< the distance function back to the device. Then, as on the CPU, the new state is checked and its ghosts and
   !< auxiliary variables refreshed. The device arrays are sized by the block capacity `nb`, so nothing is
   !< reallocated; the state and distance function copies move the blocks in use only, packed and transposed on the
   !< device (issue #75: the whole capacity cost 2.3-3.1 s per regrid on the development box, whatever the grid). The
   !< wall time of the regrid (largest over the ranks) is logged with it. `regridded` tells the forest to rebuild the 2:1
   !< flux register (host side); the grid is replicated, so every rank returns the same value. The phases are
   !< `regrid_begin_forest`, `regrid_mark_forest` and `regrid_apply_forest` per sweep, `regrid_end_forest`.
   class(flume_fnl_object), intent(inout) :: self      !< The equation.
   logical,                 intent(out)   :: regridded !< True if the grid changed.
   logical                                :: active    !< A regrid step.
   logical                                :: marked    !< The sweep marked the blocks.
   logical                                :: changed   !< The sweep changed the grid.
   integer(I4P)                           :: i         !< Counter.

   regridded = .false.
   call self%regrid_begin_forest(active=active)
   if (.not.active) return
   do i=1, self%amr%iters
      call self%regrid_mark_forest(sweep=i, marked=marked)
      call self%regrid_apply_forest(changed=changed)
      if (.not.changed) exit
   enddo
   call self%regrid_end_forest(regridded=regridded)
   endsubroutine regrid_forest

   subroutine regrid_begin_forest(self, active)
   !< Start a regrid: `active` on a regrid step of `[amr] frequency` (issue #110).
   class(flume_fnl_object), intent(inout) :: self   !< The equation.
   logical,                 intent(out)   :: active !< The realm marks its blocks at this step.

   self%regrid_phase = regrid_phases_t()
   self%regrid_phase%active = self%is_regrid_step()
   self%regrid_phase%blocks = self%blocks_number
   self%regrid_phase%seconds = MPI_Wtime()
   active = self%regrid_phase%active
   endsubroutine regrid_begin_forest

   subroutine regrid_mark_forest(self, sweep, marked)
   !< Sweep `sweep` of a regrid step: refresh the ghosts on the device, copy `q` to the host, mark there and gather the
   !< marks on the replicated tree (issue #110).
   class(flume_fnl_object), intent(inout) :: self   !< The equation.
   integer(I4P),            intent(in)    :: sweep  !< Sweep, from 1.
   logical,                 intent(out)   :: marked !< The realm marked its blocks.

   marked = self%regrid_phase%active .and. sweep <= self%amr%iters
   self%regrid_phase%marked = marked
   if (.not.marked) return
   call self%update_ghost(q_gpu=self%q_gpu)
   call copy_blocks_transposed(blocks_number=self%blocks_number, ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                               nv=self%nv, a=self%q, a_gpu=self%q_gpu, to_device=.false.)
   call self%mark_runtime
   call self%adam%mpi_gather_refinement_needed(is_marked_by_field=.true.)
   endsubroutine regrid_mark_forest

   subroutine regrid_apply_forest(self, changed)
   !< Adapt to the marks on the replicated tree, on the host (`adam_object%amr_update_apply`); on a changed grid,
   !< recompute the solids' distance function and copy the state, the block coordinates, the maps and the distance
   !< function back to the device, then the potential and the sinks' gravity (issue #110).
   class(flume_fnl_object), intent(inout) :: self    !< The equation.
   logical,                 intent(out)   :: changed !< The tree changed.

   ! the prolongation reads the ghost cells of the host state: a realm that did not mark (forced by a peer) refreshes
   ! them on the device and copies the state to the host here
   if (.not.self%regrid_phase%marked) then
      call self%update_ghost(q_gpu=self%q_gpu)
      call copy_blocks_transposed(blocks_number=self%blocks_number, ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                  nv=self%nv, a=self%q, a_gpu=self%q_gpu, to_device=.false.)
   endif
   call self%adam%amr_update_apply(q=self%q, do_mpi_redistribute=.true., do_blocks_reorder=.false., &
                                   is_grid_changed=changed, prolongation=self%amr%regrid_prolongation)
   if (.not.changed) return
   self%regrid_phase%sweeps    = self%regrid_phase%sweeps    + 1_I4P
   self%regrid_phase%refined   = self%regrid_phase%refined   + int(size(self%adam%tree%node_to_refine,   dim=1), I4P)
   self%regrid_phase%coarsened = self%regrid_phase%coarsened + &
                                 int(size(self%adam%tree%node_to_derefine, dim=1), I4P) / self%adam%tree%ratio
   call self%compute_phi
   call self%copy_cpu_gpu(bounded=.true.)
   call self%copy_phi_gpu
   call self%refresh_potential ! the potential of the new grid (issue #81)
   call self%compute_sink_accelerations ! the gravity of the new grid at the sinks (issue #94)
   endsubroutine regrid_apply_forest

   subroutine regrid_end_forest(self, regridded)
   !< End a regrid: on a changed grid, check the new state, refresh its ghosts and auxiliary variables and log the wall
   !< time of the regrid (issue #110).
   class(flume_fnl_object), intent(inout) :: self      !< The equation.
   logical,                 intent(out)   :: regridded !< The grid changed in some sweep.
   integer(I4P)                           :: blocks(2) !< Blocks over the ranks, before and after.
   real(R8P)                              :: seconds   !< Wall time of the regrid.

   regridded = self%regrid_phase%sweeps > 0_I4P
   if (.not.regridded) return
   self%equilibrium_stale = .true. ! the equilibrium residual of the new grid (M7-G2b), at the next step
   self%rho_eq_valid = .false.
   self%wm_filter_fresh = .true. ! the blocks moved: the wall-model averages restart from the next sample (#119)
   blocks = [self%regrid_phase%blocks, self%blocks_number]
   call MPI_ALLREDUCE(MPI_IN_PLACE, blocks, 2, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call self%check_regridded_state
   call self%update_ghost(q_gpu=self%q_gpu)
   call self%compute_q_aux(q_gpu=self%q_gpu)
   seconds = MPI_Wtime() - self%regrid_phase%seconds
   call MPI_ALLREDUCE(MPI_IN_PLACE, seconds, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)
   if (mpih%myrank == 0) print '(A)', 'flume: regrid at step '//trim(str(self%time%it, .true.))//': blocks '// &
                                          trim(str(blocks(1), .true.))//' -> '//trim(str(blocks(2), .true.))//', '//  &
                                          trim(str(self%regrid_phase%refined, .true.))//' refined, '//                &
                                          trim(str(self%regrid_phase%coarsened, .true.))//' coarsened, '//            &
                                          trim(str(self%regrid_phase%sweeps, .true.))//' sweeps, '//                  &
                                          trim(str(seconds, .true.))//' s (host round trip)'
   endsubroutine regrid_end_forest

   function stages_per_step_forest(self) result(K)
   !< Return the integrator stages per step: only the Butcher form is stage-splittable (staged path).
   class(flume_fnl_object), intent(in) :: self !< The equation.
   integer(I4P)                        :: K    !< Integrator stages per step.

   K = 0_I4P
   if (self%ts%is_butcher() .or. self%ts%is_imex()) then
      K = self%ts%stages()
   else
      call mpih%error_stop(msg=': RK scheme "'//trim(self%ts%scheme)//'" is not stage-splittable: the staged '// &
                                   'forest path (multi-realm, or AMR seam faces) requires a stage-splittable scheme')
   endif
   endfunction stages_per_step_forest

   ! private procedures
   subroutine copy_blocks_transposed(blocks_number, ni, nj, nk, ngc, nv, a, a_gpu, to_device)
   !< Copy blocks `1:blocks_number` of a field between the host `a(v, i, j, k, b)` and the device `a_gpu(b, i, j, k, v)`,
   !< ghost cells included (issue #75). The blocks in use are a strided section of `a_gpu` (the block is its leading
   !< index) but a contiguous slab of `a`: a device kernel packs (or unpacks) them, transposed, into a scratch buffer
   !< of the slab's shape, moved by one contiguous copy. The buffer has the extent of the slab, the host side is the
   !< slab itself: no staging buffer of another extent (issue #31). A rank without blocks copies nothing.
   integer(I4P), intent(in)                     :: blocks_number                   !< Blocks to copy.
   integer(I4P), intent(in)                     :: ni, nj, nk, ngc                 !< Block dimensions, ghosts.
   integer(I4P), intent(in)                     :: nv                              !< Variables number.
   real(R8P),    intent(inout), target, contiguous :: a(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Host field (v, i, j, k, b).
   real(R8P),    intent(in),    pointer         :: a_gpu(:,:,:,:,:)                !< Device field (b, i, j, k, v).
   logical,      intent(in)                     :: to_device                       !< Host to device, else back.
   real(R8P),    pointer                        :: buf_gpu(:,:,:,:,:)              !< Device packed blocks.
   integer(I4P)                                 :: ierr                            !< Error status.

   if (blocks_number < 1_I4P) return
   call dev_alloc(fptr_dev=buf_gpu, lbounds=[1, 1-ngc, 1-ngc, 1-ngc, 1], &
                  ubounds=[nv, ni+ngc, nj+ngc, nk+ngc, blocks_number], ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate buf_gpu in copy_blocks_transposed')
   if (to_device) then
      call dev_memcpy_to_device(dst=buf_gpu, src=a(:,:,:,:,1:blocks_number))
      call unpack_blocks_transposed_dev(blocks_number=blocks_number, ni=ni, nj=nj, nk=nk, ngc=ngc, nv=nv, &
                                        buf_gpu=buf_gpu, a_gpu=a_gpu)
   else
      call pack_blocks_transposed_dev(blocks_number=blocks_number, ni=ni, nj=nj, nk=nk, ngc=ngc, nv=nv, &
                                      a_gpu=a_gpu, buf_gpu=buf_gpu)
      call dev_memcpy_from_device(dst=a(:,:,:,:,1:blocks_number), src=buf_gpu)
   endif
   call dev_free(buf_gpu, mydev)
   endsubroutine copy_blocks_transposed

   subroutine refresh_equilibrium_residual(self)
   !< Recompute the residual of the hydrostatic equilibrium when the grid it describes is gone (issue #73, M7-G2b;
   !< device twin of the CPU procedure): the equilibrium is set on the host (`ic%set_equilibrium`) and copied into a
   !< scratch device field, its residual evaluated into `dq_e_gpu`; at AMR 2:1 seams the equilibrium's seam fluxes are
   !< accumulated with weight 1 into the realm's copy of the register, completed across the ranks, and their mismatch
   !< stored per face (`seam_e`) for the reflux to subtract.
   class(flume_fnl_object), intent(inout) :: self              !< The equation.
   real(R8P), allocatable, target         :: qe(:,:,:,:,:)     !< Equilibrium, host (v, i, j, k, b).
   real(R8P), pointer                     :: qe_gpu(:,:,:,:,:) !< Equilibrium, device (b, i, j, k, v).
   integer(I4P)                           :: f                 !< Register face counter.
   integer(I4P)                           :: ierr              !< Error status.

   if (.not.self%is_equilibrium_balanced()) return
   if (.not.self%equilibrium_stale) return
   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, ngc=>self%ngc, nv=>self%nv, nb=>self%blocks_number, &
             reg=>self%flux_register_copy)
   allocate(qe(1:nv,1-ngc:ni+ngc,1-ngc:nj+ngc,1-ngc:nk+ngc,1:max(1_I4P,nb)))
   qe = 0._R8P
   call self%ic%set_equilibrium(field=self%adam%field, q=qe)
   call dev_alloc(fptr_dev=qe_gpu, ubounds=[self%nb,ni+ngc,nj+ngc,nk+ngc,nv], lbounds=[1,1-ngc,1-ngc,1-ngc,1], &
                  init_value=0._R8P, ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate qe_gpu in refresh_equilibrium_residual')
   call copy_blocks_transposed(blocks_number=nb, ni=ni, nj=nj, nk=nk, ngc=ngc, nv=nv, a=qe, a_gpu=qe_gpu, &
                               to_device=.true.)
   if (self%physics%hevi%is_active .and. self%physics%gravity%is_balanced) then
      call hevi_build_equilibrium_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,                         &
                                      gamma=self%physics%gamma, R_gas=self%physics%R,                         &
                                      g_z=self%physics%gravity%g_uniform(3),                                  &
                                      alpha_ac=self%physics%hevi%acoustic_damping,                            &
                                      dxyz_gpu=self%field_fnl%dxyz_gpu, q_eq_gpu=qe_gpu,                      &
                                      dp_eq_gpu=self%hevi_dp_eq_gpu, s_eq_gpu=self%hevi_s_eq_gpu,             &
                                      t_eq_gpu=self%hevi_t_eq_gpu)
      if (self%physics%hevi%thermal_eq_3d) then
         block
            real(R8P), allocatable :: teq_h(:,:,:,:)
            allocate(teq_h(1:self%nb, 1:ni, 1:nj, 1:nk), source=0._R8P)
            call self%ic%set_polar_jet_3d_teq(field=self%adam%field, transposed=.true., t_eq=teq_h)
            call dev_memcpy_to_device(dst=self%hevi_t_eq_gpu, src=teq_h)
            deallocate(teq_h)
         endblock
      endif
   endif
   if (allocated(self%seam_e)) deallocate(self%seam_e)
   self%equilibrium_computing = .true.
   if (self%numerics%reflux .and. reg%is_initialized_ .and. reg%nfaces > 0_I4P) then
      call reg%reset
      call self%compute_residuals_dev(q_gpu=qe_gpu, dq_gpu=self%dq_e_gpu, flux_register=reg)
      call self%accumulate_seam_fluxes(s=1_I4P, flux_register=reg, weight=1._R8P)
      call reg%reduce_fine_sums
      allocate(self%seam_e(reg%nfaces))
      if (allocated(reg%face)) then
         do f=1, reg%nfaces
            associate(face=>reg%face(f))
            if (face%coarse_realm /= self%realm_index .or. face%coarse_rank /= mpih%myrank) cycle
            if (.not.(allocated(face%F_coarse) .and. allocated(face%F_fine_sum))) cycle
            self%seam_e(f)%d = face%F_coarse(1:nv,1:face%nface_cells,1) - face%F_fine_sum(1:nv,1:face%nface_cells,1)
            endassociate
         enddo
      endif
      call reg%reset
   else
      call self%compute_residuals_dev(q_gpu=qe_gpu, dq_gpu=self%dq_e_gpu)
   endif
   self%equilibrium_computing = .false.
   self%equilibrium_stale = .false.
   if (self%physics%gravity%is_balanced .and. allocated(self%rho_eq)) then
      call copy_blocks_transposed(blocks_number=nb, ni=ni, nj=nj, nk=nk, ngc=ngc, nv=nv, a=qe, a_gpu=qe_gpu, &
                                  to_device=.false.)
      self%rho_eq(:,:,:,1:nb) = qe(IQ_R,:,:,:,1:nb)
      self%rho_eq_valid = .true.
   endif
   call dev_free(qe_gpu, mydev)
   endassociate
   endsubroutine refresh_equilibrium_residual

   subroutine compute_gravity_correction(self, q_gpu)
   !< Compute the fourth-order correction of the gravity energy source into `gcor_gpu` (issue #73, M7-G2a; device twin
   !< of the CPU `compute_gravity_correction`): the faces of the block, then the face beyond each end of every direction
   !< with gravity, by the edge kernel of the space operator's face, selected here outside the kernels.
   class(flume_fnl_object), intent(inout) :: self                                                !< The equation.
   real(R8P),               intent(in)    :: q_gpu(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:)    !< Conservative variables.
   procedure(add_gravity_edge_correction_euler_dev),     pointer :: edge_split   !< Edge kernel, `weno`.
   procedure(add_gravity_edge_correction_euler_llf_dev), pointer :: edge_riemann !< Edge kernel, `weno-riemann`.
   logical                                :: is_char                                             !< Characteristic flag.
   real(R8P)                              :: cc(3)                                               !< Correction coefficients.
   real(R8P)                              :: tau                                                 !< Correction threshold.
   integer(I4P)                           :: ids(3,3)                                            !< Unit steps.
   integer(I4P)                           :: d                                                   !< Counter.

   edge_split => null()
   edge_riemann => null()
   ids = reshape([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
   is_char = self%numerics%reconstruction_variables == RECON_CHARACTERISTIC
   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, ngc=>self%ngc, nb=>self%blocks_number,                             &
             gamma=>self%physics%eos_arg, ch=>self%physics%mhd%glm_ch, g=>self%physics%gravity%g_uniform,              &
             weno_k=>self%weno%kernel_id, zeps=>self%weno%eps, sigma=>self%weno%sigma)
   call compute_gravity_correction_faces_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, g=g,                    &
                                             flx_f_gpu=self%flx_f_gpu, fly_f_gpu=self%fly_f_gpu,                     &
                                             flz_f_gpu=self%flz_f_gpu, gc_gpu=self%gcor_gpu)
   if (self%numerics%scheme_space == SCHEME_SPACE_WENO_RIEMANN) then
      cc = self%numerics%correction_coefficients()
      tau = self%numerics%correction_threshold()
      select case(self%physics%model)
      case(MODEL_EULER)
         select case(self%numerics%riemann_solver)
         case(RIEMANN_SOLVER_LLF)
            edge_riemann => add_gravity_edge_correction_euler_llf_dev
         case(RIEMANN_SOLVER_HLL)
            edge_riemann => add_gravity_edge_correction_euler_hll_dev
         case(RIEMANN_SOLVER_HLLC, RIEMANN_SOLVER_HLLC_THORNBER, RIEMANN_SOLVER_HLLC_APC)
            edge_riemann => add_gravity_edge_correction_euler_hllc_dev
         endselect
      case(MODEL_EULER_PS)
         select case(self%numerics%riemann_solver)
         case(RIEMANN_SOLVER_LLF)
            edge_riemann => add_gravity_edge_correction_euler_ps_llf_dev
         case(RIEMANN_SOLVER_HLL)
            edge_riemann => add_gravity_edge_correction_euler_ps_hll_dev
         case(RIEMANN_SOLVER_HLLC, RIEMANN_SOLVER_HLLC_THORNBER, RIEMANN_SOLVER_HLLC_APC)
            edge_riemann => add_gravity_edge_correction_euler_ps_hllc_dev
         endselect
      case(MODEL_EULER_DE_PS)
         select case(self%numerics%riemann_solver)
         case(RIEMANN_SOLVER_LLF)
            edge_riemann => add_gravity_edge_correction_euler_de_ps_llf_dev
         case(RIEMANN_SOLVER_HLL)
            edge_riemann => add_gravity_edge_correction_euler_de_ps_hll_dev
         case(RIEMANN_SOLVER_HLLC, RIEMANN_SOLVER_HLLC_THORNBER, RIEMANN_SOLVER_HLLC_APC)
            edge_riemann => add_gravity_edge_correction_euler_de_ps_hllc_dev
         endselect
      case(MODEL_EULER_DE)
         select case(self%numerics%riemann_solver)
         case(RIEMANN_SOLVER_LLF)
            edge_riemann => add_gravity_edge_correction_euler_de_llf_dev
         case(RIEMANN_SOLVER_HLL)
            edge_riemann => add_gravity_edge_correction_euler_de_hll_dev
         case(RIEMANN_SOLVER_HLLC, RIEMANN_SOLVER_HLLC_THORNBER, RIEMANN_SOLVER_HLLC_APC)
            edge_riemann => add_gravity_edge_correction_euler_de_hllc_dev
         endselect
      case(MODEL_MHD)
         select case(self%numerics%riemann_solver)
         case(RIEMANN_SOLVER_LLF)  ; edge_riemann => add_gravity_edge_correction_mhd_llf_dev
         case(RIEMANN_SOLVER_HLL)  ; edge_riemann => add_gravity_edge_correction_mhd_hll_dev
         case(RIEMANN_SOLVER_HLLD) ; edge_riemann => add_gravity_edge_correction_mhd_hlld_dev
         endselect
      case(MODEL_MHD_ISO) ! issue #100, P5
         select case(self%numerics%riemann_solver)
         case(RIEMANN_SOLVER_LLF)  ; edge_riemann => add_gravity_edge_correction_mhd_iso_llf_dev
         case(RIEMANN_SOLVER_HLL)  ; edge_riemann => add_gravity_edge_correction_mhd_iso_hll_dev
         case(RIEMANN_SOLVER_HLLD) ; edge_riemann => add_gravity_edge_correction_mhd_iso_hlld_dev
         endselect
      case(MODEL_MHD_BARO) ! issue #100, P5
         select case(self%numerics%riemann_solver)
         case(RIEMANN_SOLVER_LLF)  ; edge_riemann => add_gravity_edge_correction_mhd_baro_llf_dev
         case(RIEMANN_SOLVER_HLL)  ; edge_riemann => add_gravity_edge_correction_mhd_baro_hll_dev
         case(RIEMANN_SOLVER_HLLD) ; edge_riemann => add_gravity_edge_correction_mhd_baro_hlld_dev
         endselect
      case(MODEL_MHD_GLM)
         select case(self%numerics%riemann_solver)
         case(RIEMANN_SOLVER_LLF)  ; edge_riemann => add_gravity_edge_correction_mhd_glm_llf_dev
         case(RIEMANN_SOLVER_HLL)  ; edge_riemann => add_gravity_edge_correction_mhd_glm_hll_dev
         case(RIEMANN_SOLVER_HLLD) ; edge_riemann => add_gravity_edge_correction_mhd_glm_hlld_dev
         endselect
      case(MODEL_MHD_GLM_ISO) ! issue #100, P5
         select case(self%numerics%riemann_solver)
         case(RIEMANN_SOLVER_LLF)  ; edge_riemann => add_gravity_edge_correction_mhd_glm_iso_llf_dev
         case(RIEMANN_SOLVER_HLL)  ; edge_riemann => add_gravity_edge_correction_mhd_glm_iso_hll_dev
         case(RIEMANN_SOLVER_HLLD) ; edge_riemann => add_gravity_edge_correction_mhd_glm_iso_hlld_dev
         endselect
      case(MODEL_MHD_GLM_BARO) ! issue #100, P5
         select case(self%numerics%riemann_solver)
         case(RIEMANN_SOLVER_LLF)  ; edge_riemann => add_gravity_edge_correction_mhd_glm_baro_llf_dev
         case(RIEMANN_SOLVER_HLL)  ; edge_riemann => add_gravity_edge_correction_mhd_glm_baro_hll_dev
         case(RIEMANN_SOLVER_HLLD) ; edge_riemann => add_gravity_edge_correction_mhd_glm_baro_hlld_dev
         endselect
      case(MODEL_MHD_EGLM)
         select case(self%numerics%riemann_solver)
         case(RIEMANN_SOLVER_LLF)  ; edge_riemann => add_gravity_edge_correction_mhd_eglm_llf_dev
         case(RIEMANN_SOLVER_HLL)  ; edge_riemann => add_gravity_edge_correction_mhd_eglm_hll_dev
         case(RIEMANN_SOLVER_HLLD) ; edge_riemann => add_gravity_edge_correction_mhd_eglm_hlld_dev
         endselect
      endselect
      if (.not.associated(edge_riemann)) call mpih%error_stop(msg=': no FNL gravity edge kernel for the model '// &
                                                                      'and Riemann solver')
      do d=1, 3
         if (g(d) /= 0._R8P) call edge_riemann(d=d, di=ids(1,d), dj=ids(2,d), dk=ids(3,d), ni=ni, nj=nj, nk=nk,        &
                                               ngc=ngc, blocks_number=nb, S=weno_k,                                    &
                                               solver=riemann_hllc_kind(self%numerics%riemann_solver), gamma=gamma,    &
                                               ch=ch, is_characteristic=is_char, weno_zeps=zeps, weno_sigma=sigma,     &
                                               cc=cc, tau=tau, ir=IQ_R, gd=g(d), q_gpu=q_gpu,                          &
                                               q_aux_gpu=self%q_aux_gpu, gc_gpu=self%gcor_gpu)
      enddo
   elseif (self%numerics%is_hybrid) then
      do d=1, 3
         if (g(d) /= 0._R8P)                                                                                          &
            call add_gravity_edge_correction_hybrid_euler_dev(d=d, di=ids(1,d), dj=ids(2,d), dk=ids(3,d), ni=ni,      &
                                                              nj=nj, nk=nk, ngc=ngc, blocks_number=nb, S=weno_k,      &
                                                              gamma=gamma, ch=ch, is_characteristic=is_char,          &
                                                              weno_zeps=zeps, weno_sigma=sigma,                       &
                                                              threshold=self%numerics%hybrid_threshold,               &
                                                              faces_gpu=self%hybrid_faces_gpu, psi_gpu=self%psi_gpu,  &
                                                              ir=IQ_R, gd=g(d), q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu,&
                                                              gc_gpu=self%gcor_gpu)
      enddo
   else
      select case(self%physics%model)
      case(MODEL_EULER)    ; edge_split => add_gravity_edge_correction_euler_dev
      case(MODEL_EULER_PS)    ; edge_split => add_gravity_edge_correction_euler_ps_dev
      case(MODEL_EULER_DE_PS)    ; edge_split => add_gravity_edge_correction_euler_de_ps_dev
      case(MODEL_EULER_DE)    ; edge_split => add_gravity_edge_correction_euler_de_dev
      case(MODEL_MHD)      ; edge_split => add_gravity_edge_correction_mhd_dev
      case(MODEL_MHD_ISO)      ; edge_split => add_gravity_edge_correction_mhd_iso_dev ! issue #100, P5
      case(MODEL_MHD_BARO)      ; edge_split => add_gravity_edge_correction_mhd_baro_dev ! issue #100, P5
      case(MODEL_MHD_GLM)  ; edge_split => add_gravity_edge_correction_mhd_glm_dev
      case(MODEL_MHD_GLM_ISO)  ; edge_split => add_gravity_edge_correction_mhd_glm_iso_dev ! issue #100, P5
      case(MODEL_MHD_GLM_BARO)  ; edge_split => add_gravity_edge_correction_mhd_glm_baro_dev ! issue #100, P5
      case(MODEL_MHD_EGLM) ; edge_split => add_gravity_edge_correction_mhd_eglm_dev
      endselect
      if (.not.associated(edge_split)) call mpih%error_stop(msg=': no FNL gravity edge kernel for the model')
      do d=1, 3
         if (g(d) /= 0._R8P) call edge_split(d=d, di=ids(1,d), dj=ids(2,d), dk=ids(3,d), ni=ni, nj=nj, nk=nk, ngc=ngc, &
                                             blocks_number=nb, S=weno_k, gamma=gamma, ch=ch,                           &
                                             is_characteristic=is_char, weno_zeps=zeps, weno_sigma=sigma, ir=IQ_R,     &
                                             gd=g(d), q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu, gc_gpu=self%gcor_gpu)
      enddo
   endif
   endassociate
   endsubroutine compute_gravity_correction

   subroutine compute_residuals_weno_dev(self, q_gpu, dq_gpu, s, flux_register)
   !< Compute the residuals with the WENO space operator on the device: ghost update, auxiliary variables, face fluxes
   !< of the active directions, flux difference.
   !<
   !< The face fluxes of a null direction are never computed: they keep their zero initialization (`dev_alloc`). On the
   !< staged path (AMR seam faces), the seam face fluxes of every stage are accumulated into the forest's flux register.
   class(flume_fnl_object),     intent(inout)           :: self              !< The equation.
   real(R8P),                   intent(inout)           :: q_gpu(1:,         &
                                                                 1-self%ngc:,&
                                                                 1-self%ngc:,&
                                                                 1-self%ngc:,&
                                                                 1:)         !< Conservative variables.
   real(R8P),                   intent(inout)           :: dq_gpu(1:,         &
                                                                  1-self%ngc:,&
                                                                  1-self%ngc:,&
                                                                  1-self%ngc:,&
                                                                  1:)         !< Residuals.
   integer(I4P),                intent(in),    optional :: s                 !< Runge-Kutta stage.
   class(flux_register_object), intent(inout), optional :: flux_register     !< Forest's flux register for reflux.
   logical                                              :: is_char           !< Characteristic reconstruction flag.
   logical                                              :: skip_central      !< Hybrid: no WENO on the central faces (#175, 3.3).
   logical                                              :: is_null_sp(3)     !< Explicit spatial null axes (z skipped under HEVI).
   real(R8P)                                            :: g_sp(3)           !< Explicit stage gravity (g_z = 0 under HEVI).
   logical                                              :: has_g_sp          !< Non-zero explicit stage uniform gravity.
   integer(I4P)                                         :: e                 !< Eikonal iterations counter.

   is_null_sp = [self%adam%grid%null_xyz(1), self%adam%grid%null_xyz(2), &
                 self%adam%grid%null_xyz(3) .or. self%physics%hevi%is_active]
   g_sp       = [self%physics%gravity%g_uniform(1), self%physics%gravity%g_uniform(2), &
                 merge(0._R8P, self%physics%gravity%g_uniform(3), self%physics%hevi%is_active)]
   has_g_sp   = self%physics%gravity%is_active .and. (.not.self%physics%hevi%is_active .or. any(g_sp /= 0._R8P))

   if (.not.self%silw_checked) call self%silw_check_points ! the default's fallback (#178 3.4)
   ! the conservation monitors start on the committed state, before any fill of the stage (#178 5.1), after the check:
   ! their own fill of the sharp closure meets complete point sets (#178 5.3)
   if (self%ib%conservation_history .and. present(s) .and. .not.self%ib_monitor_started) call self%ib_monitor_save_gpu
   if (self%ib%solids_number > 0_I4P .and. self%ib%closure == 'silw') then
      ! the sharp closure (issue #178 4.1): the clouds read interior cells only (local, or gathered from their ranks), so
      ! no exchange precedes the fill; the main exchange below publishes the filled solid cells
      call self%silw_fill_gpu(q_gpu=q_gpu)
   elseif (self%ib%solids_number > 0_I4P) then
      ! the sweeps read only the ghost cells next to a solid cell on a block face: the exchanges before and between them
      ! fill those (ib_maps); the main exchange below fills every ghost (issue #156, lever 2)
      call self%update_ghost(q_gpu=q_gpu, ib_rows=.true.)
      do e=1, self%ib%n_eikonal
         call self%ib_fnl%evolve_eikonal(grid=self%adam%grid, field=self%adam%field, ib=self%ib, dq_gpu=dq_gpu, &
                                         q_gpu=q_gpu, dxyz_gpu=self%field_fnl%dxyz_gpu)
         ! the exchange after the last sweep is the main one below: invert_eikonal and apply_floors are pointwise on
         ! the interior cells and read no ghost cell, so the main update_ghost fills the same ghosts (issue #156, lever 2)
         if (e < self%ib%n_eikonal) call self%update_ghost(q_gpu=q_gpu, ib_rows=.true.)
      enddo
      call self%ib_fnl%invert_eikonal(grid=self%adam%grid, field=self%adam%field, ib=self%ib, q_gpu=q_gpu)
   endif
   call self%apply_floors(q_gpu=q_gpu)
   call self%update_ghost(q_gpu=q_gpu)
   if (self%equilibrium_computing .and. self%physics%gravity%is_balanced .and. associated(self%rho_eq_gpu)) &
      call copy_equilibrium_density_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                   &
                                        blocks_number=self%blocks_number, ir=IQ_R, q_gpu=q_gpu,             &
                                        rho_eq_gpu=self%rho_eq_gpu)
   if (self%physics%gravity%self_gravity) call self%solve_potential_gpu(q_gpu=q_gpu) ! Phi of this stage (issue #81)
   call self%compute_q_aux(q_gpu=q_gpu)
   is_char = self%numerics%reconstruction_variables == RECON_CHARACTERISTIC
   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, ngc=>self%ngc, nb=>self%blocks_number,                             &
             gamma=>self%physics%eos_arg, is_null=>is_null_sp, weno_s=>self%weno%S,                                     &
             weno_k=>self%weno%kernel_id, zeps=>self%weno%eps, sigma=>self%weno%sigma)
   ! the hybrid sensor before the face kernels (#175, 3.3; #186, 2.2): the hybrid Euler kernels skip the central faces,
   ! which overwrite_hybrid_fluxes writes before compute_gravity_correction so gravity consumes the final face mass fluxes
   skip_central = .false.
   if (self%numerics%is_hybrid) then
      call self%update_hybrid_sensor
      skip_central = self%physics%model == MODEL_EULER
   endif
   select case(self%physics%model)
   case(MODEL_EULER_ISO) ! issue #100
      if (.not.is_null(1)) call compute_face_fluxes_euler_iso_dev(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni, nj=nj, &
                                                              nk=nk, ngc=ngc, blocks_number=nb, S=weno_k, gamma=gamma, &
                                                              ch=self%physics%mhd%glm_ch, is_characteristic=is_char,   &
                                                              weno_zeps=zeps, weno_sigma=sigma, q_gpu=q_gpu,           &
                                                              q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flx_f_gpu)
      if (.not.is_null(2)) call compute_face_fluxes_euler_iso_dev(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni, nj=nj, &
                                                              nk=nk, ngc=ngc, blocks_number=nb, S=weno_k, gamma=gamma, &
                                                              ch=self%physics%mhd%glm_ch, is_characteristic=is_char,   &
                                                              weno_zeps=zeps, weno_sigma=sigma, q_gpu=q_gpu,           &
                                                              q_aux_gpu=self%q_aux_gpu, fl_gpu=self%fly_f_gpu)
      if (.not.is_null(3)) call compute_face_fluxes_euler_iso_dev(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni, nj=nj, &
                                                              nk=nk, ngc=ngc, blocks_number=nb, S=weno_k, gamma=gamma, &
                                                              ch=self%physics%mhd%glm_ch, is_characteristic=is_char,   &
                                                              weno_zeps=zeps, weno_sigma=sigma, q_gpu=q_gpu,           &
                                                              q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flz_f_gpu)
   case(MODEL_EULER_BARO) ! issue #100, P3; issue #186, 2.1 (`rsw-ec6`)
      if (self%numerics%is_rsw_ec6) then
         if (.not.is_null(1)) call compute_rsw_ec6_face_fluxes_dev(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni,      &
                                                                   nj=nj, nk=nk, ngc=ngc, blocks_number=nb,           &
                                                                   k_rsw=eos_tables_k(1,nint(gamma, I4P)),            &
                                                                   q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flx_f_gpu)
         if (.not.is_null(2)) call compute_rsw_ec6_face_fluxes_dev(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni,      &
                                                                   nj=nj, nk=nk, ngc=ngc, blocks_number=nb,           &
                                                                   k_rsw=eos_tables_k(1,nint(gamma, I4P)),            &
                                                                   q_aux_gpu=self%q_aux_gpu, fl_gpu=self%fly_f_gpu)
         if (.not.is_null(3)) call compute_rsw_ec6_face_fluxes_dev(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni,      &
                                                                   nj=nj, nk=nk, ngc=ngc, blocks_number=nb,           &
                                                                   k_rsw=eos_tables_k(1,nint(gamma, I4P)),            &
                                                                   q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flz_f_gpu)
      else
         if (.not.is_null(1)) call compute_face_fluxes_euler_baro_dev(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni,   &
                                                                 nj=nj, nk=nk, ngc=ngc, blocks_number=nb, S=weno_k,   &
                                                                 gamma=gamma, ch=self%physics%mhd%glm_ch,             &
                                                                 is_characteristic=is_char, weno_zeps=zeps,           &
                                                                 weno_sigma=sigma, q_gpu=q_gpu,                       &
                                                                 q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flx_f_gpu)
         if (.not.is_null(2)) call compute_face_fluxes_euler_baro_dev(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni,   &
                                                                 nj=nj, nk=nk, ngc=ngc, blocks_number=nb, S=weno_k,   &
                                                                 gamma=gamma, ch=self%physics%mhd%glm_ch,             &
                                                                 is_characteristic=is_char, weno_zeps=zeps,           &
                                                                 weno_sigma=sigma, q_gpu=q_gpu,                       &
                                                                 q_aux_gpu=self%q_aux_gpu, fl_gpu=self%fly_f_gpu)
         if (.not.is_null(3)) call compute_face_fluxes_euler_baro_dev(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni,   &
                                                                 nj=nj, nk=nk, ngc=ngc, blocks_number=nb, S=weno_k,   &
                                                                 gamma=gamma, ch=self%physics%mhd%glm_ch,             &
                                                                 is_characteristic=is_char, weno_zeps=zeps,           &
                                                                 weno_sigma=sigma, q_gpu=q_gpu,                       &
                                                                 q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flz_f_gpu)
      endif
   case(MODEL_EULER)
      if (skip_central) then
         ! the hybrid scheme (#175, 3.3): the sensor is computed above, the WENO flux is skipped on the faces that
         ! overwrite_hybrid_fluxes writes below; only without gravity, whose correction reads every WENO mass flux first
         if (.not.is_null(1)) call compute_face_fluxes_hybrid_euler_dev(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni,  &
                                        nj=nj, nk=nk, ngc=ngc, blocks_number=nb, S=weno_k, gamma=gamma,               &
                                        ch=self%physics%mhd%glm_ch, is_characteristic=is_char, weno_zeps=zeps,        &
                                        weno_sigma=sigma, threshold=self%numerics%hybrid_threshold,                   &
                                        faces_gpu=self%hybrid_faces_gpu, psi_gpu=self%psi_gpu, q_gpu=q_gpu,           &
                                        q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flx_f_gpu)
         if (.not.is_null(2)) call compute_face_fluxes_hybrid_euler_dev(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni,  &
                                        nj=nj, nk=nk, ngc=ngc, blocks_number=nb, S=weno_k, gamma=gamma,               &
                                        ch=self%physics%mhd%glm_ch, is_characteristic=is_char, weno_zeps=zeps,        &
                                        weno_sigma=sigma, threshold=self%numerics%hybrid_threshold,                   &
                                        faces_gpu=self%hybrid_faces_gpu, psi_gpu=self%psi_gpu, q_gpu=q_gpu,           &
                                        q_aux_gpu=self%q_aux_gpu, fl_gpu=self%fly_f_gpu)
         if (.not.is_null(3)) call compute_face_fluxes_hybrid_euler_dev(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni,  &
                                        nj=nj, nk=nk, ngc=ngc, blocks_number=nb, S=weno_k, gamma=gamma,               &
                                        ch=self%physics%mhd%glm_ch, is_characteristic=is_char, weno_zeps=zeps,        &
                                        weno_sigma=sigma, threshold=self%numerics%hybrid_threshold,                   &
                                        faces_gpu=self%hybrid_faces_gpu, psi_gpu=self%psi_gpu, q_gpu=q_gpu,           &
                                        q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flz_f_gpu)
      else
         if (.not.is_null(1)) call compute_face_fluxes_euler_dev(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni, nj=nj,     &
                                                                 nk=nk, ngc=ngc, blocks_number=nb, S=weno_k, gamma=gamma, &
                                                                 ch=self%physics%mhd%glm_ch, is_characteristic=is_char,   &
                                                                 weno_zeps=zeps, weno_sigma=sigma, q_gpu=q_gpu,           &
                                                                 q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flx_f_gpu)
         if (.not.is_null(2)) call compute_face_fluxes_euler_dev(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni, nj=nj,     &
                                                                 nk=nk, ngc=ngc, blocks_number=nb, S=weno_k, gamma=gamma, &
                                                                 ch=self%physics%mhd%glm_ch, is_characteristic=is_char,   &
                                                                 weno_zeps=zeps, weno_sigma=sigma, q_gpu=q_gpu,           &
                                                                 q_aux_gpu=self%q_aux_gpu, fl_gpu=self%fly_f_gpu)
         if (.not.is_null(3)) call compute_face_fluxes_euler_dev(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni, nj=nj,     &
                                                                 nk=nk, ngc=ngc, blocks_number=nb, S=weno_k, gamma=gamma, &
                                                                 ch=self%physics%mhd%glm_ch, is_characteristic=is_char,   &
                                                                 weno_zeps=zeps, weno_sigma=sigma, q_gpu=q_gpu,           &
                                                                 q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flz_f_gpu)
      endif
   case(MODEL_EULER_PS)
      if (.not.is_null(1)) call compute_face_fluxes_euler_ps_dev(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni, nj=nj,  &
                                                              nk=nk, ngc=ngc, blocks_number=nb, S=weno_k, gamma=gamma, &
                                                              ch=self%physics%mhd%glm_ch, is_characteristic=is_char,   &
                                                              weno_zeps=zeps, weno_sigma=sigma, q_gpu=q_gpu,           &
                                                              q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flx_f_gpu)
      if (.not.is_null(2)) call compute_face_fluxes_euler_ps_dev(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni, nj=nj,  &
                                                              nk=nk, ngc=ngc, blocks_number=nb, S=weno_k, gamma=gamma, &
                                                              ch=self%physics%mhd%glm_ch, is_characteristic=is_char,   &
                                                              weno_zeps=zeps, weno_sigma=sigma, q_gpu=q_gpu,           &
                                                              q_aux_gpu=self%q_aux_gpu, fl_gpu=self%fly_f_gpu)
      if (.not.is_null(3)) call compute_face_fluxes_euler_ps_dev(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni, nj=nj,  &
                                                              nk=nk, ngc=ngc, blocks_number=nb, S=weno_k, gamma=gamma, &
                                                              ch=self%physics%mhd%glm_ch, is_characteristic=is_char,   &
                                                              weno_zeps=zeps, weno_sigma=sigma, q_gpu=q_gpu,           &
                                                              q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flz_f_gpu)
   case(MODEL_EULER_DE_PS)
      if (.not.is_null(1)) call compute_face_fluxes_euler_de_ps_dev(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni,      &
                                                              nj=nj, nk=nk, ngc=ngc, blocks_number=nb, S=weno_k,       &
                                                              gamma=gamma, ch=self%physics%mhd%glm_ch,                 &
                                                              is_characteristic=is_char, weno_zeps=zeps,               &
                                                              weno_sigma=sigma, q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu, &
                                                              fl_gpu=self%flx_f_gpu)
      if (.not.is_null(2)) call compute_face_fluxes_euler_de_ps_dev(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni,      &
                                                              nj=nj, nk=nk, ngc=ngc, blocks_number=nb, S=weno_k,       &
                                                              gamma=gamma, ch=self%physics%mhd%glm_ch,                 &
                                                              is_characteristic=is_char, weno_zeps=zeps,               &
                                                              weno_sigma=sigma, q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu, &
                                                              fl_gpu=self%fly_f_gpu)
      if (.not.is_null(3)) call compute_face_fluxes_euler_de_ps_dev(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni,      &
                                                              nj=nj, nk=nk, ngc=ngc, blocks_number=nb, S=weno_k,       &
                                                              gamma=gamma, ch=self%physics%mhd%glm_ch,                 &
                                                              is_characteristic=is_char, weno_zeps=zeps,               &
                                                              weno_sigma=sigma, q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu, &
                                                              fl_gpu=self%flz_f_gpu)
   case(MODEL_EULER_DE)
      if (.not.is_null(1)) call compute_face_fluxes_euler_de_dev(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni, nj=nj,  &
                                                              nk=nk, ngc=ngc, blocks_number=nb, S=weno_k, gamma=gamma, &
                                                              ch=self%physics%mhd%glm_ch, is_characteristic=is_char,   &
                                                              weno_zeps=zeps, weno_sigma=sigma, q_gpu=q_gpu,           &
                                                              q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flx_f_gpu)
      if (.not.is_null(2)) call compute_face_fluxes_euler_de_dev(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni, nj=nj,  &
                                                              nk=nk, ngc=ngc, blocks_number=nb, S=weno_k, gamma=gamma, &
                                                              ch=self%physics%mhd%glm_ch, is_characteristic=is_char,   &
                                                              weno_zeps=zeps, weno_sigma=sigma, q_gpu=q_gpu,           &
                                                              q_aux_gpu=self%q_aux_gpu, fl_gpu=self%fly_f_gpu)
      if (.not.is_null(3)) call compute_face_fluxes_euler_de_dev(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni, nj=nj,  &
                                                              nk=nk, ngc=ngc, blocks_number=nb, S=weno_k, gamma=gamma, &
                                                              ch=self%physics%mhd%glm_ch, is_characteristic=is_char,   &
                                                              weno_zeps=zeps, weno_sigma=sigma, q_gpu=q_gpu,           &
                                                              q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flz_f_gpu)
   case(MODEL_MHD)
      if (.not.is_null(1)) call compute_face_fluxes_mhd_dev(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni, nj=nj,       &
                                                            nk=nk, ngc=ngc, blocks_number=nb, S=weno_k, gamma=gamma,   &
                                                            ch=self%physics%mhd%glm_ch, is_characteristic=is_char,     &
                                                            weno_zeps=zeps, weno_sigma=sigma, q_gpu=q_gpu,             &
                                                            q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flx_f_gpu)
      if (.not.is_null(2)) call compute_face_fluxes_mhd_dev(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni, nj=nj,       &
                                                            nk=nk, ngc=ngc, blocks_number=nb, S=weno_k, gamma=gamma,   &
                                                            ch=self%physics%mhd%glm_ch, is_characteristic=is_char,     &
                                                            weno_zeps=zeps, weno_sigma=sigma, q_gpu=q_gpu,             &
                                                            q_aux_gpu=self%q_aux_gpu, fl_gpu=self%fly_f_gpu)
      if (.not.is_null(3)) call compute_face_fluxes_mhd_dev(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni, nj=nj,       &
                                                            nk=nk, ngc=ngc, blocks_number=nb, S=weno_k, gamma=gamma,   &
                                                            ch=self%physics%mhd%glm_ch, is_characteristic=is_char,     &
                                                            weno_zeps=zeps, weno_sigma=sigma, q_gpu=q_gpu,             &
                                                            q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flz_f_gpu)
   case(MODEL_MHD_ISO) ! issue #100, P5
      if (.not.is_null(1)) call compute_face_fluxes_mhd_iso_dev(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni, nj=nj,   &
                                                            nk=nk, ngc=ngc, blocks_number=nb, S=weno_k, gamma=gamma,   &
                                                            ch=self%physics%mhd%glm_ch, is_characteristic=is_char,     &
                                                            weno_zeps=zeps, weno_sigma=sigma, q_gpu=q_gpu,             &
                                                            q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flx_f_gpu)
      if (.not.is_null(2)) call compute_face_fluxes_mhd_iso_dev(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni, nj=nj,   &
                                                            nk=nk, ngc=ngc, blocks_number=nb, S=weno_k, gamma=gamma,   &
                                                            ch=self%physics%mhd%glm_ch, is_characteristic=is_char,     &
                                                            weno_zeps=zeps, weno_sigma=sigma, q_gpu=q_gpu,             &
                                                            q_aux_gpu=self%q_aux_gpu, fl_gpu=self%fly_f_gpu)
      if (.not.is_null(3)) call compute_face_fluxes_mhd_iso_dev(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni, nj=nj,   &
                                                            nk=nk, ngc=ngc, blocks_number=nb, S=weno_k, gamma=gamma,   &
                                                            ch=self%physics%mhd%glm_ch, is_characteristic=is_char,     &
                                                            weno_zeps=zeps, weno_sigma=sigma, q_gpu=q_gpu,             &
                                                            q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flz_f_gpu)
   case(MODEL_MHD_BARO) ! issue #100, P5
      if (.not.is_null(1)) call compute_face_fluxes_mhd_baro_dev(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni, nj=nj,  &
                                                            nk=nk, ngc=ngc, blocks_number=nb, S=weno_k, gamma=gamma,   &
                                                            ch=self%physics%mhd%glm_ch, is_characteristic=is_char,     &
                                                            weno_zeps=zeps, weno_sigma=sigma, q_gpu=q_gpu,             &
                                                            q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flx_f_gpu)
      if (.not.is_null(2)) call compute_face_fluxes_mhd_baro_dev(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni, nj=nj,  &
                                                            nk=nk, ngc=ngc, blocks_number=nb, S=weno_k, gamma=gamma,   &
                                                            ch=self%physics%mhd%glm_ch, is_characteristic=is_char,     &
                                                            weno_zeps=zeps, weno_sigma=sigma, q_gpu=q_gpu,             &
                                                            q_aux_gpu=self%q_aux_gpu, fl_gpu=self%fly_f_gpu)
      if (.not.is_null(3)) call compute_face_fluxes_mhd_baro_dev(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni, nj=nj,  &
                                                            nk=nk, ngc=ngc, blocks_number=nb, S=weno_k, gamma=gamma,   &
                                                            ch=self%physics%mhd%glm_ch, is_characteristic=is_char,     &
                                                            weno_zeps=zeps, weno_sigma=sigma, q_gpu=q_gpu,             &
                                                            q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flz_f_gpu)
   case(MODEL_MHD_GLM)
      if (.not.is_null(1)) call compute_face_fluxes_mhd_glm_dev(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni, nj=nj,   &
                                                                nk=nk, ngc=ngc, blocks_number=nb, S=weno_k,            &
                                                                gamma=gamma, ch=self%physics%mhd%glm_ch,               &
                                                                is_characteristic=is_char, weno_zeps=zeps,             &
                                                                weno_sigma=sigma, q_gpu=q_gpu,                         &
                                                                q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flx_f_gpu)
      if (.not.is_null(2)) call compute_face_fluxes_mhd_glm_dev(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni, nj=nj,   &
                                                                nk=nk, ngc=ngc, blocks_number=nb, S=weno_k,            &
                                                                gamma=gamma, ch=self%physics%mhd%glm_ch,               &
                                                                is_characteristic=is_char, weno_zeps=zeps,             &
                                                                weno_sigma=sigma, q_gpu=q_gpu,                         &
                                                                q_aux_gpu=self%q_aux_gpu, fl_gpu=self%fly_f_gpu)
      if (.not.is_null(3)) call compute_face_fluxes_mhd_glm_dev(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni, nj=nj,   &
                                                                nk=nk, ngc=ngc, blocks_number=nb, S=weno_k,            &
                                                                gamma=gamma, ch=self%physics%mhd%glm_ch,               &
                                                                is_characteristic=is_char, weno_zeps=zeps,             &
                                                                weno_sigma=sigma, q_gpu=q_gpu,                         &
                                                                q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flz_f_gpu)
   case(MODEL_MHD_GLM_ISO) ! issue #100, P5
      if (.not.is_null(1)) call compute_face_fluxes_mhd_glm_iso_dev(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni,      &
                                                                nj=nj, nk=nk, ngc=ngc, blocks_number=nb, S=weno_k,     &
                                                                gamma=gamma, ch=self%physics%mhd%glm_ch,               &
                                                                is_characteristic=is_char, weno_zeps=zeps,             &
                                                                weno_sigma=sigma, q_gpu=q_gpu,                         &
                                                                q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flx_f_gpu)
      if (.not.is_null(2)) call compute_face_fluxes_mhd_glm_iso_dev(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni,      &
                                                                nj=nj, nk=nk, ngc=ngc, blocks_number=nb, S=weno_k,     &
                                                                gamma=gamma, ch=self%physics%mhd%glm_ch,               &
                                                                is_characteristic=is_char, weno_zeps=zeps,             &
                                                                weno_sigma=sigma, q_gpu=q_gpu,                         &
                                                                q_aux_gpu=self%q_aux_gpu, fl_gpu=self%fly_f_gpu)
      if (.not.is_null(3)) call compute_face_fluxes_mhd_glm_iso_dev(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni,      &
                                                                nj=nj, nk=nk, ngc=ngc, blocks_number=nb, S=weno_k,     &
                                                                gamma=gamma, ch=self%physics%mhd%glm_ch,               &
                                                                is_characteristic=is_char, weno_zeps=zeps,             &
                                                                weno_sigma=sigma, q_gpu=q_gpu,                         &
                                                                q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flz_f_gpu)
   case(MODEL_MHD_GLM_BARO) ! issue #100, P5
      if (.not.is_null(1)) call compute_face_fluxes_mhd_glm_baro_dev(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni,     &
                                                                nj=nj, nk=nk, ngc=ngc, blocks_number=nb, S=weno_k,     &
                                                                gamma=gamma, ch=self%physics%mhd%glm_ch,               &
                                                                is_characteristic=is_char, weno_zeps=zeps,             &
                                                                weno_sigma=sigma, q_gpu=q_gpu,                         &
                                                                q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flx_f_gpu)
      if (.not.is_null(2)) call compute_face_fluxes_mhd_glm_baro_dev(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni,     &
                                                                nj=nj, nk=nk, ngc=ngc, blocks_number=nb, S=weno_k,     &
                                                                gamma=gamma, ch=self%physics%mhd%glm_ch,               &
                                                                is_characteristic=is_char, weno_zeps=zeps,             &
                                                                weno_sigma=sigma, q_gpu=q_gpu,                         &
                                                                q_aux_gpu=self%q_aux_gpu, fl_gpu=self%fly_f_gpu)
      if (.not.is_null(3)) call compute_face_fluxes_mhd_glm_baro_dev(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni,     &
                                                                nj=nj, nk=nk, ngc=ngc, blocks_number=nb, S=weno_k,     &
                                                                gamma=gamma, ch=self%physics%mhd%glm_ch,               &
                                                                is_characteristic=is_char, weno_zeps=zeps,             &
                                                                weno_sigma=sigma, q_gpu=q_gpu,                         &
                                                                q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flz_f_gpu)
   case(MODEL_MHD_EGLM)
      if (.not.is_null(1)) call compute_face_fluxes_mhd_eglm_dev(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni, nj=nj,  &
                                                                nk=nk, ngc=ngc, blocks_number=nb, S=weno_k,            &
                                                                gamma=gamma, ch=self%physics%mhd%glm_ch,               &
                                                                is_characteristic=is_char, weno_zeps=zeps,             &
                                                                weno_sigma=sigma, q_gpu=q_gpu,                         &
                                                                q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flx_f_gpu)
      if (.not.is_null(2)) call compute_face_fluxes_mhd_eglm_dev(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni, nj=nj,  &
                                                                nk=nk, ngc=ngc, blocks_number=nb, S=weno_k,            &
                                                                gamma=gamma, ch=self%physics%mhd%glm_ch,               &
                                                                is_characteristic=is_char, weno_zeps=zeps,             &
                                                                weno_sigma=sigma, q_gpu=q_gpu,                         &
                                                                q_aux_gpu=self%q_aux_gpu, fl_gpu=self%fly_f_gpu)
      if (.not.is_null(3)) call compute_face_fluxes_mhd_eglm_dev(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni, nj=nj,  &
                                                                nk=nk, ngc=ngc, blocks_number=nb, S=weno_k,            &
                                                                gamma=gamma, ch=self%physics%mhd%glm_ch,               &
                                                                is_characteristic=is_char, weno_zeps=zeps,             &
                                                                weno_sigma=sigma, q_gpu=q_gpu,                         &
                                                                q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flz_f_gpu)
   case default
      call mpih%error_stop(msg=': no FNL kernels for physical model "'//self%physics%physical_model//'"')
   endselect
   if (self%numerics%is_hybrid) call self%overwrite_hybrid_fluxes
   if (self%has_noslip) call self%close_noslip_fluxes ! before the gravity correction, which reads the face mass fluxes
   if (has_g_sp .and. .not.has_inert_energy(self%physics%model)) &
      call self%compute_gravity_correction(q_gpu=q_gpu)
   if (self%physics%dissipation%is_active) call self%add_dissipative_fluxes_dev
   if (self%numerics%positivity_limiter == POSITIVITY_LIMITER_CELL) call self%limit_positivity_dev(q_gpu=q_gpu, &
                                                                                             flux_register=flux_register, s=s)
   if (has_inert_energy(self%physics%model) .and. self%physics%passive_scalars > 0_I4P) then
      if (.not.is_null(1)) call compute_inert_scalar_fluxes_dev(di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk,  &
                                                                ngc=ngc, blocks_number=nb,                          &
                                                                nscalars=self%physics%passive_scalars, S=self%weno%S,&
                                                                eps=self%weno%eps, sigma=self%weno%sigma,           &
                                                                q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flx_f_gpu)
      if (.not.is_null(2)) call compute_inert_scalar_fluxes_dev(di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk,  &
                                                                ngc=ngc, blocks_number=nb,                          &
                                                                nscalars=self%physics%passive_scalars, S=self%weno%S,&
                                                                eps=self%weno%eps, sigma=self%weno%sigma,           &
                                                                q_aux_gpu=self%q_aux_gpu, fl_gpu=self%fly_f_gpu)
      if (.not.is_null(3)) call compute_inert_scalar_fluxes_dev(di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni, nj=nj, nk=nk,  &
                                                                ngc=ngc, blocks_number=nb,                          &
                                                                nscalars=self%physics%passive_scalars, S=self%weno%S,&
                                                                eps=self%weno%eps, sigma=self%weno%sigma,           &
                                                                q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flz_f_gpu)
   endif
   if (self%physics%planetary%is_conformal)                                                                              &
      call scale_conformal_scalar_fluxes_dev(nv=self%physics%nv, ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,         &
                                             x0=self%physics%planetary%x0, y0=self%physics%planetary%y0,                 &
                                             inv_rmax2=self%physics%planetary%inv_rmax2, cm=self%physics%planetary%cm,   &
                                             cdm=self%physics%planetary%cdm, cs=self%physics%planetary%cs,               &
                                             dxyz_gpu=self%field_fnl%dxyz_gpu, x_cell_gpu=self%field_fnl%x_cell_gpu,     &
                                             y_cell_gpu=self%field_fnl%y_cell_gpu, flx_f_gpu=self%flx_f_gpu,             &
                                             fly_f_gpu=self%fly_f_gpu)
   if (present(flux_register) .and. present(s) .and. self%numerics%reflux) then
      if (flux_register%nfaces > 0_I4P) call self%accumulate_seam_fluxes(s=s, flux_register=flux_register)
      if (flux_register%nfaces > 0_I4P .and. self%numerics%reflux_policy == REFLUX_POLICY_TROUBLED) &
         call self%flag_troubled_seam_cells(flux_register=flux_register)
   endif
   ! the conservation monitors of the solids (#178 5.1): the final face fluxes of the stage
   if (self%ib%conservation_history .and. present(s)) call self%ib_monitor_stage_gpu(s=s)
   if (self%physics%planetary%is_conformal) then
      call compute_conformal_flux_difference_dev(nv=self%physics%nv, ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,     &
                                                 is_null=is_null, freeze=self%null_freeze(),                             &
                                                 x0=self%physics%planetary%x0, y0=self%physics%planetary%y0,             &
                                                 inv_rmax2=self%physics%planetary%inv_rmax2,                             &
                                                 cm=self%physics%planetary%cm, cdm=self%physics%planetary%cdm,           &
                                                 cs=self%physics%planetary%cs, dxyz_gpu=self%field_fnl%dxyz_gpu,         &
                                                 x_cell_gpu=self%field_fnl%x_cell_gpu,                                   &
                                                 y_cell_gpu=self%field_fnl%y_cell_gpu, q_gpu=q_gpu,                      &
                                                 flx_f_gpu=self%flx_f_gpu, fly_f_gpu=self%fly_f_gpu,                     &
                                                 flz_f_gpu=self%flz_f_gpu, dq_gpu=dq_gpu)
   elseif (self%ib%solids_number > 0_I4P .and. self%ib%closure /= 'silw') then ! the sharp closure: no cut spacing (#178 D5)
      call compute_flux_difference_ib_dev(nv=self%physics%nv, ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,           &
                                          is_null=is_null, freeze=self%null_freeze(), dxyz_gpu=self%field_fnl%dxyz_gpu, &
                                          flx_f_gpu=self%flx_f_gpu,                                                      &
                                          fly_f_gpu=self%fly_f_gpu, flz_f_gpu=self%flz_f_gpu,                            &
                                          phi_gpu=self%ib_fnl%phi_gpu, dq_gpu=dq_gpu)
   else
      call compute_flux_difference_dev(nv=self%physics%nv, ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,              &
                                       is_null=is_null, freeze=self%null_freeze(), dxyz_gpu=self%field_fnl%dxyz_gpu,    &
                                       flx_f_gpu=self%flx_f_gpu,                                                         &
                                       fly_f_gpu=self%fly_f_gpu, flz_f_gpu=self%flz_f_gpu, dq_gpu=dq_gpu)
   endif
   if (self%physics%planetary%is_active .and. .not.self%physics%planetary%is_cayley)                                     &
      call add_planetary_coriolis_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, x0=self%physics%planetary%x0,      &
                                      y0=self%physics%planetary%y0, inv_rmax2=self%physics%planetary%inv_rmax2,          &
                                      two_omega_sgn=self%physics%planetary%two_omega_sgn,                                &
                                      is_conformal=self%physics%planetary%is_conformal, cm=self%physics%planetary%cm,    &
                                      cdm=self%physics%planetary%cdm, cs=self%physics%planetary%cs,                      &
                                      x_cell_gpu=self%field_fnl%x_cell_gpu, y_cell_gpu=self%field_fnl%y_cell_gpu,        &
                                      q_gpu=q_gpu, dq_gpu=dq_gpu)
   if (self%physics%planetary%is_active .and. self%physics%planetary%has_basal)                                          &
      call add_planetary_basal_source_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, x0=self%physics%planetary%x0,  &
                                          y0=self%physics%planetary%y0, inv_rmax2=self%physics%planetary%inv_rmax2,      &
                                          is_conformal=self%physics%planetary%is_conformal,                              &
                                          g_reduced=self%physics%planetary%g_reduced,                                    &
                                          topo_amp=self%physics%planetary%topo_amplitude,                                &
                                          topo_rad=self%physics%planetary%topo_radius,                                   &
                                          topo_wid=self%physics%planetary%topo_width,                                    &
                                          has_deep_cheb=self%physics%planetary%has_deep_cheb,                            &
                                          cm=self%physics%planetary%cm, cdm=self%physics%planetary%cdm,                  &
                                          cs=self%physics%planetary%cs, chb=self%physics%planetary%chb,                  &
                                          cdhb=self%physics%planetary%cdhb, x_cell_gpu=self%field_fnl%x_cell_gpu,        &
                                          y_cell_gpu=self%field_fnl%y_cell_gpu, q_gpu=q_gpu, dq_gpu=dq_gpu)
   if (self%physics%dissipation%has_hyperviscosity)                                                                      &
      call add_hyperviscosity_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, nu4=self%physics%dissipation%nu4,      &
                                  is_null=is_null, freeze=self%null_freeze(),                                            &
                                  is_conformal=self%physics%planetary%is_active .and. self%physics%planetary%is_conformal,&
                                  x0=self%physics%planetary%x0, y0=self%physics%planetary%y0,                            &
                                  inv_rmax2=self%physics%planetary%inv_rmax2, cm=self%physics%planetary%cm,              &
                                  cdm=self%physics%planetary%cdm, cs=self%physics%planetary%cs,                          &
                                  dxyz_gpu=self%field_fnl%dxyz_gpu, x_cell_gpu=self%field_fnl%x_cell_gpu,                &
                                  y_cell_gpu=self%field_fnl%y_cell_gpu, q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu,           &
                                  dq_gpu=dq_gpu)
   if (has_g_sp) &
      call add_gravity_sources_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, g=g_sp,                             &
                                   q_gpu=q_gpu,                                                                      &
                                   flx_f_gpu=self%flx_f_gpu, fly_f_gpu=self%fly_f_gpu, flz_f_gpu=self%flz_f_gpu,          &
                                   gc_gpu=self%gcor_gpu, dq_gpu=dq_gpu)
   if (self%physics%gravity%has_potential)                                                                          &
      call add_potential_sources_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null,               &
                                     dxyz_gpu=self%field_fnl%dxyz_gpu, phi_gpu=self%phi_grav_gpu, q_gpu=q_gpu,       &
                                     flx_f_gpu=self%flx_f_gpu, fly_f_gpu=self%fly_f_gpu, flz_f_gpu=self%flz_f_gpu,   &
                                     dq_gpu=dq_gpu)
   if (has_g_sp .and. self%numerics%positivity_limiter == POSITIVITY_LIMITER_CELL) &
      call add_gravity_limited_correction_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, lam_gpu=self%lam_gpu, &
                                              dq_gpu=dq_gpu)
   ! a barotropic gas (issue #100, P4): gravity acts on the momentum only, the energy slot stays inert
   if (has_g_sp .and. has_inert_energy(self%physics%model)) &
      call clear_inert_energy_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, dq_gpu=dq_gpu)
   if (has_mixed_glm(self%physics%model)) call add_glm_damping_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,      &
                                                                      damping=self%physics%mhd%glm_damping, q_gpu=q_gpu, &
                                                                      dq_gpu=dq_gpu)
   if (self%physics%model == MODEL_MHD_EGLM) then
      call add_glm_damping_eglm_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,                               &
                                    damping=self%physics%mhd%glm_damping, q_gpu=q_gpu, dq_gpu=dq_gpu)
      if (self%numerics%positivity_limiter == POSITIVITY_LIMITER_CELL) then
         call add_eglm_sources_limited_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, hs=weno_s,              &
                                           dxyz_gpu=self%field_fnl%dxyz_gpu, is_null=is_null, q_gpu=q_gpu,         &
                                           q_aux_gpu=self%q_aux_gpu, lam_gpu=self%lam_gpu, dq_gpu=dq_gpu)
      else
         call add_eglm_sources_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, hs=weno_s,                      &
                                   dxyz_gpu=self%field_fnl%dxyz_gpu, is_null=is_null, q_gpu=q_gpu,                 &
                                   q_aux_gpu=self%q_aux_gpu, dq_gpu=dq_gpu)
      endif
   endif
   if (self%is_equilibrium_balanced() .and. .not.self%equilibrium_computing) &
      call subtract_equilibrium_residual_dev(nv=self%physics%nv, ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, &
                                             dq_e_gpu=self%dq_e_gpu, dq_gpu=dq_gpu)
   if (self%physics%planetary%is_active .and. self%physics%planetary%has_sponge)                                       &
      call add_planetary_sponge_dev(nv=self%physics%nv, ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,                &
                                    iq_s1=self%physics%planetary%sp_iq_s1, x0=self%physics%planetary%x0,               &
                                    y0=self%physics%planetary%y0, r_in2=self%physics%planetary%sp_r_in2,               &
                                    r_out2=self%physics%planetary%sp_r_out2,                                           &
                                    inv_dr2_out=self%physics%planetary%sp_inv_dr2_out,                                 &
                                    inv_span2=self%physics%planetary%sp_inv_span2,                                     &
                                    sponge_rate=self%physics%planetary%sponge_rate, ch_sp=self%physics%planetary%ch_sp,&
                                    com_sp=self%physics%planetary%com_sp, chq_sp=self%physics%planetary%chq_sp,        &
                                    x_cell_gpu=self%field_fnl%x_cell_gpu, y_cell_gpu=self%field_fnl%y_cell_gpu,        &
                                    q_gpu=q_gpu, dq_gpu=dq_gpu)
   if (.not.self%equilibrium_computing) then
      block
         real(R8P) :: t_st
         t_st = self%time%time
         if (present(s)) t_st = self%time%time + self%ts%stage_time(s) * self%time%dt
         if (self%physics%hevi%is_storm_active(t=t_st))                                                                &
            call add_hevi_storm_heating_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,                            &
                                            q_pref=self%physics%hevi%storm_heating_prefactor(t=t_st,                   &
                                                   R_gas=self%physics%R, gamma=self%physics%gamma),                    &
                                            xs=self%physics%hevi%storm_x, ys=self%physics%hevi%storm_y,                &
                                            zs=self%physics%hevi%storm_z,                                              &
                                            inv_2sxy2=0.5_R8P / (self%physics%hevi%storm_radius_xy**2),                &
                                            inv_2sz2=0.5_R8P / (self%physics%hevi%storm_radius_z**2),                  &
                                            x_cell_gpu=self%field_fnl%x_cell_gpu,                                      &
                                            y_cell_gpu=self%field_fnl%y_cell_gpu,                                      &
                                            z_cell_gpu=self%field_fnl%z_cell_gpu, q_gpu=q_gpu, dq_gpu=dq_gpu)
      endblock
   endif
   endassociate
   endsubroutine compute_residuals_weno_dev

   subroutine compute_residuals_riemann_dev(self, q_gpu, dq_gpu, s, flux_register)
   !< Compute the residuals with the `weno-riemann` space operator on the device (issue #47): as
   !< `compute_residuals_weno_dev`, with the face fluxes of the WENO interpolation, the Riemann solver and the high-order
   !< correction. The host selects the kernel of the (model, solver) pair; a pair without kernels is fatal.
   class(flume_fnl_object),     intent(inout)           :: self              !< The equation.
   real(R8P),                   intent(inout)           :: q_gpu(1:,         &
                                                                 1-self%ngc:,&
                                                                 1-self%ngc:,&
                                                                 1-self%ngc:,&
                                                                 1:)         !< Conservative variables.
   real(R8P),                   intent(inout)           :: dq_gpu(1:,         &
                                                                  1-self%ngc:,&
                                                                  1-self%ngc:,&
                                                                  1-self%ngc:,&
                                                                  1:)         !< Residuals.
   integer(I4P),                intent(in),    optional :: s                 !< Runge-Kutta stage.
   class(flux_register_object), intent(inout), optional :: flux_register     !< Forest's flux register for reflux.
   logical                                              :: is_char           !< Characteristic interpolation flag.
   real(R8P)                                            :: cc(3)             !< Correction coefficients.
   real(R8P)                                            :: tau               !< Correction sensor threshold.
   integer(I4P)                                         :: e                 !< Eikonal iterations counter.
   procedure(compute_riemann_face_fluxes_euler_llf_dev), pointer :: face_fluxes !< Kernel of the (model, solver) pair.
   integer(I4P)                                         :: fallbacks(3)      !< Riemann solver fallbacks per direction.
   logical                                              :: is_null_sp(3)     !< Explicit spatial null axes (z skipped under HEVI).
   real(R8P)                                            :: g_sp(3)           !< Explicit stage gravity (g_z = 0 under HEVI).
   logical                                              :: has_g_sp          !< Non-zero explicit stage uniform gravity.

   is_null_sp = [self%adam%grid%null_xyz(1), self%adam%grid%null_xyz(2), &
                 self%adam%grid%null_xyz(3) .or. self%physics%hevi%is_active]
   g_sp       = [self%physics%gravity%g_uniform(1), self%physics%gravity%g_uniform(2), &
                 merge(0._R8P, self%physics%gravity%g_uniform(3), self%physics%hevi%is_active)]
   has_g_sp   = self%physics%gravity%is_active .and. (.not.self%physics%hevi%is_active .or. any(g_sp /= 0._R8P))

   if (.not.self%silw_checked) call self%silw_check_points ! the default's fallback (#178 3.4)
   ! the conservation monitors start on the committed state, before any fill of the stage (#178 5.1), after the check:
   ! their own fill of the sharp closure meets complete point sets (#178 5.3)
   if (self%ib%conservation_history .and. present(s) .and. .not.self%ib_monitor_started) call self%ib_monitor_save_gpu
   if (self%ib%solids_number > 0_I4P .and. self%ib%closure == 'silw') then
      ! the sharp closure (issue #178 4.1): the clouds read interior cells only (local, or gathered from their ranks), so
      ! no exchange precedes the fill; the main exchange below publishes the filled solid cells
      call self%silw_fill_gpu(q_gpu=q_gpu)
   elseif (self%ib%solids_number > 0_I4P) then
      ! the sweeps read only the ghost cells next to a solid cell on a block face: the exchanges before and between them
      ! fill those (ib_maps); the main exchange below fills every ghost (issue #156, lever 2)
      call self%update_ghost(q_gpu=q_gpu, ib_rows=.true.)
      do e=1, self%ib%n_eikonal
         call self%ib_fnl%evolve_eikonal(grid=self%adam%grid, field=self%adam%field, ib=self%ib, dq_gpu=dq_gpu, &
                                         q_gpu=q_gpu, dxyz_gpu=self%field_fnl%dxyz_gpu)
         ! the exchange after the last sweep is the main one below: invert_eikonal and apply_floors are pointwise on
         ! the interior cells and read no ghost cell, so the main update_ghost fills the same ghosts (issue #156, lever 2)
         if (e < self%ib%n_eikonal) call self%update_ghost(q_gpu=q_gpu, ib_rows=.true.)
      enddo
      call self%ib_fnl%invert_eikonal(grid=self%adam%grid, field=self%adam%field, ib=self%ib, q_gpu=q_gpu)
   endif
   call self%apply_floors(q_gpu=q_gpu)
   call self%update_ghost(q_gpu=q_gpu)
   if (self%equilibrium_computing .and. self%physics%gravity%is_balanced .and. associated(self%rho_eq_gpu)) &
      call copy_equilibrium_density_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                   &
                                        blocks_number=self%blocks_number, ir=IQ_R, q_gpu=q_gpu,             &
                                        rho_eq_gpu=self%rho_eq_gpu)
   if (self%physics%gravity%self_gravity) call self%solve_potential_gpu(q_gpu=q_gpu) ! Phi of this stage (issue #81)
   call self%compute_q_aux(q_gpu=q_gpu)
   is_char = self%numerics%reconstruction_variables == RECON_CHARACTERISTIC
   cc = self%numerics%correction_coefficients()
   tau = self%numerics%correction_threshold()
   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, ngc=>self%ngc, nb=>self%blocks_number,                             &
             gamma=>self%physics%eos_arg, ch=>self%physics%mhd%glm_ch, is_null=>is_null_sp,                            &
             weno_s=>self%weno%S, weno_k=>self%weno%kernel_id, zeps=>self%weno%eps, sigma=>self%weno%sigma)
   face_fluxes => null()
   if (self%physics%model == MODEL_EULER) then
      select case(self%numerics%riemann_solver)
      case(RIEMANN_SOLVER_LLF)
         face_fluxes => compute_riemann_face_fluxes_euler_llf_dev
      case(RIEMANN_SOLVER_HLL)
         face_fluxes => compute_riemann_face_fluxes_euler_hll_dev
      case(RIEMANN_SOLVER_HLLC, RIEMANN_SOLVER_HLLC_THORNBER, RIEMANN_SOLVER_HLLC_APC)
         face_fluxes => compute_riemann_face_fluxes_euler_hllc_dev
      endselect
   elseif (self%physics%model == MODEL_EULER_ISO) then ! issue #100
      select case(self%numerics%riemann_solver)
      case(RIEMANN_SOLVER_LLF)
         face_fluxes => compute_riemann_face_fluxes_euler_iso_llf_dev
      case(RIEMANN_SOLVER_HLL)
         face_fluxes => compute_riemann_face_fluxes_euler_iso_hll_dev
      case(RIEMANN_SOLVER_HLLC, RIEMANN_SOLVER_HLLC_THORNBER, RIEMANN_SOLVER_HLLC_APC)
         face_fluxes => compute_riemann_face_fluxes_euler_iso_hllc_dev
      endselect
   elseif (self%physics%model == MODEL_EULER_BARO) then ! issue #100, P3
      select case(self%numerics%riemann_solver)
      case(RIEMANN_SOLVER_LLF)
         face_fluxes => compute_riemann_face_fluxes_euler_baro_llf_dev
      case(RIEMANN_SOLVER_HLL)
         face_fluxes => compute_riemann_face_fluxes_euler_baro_hll_dev
      case(RIEMANN_SOLVER_HLLC, RIEMANN_SOLVER_HLLC_THORNBER, RIEMANN_SOLVER_HLLC_APC)
         face_fluxes => compute_riemann_face_fluxes_euler_baro_hllc_dev
      endselect
   elseif (self%physics%model == MODEL_EULER_DE) then
      select case(self%numerics%riemann_solver)
      case(RIEMANN_SOLVER_LLF)
         face_fluxes => compute_riemann_face_fluxes_euler_de_llf_dev
      case(RIEMANN_SOLVER_HLL)
         face_fluxes => compute_riemann_face_fluxes_euler_de_hll_dev
      case(RIEMANN_SOLVER_HLLC, RIEMANN_SOLVER_HLLC_THORNBER, RIEMANN_SOLVER_HLLC_APC)
         face_fluxes => compute_riemann_face_fluxes_euler_de_hllc_dev
      endselect
   elseif (self%physics%model == MODEL_EULER_PS) then
      select case(self%numerics%riemann_solver)
      case(RIEMANN_SOLVER_LLF)
         face_fluxes => compute_riemann_face_fluxes_euler_ps_llf_dev
      case(RIEMANN_SOLVER_HLL)
         face_fluxes => compute_riemann_face_fluxes_euler_ps_hll_dev
      case(RIEMANN_SOLVER_HLLC, RIEMANN_SOLVER_HLLC_THORNBER, RIEMANN_SOLVER_HLLC_APC)
         face_fluxes => compute_riemann_face_fluxes_euler_ps_hllc_dev
      endselect
   elseif (self%physics%model == MODEL_EULER_DE_PS) then
      select case(self%numerics%riemann_solver)
      case(RIEMANN_SOLVER_LLF)
         face_fluxes => compute_riemann_face_fluxes_euler_de_ps_llf_dev
      case(RIEMANN_SOLVER_HLL)
         face_fluxes => compute_riemann_face_fluxes_euler_de_ps_hll_dev
      case(RIEMANN_SOLVER_HLLC, RIEMANN_SOLVER_HLLC_THORNBER, RIEMANN_SOLVER_HLLC_APC)
         face_fluxes => compute_riemann_face_fluxes_euler_de_ps_hllc_dev
      endselect
   elseif (self%physics%model == MODEL_MHD) then
      select case(self%numerics%riemann_solver)
      case(RIEMANN_SOLVER_LLF)
         face_fluxes => compute_riemann_face_fluxes_mhd_llf_dev
      case(RIEMANN_SOLVER_HLL)
         face_fluxes => compute_riemann_face_fluxes_mhd_hll_dev
      case(RIEMANN_SOLVER_HLLD)
         face_fluxes => compute_riemann_face_fluxes_mhd_hlld_dev
      endselect
   elseif (self%physics%model == MODEL_MHD_ISO) then ! issue #100, P5
      select case(self%numerics%riemann_solver)
      case(RIEMANN_SOLVER_LLF)
         face_fluxes => compute_riemann_face_fluxes_mhd_iso_llf_dev
      case(RIEMANN_SOLVER_HLL)
         face_fluxes => compute_riemann_face_fluxes_mhd_iso_hll_dev
      case(RIEMANN_SOLVER_HLLD)
         face_fluxes => compute_riemann_face_fluxes_mhd_iso_hlld_dev
      endselect
   elseif (self%physics%model == MODEL_MHD_BARO) then ! issue #100, P5
      select case(self%numerics%riemann_solver)
      case(RIEMANN_SOLVER_LLF)
         face_fluxes => compute_riemann_face_fluxes_mhd_baro_llf_dev
      case(RIEMANN_SOLVER_HLL)
         face_fluxes => compute_riemann_face_fluxes_mhd_baro_hll_dev
      case(RIEMANN_SOLVER_HLLD)
         face_fluxes => compute_riemann_face_fluxes_mhd_baro_hlld_dev
      endselect
   elseif (self%physics%model == MODEL_MHD_GLM) then
      select case(self%numerics%riemann_solver)
      case(RIEMANN_SOLVER_LLF)
         face_fluxes => compute_riemann_face_fluxes_mhd_glm_llf_dev
      case(RIEMANN_SOLVER_HLL)
         face_fluxes => compute_riemann_face_fluxes_mhd_glm_hll_dev
      case(RIEMANN_SOLVER_HLLD)
         face_fluxes => compute_riemann_face_fluxes_mhd_glm_hlld_dev
      endselect
   elseif (self%physics%model == MODEL_MHD_GLM_ISO) then ! issue #100, P5
      select case(self%numerics%riemann_solver)
      case(RIEMANN_SOLVER_LLF)
         face_fluxes => compute_riemann_face_fluxes_mhd_glm_iso_llf_dev
      case(RIEMANN_SOLVER_HLL)
         face_fluxes => compute_riemann_face_fluxes_mhd_glm_iso_hll_dev
      case(RIEMANN_SOLVER_HLLD)
         face_fluxes => compute_riemann_face_fluxes_mhd_glm_iso_hlld_dev
      endselect
   elseif (self%physics%model == MODEL_MHD_GLM_BARO) then ! issue #100, P5
      select case(self%numerics%riemann_solver)
      case(RIEMANN_SOLVER_LLF)
         face_fluxes => compute_riemann_face_fluxes_mhd_glm_baro_llf_dev
      case(RIEMANN_SOLVER_HLL)
         face_fluxes => compute_riemann_face_fluxes_mhd_glm_baro_hll_dev
      case(RIEMANN_SOLVER_HLLD)
         face_fluxes => compute_riemann_face_fluxes_mhd_glm_baro_hlld_dev
      endselect
   elseif (self%physics%model == MODEL_MHD_EGLM) then
      select case(self%numerics%riemann_solver)
      case(RIEMANN_SOLVER_LLF)
         face_fluxes => compute_riemann_face_fluxes_mhd_eglm_llf_dev
      case(RIEMANN_SOLVER_HLL)
         face_fluxes => compute_riemann_face_fluxes_mhd_eglm_hll_dev
      case(RIEMANN_SOLVER_HLLD)
         face_fluxes => compute_riemann_face_fluxes_mhd_eglm_hlld_dev
      endselect
   endif
   if (.not.associated(face_fluxes)) call mpih%error_stop(msg=': no FNL weno-riemann kernels yet for '//      &
                                                                  '[physics].(physical_model)='//                 &
                                                                  self%physics%physical_model//                   &
                                                                  ' with [numerics].(riemann_solver)='//          &
                                                                  self%numerics%riemann_solver)
   fallbacks = 0_I4P
   if (.not.is_null(1)) call face_fluxes(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,          &
                                         blocks_number=nb, S=weno_k,                                                   &
                                         solver=riemann_hllc_kind(self%numerics%riemann_solver), gamma=gamma, ch=ch,   &
                                         is_characteristic=is_char, weno_zeps=zeps, weno_sigma=sigma, cc=cc, tau=tau,  &
                                         q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flx_f_gpu,                 &
                                         fallbacks=fallbacks(1))
   if (.not.is_null(2)) call face_fluxes(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,          &
                                         blocks_number=nb, S=weno_k,                                                   &
                                         solver=riemann_hllc_kind(self%numerics%riemann_solver), gamma=gamma, ch=ch,   &
                                         is_characteristic=is_char, weno_zeps=zeps, weno_sigma=sigma, cc=cc, tau=tau,  &
                                         q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu, fl_gpu=self%fly_f_gpu,                 &
                                         fallbacks=fallbacks(2))
   if (.not.is_null(3)) call face_fluxes(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,          &
                                         blocks_number=nb, S=weno_k,                                                   &
                                         solver=riemann_hllc_kind(self%numerics%riemann_solver), gamma=gamma, ch=ch,   &
                                         is_characteristic=is_char, weno_zeps=zeps, weno_sigma=sigma, cc=cc, tau=tau,  &
                                         q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flz_f_gpu,                 &
                                         fallbacks=fallbacks(3))
   ! the fallback count is reported at the residual-log cadence (issue #175, 2.5): one allreduce per logged step and
   ! stage, none on the other stages (the predicate is the same on every rank: `it` and the cadence are replicated)
   if (self%numerics%riemann_solver == RIEMANN_SOLVER_HLLD .and. self%time%is_to_save(cadence=self%io%residuals_save)) then
      call MPI_ALLREDUCE(MPI_IN_PLACE, fallbacks, 3, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, mpih%error)
      if (sum(fallbacks) > 0_I4P .and. mpih%myrank == 0) &
         print '(A)', mpih%myrankstr//'HLLD fallbacks to HLL: '//trim(str(sum(fallbacks)))//' faces at step '// &
                      trim(str(self%time%it))
   endif
   if (self%has_noslip) call self%close_noslip_fluxes ! before the gravity correction, which reads the face mass fluxes
   if (has_g_sp .and. .not.has_inert_energy(self%physics%model)) &
      call self%compute_gravity_correction(q_gpu=q_gpu)
   if (self%has_noslip) call self%close_noslip_fluxes
   if (self%physics%dissipation%is_active) call self%add_dissipative_fluxes_dev
   if (self%numerics%positivity_limiter == POSITIVITY_LIMITER_CELL) call self%limit_positivity_dev(q_gpu=q_gpu, &
                                                                                             flux_register=flux_register, s=s)
   if (has_inert_energy(self%physics%model) .and. self%physics%passive_scalars > 0_I4P) then
      if (.not.is_null(1)) call compute_inert_scalar_fluxes_dev(di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk,  &
                                                                ngc=ngc, blocks_number=nb,                          &
                                                                nscalars=self%physics%passive_scalars, S=self%weno%S,&
                                                                eps=self%weno%eps, sigma=self%weno%sigma,           &
                                                                q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flx_f_gpu)
      if (.not.is_null(2)) call compute_inert_scalar_fluxes_dev(di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk,  &
                                                                ngc=ngc, blocks_number=nb,                          &
                                                                nscalars=self%physics%passive_scalars, S=self%weno%S,&
                                                                eps=self%weno%eps, sigma=self%weno%sigma,           &
                                                                q_aux_gpu=self%q_aux_gpu, fl_gpu=self%fly_f_gpu)
      if (.not.is_null(3)) call compute_inert_scalar_fluxes_dev(di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni, nj=nj, nk=nk,  &
                                                                ngc=ngc, blocks_number=nb,                          &
                                                                nscalars=self%physics%passive_scalars, S=self%weno%S,&
                                                                eps=self%weno%eps, sigma=self%weno%sigma,           &
                                                                q_aux_gpu=self%q_aux_gpu, fl_gpu=self%flz_f_gpu)
   endif
   if (self%physics%planetary%is_conformal)                                                                              &
      call scale_conformal_scalar_fluxes_dev(nv=self%physics%nv, ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,         &
                                             x0=self%physics%planetary%x0, y0=self%physics%planetary%y0,                 &
                                             inv_rmax2=self%physics%planetary%inv_rmax2, cm=self%physics%planetary%cm,   &
                                             cdm=self%physics%planetary%cdm, cs=self%physics%planetary%cs,               &
                                             dxyz_gpu=self%field_fnl%dxyz_gpu, x_cell_gpu=self%field_fnl%x_cell_gpu,     &
                                             y_cell_gpu=self%field_fnl%y_cell_gpu, flx_f_gpu=self%flx_f_gpu,             &
                                             fly_f_gpu=self%fly_f_gpu)
   if (present(flux_register) .and. present(s) .and. self%numerics%reflux) then
      if (flux_register%nfaces > 0_I4P) call self%accumulate_seam_fluxes(s=s, flux_register=flux_register)
      if (flux_register%nfaces > 0_I4P .and. self%numerics%reflux_policy == REFLUX_POLICY_TROUBLED) &
         call self%flag_troubled_seam_cells(flux_register=flux_register)
   endif
   ! the conservation monitors of the solids (#178 5.1): the final face fluxes of the stage
   if (self%ib%conservation_history .and. present(s)) call self%ib_monitor_stage_gpu(s=s)
   if (self%physics%planetary%is_conformal) then
      call compute_conformal_flux_difference_dev(nv=self%physics%nv, ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,     &
                                                 is_null=is_null, freeze=self%null_freeze(),                             &
                                                 x0=self%physics%planetary%x0, y0=self%physics%planetary%y0,             &
                                                 inv_rmax2=self%physics%planetary%inv_rmax2,                             &
                                                 cm=self%physics%planetary%cm, cdm=self%physics%planetary%cdm,           &
                                                 cs=self%physics%planetary%cs, dxyz_gpu=self%field_fnl%dxyz_gpu,         &
                                                 x_cell_gpu=self%field_fnl%x_cell_gpu,                                   &
                                                 y_cell_gpu=self%field_fnl%y_cell_gpu, q_gpu=q_gpu,                      &
                                                 flx_f_gpu=self%flx_f_gpu, fly_f_gpu=self%fly_f_gpu,                     &
                                                 flz_f_gpu=self%flz_f_gpu, dq_gpu=dq_gpu)
   elseif (self%ib%solids_number > 0_I4P .and. self%ib%closure /= 'silw') then ! the sharp closure: no cut spacing (#178 D5)
      call compute_flux_difference_ib_dev(nv=self%physics%nv, ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,           &
                                          is_null=is_null, freeze=self%null_freeze(), dxyz_gpu=self%field_fnl%dxyz_gpu, &
                                          flx_f_gpu=self%flx_f_gpu,                                                      &
                                          fly_f_gpu=self%fly_f_gpu, flz_f_gpu=self%flz_f_gpu,                            &
                                          phi_gpu=self%ib_fnl%phi_gpu, dq_gpu=dq_gpu)
   else
      call compute_flux_difference_dev(nv=self%physics%nv, ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,              &
                                       is_null=is_null, freeze=self%null_freeze(), dxyz_gpu=self%field_fnl%dxyz_gpu,    &
                                       flx_f_gpu=self%flx_f_gpu,                                                         &
                                       fly_f_gpu=self%fly_f_gpu, flz_f_gpu=self%flz_f_gpu, dq_gpu=dq_gpu)
   endif
   if (self%physics%planetary%is_active .and. .not.self%physics%planetary%is_cayley)                                     &
      call add_planetary_coriolis_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, x0=self%physics%planetary%x0,      &
                                      y0=self%physics%planetary%y0, inv_rmax2=self%physics%planetary%inv_rmax2,          &
                                      two_omega_sgn=self%physics%planetary%two_omega_sgn,                                &
                                      is_conformal=self%physics%planetary%is_conformal, cm=self%physics%planetary%cm,    &
                                      cdm=self%physics%planetary%cdm, cs=self%physics%planetary%cs,                      &
                                      x_cell_gpu=self%field_fnl%x_cell_gpu, y_cell_gpu=self%field_fnl%y_cell_gpu,        &
                                      q_gpu=q_gpu, dq_gpu=dq_gpu)
   if (self%physics%planetary%is_active .and. self%physics%planetary%has_basal)                                          &
      call add_planetary_basal_source_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, x0=self%physics%planetary%x0,  &
                                          y0=self%physics%planetary%y0, inv_rmax2=self%physics%planetary%inv_rmax2,      &
                                          is_conformal=self%physics%planetary%is_conformal,                              &
                                          g_reduced=self%physics%planetary%g_reduced,                                    &
                                          topo_amp=self%physics%planetary%topo_amplitude,                                &
                                          topo_rad=self%physics%planetary%topo_radius,                                   &
                                          topo_wid=self%physics%planetary%topo_width,                                    &
                                          has_deep_cheb=self%physics%planetary%has_deep_cheb,                            &
                                          cm=self%physics%planetary%cm, cdm=self%physics%planetary%cdm,                  &
                                          cs=self%physics%planetary%cs, chb=self%physics%planetary%chb,                  &
                                          cdhb=self%physics%planetary%cdhb, x_cell_gpu=self%field_fnl%x_cell_gpu,        &
                                          y_cell_gpu=self%field_fnl%y_cell_gpu, q_gpu=q_gpu, dq_gpu=dq_gpu)
   if (self%physics%dissipation%has_hyperviscosity)                                                                      &
      call add_hyperviscosity_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, nu4=self%physics%dissipation%nu4,      &
                                  is_null=is_null, freeze=self%null_freeze(),                                            &
                                  is_conformal=self%physics%planetary%is_active .and. self%physics%planetary%is_conformal,&
                                  x0=self%physics%planetary%x0, y0=self%physics%planetary%y0,                            &
                                  inv_rmax2=self%physics%planetary%inv_rmax2, cm=self%physics%planetary%cm,              &
                                  cdm=self%physics%planetary%cdm, cs=self%physics%planetary%cs,                          &
                                  dxyz_gpu=self%field_fnl%dxyz_gpu, x_cell_gpu=self%field_fnl%x_cell_gpu,                &
                                  y_cell_gpu=self%field_fnl%y_cell_gpu, q_gpu=q_gpu, q_aux_gpu=self%q_aux_gpu,           &
                                  dq_gpu=dq_gpu)
   if (has_g_sp) &
      call add_gravity_sources_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, g=g_sp,                             &
                                   q_gpu=q_gpu,                                                                      &
                                   flx_f_gpu=self%flx_f_gpu, fly_f_gpu=self%fly_f_gpu, flz_f_gpu=self%flz_f_gpu,          &
                                   gc_gpu=self%gcor_gpu, dq_gpu=dq_gpu)
   if (self%physics%gravity%has_potential)                                                                          &
      call add_potential_sources_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null,               &
                                     dxyz_gpu=self%field_fnl%dxyz_gpu, phi_gpu=self%phi_grav_gpu, q_gpu=q_gpu,       &
                                     flx_f_gpu=self%flx_f_gpu, fly_f_gpu=self%fly_f_gpu, flz_f_gpu=self%flz_f_gpu,   &
                                     dq_gpu=dq_gpu)
   if (has_g_sp .and. self%numerics%positivity_limiter == POSITIVITY_LIMITER_CELL) &
      call add_gravity_limited_correction_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, lam_gpu=self%lam_gpu, &
                                              dq_gpu=dq_gpu)
   ! a barotropic gas (issue #100, P4): gravity acts on the momentum only, the energy slot stays inert
   if (has_g_sp .and. has_inert_energy(self%physics%model)) &
      call clear_inert_energy_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, dq_gpu=dq_gpu)
   if (has_mixed_glm(self%physics%model)) call add_glm_damping_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,      &
                                                                      damping=self%physics%mhd%glm_damping, q_gpu=q_gpu, &
                                                                      dq_gpu=dq_gpu)
   if (self%physics%model == MODEL_MHD_EGLM) then
      call add_glm_damping_eglm_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,                               &
                                    damping=self%physics%mhd%glm_damping, q_gpu=q_gpu, dq_gpu=dq_gpu)
      if (self%numerics%positivity_limiter == POSITIVITY_LIMITER_CELL) then
         call add_eglm_sources_limited_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, hs=weno_s,              &
                                           dxyz_gpu=self%field_fnl%dxyz_gpu, is_null=is_null, q_gpu=q_gpu,         &
                                           q_aux_gpu=self%q_aux_gpu, lam_gpu=self%lam_gpu, dq_gpu=dq_gpu)
      else
         call add_eglm_sources_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, hs=weno_s,                      &
                                   dxyz_gpu=self%field_fnl%dxyz_gpu, is_null=is_null, q_gpu=q_gpu,                 &
                                   q_aux_gpu=self%q_aux_gpu, dq_gpu=dq_gpu)
      endif
   endif
   if (self%is_equilibrium_balanced() .and. .not.self%equilibrium_computing) &
      call subtract_equilibrium_residual_dev(nv=self%physics%nv, ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, &
                                             dq_e_gpu=self%dq_e_gpu, dq_gpu=dq_gpu)
   if (self%physics%planetary%is_active .and. self%physics%planetary%has_sponge)                                       &
      call add_planetary_sponge_dev(nv=self%physics%nv, ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,                &
                                    iq_s1=self%physics%planetary%sp_iq_s1, x0=self%physics%planetary%x0,               &
                                    y0=self%physics%planetary%y0, r_in2=self%physics%planetary%sp_r_in2,               &
                                    r_out2=self%physics%planetary%sp_r_out2,                                           &
                                    inv_dr2_out=self%physics%planetary%sp_inv_dr2_out,                                 &
                                    inv_span2=self%physics%planetary%sp_inv_span2,                                     &
                                    sponge_rate=self%physics%planetary%sponge_rate, ch_sp=self%physics%planetary%ch_sp,&
                                    com_sp=self%physics%planetary%com_sp, chq_sp=self%physics%planetary%chq_sp,        &
                                    x_cell_gpu=self%field_fnl%x_cell_gpu, y_cell_gpu=self%field_fnl%y_cell_gpu,        &
                                    q_gpu=q_gpu, dq_gpu=dq_gpu)
   if (.not.self%equilibrium_computing) then
      block
         real(R8P) :: t_st
         t_st = self%time%time
         if (present(s)) t_st = self%time%time + self%ts%stage_time(s) * self%time%dt
         if (self%physics%hevi%is_storm_active(t=t_st))                                                                &
            call add_hevi_storm_heating_dev(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,                            &
                                            q_pref=self%physics%hevi%storm_heating_prefactor(t=t_st,                   &
                                                   R_gas=self%physics%R, gamma=self%physics%gamma),                    &
                                            xs=self%physics%hevi%storm_x, ys=self%physics%hevi%storm_y,                &
                                            zs=self%physics%hevi%storm_z,                                              &
                                            inv_2sxy2=0.5_R8P / (self%physics%hevi%storm_radius_xy**2),                &
                                            inv_2sz2=0.5_R8P / (self%physics%hevi%storm_radius_z**2),                  &
                                            x_cell_gpu=self%field_fnl%x_cell_gpu,                                      &
                                            y_cell_gpu=self%field_fnl%y_cell_gpu,                                      &
                                            z_cell_gpu=self%field_fnl%z_cell_gpu, q_gpu=q_gpu, dq_gpu=dq_gpu)
      endblock
   endif
   endassociate
   endsubroutine compute_residuals_riemann_dev

   subroutine integrate_rk_ls_dev(self)
   !< Integrate one time step with a low-storage Runge-Kutta scheme on the device: SELAH's two-register form, every stage
   !< on `q_gpu`; the residual of each stage straight into the stepper's residual register (no copy, #175 3.1), the
   !< residual log stage 1's.
   class(flume_fnl_object), intent(inout) :: self         !< The equation.
   real(R8P), pointer                     :: r(:,:,:,:,:) !< Residual register of the stage.
   integer(I4P)                           :: s            !< Counter.

   call ts_begin_step(self)
   do s=1, self%ts%stages()
      call ts_begin_stage(self, s=s)
      r => self%ts%rhs_register()
      call self%compute_residuals_dev(q_gpu=self%q_gpu, dq_gpu=r, s=s)
      if (s == 1) call self%save_residuals(dq=r)
      call ts_end_stage(self, s=s)
   enddo
   call ts_finish_step(self)
   endsubroutine integrate_rk_ls_dev

   subroutine integrate_rk_ssp_dev(self)
   !< Integrate one time step with a strong stability preserving Runge-Kutta scheme on the device: SELAH's Butcher form,
   !< each stage state on the stepper's register; the residual straight into the residual register (no copy, #175 3.1);
   !< the step closes with the step residual `dq = sum_s b_s R_s` in `dq_gpu` (0 in the solid cells, #128 D4).
   class(flume_fnl_object), intent(inout) :: self         !< The equation.
   real(R8P), pointer                     :: u(:,:,:,:,:) !< State of the stage.
   real(R8P), pointer                     :: r(:,:,:,:,:) !< Residual register of the stage.
   integer(I4P)                           :: s            !< Counter.

   call ts_begin_step(self)
   do s=1, self%ts%stages()
      call ts_begin_stage(self, s=s)
      u => self%ts%stage_state()
      r => self%ts%rhs_register()
      call self%compute_residuals_dev(q_gpu=u, dq_gpu=r, s=s)
      call ts_end_stage(self, s=s)
   enddo
   call ts_finish_step(self)
   call self%save_residuals
   endsubroutine integrate_rk_ssp_dev

   subroutine solve_hevi_stage(self, s)
   !< Execute the vertical HEVI stage `s` on the device (issue #186, 3.3): solve `Y - tau * R^I(Y) = E` in place on
   !< `stage_state()` when `stage_gamma(s) > 0`, or evaluate `R^I(stage_state())` into `rhs_implicit_register()` on
   !< explicit rows where `stage_needs_residual(s)` is true.
   class(flume_fnl_object), intent(inout) :: self !< The equation.
   integer(I4P),            intent(in)    :: s    !< Stage index.
   real(R8P), pointer                     :: u(:,:,:,:,:), e_st(:,:,:,:,:), ri(:,:,:,:,:)
   real(R8P)                              :: gam, tau

   u   => self%ts%stage_state()
   gam =  self%ts%stage_gamma(s)
   associate(h=>self%physics%hevi, p=>self%physics%planetary, ff=>self%field_fnl)
   if (gam > 0._R8P) then
      tau  = gam * self%time%dt
      e_st => self%ts%explicit_part()
      call hevi_solve_columns_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, nv=self%nv,                      &
                                  blocks_number=self%blocks_number, nscalars=self%physics%passive_scalars,           &
                                  iq_scalar1=self%physics%iq_scalar1, newton_iters=h%newton_iters,                   &
                                  gamma=self%physics%gamma, R_gas=self%physics%R,                                    &
                                  g_z=self%physics%gravity%g_uniform(3), alpha_ac=h%acoustic_damping, tau=tau,       &
                                  is_balanced=self%physics%gravity%is_balanced, has_sponge=h%has_sponge,             &
                                  sponge_rate=h%sponge_rate, sponge_z_start=h%sponge_z_start,                        &
                                  inv_sponge_thick=h%inv_sponge_thick, has_thermal=h%has_thermal_relax,              &
                                  thermal_rate=h%thermal_relax_rate, thermal_t_const=h%thermal_eq_temperature,       &
                                  has_drag=h%has_basal_drag, drag_rate=h%basal_drag_rate, z_min=h%z_min,             &
                                  basal_z_end=h%basal_z_end, inv_basal_depth=h%inv_basal_depth,                      &
                                  has_drag_prof=h%has_drag_profile, x0=p%x0, y0=p%y0, inv_rmax2=p%inv_rmax2,         &
                                  com_drag=h%com_drag, dxyz_gpu=ff%dxyz_gpu, x_cell_gpu=ff%x_cell_gpu,               &
                                  y_cell_gpu=ff%y_cell_gpu, z_cell_gpu=ff%z_cell_gpu,                                &
                                  dp_eq_gpu=self%hevi_dp_eq_gpu, s_eq_gpu=self%hevi_s_eq_gpu,                        &
                                  t_eq_gpu=self%hevi_t_eq_gpu, e_gpu=e_st, u_gpu=u)
   endif
   if (self%ts%stage_uses_implicit_residual(s)) then
      ri => self%ts%rhs_implicit_register()
      call hevi_eval_columns_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, nv=self%nv,                       &
                                 blocks_number=self%blocks_number, nscalars=self%physics%passive_scalars,            &
                                 iq_scalar1=self%physics%iq_scalar1, gamma=self%physics%gamma,                       &
                                 R_gas=self%physics%R, g_z=self%physics%gravity%g_uniform(3),                        &
                                 alpha_ac=h%acoustic_damping, is_balanced=self%physics%gravity%is_balanced,          &
                                 has_sponge=h%has_sponge, sponge_rate=h%sponge_rate,                                 &
                                 sponge_z_start=h%sponge_z_start, inv_sponge_thick=h%inv_sponge_thick,               &
                                 has_thermal=h%has_thermal_relax, thermal_rate=h%thermal_relax_rate,                 &
                                 thermal_t_const=h%thermal_eq_temperature, has_drag=h%has_basal_drag,                &
                                 drag_rate=h%basal_drag_rate, z_min=h%z_min, basal_z_end=h%basal_z_end,              &
                                 inv_basal_depth=h%inv_basal_depth, has_drag_prof=h%has_drag_profile,                &
                                 x0=p%x0, y0=p%y0, inv_rmax2=p%inv_rmax2, com_drag=h%com_drag,                       &
                                 dxyz_gpu=ff%dxyz_gpu, x_cell_gpu=ff%x_cell_gpu, y_cell_gpu=ff%y_cell_gpu,           &
                                 z_cell_gpu=ff%z_cell_gpu, dp_eq_gpu=self%hevi_dp_eq_gpu,                            &
                                 s_eq_gpu=self%hevi_s_eq_gpu, t_eq_gpu=self%hevi_t_eq_gpu, u_gpu=u, ri_gpu=ri)
   endif
   endassociate
   endsubroutine solve_hevi_stage

   subroutine integrate_rk_imex_dev(self)
   !< Integrate one time step on the device with a SELAH IMEX Runge-Kutta pair (`[hevi] active = .true.`, issue #186).
   class(flume_fnl_object), intent(inout) :: self         !< The equation.
   real(R8P), pointer                     :: u(:,:,:,:,:) !< State of the stage.
   real(R8P), pointer                     :: r(:,:,:,:,:) !< Explicit residual register of the stage.
   integer(I4P)                           :: s            !< Counter.

   call ts_begin_step(self)
   do s = 1, self%ts%stages()
      call ts_begin_stage(self, s=s)
      call self%solve_hevi_stage(s=s)
      u => self%ts%stage_state()
      r => self%ts%rhs_register()
      if (self%ts%stage_uses_explicit_residual(s)) call self%compute_residuals_dev(q_gpu=u, dq_gpu=r, s=s)
      if (self%ts%is_low_storage_imex() .and. s == 1_I4P .and. self%time%is_to_save(cadence=self%io%residuals_save)) &
         call copy_state_dev(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, nv=self%nv, &
                             blocks_number=self%blocks_number, src_gpu=r, dst_gpu=self%dq_gpu)
      call ts_end_stage(self, s=s)
   enddo
   call ts_finish_step(self)
   call self%save_residuals
   endsubroutine integrate_rk_imex_dev

   subroutine ts_begin_step(self)
   !< Open the stepper's step on `q_gpu`; the solid cells are masked with immersed solids.
   class(flume_fnl_object), intent(inout) :: self !< The equation.

   if (associated(self%ib_fnl%phi_gpu)) then
      call self%ts%begin_step(field=self%adam%field, q=self%q_gpu, phi=self%ib_fnl%phi_gpu)
   else
      call self%ts%begin_step(field=self%adam%field, q=self%q_gpu)
   endif
   endsubroutine ts_begin_step

   subroutine ts_begin_stage(self, s)
   !< Open stage `s` of the stepper: its state; the solid cells are masked with immersed solids.
   class(flume_fnl_object), intent(inout) :: self !< The equation.
   integer(I4P),            intent(in)    :: s    !< Stage.

   if (associated(self%ib_fnl%phi_gpu)) then
      call self%ts%begin_stage(k=s, field=self%adam%field, dt=self%time%dt, q=self%q_gpu, phi=self%ib_fnl%phi_gpu)
   else
      call self%ts%begin_stage(k=s, field=self%adam%field, dt=self%time%dt, q=self%q_gpu)
   endif
   endsubroutine ts_begin_stage

   subroutine ts_end_stage(self, s)
   !< Close stage `s` of the stepper (the two-register forms advance `q_gpu` here); masked with immersed solids.
   class(flume_fnl_object), intent(inout) :: self !< The equation.
   integer(I4P),            intent(in)    :: s    !< Stage.

   if (associated(self%ib_fnl%phi_gpu)) then
      call self%ts%end_stage(k=s, field=self%adam%field, dt=self%time%dt, q=self%q_gpu, phi=self%ib_fnl%phi_gpu)
   else
      call self%ts%end_stage(k=s, field=self%adam%field, dt=self%time%dt, q=self%q_gpu)
   endif
   endsubroutine ts_end_stage

   subroutine ts_finish_step(self)
   !< Close the stepper's step: the Butcher form advances `q_gpu` and gives the step residual in `dq_gpu`.
   class(flume_fnl_object), intent(inout) :: self !< The equation.

   if (associated(self%ib_fnl%phi_gpu)) then
      call self%ts%finish_step(field=self%adam%field, dt=self%time%dt, q=self%q_gpu, dq=self%dq_gpu, &
                               phi=self%ib_fnl%phi_gpu)
   else
      call self%ts%finish_step(field=self%adam%field, dt=self%time%dt, q=self%q_gpu, dq=self%dq_gpu)
   endif
   endsubroutine ts_finish_step

   subroutine seam_gather_cells(cells, nv, ngc, a_gpu, out)
   !< Gather on the host `out(v, m)` = the first `nv` components of the device field `a_gpu` at `cells(:, m)` (issue #50).
   integer(I4P), intent(in)    :: cells(1:,1:)                      !< Cells (i, j, k, b) [4, n].
   integer(I4P), intent(in)    :: nv                                !< Components.
   integer(I4P), intent(in)    :: ngc                               !< Ghost cells number.
   real(R8P),    intent(in)    :: a_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Device field.
   real(R8P),    intent(inout) :: out(1:,1:)                        !< Gathered values [nv, n].
   integer(I4P), pointer       :: cells_gpu(:,:)                    !< Device cells.
   real(R8P),    pointer       :: out_gpu(:,:)                      !< Device values.
   integer(I4P)                :: n, ierr                           !< Cells number, error status.

   n = size(cells, dim=2)
   if (n == 0_I4P) return
   call dev_alloc(fptr_dev=cells_gpu, lbounds=[1,1], ubounds=[4,n], ierr=ierr)
   call dev_alloc(fptr_dev=out_gpu, lbounds=[1,1], ubounds=[nv,n], ierr=ierr)
   call dev_memcpy_to_device(dst=cells_gpu, src=cells)
   call gather_seam_cells_dev(n=n, nv=nv, ngc=ngc, cells_gpu=cells_gpu, a_gpu=a_gpu, out_gpu=out_gpu)
   call dev_memcpy_from_device(dst=out, src=out_gpu)
   call dev_free(cells_gpu, mydev)
   call dev_free(out_gpu, mydev)
   endsubroutine seam_gather_cells

   subroutine seam_gather_stencils(cells, nv, ngc, s, q_gpu, out)
   !< Gather on the host the axis stencils of half width `s` around `cells(:, m)` (issue #50).
   integer(I4P), intent(in)    :: cells(1:,1:)                      !< Cells (i, j, k, b) [4, n].
   integer(I4P), intent(in)    :: nv                                !< Variables number.
   integer(I4P), intent(in)    :: ngc                               !< Ghost cells number.
   integer(I4P), intent(in)    :: s                                 !< Stencil half width.
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Device conservative variables.
   real(R8P),    intent(inout) :: out(1:,1:,1:,1:)                  !< Stencils [nv, 2 s + 1, 3, n].
   integer(I4P), pointer       :: cells_gpu(:,:)                    !< Device cells.
   real(R8P),    pointer       :: out_gpu(:,:,:,:)                  !< Device stencils.
   integer(I4P)                :: n, ierr                           !< Cells number, error status.

   n = size(cells, dim=2)
   if (n == 0_I4P) return
   call dev_alloc(fptr_dev=cells_gpu, lbounds=[1,1], ubounds=[4,n], ierr=ierr)
   call dev_alloc(fptr_dev=out_gpu, lbounds=[1,1,1,1], ubounds=[nv,2*s+1,3,n], ierr=ierr)
   call dev_memcpy_to_device(dst=cells_gpu, src=cells)
   call gather_seam_stencils_dev(n=n, nv=nv, ngc=ngc, s=s, cells_gpu=cells_gpu, q_gpu=q_gpu, out_gpu=out_gpu)
   call dev_memcpy_from_device(dst=out, src=out_gpu)
   call dev_free(cells_gpu, mydev)
   call dev_free(out_gpu, mydev)
   endsubroutine seam_gather_stencils

   subroutine seam_gather_faces(faces, nv, flx_f_gpu, fly_f_gpu, flz_f_gpu, out)
   !< Gather on the host the device face fluxes at `faces(:, m) = (axis, i, j, k, b)` (issue #50).
   integer(I4P), intent(in)    :: faces(1:,1:)              !< Faces [5, n].
   integer(I4P), intent(in)    :: nv                        !< Variables number.
   real(R8P),    intent(in)    :: flx_f_gpu(1:,0:,1:,1:,1:) !< X-face fluxes.
   real(R8P),    intent(in)    :: fly_f_gpu(1:,1:,0:,1:,1:) !< Y-face fluxes.
   real(R8P),    intent(in)    :: flz_f_gpu(1:,1:,1:,0:,1:) !< Z-face fluxes.
   real(R8P),    intent(inout) :: out(1:,1:)                !< Gathered fluxes [nv, n].
   integer(I4P), pointer       :: faces_gpu(:,:)            !< Device faces.
   real(R8P),    pointer       :: out_gpu(:,:)              !< Device fluxes.
   integer(I4P)                :: n, ierr                   !< Faces number, error status.

   n = size(faces, dim=2)
   if (n == 0_I4P) return
   call dev_alloc(fptr_dev=faces_gpu, lbounds=[1,1], ubounds=[5,n], ierr=ierr)
   call dev_alloc(fptr_dev=out_gpu, lbounds=[1,1], ubounds=[nv,n], ierr=ierr)
   call dev_memcpy_to_device(dst=faces_gpu, src=faces)
   call gather_seam_faces_dev(n=n, nv=nv, faces_gpu=faces_gpu, flx_f_gpu=flx_f_gpu, fly_f_gpu=fly_f_gpu, &
                              flz_f_gpu=flz_f_gpu, out_gpu=out_gpu)
   call dev_memcpy_from_device(dst=out, src=out_gpu)
   call dev_free(faces_gpu, mydev)
   call dev_free(out_gpu, mydev)
   endsubroutine seam_gather_faces

   subroutine seam_scatter_faces(faces, nv, in, flx_f_gpu, fly_f_gpu, flz_f_gpu)
   !< Set the device face fluxes at `faces(:, m) = (axis, i, j, k, b)` to the host `in(:, m)` (issue #50).
   integer(I4P), intent(in)    :: faces(1:,1:)              !< Faces [5, n].
   integer(I4P), intent(in)    :: nv                        !< Variables number.
   real(R8P),    intent(in)    :: in(1:,1:)                 !< Fluxes [nv, n].
   real(R8P),    intent(inout) :: flx_f_gpu(1:,0:,1:,1:,1:) !< X-face fluxes.
   real(R8P),    intent(inout) :: fly_f_gpu(1:,1:,0:,1:,1:) !< Y-face fluxes.
   real(R8P),    intent(inout) :: flz_f_gpu(1:,1:,1:,0:,1:) !< Z-face fluxes.
   integer(I4P), pointer       :: faces_gpu(:,:)            !< Device faces.
   real(R8P),    pointer       :: in_gpu(:,:)               !< Device fluxes.
   integer(I4P)                :: n, ierr                   !< Faces number, error status.

   n = size(faces, dim=2)
   if (n == 0_I4P) return
   call dev_alloc(fptr_dev=faces_gpu, lbounds=[1,1], ubounds=[5,n], ierr=ierr)
   call dev_alloc(fptr_dev=in_gpu, lbounds=[1,1], ubounds=[nv,n], ierr=ierr)
   call dev_memcpy_to_device(dst=faces_gpu, src=faces)
   call dev_memcpy_to_device(dst=in_gpu, src=in)
   call scatter_seam_faces_dev(n=n, nv=nv, faces_gpu=faces_gpu, in_gpu=in_gpu, flx_f_gpu=flx_f_gpu, &
                               fly_f_gpu=fly_f_gpu, flz_f_gpu=flz_f_gpu)
   call dev_free(faces_gpu, mydev)
   call dev_free(in_gpu, mydev)
   endsubroutine seam_scatter_faces

   subroutine seam_scatter_cells(cells, nv, ngc, in, a_gpu)
   !< Set the first `nv` components of the device field `a_gpu` at `cells(:, m)` to the host `in(:, m)` (issue #50).
   integer(I4P), intent(in)    :: cells(1:,1:)                      !< Cells (i, j, k, b) [4, n].
   integer(I4P), intent(in)    :: nv                                !< Components.
   integer(I4P), intent(in)    :: ngc                               !< Ghost cells number.
   real(R8P),    intent(in)    :: in(1:,1:)                         !< Values [nv, n].
   real(R8P),    intent(inout) :: a_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Device field.
   integer(I4P), pointer       :: cells_gpu(:,:)                    !< Device cells.
   real(R8P),    pointer       :: in_gpu(:,:)                       !< Device values.
   integer(I4P)                :: n, ierr                           !< Cells number, error status.

   n = size(cells, dim=2)
   if (n == 0_I4P) return
   call dev_alloc(fptr_dev=cells_gpu, lbounds=[1,1], ubounds=[4,n], ierr=ierr)
   call dev_alloc(fptr_dev=in_gpu, lbounds=[1,1], ubounds=[nv,n], ierr=ierr)
   call dev_memcpy_to_device(dst=cells_gpu, src=cells)
   call dev_memcpy_to_device(dst=in_gpu, src=in)
   call scatter_seam_cells_dev(n=n, nv=nv, ngc=ngc, cells_gpu=cells_gpu, in_gpu=in_gpu, a_gpu=a_gpu)
   call dev_free(cells_gpu, mydev)
   call dev_free(in_gpu, mydev)
   endsubroutine seam_scatter_cells
endmodule adam_flume_fnl_object
