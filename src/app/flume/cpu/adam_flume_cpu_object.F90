!< ADAM, FLUME CPU backend object.
module adam_flume_cpu_object
!< ADAM, FLUME CPU backend object.
!<
!< Implements the forest contract on the host (MPI + OpenMP). The dispatch procedure pointers are type components,
!< bound in `initialize_flume` by exhaustive `select case` with a fatal `case default` (issue #35, D-10).
!< Space operator: characteristic (or conservative) WENO flux splitting, face fluxes then flux difference (issue #35,
!< section 3.4); the per-model loops live in `adam_flume_cpu_<model>_kernels`, selected here by `select case` on the
!< physical model, never inside a loop (issue #41, section 4).

! ADAM classes, libraries, parameters
use :: adam_flux_register_object, only : face_tangential_ratios, flux_register_object, SEAM_KIND_INTRA_REALM_AMR
use :: adam_maps_object,          only : CADENCE_END_OF_STEP, face_axis_sign
use :: adam_parameters,           only : BC_SEAM, FEC_1_6_ARRAY, FEC_TO_DELTA
use :: adam_realm_object,         only : realm_object, realm_pointer
use :: adam_flume_cpu_forcing_kernels, only : add_wall_mu_t, close_wall_fluxes, overwrite_wall_fluxes, add_uniform_momentum, sum_momentum
use :: adam_flume_cpu_hybrid_kernels, only : compute_hybrid_sensor, compute_hybrid_sensor_perturbation, mask_mu_t, &
                                             overwrite_central_fluxes
use :: adam_flume_cpu_hevi_kernels,   only : hevi_build_equilibrium_cpu, hevi_eval_columns_cpu, hevi_solve_columns_cpu
use :: adam_flume_cpu_polar_diag_kernels, only : add_hevi_storm_heating_cpu, polar_diag_dft_cpu, &
                                                 polar_diag_eddy_cpu, polar_diag_sample_rings_cpu
use :: adam_flume_cpu_rsw_kernels,    only : compute_rsw_ec6_face_fluxes
use :: adam_flume_eos_tables_library, only : eos_tables_k
use :: adam_flume_cpu_silw_kernels, only : silw_wall_budget, silw_close_wall_fluxes, silw_domain_outflow
use :: adam_turbulence_kernels, only : compute_mu_t_sigma, compute_mu_t_vreman, compute_mu_t_wale
use :: adam_turbulence_object,    only : SGS_SIGMA_MODEL, SGS_VREMAN_MODEL, SGS_WALE_MODEL
use :: adam_seam_exchange,        only : seam_fill_all, seam_ghosts_to_state, pack_seam_rows, unpack_seam_rows
! ADAM singleton objects
use :: adam_mpih_global,          only : host_memory_avail, mpih
! FLUME modules
use :: adam_flume_parameters,          only : IA_S, IA_V, IA_W, IQ_BX, IQ_BY, IQ_BZ, IQ_PSI, IQ_R, IQ_RE, IQ_RU, &
                                              IQ_RV, IQ_RW, IQ_S, NS_MAX, NV_EULER, S_MAX
use :: adam_flume_planetary_library,   only : inert_scalar_flux_1d, PLANETARY_DEEP_NCOEF, PLANETARY_NCOEF, &
                                              PLANETARY_SPONGE_NCOEF, planetary_cayley_pair,               &
                                              planetary_metric_point, planetary_sponge_point, planetary_topo_point
use :: adam_flume_common_library,      only : flume_common_object, regrid_phases_t, flume_seam_sync_object,        &
                                              ib_cut_spacing,                                                          &
                                              seam_face_cells, seam_fine_to_coarse, seam_skin_cell, seam_skin_index,   &
                                              reflux_positivity_theta,                                                 &
                                              BC_EXTRAPOLATION,                                                        &
                                              BC_INFLOW, BC_INFLOW_DF, BC_INFLOW_RR, BC_NONREFLECTING, BC_SHOCK_GENERATOR, BC_WALL_INVISCID, BC_WALL_ISOTHERMAL,        &
                                              BC_WALL_NOSLIP, BC_DOUBLE_MACH, double_mach_ghost, nonreflecting_ghost,                 &
                                              realm_edge_donor, realm_edge_face, wall_noslip_ghost,                     &
                                              BC_HYDROSTATIC, hydrostatic_ghost,                                        &
                                              MODEL_EULER, MODEL_EULER_DE, MODEL_EULER_PS, MODEL_EULER_DE_PS,           &
                                              MODEL_EULER_ISO, MODEL_EULER_BARO, has_inert_energy,                      &
                                              has_mixed_glm,                                                            &
                                              is_hydrodynamic, has_entropy,                                             &
                                              MODEL_MHD, MODEL_MHD_EGLM, MODEL_MHD_GLM, POSITIVITY_LIMITER_CELL,        &
                                              MODEL_MHD_ISO, MODEL_MHD_BARO, MODEL_MHD_GLM_ISO, MODEL_MHD_GLM_BARO,     &
                                              RECON_CHARACTERISTIC, RIEMANN_SOLVER_HLL,                                 &
                                              RIEMANN_SOLVER_HLLC, RIEMANN_SOLVER_HLLC_APC,                             &
                                              RIEMANN_SOLVER_HLLC_THORNBER, RIEMANN_SOLVER_HLLD, RIEMANN_SOLVER_LLF,    &
                                              riemann_hllc_kind, SCHEME_SPACE_WENO, REFLUX_CADENCE_STAGE,               &
                                              SCHEME_SPACE_WENO_RIEMANN, REFLUX_POLICY_TROUBLED, IA_R, IA_U, IA_P,     &
                                              FLUX_CORRECTION_SENSOR_TAU, seam_weno5_sensor,                           &
                                              POLAR_NEDDY, POLAR_NFLD, POLAR_NSAMP, POLAR_NZM, polar_diag_finalize_zmean
use :: adam_flume_cpu_euler_hll_kernels,  only : add_gravity_edge_correction_euler_hll=>add_gravity_edge_correction, &
                                                 compute_riemann_face_fluxes_euler_hll=>compute_riemann_face_fluxes
use :: adam_flume_cpu_euler_hllc_kernels, only : add_gravity_edge_correction_euler_hllc=>add_gravity_edge_correction, &
                                                 compute_riemann_face_fluxes_euler_hllc=>compute_riemann_face_fluxes
use :: adam_flume_cpu_euler_llf_kernels,  only : add_gravity_edge_correction_euler_llf=>add_gravity_edge_correction, &
                                                 compute_riemann_face_fluxes_euler_llf=>compute_riemann_face_fluxes
use :: adam_flume_cpu_euler_ps_hll_kernels,  only : add_gravity_edge_correction_euler_ps_hll=>add_gravity_edge_correction, &
                                                 compute_riemann_face_fluxes_euler_ps_hll=>compute_riemann_face_fluxes
use :: adam_flume_cpu_euler_ps_hllc_kernels, only : add_gravity_edge_correction_euler_ps_hllc=>add_gravity_edge_correction, &
                                                 compute_riemann_face_fluxes_euler_ps_hllc=>compute_riemann_face_fluxes
use :: adam_flume_cpu_euler_ps_llf_kernels,  only : add_gravity_edge_correction_euler_ps_llf=>add_gravity_edge_correction, &
                                                 compute_riemann_face_fluxes_euler_ps_llf=>compute_riemann_face_fluxes
use :: adam_flume_cpu_euler_de_ps_hll_kernels,  only : add_gravity_edge_correction_euler_de_ps_hll=>add_gravity_edge_correction, &
                                                 compute_riemann_face_fluxes_euler_de_ps_hll=>compute_riemann_face_fluxes
use :: adam_flume_cpu_euler_de_ps_hllc_kernels, &
      only : add_gravity_edge_correction_euler_de_ps_hllc=>add_gravity_edge_correction, &
                                                 compute_riemann_face_fluxes_euler_de_ps_hllc=>compute_riemann_face_fluxes
use :: adam_flume_cpu_euler_de_ps_llf_kernels,  only : add_gravity_edge_correction_euler_de_ps_llf=>add_gravity_edge_correction, &
                                                 compute_riemann_face_fluxes_euler_de_ps_llf=>compute_riemann_face_fluxes
use :: adam_flume_cpu_euler_de_hll_kernels,  only : add_gravity_edge_correction_euler_de_hll=>add_gravity_edge_correction, &
                                                 compute_riemann_face_fluxes_euler_de_hll=>compute_riemann_face_fluxes
use :: adam_flume_cpu_euler_de_hllc_kernels, only : add_gravity_edge_correction_euler_de_hllc=>add_gravity_edge_correction, &
                                                 compute_riemann_face_fluxes_euler_de_hllc=>compute_riemann_face_fluxes
use :: adam_flume_cpu_euler_de_llf_kernels,  only : add_gravity_edge_correction_euler_de_llf=>add_gravity_edge_correction, &
                                                 compute_riemann_face_fluxes_euler_de_llf=>compute_riemann_face_fluxes
use :: adam_flume_cpu_mhd_hll_kernels,          only : add_gravity_edge_correction_mhd_hll=>add_gravity_edge_correction, &
                                                       compute_riemann_face_fluxes_mhd_hll=>compute_riemann_face_fluxes
use :: adam_flume_cpu_mhd_iso_hll_kernels, only : &
   add_gravity_edge_correction_mhd_iso_hll=>add_gravity_edge_correction, &
   compute_riemann_face_fluxes_mhd_iso_hll=>compute_riemann_face_fluxes
use :: adam_flume_cpu_mhd_baro_hll_kernels, only : &
   add_gravity_edge_correction_mhd_baro_hll=>add_gravity_edge_correction, &
   compute_riemann_face_fluxes_mhd_baro_hll=>compute_riemann_face_fluxes
use :: adam_flume_cpu_mhd_hlld_kernels,         only : add_gravity_edge_correction_mhd_hlld=>add_gravity_edge_correction, &
                                                       compute_riemann_face_fluxes_mhd_hlld=>compute_riemann_face_fluxes
use :: adam_flume_cpu_mhd_iso_hlld_kernels, only : &
   add_gravity_edge_correction_mhd_iso_hlld=>add_gravity_edge_correction, &
   compute_riemann_face_fluxes_mhd_iso_hlld=>compute_riemann_face_fluxes
use :: adam_flume_cpu_mhd_baro_hlld_kernels, only : &
   add_gravity_edge_correction_mhd_baro_hlld=>add_gravity_edge_correction, &
   compute_riemann_face_fluxes_mhd_baro_hlld=>compute_riemann_face_fluxes
use :: adam_flume_cpu_mhd_llf_kernels,          only : add_gravity_edge_correction_mhd_llf=>add_gravity_edge_correction, &
                                                       compute_riemann_face_fluxes_mhd_llf=>compute_riemann_face_fluxes
use :: adam_flume_cpu_mhd_iso_llf_kernels, only : &
   add_gravity_edge_correction_mhd_iso_llf=>add_gravity_edge_correction, &
   compute_riemann_face_fluxes_mhd_iso_llf=>compute_riemann_face_fluxes
use :: adam_flume_cpu_mhd_baro_llf_kernels, only : &
   add_gravity_edge_correction_mhd_baro_llf=>add_gravity_edge_correction, &
   compute_riemann_face_fluxes_mhd_baro_llf=>compute_riemann_face_fluxes
use :: adam_flume_cpu_mhd_glm_hll_kernels,      only : add_gravity_edge_correction_mhd_glm_hll=>add_gravity_edge_correction, &
                                                       compute_riemann_face_fluxes_mhd_glm_hll=>compute_riemann_face_fluxes
use :: adam_flume_cpu_mhd_glm_iso_hll_kernels, only : &
   add_gravity_edge_correction_mhd_glm_iso_hll=>add_gravity_edge_correction, &
   compute_riemann_face_fluxes_mhd_glm_iso_hll=>compute_riemann_face_fluxes
use :: adam_flume_cpu_mhd_glm_baro_hll_kernels, only : &
   add_gravity_edge_correction_mhd_glm_baro_hll=>add_gravity_edge_correction, &
   compute_riemann_face_fluxes_mhd_glm_baro_hll=>compute_riemann_face_fluxes
use :: adam_flume_cpu_mhd_glm_hlld_kernels,     only : add_gravity_edge_correction_mhd_glm_hlld=>add_gravity_edge_correction, &
                                                       compute_riemann_face_fluxes_mhd_glm_hlld=>compute_riemann_face_fluxes
use :: adam_flume_cpu_mhd_glm_iso_hlld_kernels, only : &
   add_gravity_edge_correction_mhd_glm_iso_hlld=>add_gravity_edge_correction, &
   compute_riemann_face_fluxes_mhd_glm_iso_hlld=>compute_riemann_face_fluxes
use :: adam_flume_cpu_mhd_glm_baro_hlld_kernels, only : &
   add_gravity_edge_correction_mhd_glm_baro_hlld=>add_gravity_edge_correction, &
   compute_riemann_face_fluxes_mhd_glm_baro_hlld=>compute_riemann_face_fluxes
use :: adam_flume_cpu_mhd_glm_llf_kernels,      only : add_gravity_edge_correction_mhd_glm_llf=>add_gravity_edge_correction, &
                                                       compute_riemann_face_fluxes_mhd_glm_llf=>compute_riemann_face_fluxes
use :: adam_flume_cpu_mhd_glm_iso_llf_kernels, only : &
   add_gravity_edge_correction_mhd_glm_iso_llf=>add_gravity_edge_correction, &
   compute_riemann_face_fluxes_mhd_glm_iso_llf=>compute_riemann_face_fluxes
use :: adam_flume_cpu_mhd_glm_baro_llf_kernels, only : &
   add_gravity_edge_correction_mhd_glm_baro_llf=>add_gravity_edge_correction, &
   compute_riemann_face_fluxes_mhd_glm_baro_llf=>compute_riemann_face_fluxes
use :: adam_flume_cpu_mhd_eglm_hll_kernels,     only : add_gravity_edge_correction_mhd_eglm_hll=>add_gravity_edge_correction, &
                                                       compute_riemann_face_fluxes_mhd_eglm_hll=>compute_riemann_face_fluxes
use :: adam_flume_cpu_mhd_eglm_hlld_kernels,    only : add_gravity_edge_correction_mhd_eglm_hlld=>add_gravity_edge_correction, &
                                                       compute_riemann_face_fluxes_mhd_eglm_hlld=>compute_riemann_face_fluxes
use :: adam_flume_cpu_mhd_eglm_llf_kernels,     only : add_gravity_edge_correction_mhd_eglm_llf=>add_gravity_edge_correction, &
                                                       compute_riemann_face_fluxes_mhd_eglm_llf=>compute_riemann_face_fluxes
use :: adam_flume_cooling_library,          only : cooled_internal_energy, cooling_function
use :: adam_flume_cpu_dissipation_kernels, only : add_dissipative_fluxes_o2, add_dissipative_fluxes_o4, &
                                                   add_sgs_fluxes_o2, add_sgs_fluxes_o4, compute_lambda_sgs, &
                                                         compute_sgs_dissipation, &
                                                   compute_turbulence_integrals, &
                                              add_resistive_fluxes_o2, add_resistive_fluxes_o4
use :: adam_flume_cpu_euler_kernels,   only : blend_inadmissible_ghosts_euler=>blend_inadmissible_ghosts,            &
                                              blend_positivity_fluxes_euler=>blend_positivity_fluxes,                &
                                              compute_backbone_fluxes_euler=>compute_backbone_fluxes,                &
                                              compute_seam_positivity_factors_euler=>compute_seam_positivity_factors,&
                                              compute_face_fluxes_euler=>compute_face_fluxes,                        &
                                              compute_face_fluxes_hybrid_euler=>compute_face_fluxes_hybrid,          &
                                              add_gravity_edge_correction_euler=>add_gravity_edge_correction,        &
                                              add_gravity_edge_correction_hybrid_euler=>                             &
                                                 add_gravity_edge_correction_hybrid,                                 &
                                              compute_positivity_factors_euler=>compute_positivity_factors,          &
                                              compute_lambda_max_euler=>compute_lambda_max,                          &
                                              compute_lambda_max_dissipative_euler=>compute_lambda_max_dissipative,  &
                                              compute_q_aux_euler=>compute_q_aux,                                    &
                                              count_nonfinite_euler=>count_nonfinite
use :: adam_flume_cpu_euler_iso_kernels, only : blend_inadmissible_ghosts_euler_iso=>blend_inadmissible_ghosts,         &
                                               compute_face_fluxes_euler_iso=>compute_face_fluxes,                     &
                                               compute_lambda_max_euler_iso=>compute_lambda_max,                       &
                                               blend_positivity_fluxes_euler_iso=>blend_positivity_fluxes, &
                                               compute_backbone_fluxes_euler_iso=>compute_backbone_fluxes, &
                                               compute_seam_positivity_factors_euler_iso=>compute_seam_positivity_factors, &
                                               compute_positivity_factors_euler_iso=>compute_positivity_factors, &
                                               compute_q_aux_euler_iso=>compute_q_aux,                                 &
                                               count_nonfinite_euler_iso=>count_nonfinite
use :: adam_flume_cpu_euler_baro_kernels, only : blend_inadmissible_ghosts_euler_baro=>blend_inadmissible_ghosts,         &
                                               compute_face_fluxes_euler_baro=>compute_face_fluxes,                     &
                                               compute_lambda_max_euler_baro=>compute_lambda_max,                       &
                                               blend_positivity_fluxes_euler_baro=>blend_positivity_fluxes, &
                                               compute_backbone_fluxes_euler_baro=>compute_backbone_fluxes, &
                                               compute_seam_positivity_factors_euler_baro=>compute_seam_positivity_factors, &
                                               compute_positivity_factors_euler_baro=>compute_positivity_factors, &
                                               compute_q_aux_euler_baro=>compute_q_aux,                                 &
                                               count_nonfinite_euler_baro=>count_nonfinite
use :: adam_flume_cpu_euler_iso_hll_kernels,  only : compute_riemann_face_fluxes_euler_iso_hll=>compute_riemann_face_fluxes
use :: adam_flume_cpu_euler_baro_hll_kernels,  only : compute_riemann_face_fluxes_euler_baro_hll=>compute_riemann_face_fluxes
use :: adam_flume_cpu_euler_iso_hllc_kernels, only : compute_riemann_face_fluxes_euler_iso_hllc=>compute_riemann_face_fluxes
use :: adam_flume_cpu_euler_baro_hllc_kernels, only : compute_riemann_face_fluxes_euler_baro_hllc=>compute_riemann_face_fluxes
use :: adam_flume_cpu_euler_iso_llf_kernels,  only : compute_riemann_face_fluxes_euler_iso_llf=>compute_riemann_face_fluxes
use :: adam_flume_cpu_euler_baro_llf_kernels,  only : compute_riemann_face_fluxes_euler_baro_llf=>compute_riemann_face_fluxes
use :: adam_flume_cpu_euler_ps_kernels, only : blend_inadmissible_ghosts_euler_ps=>blend_inadmissible_ghosts,            &
                                              blend_positivity_fluxes_euler_ps=>blend_positivity_fluxes,                &
                                              compute_backbone_fluxes_euler_ps=>compute_backbone_fluxes,                &
                                              compute_seam_positivity_factors_euler_ps=>compute_seam_positivity_factors,&
                                              compute_face_fluxes_euler_ps=>compute_face_fluxes,                        &
                                              add_gravity_edge_correction_euler_ps=>add_gravity_edge_correction,        &
                                              compute_positivity_factors_euler_ps=>compute_positivity_factors,          &
                                              compute_lambda_max_euler_ps=>compute_lambda_max,                          &
                                              compute_lambda_max_dissipative_euler_ps=>compute_lambda_max_dissipative,  &
                                              compute_q_aux_euler_ps=>compute_q_aux,                                    &
                                              count_nonfinite_euler_ps=>count_nonfinite
use :: adam_flume_cpu_euler_de_ps_kernels, only : blend_inadmissible_ghosts_euler_de_ps=>blend_inadmissible_ghosts,            &
                                              blend_positivity_fluxes_euler_de_ps=>blend_positivity_fluxes,                &
                                              compute_backbone_fluxes_euler_de_ps=>compute_backbone_fluxes,                &
                                              compute_seam_positivity_factors_euler_de_ps=>compute_seam_positivity_factors,&
                                              compute_face_fluxes_euler_de_ps=>compute_face_fluxes,                        &
                                              add_gravity_edge_correction_euler_de_ps=>add_gravity_edge_correction,        &
                                              compute_positivity_factors_euler_de_ps=>compute_positivity_factors,          &
                                              compute_lambda_max_euler_de_ps=>compute_lambda_max,                          &
                                              compute_lambda_max_dissipative_euler_de_ps=>compute_lambda_max_dissipative,  &
                                              compute_q_aux_euler_de_ps=>compute_q_aux,                                    &
                                              count_nonfinite_euler_de_ps=>count_nonfinite
use :: adam_flume_cpu_euler_de_kernels, only : blend_inadmissible_ghosts_euler_de=>blend_inadmissible_ghosts,            &
                                              blend_positivity_fluxes_euler_de=>blend_positivity_fluxes,                &
                                              compute_backbone_fluxes_euler_de=>compute_backbone_fluxes,                &
                                              compute_seam_positivity_factors_euler_de=>compute_seam_positivity_factors,&
                                              compute_face_fluxes_euler_de=>compute_face_fluxes,                        &
                                              add_gravity_edge_correction_euler_de=>add_gravity_edge_correction,        &
                                              compute_positivity_factors_euler_de=>compute_positivity_factors,          &
                                              compute_lambda_max_euler_de=>compute_lambda_max,                          &
                                              compute_lambda_max_dissipative_euler_de=>compute_lambda_max_dissipative,  &
                                              compute_q_aux_euler_de=>compute_q_aux,                                    &
                                              count_nonfinite_euler_de=>count_nonfinite
use :: adam_flume_cpu_mhd_kernels,     only : apply_floors_mhd=>apply_floors,                                   &
                                              blend_inadmissible_ghosts_mhd=>blend_inadmissible_ghosts,            &
                                              blend_positivity_fluxes_mhd=>blend_positivity_fluxes,                &
                                              compute_backbone_fluxes_mhd=>compute_backbone_fluxes,                &
                                              compute_seam_positivity_factors_mhd=>compute_seam_positivity_factors,&
                                              compute_positivity_factors_mhd=>compute_positivity_factors,          &
                                              compute_divb_norms_mhd=>compute_divb_norms,                          &
                                              compute_face_fluxes_mhd=>compute_face_fluxes,                        &
                                              add_gravity_edge_correction_mhd=>add_gravity_edge_correction,        &
                                              compute_lambda_max_mhd=>compute_lambda_max,                            &
                                              compute_lambda_max_dissipative_mhd=>compute_lambda_max_dissipative,    &
                                              compute_q_aux_mhd=>compute_q_aux,                                      &
                                              count_nonfinite_mhd=>count_nonfinite
use :: adam_flume_cpu_mhd_iso_kernels,     only : &
                                              blend_inadmissible_ghosts_mhd_iso=>blend_inadmissible_ghosts,            &
                                              blend_positivity_fluxes_mhd_iso=>blend_positivity_fluxes,                &
                                              compute_backbone_fluxes_mhd_iso=>compute_backbone_fluxes,                &
                                              compute_seam_positivity_factors_mhd_iso=>compute_seam_positivity_factors,&
                                              compute_positivity_factors_mhd_iso=>compute_positivity_factors,          &
                                              compute_divb_norms_mhd_iso=>compute_divb_norms,                          &
                                              compute_face_fluxes_mhd_iso=>compute_face_fluxes,                        &
                                              add_gravity_edge_correction_mhd_iso=>add_gravity_edge_correction,        &
                                              compute_lambda_max_mhd_iso=>compute_lambda_max,                            &
                                              compute_lambda_max_dissipative_mhd_iso=>compute_lambda_max_dissipative,    &
                                              compute_q_aux_mhd_iso=>compute_q_aux,                                      &
                                              count_nonfinite_mhd_iso=>count_nonfinite
use :: adam_flume_cpu_mhd_baro_kernels,     only : &
                                              blend_inadmissible_ghosts_mhd_baro=>blend_inadmissible_ghosts,            &
                                              blend_positivity_fluxes_mhd_baro=>blend_positivity_fluxes,                &
                                              compute_backbone_fluxes_mhd_baro=>compute_backbone_fluxes,                &
                                              compute_seam_positivity_factors_mhd_baro=>compute_seam_positivity_factors,&
                                              compute_positivity_factors_mhd_baro=>compute_positivity_factors,          &
                                              compute_divb_norms_mhd_baro=>compute_divb_norms,                          &
                                              compute_face_fluxes_mhd_baro=>compute_face_fluxes,                        &
                                              add_gravity_edge_correction_mhd_baro=>add_gravity_edge_correction,        &
                                              compute_lambda_max_mhd_baro=>compute_lambda_max,                            &
                                              compute_lambda_max_dissipative_mhd_baro=>compute_lambda_max_dissipative,    &
                                              compute_q_aux_mhd_baro=>compute_q_aux,                                      &
                                              count_nonfinite_mhd_baro=>count_nonfinite
use :: adam_flume_cpu_mhd_eglm_kernels, only : add_eglm_sources, add_eglm_sources_limited,                      &
                                               add_glm_damping_eglm=>add_glm_damping,                           &
                                               blend_inadmissible_ghosts_mhd_eglm=>blend_inadmissible_ghosts,   &
                                               blend_positivity_fluxes_mhd_eglm=>blend_positivity_fluxes,       &
                                               compute_backbone_fluxes_mhd_eglm=>compute_backbone_fluxes,       &
                                               compute_seam_positivity_factors_mhd_eglm=>                       &
                                                  compute_seam_positivity_factors,                             &
                                               compute_positivity_factors_mhd_eglm=>compute_positivity_factors, &
                                               apply_floors_mhd_eglm=>apply_floors,                             &
                                               compute_divb_norms_mhd_eglm=>compute_divb_norms,                 &
                                               compute_face_fluxes_mhd_eglm=>compute_face_fluxes,               &
                                               add_gravity_edge_correction_mhd_eglm=>add_gravity_edge_correction, &
                                               compute_lambda_max_mhd_eglm=>compute_lambda_max,                 &
                                               compute_lambda_max_dissipative_mhd_eglm=>compute_lambda_max_dissipative, &
                                               compute_q_aux_mhd_eglm=>compute_q_aux,                           &
                                               compute_speed_max_mhd_eglm=>compute_speed_max,                   &
                                               count_nonfinite_mhd_eglm=>count_nonfinite
use :: adam_flume_cpu_mhd_glm_kernels, only : add_glm_damping, apply_floors_mhd_glm=>apply_floors,              &
                                              blend_inadmissible_ghosts_mhd_glm=>blend_inadmissible_ghosts,        &
                                              compute_divb_norms_mhd_glm=>compute_divb_norms,                      &
                                              compute_face_fluxes_mhd_glm=>compute_face_fluxes,                      &
                                              add_gravity_edge_correction_mhd_glm=>add_gravity_edge_correction,      &
                                              compute_lambda_max_mhd_glm=>compute_lambda_max,                        &
                                              compute_lambda_max_dissipative_mhd_glm=>compute_lambda_max_dissipative, &
                                              compute_q_aux_mhd_glm=>compute_q_aux,                                  &
                                              compute_speed_max_mhd_glm=>compute_speed_max,                          &
                                              count_nonfinite_mhd_glm=>count_nonfinite
use :: adam_flume_cpu_mhd_glm_iso_kernels, only : &
                                              blend_inadmissible_ghosts_mhd_glm_iso=>blend_inadmissible_ghosts,        &
                                              compute_divb_norms_mhd_glm_iso=>compute_divb_norms,                      &
                                              compute_face_fluxes_mhd_glm_iso=>compute_face_fluxes,                      &
                                              add_gravity_edge_correction_mhd_glm_iso=>add_gravity_edge_correction,      &
                                              compute_lambda_max_mhd_glm_iso=>compute_lambda_max,                        &
                                              compute_lambda_max_dissipative_mhd_glm_iso=>compute_lambda_max_dissipative, &
                                              compute_q_aux_mhd_glm_iso=>compute_q_aux,                                  &
                                              compute_speed_max_mhd_glm_iso=>compute_speed_max,                          &
                                              count_nonfinite_mhd_glm_iso=>count_nonfinite
use :: adam_flume_cpu_mhd_glm_baro_kernels, only : &
                                              blend_inadmissible_ghosts_mhd_glm_baro=>blend_inadmissible_ghosts,        &
                                              compute_divb_norms_mhd_glm_baro=>compute_divb_norms,                      &
                                              compute_face_fluxes_mhd_glm_baro=>compute_face_fluxes,                      &
                                              add_gravity_edge_correction_mhd_glm_baro=>add_gravity_edge_correction,      &
                                              compute_lambda_max_mhd_glm_baro=>compute_lambda_max,                        &
                                              compute_lambda_max_dissipative_mhd_glm_baro=>compute_lambda_max_dissipative, &
                                              compute_q_aux_mhd_glm_baro=>compute_q_aux,                                  &
                                              compute_speed_max_mhd_glm_baro=>compute_speed_max,                          &
                                              count_nonfinite_mhd_glm_baro=>count_nonfinite
! third party modules
use, intrinsic :: ieee_arithmetic, only : ieee_quiet_nan, ieee_value
use :: mpi
use :: penf,                      only : I4P, I8P, R8P, str
use :: selah,                     only : OPERATOR_FLOW

implicit none
private
public :: flume_cpu_object

type, extends(flume_common_object) :: flume_cpu_object
   !< FLUME CPU backend object.
   ! fluxes data
   real(R8P), allocatable :: psi(:,:,:,:,:)   !< Hybrid sensor [1, 1-ngc:ni+ngc, ..., nb], one component (#186, 2.2).
   real(R8P), allocatable :: mu_t(:,:,:,:)    !< Eddy viscosity [1-ngc:ni+ngc, ..., nb], with a subgrid-scale model.
   real(R8P), allocatable :: flx_f(:,:,:,:,:) !< X-face fluxes [nv, 0:ni, 1:nj, 1:nk, nb], face i = i+1/2.
   real(R8P), allocatable :: fly_f(:,:,:,:,:) !< Y-face fluxes [nv, 1:ni, 0:nj, 1:nk, nb], face j = j+1/2.
   real(R8P), allocatable :: flz_f(:,:,:,:,:) !< Z-face fluxes [nv, 1:ni, 1:nj, 0:nk, nb], face k = k+1/2.
   real(R8P), allocatable :: gcor(:,:,:,:,:)  !< Fourth-order correction of the gravity energy source (issue #73,
                                              !< M7-G2a) [1, 1-ngc:ni+ngc, ..., nb]; zero without gravity.
   real(R8P), allocatable :: dq_e(:,:,:,:,:)  !< Residual of the hydrostatic equilibrium (issue #73, M7-G2b)
                                              !< [nv, 1-ngc:ni+ngc, ..., nb]; with the well-balanced mode.
   real(R8P), allocatable :: hevi_dp_eq(:,:,:,:) !< Vertical HEVI face equilibrium pressure jumps [nk, ni, nj, nb].
   real(R8P), allocatable :: hevi_s_eq(:,:,:,:)  !< Vertical HEVI cell momentum equilibrium defect [nk, ni, nj, nb].
   real(R8P), allocatable :: hevi_t_eq(:,:,:,:)  !< Vertical HEVI local equilibrium temperature [nk, ni, nj, nb].
   logical                :: equilibrium_stale=.true.     !< dq_e describes another grid (init, regrid).
   logical                :: equilibrium_computing=.false. !< dq_e is being computed: no subtraction.
   ! positivity limiter data
   type(flume_seam_sync_object) :: seam        !< Per-stage seam flux synchronisation of the limiter (issue #50).
   real(R8P), allocatable :: lam(:,:,:,:,:)   !< Cell factors of the positivity limiter (component 1, q-shaped for the
                                              !< ghost exchange) [nv, 1-ngc:ni+ngc, ..., nb]; allocated with the limiter.
   ! dispatch
   procedure(compute_residuals_interface), pass(self), pointer :: compute_residuals=>null() !< Space operator.
   procedure(integrate_interface),         pass(self), pointer :: integrate=>null()         !< Time operator.
   contains
      ! public methods
      procedure, pass(self) :: accumulate_seam_fluxes  !< Accumulate the weighted seam face fluxes of one stage.
      procedure, pass(self) :: reflux_stage            !< The per-stage reflux (issue #81, P5c).
      procedure, pass(self) :: flag_troubled_seam_cells !< Flag the troubled seam face cells of one stage (#68 E1).
      procedure, pass(self) :: add_dissipative_fluxes  !< Add the dissipative face fluxes (issue #65).
      procedure, pass(self) :: apply_floors            !< Apply the MHD positivity floors of a stage.
      procedure, pass(self) :: allocate_cpu            !< Allocate CPU data.
      procedure, pass(self) :: check_glm_ch            !< Check the GLM c_h against the fastest wave.
      procedure, pass(self) :: compute_conservation    !< Compute and save the conservation integrals.
      procedure, pass(self) :: compute_divb_history    !< Compute and save the div(B) norms (MHD).
      procedure, pass(self) :: compute_turbulence_history !< Compute and save the turbulence history (issue #119).
      procedure, pass(self) :: compute_polar_diagnostics !< Compute and save in-situ polar FFT/PV/budget (#186, 4.1).
      procedure, pass(self) :: apply_forcing           !< Hold the bulk momentum of a channel (issue #119, T3.1).
      procedure, pass(self) :: update_hybrid_sensor    !< Compute the sensor, single-valued on the ghost cells (issue #119, T2).
      procedure, pass(self) :: overwrite_hybrid_fluxes !< Central flux where the sensor allows it (issue #119, T2).
      procedure, pass(self) :: update_wall_model_faces !< Flag the block faces of the wall model (issue #119, T3.3).
      procedure, pass(self) :: overwrite_wall_model_fluxes !< The wall-face fluxes of the wall model (issue #119, T3.3).
      procedure, pass(self) :: close_noslip_fluxes     !< Close the inviscid fluxes through no-slip wall faces (the #65 mass leak).
      procedure, pass(self) :: ib_monitor_stage              !< Add a stage's fluxes to the monitors (#178 5.1).
      procedure, pass(self) :: close_silw_wall_fluxes  !< The sharp closure's conservative wall fluxes (#178 3.6).
      procedure, pass(self) :: find_closed_solids      !< The solids not cut by a domain face (#178 3.6).
      procedure, pass(self) :: update_hybrid_faces     !< Flag the block faces of the sensor (issue #119, T2.4).
      procedure, pass(self) :: compute_mu_t            !< Compute the eddy viscosity of the model (issue #119).
      procedure, pass(self) :: update_sgs_lambda       !< Update the time step limit of the eddy viscosity (issue #119).
      procedure, pass(self) :: compute_dflux_norms     !< Compute the D_flux norms of the committed state (#68 A2).
      procedure, pass(self) :: compute_q_aux           !< Compute the auxiliary variables.
      procedure, pass(self) :: compute_gravity_correction !< Compute the fourth-order gravity energy correction.
      procedure, pass(self) :: refresh_equilibrium_residual !< Recompute the equilibrium residual if stale.
      procedure, pass(self) :: solve_hevi_stage        !< Solve or evaluate the vertical HEVI stage on CPU (#186, 3.3).
      procedure, pass(self) :: check_nonfinite         !< Stop on a non-finite committed state.
      procedure, pass(self) :: sync_dual_energy        !< Synchronise the total energy and the entropy (issue #91).
      procedure, pass(self) :: apply_cooling           !< Radiative cooling of the committed state (issue #93).
      procedure, pass(self) :: apply_planetary_cayley  !< Half-step Cayley Coriolis rotation (issue #186).
      procedure, pass(self) :: cooling_time_min        !< Shortest cooling time of the committed state (issue #93).
      procedure, pass(self) :: initialize_flume        !< Initialize the CPU backend.
      procedure, pass(self) :: limit_positivity        !< Apply the positivity limiter to the stage face fluxes.
      procedure, pass(self) :: seam_sync_blend         !< Set the seam face fluxes with the seam factors (issue #50).
      procedure, pass(self) :: seam_sync_factors       !< Recompute the seam cells' factors (issue #50).
      procedure, pass(self) :: seam_sync_fluxes        !< Publish the donor states and the fine means (issue #50).
      procedure, pass(self) :: seam_sync_theta         !< Compute the seam factors (issue #50).
      procedure, pass(self) :: save_residuals          !< Save residuals history.
      procedure, pass(self) :: save_simulation_data    !< Save fields, restart and diagnostics on their cadence.
      procedure, pass(self) :: set_boundary_conditions !< Set boundary conditions on the crown maps.
      procedure, pass(self) :: set_initial_conditions  !< Set initial conditions.
      procedure, pass(self) :: update_ghost            !< Update ghost cells: local, MPI, boundary conditions.
      ! forest methods
      procedure, pass(self) :: advance_one_step_forest      !< Advance one full step (fast path).
      procedure, pass(self) :: apply_reflux_to_stage_forest !< Apply the reflux correction.
      procedure, pass(self) :: begin_stage_forest           !< Begin an integrator stage (staged path).
      procedure, pass(self) :: close_step_forest            !< Close a step (staged path).
      procedure, pass(self) :: compute_local_dt_forest      !< Compute the local stability-limited time step.
      procedure, pass(self) :: end_stage_forest             !< End an integrator stage (staged path).
      procedure, pass(self) :: fill_seam_from_peer_forest   !< Fill inter-realm seam ghosts from a peer.
      procedure, pass(self) :: pack_seam_cells_forest       !< Pack own cells of the cross-rank seam send rows.
      procedure, pass(self) :: unpack_seam_cells_forest     !< Unpack the cross-rank seam receive rows into own ghosts.
      procedure, pass(self) :: finalize_forest              !< Finalize the realm.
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
endtype flume_cpu_object

abstract interface
   subroutine compute_residuals_interface(self, q, dq, s, flux_register)
   !< Compute the residuals, space operator; `q` is `intent(inout)` because its ghost cells are filled inside.
   import :: flume_cpu_object, flux_register_object, I4P, R8P
   class(flume_cpu_object),     intent(inout)           :: self          !< The equation.
   real(R8P),                   intent(inout)           :: q(1:,         &
                                                             1-self%ngc:,&
                                                             1-self%ngc:,&
                                                             1-self%ngc:,&
                                                             1:)         !< Conservative variables.
   real(R8P),                   intent(inout)           :: dq(1:,         &
                                                              1-self%ngc:,&
                                                              1-self%ngc:,&
                                                              1-self%ngc:,&
                                                              1:)         !< Residuals.
   integer(I4P),                intent(in),    optional :: s             !< Runge-Kutta stage.
   class(flux_register_object), intent(inout), optional :: flux_register !< Forest's flux register for reflux.
   endsubroutine compute_residuals_interface

   subroutine integrate_interface(self)
   !< Integrate one time step, time operator.
   import :: flume_cpu_object
   class(flume_cpu_object), intent(inout) :: self !< The equation.
   endsubroutine integrate_interface
endinterface

contains
   ! public methods
   subroutine accumulate_seam_fluxes(self, s, flux_register, weight, with_gravity_work)
   !< Accumulate the seam face fluxes of stage `s`, weighted by its effective Butcher weight b_s (SELAH's
   !< `stage_weight`), into the forest's flux register.
   !<
   !< Every stage contributes (issue #35, P5): the register holds `sum_s beta_s F_s`, the flux of the committed step.
   !< `weight` replaces the SSP coefficient (the D_flux diagnostic accumulates one evaluation with weight 1, #68 A2).
   class(flume_cpu_object),     intent(inout)        :: self          !< The equation.
   integer(I4P),                intent(in)           :: s             !< Runge-Kutta stage.
   class(flux_register_object), intent(inout)        :: flux_register !< Forest's flux register.
   real(R8P),                   intent(in), optional :: weight        !< Weight replacing beta(s).
   logical,                     intent(in), optional :: with_gravity_work !< Add the seam gravity work (default:
                                                                  !< without `weight`; issue #81).
   logical                                           :: gw            !< Add the seam gravity work.
   real(R8P), allocatable                            :: skin(:,:)     !< Face skin (nv, inner_n*outer_n).
   real(R8P)                                         :: w             !< Accumulation weight.
   integer(I4P)                                      :: b, fec        !< Block, face counters.
   integer(I4P)                                      :: i, j, k, c    !< Cell counters.

   w = self%ts%stage_weight(s) ; if (present(weight)) w = weight
   gw = .not.present(weight) ; if (present(with_gravity_work)) gw = with_gravity_work
   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, nv=>self%nv)
   do b=1, self%blocks_number
      do fec=1, 6
         if (self%adam%maps%inter_realm_face_register_index(b, fec) == 0_I4P) cycle
         if (allocated(skin)) deallocate(skin)
         c = 0
         select case(fec)
         case(1_I4P, 2_I4P)
            allocate(skin(nv, nj*nk))
            i = merge(0_I4P, ni, fec == 1_I4P)
            do k=1, nk
               do j=1, nj
                  c = c + 1 ; skin(:,c) = self%flx_f(1:nv,i,j,k,b)
               enddo
            enddo
         case(3_I4P, 4_I4P)
            allocate(skin(nv, ni*nk))
            j = merge(0_I4P, nj, fec == 3_I4P)
            do k=1, nk
               do i=1, ni
                  c = c + 1 ; skin(:,c) = self%fly_f(1:nv,i,j,k,b)
               enddo
            enddo
         case default
            allocate(skin(nv, ni*nj))
            k = merge(0_I4P, nk, fec == 5_I4P)
            do j=1, nj
               do i=1, ni
                  c = c + 1 ; skin(:,c) = self%flz_f(1:nv,i,j,k,b)
               enddo
            enddo
         endselect
         ! the seam gravity work of self-gravity (issue #81, P5b): in the step and stage registers, not in the
         ! one-evaluation D_flux diagnostic
         if (gw) call self%add_seam_gravity_work(flux_register=flux_register, b=b, fec=fec, skin=skin)
         call self%accumulate_seam_skin(flux_register=flux_register, b=b, fec=fec, weight=w, skin=skin)
      enddo
   enddo
   endassociate
   endsubroutine accumulate_seam_fluxes

   subroutine flag_troubled_seam_cells(self, flux_register)
   !< Flag the troubled seam face cells of one stage for the reflux policy `troubled` (issue #68 E1): on every register
   !< face whose coarse side this realm and rank own, a face cell is troubled when the positivity limiter blended it
   !< this stage (its seam factor below 1, issue #50: such a face is always refluxed) or when the WENO-5 sensor
   !< `seam_weno5_sensor` of the density, the normal velocity or the pressure across it is below
   !< `FLUX_CORRECTION_SENSOR_TAU` (the stage's auxiliary variables, the coarse skin cell, the two inside it and the
   !< three ghosts outside, filled by the restriction). The flags accumulate over the stages of the step (reset with
   !< the register): a cell troubled at any stage is refluxed.
   class(flume_cpu_object),     intent(inout) :: self          !< The equation.
   class(flux_register_object), intent(inout) :: flux_register !< Forest's flux register.
   real(R8P)                                  :: v(1:6)        !< One variable across the face.
   real(R8P)                                  :: r             !< Sensor.
   integer(I4P)                               :: var(1:3)      !< Sensed auxiliary variables.
   integer(I4P)                               :: f, c, n, iv   !< Counters.
   integer(I4P)                               :: axis, sgn     !< Face normal axis and side.
   integer(I4P)                               :: e(1:3)        !< Outward unit step.
   integer(I4P)                               :: i, j, k       !< Coarse skin cell.
   logical                                    :: blended       !< The limiter's seam factors are available.

   if (.not.allocated(flux_register%face)) return
   do f=1, flux_register%nfaces
      associate(face=>flux_register%face(f))
      if (face%coarse_realm /= self%realm_index .or. face%coarse_rank /= mpih%myrank) cycle
      if (.not.allocated(face%troubled)) cycle
      call face_axis_sign(face_code=face%coarse_face, axis=axis, sgn=sgn)
      e = 0_I4P ; e(axis) = sgn
      var = [IA_R, IA_U + axis - 1_I4P, IA_P]
      blended = .false.
      if (self%numerics%positivity_limiter == POSITIVITY_LIMITER_CELL .and. allocated(self%seam%off) .and. &
          allocated(self%seam%th)) then
         if (f <= size(self%seam%off)) blended = self%seam%off(f) >= 0_I4P
      endif
      do c=1, face%nface_cells
         if (face%troubled(c)) cycle
         if (blended) then
            if (self%seam%th(self%seam%off(f) + c) < 1._R8P) then
               face%troubled(c) = .true.
               cycle
            endif
         endif
         call seam_skin_cell(axis=axis, sgn=sgn, ni=self%ni, nj=self%nj, nk=self%nk, c=c, i=i, j=j, k=k)
         r = 1._R8P
         do iv=1, 3
            do n=1, 6 ! the skin cell is node 3, the first ghost node 4
               v(n) = self%q_aux(var(iv), i + (n-3)*e(1), j + (n-3)*e(2), k + (n-3)*e(3), face%coarse_block)
            enddo
            r = min(r, seam_weno5_sensor(v))
         enddo
         face%troubled(c) = r < FLUX_CORRECTION_SENSOR_TAU
      enddo
      endassociate
   enddo
   endsubroutine flag_troubled_seam_cells

   subroutine add_dissipative_fluxes(self)
   !< Add the dissipative face fluxes of the active directions to the inviscid ones (issue #65), from the auxiliary
   !< variables of the stage: the viscous and heat fluxes when a viscosity or a conductivity is on, the Ohmic ones
   !< (MHD) when the resistivity is; the kernel of the order is selected here, never inside the loops.
   class(flume_cpu_object), intent(inout) :: self              !< The equation.
   real(R8P)                              :: tref, suth        !< Reference temperature, Sutherland constant (0: power law).
   real(R8P)                              :: omega_mu, omega_k !< Exponents of the laws.
   procedure(add_dissipative_fluxes_o4), pointer :: add_fluxes  !< Viscous kernel of the order.
   procedure(add_resistive_fluxes_o4),   pointer :: add_ohmic   !< Ohmic kernel of the order.
   procedure(add_sgs_fluxes_o4),      pointer :: add_sgs     !< Subgrid-scale kernel of the order.
   integer(I4P)                           :: d                 !< Direction counter.
   integer(I4P)                           :: e(3)              !< Unit step along `d`.

   call self%physics%dissipation%laws(tref=tref, suth=suth, omega_mu=omega_mu, omega_k=omega_k)
   select case(self%numerics%dissipative_order)
   case(2_I4P)
      add_fluxes => add_dissipative_fluxes_o2
      add_ohmic  => add_resistive_fluxes_o2
   case(4_I4P)
      add_fluxes => add_dissipative_fluxes_o4
      add_ohmic  => add_resistive_fluxes_o4
   case default
      call mpih%error_stop(msg=': no dissipative kernels of order '//trim(str(self%numerics%dissipative_order)))
   endselect
   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, ngc=>self%ngc, nb=>self%blocks_number, dxyz=>self%adam%field%dxyz, &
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
                                          mu0=mu0, k0=k0, tref=tref, suth=suth, omega_mu=omega_mu, omega_k=omega_k, dxyz=dxyz,     &
                                          is_null=is_null, q_aux=self%q_aux, fl=self%flx_f)
         if (has_ohmic) call add_ohmic(d=d, di=e(1), dj=e(2), dk=e(3), ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,   &
                                       eta=eta, dxyz=dxyz, is_null=is_null, q_aux=self%q_aux, fl=self%flx_f)
      case(2)
         if (has_viscous) call add_fluxes(d=d, di=e(1), dj=e(2), dk=e(3), ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, &
                                          mu0=mu0, k0=k0, tref=tref, suth=suth, omega_mu=omega_mu, omega_k=omega_k, dxyz=dxyz,     &
                                          is_null=is_null, q_aux=self%q_aux, fl=self%fly_f)
         if (has_ohmic) call add_ohmic(d=d, di=e(1), dj=e(2), dk=e(3), ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,   &
                                       eta=eta, dxyz=dxyz, is_null=is_null, q_aux=self%q_aux, fl=self%fly_f)
      case(3)
         if (has_viscous) call add_fluxes(d=d, di=e(1), dj=e(2), dk=e(3), ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, &
                                          mu0=mu0, k0=k0, tref=tref, suth=suth, omega_mu=omega_mu, omega_k=omega_k, dxyz=dxyz,     &
                                          is_null=is_null, q_aux=self%q_aux, fl=self%flz_f)
         if (has_ohmic) call add_ohmic(d=d, di=e(1), dj=e(2), dk=e(3), ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,   &
                                       eta=eta, dxyz=dxyz, is_null=is_null, q_aux=self%q_aux, fl=self%flz_f)
      endselect
   enddo
   endassociate
   ! issue #119, T1: the fluxes are linear in mu and k, so the subgrid-scale ones add to the molecular ones, in kernels of their own; the wall model's
   ! eddy viscosity below h takes the same path
   if (self%turbulence%is_active .or. self%has_wm_viscosity) then
      call self%compute_mu_t
      select case(self%numerics%dissipative_order)
      case(2_I4P)
         add_sgs => add_sgs_fluxes_o2
      case(4_I4P)
         add_sgs => add_sgs_fluxes_o4
      endselect
      associate(cp_prt=>self%physics%cp / self%turbulence%prandtl_t, ni=>self%ni, nj=>self%nj, nk=>self%nk, ngc=>self%ngc, &
                nb=>self%blocks_number, is_null=>self%adam%grid%null_xyz)
      if (.not.is_null(1)) call add_sgs(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc, &
            blocks_number=nb, &
                                        cp_prt=cp_prt, dxyz=self%adam%field%dxyz, is_null=is_null, q_aux=self%q_aux,   &
                                        mu_t=self%mu_t, fl=self%flx_f)
      if (.not.is_null(2)) call add_sgs(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc, &
            blocks_number=nb, &
                                        cp_prt=cp_prt, dxyz=self%adam%field%dxyz, is_null=is_null, q_aux=self%q_aux,   &
                                        mu_t=self%mu_t, fl=self%fly_f)
      if (.not.is_null(3)) call add_sgs(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc, &
            blocks_number=nb, &
                                        cp_prt=cp_prt, dxyz=self%adam%field%dxyz, is_null=is_null, q_aux=self%q_aux,   &
                                        mu_t=self%mu_t, fl=self%flz_f)
      endassociate
   endif
   if (self%has_wall_model) call self%overwrite_wall_model_fluxes
   endsubroutine add_dissipative_fluxes

   subroutine apply_floors(self, q)
   !< Apply the MHD positivity floors to the interior of a stage state, before its ghost exchange (issue #41, 3.8).
   !<
   !< Euler has no floors (return before any work). MHD: the floored cells of the stage are logged by rank 0 when any;
   !< a non-positive density or pressure with the floors disabled (both zero) is fatal, reported with the global
   !< minimum density and pressure.
   class(flume_cpu_object), intent(inout) :: self      !< The equation.
   real(R8P),               intent(inout) :: q(1:,         &
                                                1-self%ngc:,&
                                                1-self%ngc:,&
                                                1-self%ngc:,&
                                                1:)         !< Conservative variables.
   integer(I4P)                           :: counts(2) !< Floored cells, non-positive cells.
   real(R8P)                              :: mins(2)   !< Minimum density and pressure.

   select case(self%physics%model)
   case(MODEL_EULER)
      return
   case(MODEL_EULER_ISO)
      return
   case(MODEL_EULER_BARO) ! issue #100, P3
      return
   case(MODEL_EULER_PS)
      return
   case(MODEL_EULER_DE_PS)
      return
   case(MODEL_EULER_DE)
      return
   case(MODEL_MHD)
      call apply_floors_mhd(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number,    &
                                gamma=self%physics%gamma, R=self%physics%R, rho_floor=self%physics%mhd%rho_floor,   &
                                p_floor=self%physics%mhd%p_floor, q=q,               &
                                floored=counts(1), nonpositive=counts(2), rho_min=mins(1), p_min=mins(2))
   case(MODEL_MHD_ISO) ! issue #100, P5
      return ! no floors: the density is the one positive quantity (no pressure to floor)
   case(MODEL_MHD_BARO) ! issue #100, P5
      return ! no floors: the density is the one positive quantity (no pressure to floor)
   case(MODEL_MHD_GLM)
      call apply_floors_mhd_glm(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                gamma=self%physics%gamma, R=self%physics%R, rho_floor=self%physics%mhd%rho_floor,   &
                                p_floor=self%physics%mhd%p_floor, q=q,                            &
                                floored=counts(1), nonpositive=counts(2), rho_min=mins(1), p_min=mins(2))
   case(MODEL_MHD_GLM_ISO) ! issue #100, P5
      return ! no floors: the density is the one positive quantity (no pressure to floor)
   case(MODEL_MHD_GLM_BARO) ! issue #100, P5
      return ! no floors: the density is the one positive quantity (no pressure to floor)
   case(MODEL_MHD_EGLM)
      call apply_floors_mhd_eglm(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                gamma=self%physics%gamma, R=self%physics%R, rho_floor=self%physics%mhd%rho_floor,   &
                                p_floor=self%physics%mhd%p_floor, q=q,                            &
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

   subroutine allocate_cpu(self)
   !< Allocate CPU data.
   class(flume_cpu_object), intent(inout) :: self       !< The equation.
   integer(I4P)                           :: alloc_stat !< Allocation status.
   character(999)                         :: alloc_msg  !< Allocation error message.

   associate(nv=>self%physics%nv, ni=>self%ni, nj=>self%nj, nk=>self%nk, nb=>self%nb)
   allocate(self%flx_f(1:nv,0:ni,1:nj,1:nk,1:nb), stat=alloc_stat, errmsg=alloc_msg)
   if (alloc_stat /= 0_I4P) call mpih%error_stop(msg=': failed to allocate flx_f: '//trim(alloc_msg))
   allocate(self%fly_f(1:nv,1:ni,0:nj,1:nk,1:nb), stat=alloc_stat, errmsg=alloc_msg)
   if (alloc_stat /= 0_I4P) call mpih%error_stop(msg=': failed to allocate fly_f: '//trim(alloc_msg))
   allocate(self%flz_f(1:nv,1:ni,1:nj,0:nk,1:nb), stat=alloc_stat, errmsg=alloc_msg)
   if (alloc_stat /= 0_I4P) call mpih%error_stop(msg=': failed to allocate flz_f: '//trim(alloc_msg))
   allocate(self%gcor(1:1,1-self%ngc:ni+self%ngc,1-self%ngc:nj+self%ngc,1-self%ngc:nk+self%ngc,1:nb), &
            stat=alloc_stat, errmsg=alloc_msg)
   if (alloc_stat /= 0_I4P) call mpih%error_stop(msg=': failed to allocate gcor: '//trim(alloc_msg))
   self%gcor = 0._R8P
   if (self%is_equilibrium_balanced()) then
      allocate(self%dq_e(1:nv,1-self%ngc:ni+self%ngc,1-self%ngc:nj+self%ngc,1-self%ngc:nk+self%ngc,1:nb), &
               stat=alloc_stat, errmsg=alloc_msg)
      if (alloc_stat /= 0_I4P) call mpih%error_stop(msg=': failed to allocate dq_e: '//trim(alloc_msg))
      self%dq_e = 0._R8P
      self%equilibrium_stale = .true.
   endif
   if (self%numerics%positivity_limiter == POSITIVITY_LIMITER_CELL) then
      allocate(self%lam(1:nv,1-self%ngc:ni+self%ngc,1-self%ngc:nj+self%ngc,1-self%ngc:nk+self%ngc,1:nb), &
               stat=alloc_stat, errmsg=alloc_msg)
      if (alloc_stat /= 0_I4P) call mpih%error_stop(msg=': failed to allocate lam: '//trim(alloc_msg))
      self%lam = 1._R8P
   endif
   if (self%physics%hevi%is_active) then
      if (allocated(self%hevi_dp_eq)) deallocate(self%hevi_dp_eq, self%hevi_s_eq, self%hevi_t_eq)
      allocate(self%hevi_dp_eq(1:nk,1:ni,1:nj,1:nb), self%hevi_s_eq(1:nk,1:ni,1:nj,1:nb), &
               self%hevi_t_eq(1:nk,1:ni,1:nj,1:nb), stat=alloc_stat, errmsg=alloc_msg)
      if (alloc_stat /= 0_I4P) call mpih%error_stop(msg=': failed to allocate hevi_*_eq: '//trim(alloc_msg))
      self%hevi_dp_eq = 0._R8P ; self%hevi_s_eq = 0._R8P ; self%hevi_t_eq = 0._R8P
   endif
   endassociate
   self%flx_f = 0._R8P
   self%fly_f = 0._R8P
   self%flz_f = 0._R8P
   endsubroutine allocate_cpu

   subroutine check_glm_ch(self)
   !< Check the GLM cleaning speed against the fastest wave of the committed state (issue #41, section 3.5); a no-op
   !< without GLM.
   class(flume_cpu_object), intent(inout) :: self      !< The equation.
   real(R8P)                              :: speed_max !< Fastest wave speed of this rank.

   select case(self%physics%model)
   case(MODEL_EULER, MODEL_EULER_DE, MODEL_EULER_PS, MODEL_EULER_DE_PS, MODEL_MHD, MODEL_MHD_ISO, MODEL_MHD_BARO, &
        MODEL_EULER_ISO, MODEL_EULER_BARO)
      return
   case(MODEL_MHD_GLM)
      call compute_speed_max_mhd_glm(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                     gamma=self%physics%gamma, R=self%physics%R, is_null=self%adam%grid%null_xyz,       &
                                     q=self%q, speed_max=speed_max)
   case(MODEL_MHD_GLM_ISO) ! issue #100, P5
      call compute_speed_max_mhd_glm_iso(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                     gamma=self%physics%eos_arg, R=self%physics%R, is_null=self%adam%grid%null_xyz,       &
                                     q=self%q, speed_max=speed_max)
   case(MODEL_MHD_GLM_BARO) ! issue #100, P5
      call compute_speed_max_mhd_glm_baro(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                     gamma=self%physics%eos_arg, R=self%physics%R, is_null=self%adam%grid%null_xyz,       &
                                     q=self%q, speed_max=speed_max)
   case(MODEL_MHD_EGLM)
      call compute_speed_max_mhd_eglm(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                     gamma=self%physics%gamma, R=self%physics%R, is_null=self%adam%grid%null_xyz,       &
                                     q=self%q, speed_max=speed_max)
   case default
      call mpih%error_stop(msg=': no CPU kernels for physical model "'//self%physics%physical_model//'"')
   endselect
   call self%report_glm_speed(speed_max=speed_max)
   endsubroutine check_glm_ch

   subroutine check_nonfinite(self)
   !< Stop the run when the committed state holds a non-finite (NaN or infinite) value (issue #45): a run could otherwise
   !< finish with NaN fields and exit 0. One pass over the interior cells, the model selected outside the loops.
   class(flume_cpu_object), intent(inout) :: self !< The equation.
   integer(I8P)                           :: n    !< Non-finite values number of this rank.

   select case(self%physics%model)
   case(MODEL_EULER)
      call count_nonfinite_euler(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                 q=self%q, n=n)
   case(MODEL_EULER_ISO)
      call count_nonfinite_euler_iso(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                     q=self%q, n=n)
      if (self%physics%passive_scalars > 0_I4P) &
         call count_nonfinite_inert_scalars(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                            blocks_number=self%blocks_number, q=self%q, n=n)
   case(MODEL_EULER_BARO) ! issue #100, P3
      call count_nonfinite_euler_baro(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                     q=self%q, n=n)
      if (self%physics%passive_scalars > 0_I4P) &
         call count_nonfinite_inert_scalars(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                            blocks_number=self%blocks_number, q=self%q, n=n)
   case(MODEL_EULER_PS)
      call count_nonfinite_euler_ps(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                 q=self%q, n=n)
   case(MODEL_EULER_DE_PS)
      call count_nonfinite_euler_de_ps(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                 q=self%q, n=n)
   case(MODEL_EULER_DE)
      call count_nonfinite_euler_de(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                 q=self%q, n=n)
   case(MODEL_MHD)
      call count_nonfinite_mhd(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                               q=self%q, n=n)
   case(MODEL_MHD_ISO) ! issue #100, P5
      call count_nonfinite_mhd_iso(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                               q=self%q, n=n)
   case(MODEL_MHD_BARO) ! issue #100, P5
      call count_nonfinite_mhd_baro(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                               q=self%q, n=n)
   case(MODEL_MHD_GLM)
      call count_nonfinite_mhd_glm(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                   q=self%q, n=n)
   case(MODEL_MHD_GLM_ISO) ! issue #100, P5
      call count_nonfinite_mhd_glm_iso(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                   q=self%q, n=n)
   case(MODEL_MHD_GLM_BARO) ! issue #100, P5
      call count_nonfinite_mhd_glm_baro(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                   q=self%q, n=n)
   case(MODEL_MHD_EGLM)
      call count_nonfinite_mhd_eglm(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                   q=self%q, n=n)
   case default
      call mpih%error_stop(msg=': no CPU kernels for physical model "'//self%physics%physical_model//'"')
   endselect
   n = self%nonfinite_total(n_local=n)
   if (n > 0_I8P) call self%stop_nonfinite(n_total=n)
   endsubroutine check_nonfinite

   subroutine compute_conservation(self)
   !< Compute the volume integrals of the conservative variables and save them on the diagnostics cadence.
   !<
   !< The cell volume includes the null directions: the tree splits them too, so a refined block's cells are smaller
   !< along them, and a volume without them overweights the fine cells (issue #37).
   !<
   !< The sum is compensated (Neumaier): a plain running sum of a uniform field adds equal terms to a growing total, so
   !< its rounding errors do not cancel and grow with the cells number (M2-P7b: 1.3e-12 relative on the ~2.6e5 cells of
   !< a uniform-density AMR run, against a 1e-13 conservation criterion); the FNL twin reduces on the device (a tree).
   !<
   !< With self-gravity (issue #81) the row gains `W = 1/2 sum rho Phi dV` and `E + W`, Phi solved from the committed
   !< state (the stage potentials belong to the stage states).
   class(flume_cpu_object), intent(inout) :: self             !< The equation.
   real(R8P), allocatable                 :: row(:)           !< History row: the integrals, then W and E + W.
   real(R8P), allocatable                 :: factors(:)       !< Output factors of the integrals.
   real(R8P)                              :: w                !< Gravitational energy.
   real(R8P), allocatable                 :: integrals(:)     !< Volume integrals [nv].
   real(R8P), allocatable                 :: compensation(:)  !< Neumaier compensation of each integral [nv].
   real(R8P)                              :: volume, cell_vol !< Block cell volume, conformal-weighted cell volume.
   real(R8P)                              :: mc, mxc, myc, fc !< Conformal metric temporaries.
   real(R8P)                              :: term, total      !< Cell contribution, updated sum.
   integer(I4P)                           :: b, i, j, k, v    !< Counters.

   if (.not.self%time%is_to_save(cadence=self%diagnostics%conservation_history_save)) return
   allocate(integrals(self%physics%nv), compensation(self%physics%nv))
   integrals    = 0._R8P
   compensation = 0._R8P
   do b=1, self%blocks_number
      volume = product(self%adam%field%dxyz(:,b))
      do k=1, self%nk
         do j=1, self%nj
            do i=1, self%ni
               cell_vol = volume
               if (self%physics%planetary%is_conformal) then
                  call planetary_metric_point(x=self%adam%field%x_cell(i,b), y=self%adam%field%y_cell(j,b), &
                                              x0=self%physics%planetary%x0, y0=self%physics%planetary%y0,   &
                                              inv_rmax2=self%physics%planetary%inv_rmax2, two_omega_sgn=0._R8P, &
                                              is_conformal=.true., cm=self%physics%planetary%cm,            &
                                              cdm=self%physics%planetary%cdm, cs=self%physics%planetary%cs, &
                                              m_map=mc, mx=mxc, my=myc, f_cor=fc)
                  cell_vol = volume / (mc * mc)
               endif
               do v=1, self%physics%nv
                  term  = self%q(v,i,j,k,b) * cell_vol
                  total = integrals(v) + term
                  if (abs(integrals(v)) >= abs(term)) then
                     compensation(v) = compensation(v) + ((integrals(v) - total) + term)
                  else
                     compensation(v) = compensation(v) + ((term - total) + integrals(v))
                  endif
                  integrals(v) = total
               enddo
            enddo
         enddo
      enddo
   enddo
   integrals = integrals + compensation
   call MPI_ALLREDUCE(MPI_IN_PLACE, integrals, size(integrals), MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   factors = self%output_factors(self%q_name) * self%units%length_output()**3
   row = integrals * factors
   if (self%physics%gravity%self_gravity) then
      call self%solve_potential(q=self%q, energy=w)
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
   class(flume_cpu_object), intent(inout) :: self    !< The equation.
   real(R8P)                              :: sums(2) !< Momentum times volume, volume.
   real(R8P)                              :: dm      !< Momentum added.

   if (.not.self%forcing%is_active) return
   call sum_momentum(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, axis=self%forcing%axis, dxyz=self%adam%field%dxyz, q=self%q, sums=sums)
   call MPI_ALLREDUCE(MPI_IN_PLACE, sums, 2, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   dm = self%forcing%bulk_momentum - sums(1) / sums(2)
   call add_uniform_momentum(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, axis=self%forcing%axis, dm=dm, q=self%q)
   if (self%time%dt > 0._R8P) self%forcing%f = dm / self%time%dt
   if (self%time%is_to_save(cadence=self%diagnostics%conservation_history_save)) &
      call self%forcing%save_row(output_basename=self%io%output_basename, it=self%time%it, &
                                 time=self%time%time*self%units%time_output(), force=self%units%force_density_output(), is_restart=self%io%restart)
   endsubroutine apply_forcing

   subroutine update_hybrid_sensor(self)
   !< Compute the sensor; exchanged where the realm has flagged faces, its ghost cells then exact copies. With balanced
   !< atmospheric gravity (`[gravity] equilibrium = atmosphere`, issue #186, 2.2), evaluates the contact jump on
   !< perturbation density `rho - rho_eq`.
   class(flume_cpu_object), intent(inout) :: self !< The equation.

   if (self%physics%gravity%is_balanced) then
      call compute_hybrid_sensor_perturbation(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                      &
                                              blocks_number=self%blocks_number, floor=self%numerics%hybrid_floor,    &
                                              jump_max=self%numerics%hybrid_jump, dxyz=self%adam%field%dxyz,         &
                                              is_null=self%adam%grid%null_xyz, rho_eq=self%rho_eq, q_aux=self%q_aux, &
                                              psi=self%psi)
   else
      call compute_hybrid_sensor(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                 floor=self%numerics%hybrid_floor, jump_max=self%numerics%hybrid_jump,               &
                                 dxyz=self%adam%field%dxyz, is_null=self%adam%grid%null_xyz, q_aux=self%q_aux,       &
                                 psi=self%psi)
   endif
   if (self%hybrid_has_faces) then
      call self%adam%field%update_ghost_local(grid=self%adam%grid, maps=self%adam%maps, q=self%psi, seam_guard=.false.)
      call self%adam%field%update_ghost_mpi(grid=self%adam%grid, maps=self%adam%maps, q=self%psi, seam_guard=.false.)
   endif
   endsubroutine update_hybrid_sensor

   subroutine overwrite_hybrid_fluxes(self)
   !< Replace the WENO flux by the central one where the sensor allows it (issue #119, T2); the sensor was computed
   !< before the face kernels of the stage (`update_hybrid_sensor` in `compute_residuals_weno`, issue #186, 2.2).
   class(flume_cpu_object), intent(inout) :: self !< The equation.

   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, ngc=>self%ngc, nb=>self%blocks_number, gamma=>self%physics%gamma, &
             thr=>self%numerics%hybrid_threshold, is_null=>self%adam%grid%null_xyz)
   if (.not.is_null(1)) call overwrite_central_fluxes(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc, &
                                 blocks_number=nb, gamma=gamma, threshold=thr, faces=self%hybrid_faces, q_aux=self%q_aux, psi=self%psi, fl=self%flx_f)
   if (.not.is_null(2)) call overwrite_central_fluxes(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc, &
                                 blocks_number=nb, gamma=gamma, threshold=thr, faces=self%hybrid_faces, q_aux=self%q_aux, psi=self%psi, fl=self%fly_f)
   if (.not.(is_null(3) .or. self%physics%hevi%is_active)) &
      call overwrite_central_fluxes(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc, &
                                    blocks_number=nb, gamma=gamma, threshold=thr, faces=self%hybrid_faces, &
                                    q_aux=self%q_aux, psi=self%psi, fl=self%flz_f)
   endassociate
   endsubroutine overwrite_hybrid_fluxes

   subroutine update_wall_model_faces(self)
   !< Flag the block faces of the wall model (issue #119, T3.3), at the start and after each step, so after a regrid.
   class(flume_cpu_object), intent(inout) :: self !< The equation.

   if (.not.(self%has_wall_model .or. self%has_noslip)) return
   call self%set_wall_model_faces
   endsubroutine update_wall_model_faces

   subroutine close_noslip_fluxes(self)
   !< Zero the inviscid fluxes through no-slip wall faces but the normal momentum, before the dissipative ones are added: the wall is impermeable.
   class(flume_cpu_object), intent(inout) :: self !< The equation.

   if (.not.self%adam%grid%null_xyz(1)) call close_wall_fluxes(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=self%ni, nj=self%nj, nk=self%nk, nv=self%nv, &
        blocks_number=self%blocks_number, faces=self%ns_faces, fl=self%flx_f)
   if (.not.self%adam%grid%null_xyz(2)) call close_wall_fluxes(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=self%ni, nj=self%nj, nk=self%nk, nv=self%nv, &
        blocks_number=self%blocks_number, faces=self%ns_faces, fl=self%fly_f)
   if (.not.self%adam%grid%null_xyz(3)) call close_wall_fluxes(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=self%ni, nj=self%nj, nk=self%nk, nv=self%nv, &
        blocks_number=self%blocks_number, faces=self%ns_faces, fl=self%flz_f)
   endsubroutine close_noslip_fluxes

   subroutine ib_monitor_stage(self, q, s)
   !< Add stage s's wall and domain-face mass fluxes to the conservation monitors (#178 5.1), weighted by the stage's
   !< Butcher weight times dt: the fluxes the flux difference applies (the monitors start at the residual's entry).
   class(flume_cpu_object), intent(inout) :: self !< The equation.
   real(R8P), intent(in) :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< The stage's state.
   integer(I4P),            intent(in)    :: s    !< Runge-Kutta stage.
   real(R8P), allocatable                 :: sums(:,:)              !< Wall budget [4, solids].
   logical, allocatable                   :: on_min(:,:), on_max(:,:) !< Block faces on the domain faces.
   real(R8P)                              :: outflow, w             !< Domain outflow, stage weight times dt.

   allocate(sums(4,self%ib%solids_number))
   call silw_wall_budget(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number,         &
                         solids=self%ib%solids_number, is_null=self%adam%grid%null_xyz, dxyz=self%adam%field%dxyz, &
                         phi=self%ib%phi, flx=self%flx_f, fly=self%fly_f, flz=self%flz_f, sums=sums)
   call self%ib_domain_faces(on_min=on_min, on_max=on_max)
   call silw_domain_outflow(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number,        &
                            ns=self%ib%solids_number+1_I4P, is_null=self%adam%grid%null_xyz, dxyz=self%adam%field%dxyz,&
                            on_min=on_min, on_max=on_max, phi=self%ib%phi, flx=self%flx_f, fly=self%fly_f,             &
                            flz=self%flz_f, outflow=outflow)
   w = self%ts%stage_weight(s) * self%time%dt
   self%ib_leak = self%ib_leak + w * sums(1,:)
   self%ib_outflow = self%ib_outflow + w * outflow
   endsubroutine ib_monitor_stage

   subroutine close_silw_wall_fluxes(self)
   !< The conservative wall fluxes of the sharp closure (issue #178 3.6, E1; `adam_flume_cpu_silw_kernels`): per body
   !< the net mass and energy outflow through the faces between fluid and solid cells, summed over the ranks, removed
   !< from those faces in proportion to their flux magnitudes. Before the positivity limiter: it keeps the stage admissible (scaling a
   !< face's mass and energy fluxes apart after it emptied wall cells of the Mach 3 cylinder in its impulsive start), so
   !< the budget is exact where it leaves the wall faces alone. Only closed bodies: a solid cut by a non-periodic domain
   !< face has an open staircase, whose outflow and inflow differ even in a uniform flow (a channel wall: correcting it
   !< would break free-stream preservation); its faces are left alone, reported at the first stage. Collective (one
   !< reduction per stage, and the closure test once).
   class(flume_cpu_object), intent(inout) :: self !< The equation.
   real(R8P), allocatable                 :: sums(:,:) !< [R mass, S mass, R energy, S energy; solid].
   integer(I4P)                           :: s   !< Counter.

   if (.not.allocated(self%silw_closed)) call self%find_closed_solids
   allocate(sums(4,self%ib%solids_number))
   call silw_wall_budget(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number,         &
                         solids=self%ib%solids_number, is_null=self%adam%grid%null_xyz, dxyz=self%adam%field%dxyz, &
                         phi=self%ib%phi, flx=self%flx_f, fly=self%fly_f, flz=self%flz_f, sums=sums)
   call MPI_ALLREDUCE(MPI_IN_PLACE, sums, size(sums), MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   do s=1, self%ib%solids_number
      if (.not.self%silw_closed(s)) sums(:,s) = 0._R8P ! an open staircase: no correction
      if (sums(2,s) > 0._R8P) self%silw_defect_max = max(self%silw_defect_max, abs(sums(1,s)) / sums(2,s))
   enddo
   call silw_close_wall_fluxes(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number,   &
                               solids=self%ib%solids_number, is_null=self%adam%grid%null_xyz, phi=self%ib%phi,     &
                               sums=sums, flx=self%flx_f, fly=self%fly_f, flz=self%flz_f)
   endsubroutine close_silw_wall_fluxes

   subroutine find_closed_solids(self)
   !< The solids whose wall faces E1 corrects (#178 3.6): a solid is open when its wall reaches a non-periodic face of
   !< the domain, i.e. a fluid cell of the first interior layer along such a face has a neighbour in the solid
   !< (phi(s) > 0), on any rank (the annulus's outer solid fills the box's edges but its wall is a closed circle; a
   !< channel's walls run into the box faces). Collective; printed once.
   class(flume_cpu_object), intent(inout) :: self      !< The equation.
   logical, allocatable                   :: open_(:)  !< Open solids.
   real(R8P)                              :: tol(3)    !< Half a cell, per block.
   integer(I4P)                           :: b, i, j, k, s, d !< Counters.
   logical                                :: edge      !< The cell touches a non-periodic domain face.

   associate(g=>self%adam%grid, f=>self%adam%field, phi=>self%ib%phi)
   allocate(open_(self%ib%solids_number), source=.false.)
   do b=1, self%blocks_number
      tol = 0.5_R8P * f%dxyz(:,b) * 1.01_R8P
      do k=1, self%nk
         do j=1, self%nj
            do i=1, self%ni
               edge = .false.
               do d=1, 3
                  if (g%null_xyz(d) .or. g%is_ijk_periodic(d)) cycle
                  select case(d)
                  case(1)
                     edge = edge .or. f%x_cell(i,b) - g%domain_emin(1) < tol(1) .or. g%domain_emax(1) - f%x_cell(i,b) < tol(1)
                  case(2)
                     edge = edge .or. f%y_cell(j,b) - g%domain_emin(2) < tol(2) .or. g%domain_emax(2) - f%y_cell(j,b) < tol(2)
                  case(3)
                     edge = edge .or. f%z_cell(k,b) - g%domain_emin(3) < tol(3) .or. g%domain_emax(3) - f%z_cell(k,b) < tol(3)
                  endselect
               enddo
               if (.not.edge) cycle
               if (any(phi(1:self%ib%solids_number,i,j,k,b) > 0._R8P)) cycle ! a solid cell: not where a wall ends
               do s=1, self%ib%solids_number
                  if (phi(s,i-1,j,k,b) > 0._R8P .or. phi(s,i+1,j,k,b) > 0._R8P) open_(s) = .true.
                  if (.not.g%null_xyz(2)) then
                     if (phi(s,i,j-1,k,b) > 0._R8P .or. phi(s,i,j+1,k,b) > 0._R8P) open_(s) = .true.
                  endif
                  if (.not.g%null_xyz(3)) then
                     if (phi(s,i,j,k-1,b) > 0._R8P .or. phi(s,i,j,k+1,b) > 0._R8P) open_(s) = .true.
                  endif
               enddo
            enddo
         enddo
      enddo
   enddo
   call MPI_ALLREDUCE(MPI_IN_PLACE, open_, size(open_), MPI_LOGICAL, MPI_LOR, MPI_COMM_WORLD, mpih%error)
   self%silw_closed = .not.open_
   if (mpih%myrank == 0) then
      do s=1, self%ib%solids_number
         if (open_(s)) print '(A,I0,A)', 'sharp closure: solid ', s, ' is cut by a domain face: its wall fluxes are not '// &
                                         'corrected (silw_conservative, #178 3.6)'
      enddo
   endif
   endassociate
   endsubroutine find_closed_solids

   subroutine overwrite_wall_model_fluxes(self)
   !< The wall-face fluxes of the wall model, after every other dissipative flux (issue #119, T3.3).
   class(flume_cpu_object), intent(inout) :: self !< The equation.
   real(R8P)                              :: tref, suth, omega_mu, omega_k, mu0 !< Laws.
   logical                                :: commit !< The input filter takes this sample: the first evaluation of a step.
   real(R8P)                              :: tf(6)  !< Filter times: none for the equilibrium residual (a steady state, no history).
   real(R8P)                              :: tp(6)  !< Pressure-gradient filter times: none for the equilibrium residual.

   call self%physics%dissipation%laws(tref=tref, suth=suth, omega_mu=omega_mu, omega_k=omega_k)
   mu0 = self%physics%dissipation%mu
   commit = self%time%it /= self%wm_filter_it .and. .not.self%equilibrium_computing
   tf = merge(0._R8P, self%bc%wm_filter, self%equilibrium_computing)
   tp = merge(0._R8P, self%bc%wm_pg_filter, self%equilibrium_computing)
   if (.not.self%adam%grid%null_xyz(1)) call overwrite_wall_fluxes(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
        blocks_number=self%blocks_number, gamma=self%physics%gamma, R=self%physics%R, pr=self%physics%dissipation%prandtl, mu0=mu0, tref=tref, suth=suth, omega_mu=omega_mu, &
        faces=self%wm_faces, tw=self%bc%wall_temperature, hwm=self%bc%wm_height, sl=self%bc%wm_semilocal, &
        tf=tf, dt=self%time%dt, commit=commit, fresh=self%wm_filter_fresh, avg=self%wm_avg_x, inv=self%bc%wm_inverse, ue=self%bc%wm_edge_u, te=self%bc%wm_edge_t, pg=self%bc%wm_pressure, yp=self%bc%wm_ypg, cv=self%bc%wm_conv, rsf=self%bc%wm_rstress, tsf=self%bc%wm_ftau, vc=self%bc%wm_vcoupling, tp=tp, is_null=self%adam%grid%null_xyz, dxyz=self%adam%field%dxyz, q_aux=self%q_aux, fl=self%flx_f)
   if (.not.self%adam%grid%null_xyz(2)) call overwrite_wall_fluxes(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
        blocks_number=self%blocks_number, gamma=self%physics%gamma, R=self%physics%R, pr=self%physics%dissipation%prandtl, mu0=mu0, tref=tref, suth=suth, omega_mu=omega_mu, &
        faces=self%wm_faces, tw=self%bc%wall_temperature, hwm=self%bc%wm_height, sl=self%bc%wm_semilocal, &
        tf=tf, dt=self%time%dt, commit=commit, fresh=self%wm_filter_fresh, avg=self%wm_avg_y, inv=self%bc%wm_inverse, ue=self%bc%wm_edge_u, te=self%bc%wm_edge_t, pg=self%bc%wm_pressure, yp=self%bc%wm_ypg, cv=self%bc%wm_conv, rsf=self%bc%wm_rstress, tsf=self%bc%wm_ftau, vc=self%bc%wm_vcoupling, tp=tp, is_null=self%adam%grid%null_xyz, dxyz=self%adam%field%dxyz, q_aux=self%q_aux, fl=self%fly_f)
   if (.not.self%adam%grid%null_xyz(3)) call overwrite_wall_fluxes(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
        blocks_number=self%blocks_number, gamma=self%physics%gamma, R=self%physics%R, pr=self%physics%dissipation%prandtl, mu0=mu0, tref=tref, suth=suth, omega_mu=omega_mu, &
        faces=self%wm_faces, tw=self%bc%wall_temperature, hwm=self%bc%wm_height, sl=self%bc%wm_semilocal, &
        tf=tf, dt=self%time%dt, commit=commit, fresh=self%wm_filter_fresh, avg=self%wm_avg_z, inv=self%bc%wm_inverse, ue=self%bc%wm_edge_u, te=self%bc%wm_edge_t, pg=self%bc%wm_pressure, yp=self%bc%wm_ypg, cv=self%bc%wm_conv, rsf=self%bc%wm_rstress, tsf=self%bc%wm_ftau, vc=self%bc%wm_vcoupling, tp=tp, is_null=self%adam%grid%null_xyz, dxyz=self%adam%field%dxyz, q_aux=self%q_aux, fl=self%flz_f)
   if (commit) then
      self%wm_filter_it = self%time%it
      self%wm_filter_fresh = .false.
   endif
   endsubroutine overwrite_wall_model_fluxes

   subroutine update_hybrid_faces(self)
   !< Flag the block faces for the sensor (issue #119, T2.4), at the start and after each step, so after any regrid.
   class(flume_cpu_object), intent(inout) :: self !< The equation.

   if (.not.self%numerics%is_hybrid) return
   call self%set_hybrid_faces
   endsubroutine update_hybrid_faces

   subroutine compute_mu_t(self)
   !< Compute the eddy viscosity from the auxiliary variables, ghost cells included in them (issue #119, T1): the kernel of the
   !< model is selected here, never inside the loops.
   class(flume_cpu_object), intent(inout) :: self !< The equation.
   integer(I4P)                           :: d    !< Direction counter.
   integer(I4P)                           :: e(3) !< Unit step along `d`.
   real(R8P)                              :: tref, suth, omega_mu, omega_k !< Viscosity and conductivity laws.

   if (.not.self%turbulence%is_active) then ! the wall model's eddy viscosity alone (#119): it raises a zero field
      self%mu_t = 0._R8P
   else
   select case(self%turbulence%model)
   case(SGS_VREMAN_MODEL)
      call compute_mu_t_vreman(ir=IA_R, iu=IA_U, ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
            blocks_number=self%blocks_number, &
                 c=self%turbulence%constant, dxyz=self%adam%field%dxyz, is_null=self%adam%grid%null_xyz, q_aux=self%q_aux, &
                       mu_t=self%mu_t)
   case(SGS_WALE_MODEL)
      call compute_mu_t_wale(ir=IA_R, iu=IA_U, ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
            blocks_number=self%blocks_number, &
                 c=self%turbulence%constant, dxyz=self%adam%field%dxyz, is_null=self%adam%grid%null_xyz, q_aux=self%q_aux, &
                       mu_t=self%mu_t)
   case(SGS_SIGMA_MODEL)
      call compute_mu_t_sigma(ir=IA_R, iu=IA_U, ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
            blocks_number=self%blocks_number, &
                 c=self%turbulence%constant, dxyz=self%adam%field%dxyz, is_null=self%adam%grid%null_xyz, q_aux=self%q_aux, &
                       mu_t=self%mu_t)
   endselect
   ! issue #119, T2.6: no model on flagged cells, so not on every WENO face (next to a flagged cell, on a skin); callers outside the flux path need
   ! the sensor of this state too
   if (self%numerics%is_hybrid) then
      call self%update_hybrid_sensor
      call mask_mu_t(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                     threshold=self%numerics%hybrid_threshold, is_null=self%adam%grid%null_xyz, psi=self%psi, mu_t=self%mu_t)
   endif
   endif
   ! issue #119: the wall model's eddy viscosity below h, after the hybrid mask (a drained wall cell is often flagged, and it is the one that needs it)
   if (self%has_wm_viscosity) then
      call self%physics%dissipation%laws(tref=tref, suth=suth, omega_mu=omega_mu, omega_k=omega_k)
      do d=1, 3
         if (self%adam%grid%null_xyz(d)) cycle
         e = 0_I4P ; e(d) = 1_I4P
         call add_wall_mu_t(d=d, di=e(1), dj=e(2), dk=e(3), ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                            gamma=self%physics%gamma, R=self%physics%R, pr=self%physics%dissipation%prandtl, mu0=self%physics%dissipation%mu,     &
                            tref=tref, suth=suth, omega_mu=omega_mu, faces=self%wm_faces,                                                                    &
                            ev=self%bc%wm_viscosity .and. self%bc%wall_modelled, tw=self%bc%wall_temperature, hwm=self%bc%wm_height,                &
                            sl=self%bc%wm_semilocal, inv=self%bc%wm_inverse, ue=self%bc%wm_edge_u, te=self%bc%wm_edge_t,                           &
                            is_null=self%adam%grid%null_xyz, dxyz=self%adam%field%dxyz, q_aux=self%q_aux, mu_t=self%mu_t)
      enddo
   endif
   endsubroutine compute_mu_t

   subroutine update_sgs_lambda(self, realm)
   !< Update the local time step limit of the eddy viscosity from the committed state (issue #119, T1): `compute_local_dt_forest`
   !< cannot refresh the ghost cells, and adds this limit to its own, which over-estimates the sum of the two per cell.
   class(flume_cpu_object), intent(inout)                   :: self     !< The equation.
   type(realm_pointer),     intent(inout), optional, target :: realm(:) !< Sibling realms.

   if (.not.(self%turbulence%is_active .or. self%has_wm_viscosity)) return
   call self%update_ghost(q=self%q)
   if (present(realm)) call seam_fill_all(self=self, realm=realm)
   call self%compute_q_aux(q=self%q)
   call self%compute_mu_t
   call compute_lambda_sgs(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number,                  &
                           factor=max(4._R8P / 3._R8P, self%physics%gamma / self%turbulence%prandtl_t), &
                                 dxyz=self%adam%field%dxyz, &
                           is_null=self%adam%grid%null_xyz, q_aux=self%q_aux, mu_t=self%mu_t, lambda_sgs=self%sgs_lambda)
   ! the largest of all ranks: the cell maxima of the two limits lie in different cells, and their sum must not depend on the partition
   call MPI_ALLREDUCE(MPI_IN_PLACE, self%sgs_lambda, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)
   endsubroutine update_sgs_lambda

   subroutine compute_turbulence_history(self, realm)
   !< Compute and save the turbulence history of the committed state on its cadence (issue #119, T0.1): the ghost cells are
   !< refreshed first and, with sibling realms, the inter-realm seam ghosts are refilled from the peers, as for the div(B)
   !< history; the auxiliary variables are recomputed from them.
   class(flume_cpu_object), intent(inout)                   :: self         !< The equation.
   type(realm_pointer),     intent(inout), optional, target :: realm(:)     !< Sibling realms.
   real(R8P)                                                :: integrals(7) !< Integrals (K, Z, eps_s, eps_d, eps, pd, eps_sgs).
   integer(I4P)                                             :: n            !< Columns.
   real(R8P)                                                :: tref, suth   !< Reference temperature, Sutherland constant (0: power law).
   real(R8P)                                                :: omega_mu     !< Exponent of the law.
   real(R8P)                                                :: omega_k      !< Conductivity exponent (unused).
   real(R8P)                                                :: factors(7)   !< Output factors of the columns.

   if (.not.self%time%is_to_save(cadence=self%diagnostics%turbulence_history_save)) return
   if (self%ngc < 2_I4P) call mpih%error_stop(msg=': the turbulence history stencil needs 2 ghost cells')
   call self%update_ghost(q=self%q)
   if (present(realm)) call seam_fill_all(self=self, realm=realm)
   call self%compute_q_aux(q=self%q)
   call self%physics%dissipation%laws(tref=tref, suth=suth, omega_mu=omega_mu, omega_k=omega_k)
   call compute_turbulence_integrals(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                    mu0=self%physics%dissipation%mu, tref=tref, suth=suth, omega_mu=omega_mu, &
                                    dxyz=self%adam%field%dxyz, is_null=self%adam%grid%null_xyz, q_aux=self%q_aux, &
                                    integrals=integrals(1:6))
   n = 6_I4P
   if (self%turbulence%is_active) then
      n = 7_I4P
      call self%compute_mu_t
      call compute_sgs_dissipation(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
            dxyz=self%adam%field%dxyz, &
                                   is_null=self%adam%grid%null_xyz, q_aux=self%q_aux, mu_t=self%mu_t, eps=integrals(7))
   endif
   call MPI_ALLREDUCE(MPI_IN_PLACE, integrals, n, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   factors = self%units%turbulence_output()
   call self%diagnostics%save_turbulence_row(it=self%time%it, time=self%time%time*self%units%time_output(), &
                                             integrals=integrals(1:n)*factors(1:n))
   endsubroutine compute_turbulence_history

   subroutine compute_polar_diagnostics(self, realm)
   !< Compute and stream in-situ polar azimuthal FFT, dual-frame phase speeds, Ertel PV, and Lorenz energy-budget CSVs
   !< on `[polar_diagnostics] save_frequency` cadence (#186, 4.1).
   class(flume_cpu_object), intent(inout)                   :: self     !< The equation.
   type(realm_pointer),     intent(inout), optional, target :: realm(:) !< Sibling realms.
   real(R8P), allocatable                                   :: ring_q(:,:,:,:), spec(:,:,:,:,:), zmean(:,:,:), eddy(:,:,:)
   integer(I4P)                                             :: n_spec, n_zm, n_ed

   if (.not.self%polar_diag%is_active) return
   if (.not.self%time%is_to_save(cadence=self%polar_diag%save_frequency)) return
   call self%update_ghost(q=self%q)
   if (present(realm)) call seam_fill_all(self=self, realm=realm)
   associate(pd=>self%polar_diag, p=>self%physics%planetary, f=>self%adam%field)
   if (pd%mapped_build /= self%adam%maps%ghost_maps_build) then
      call pd%rebuild_ring_map(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                               dxyz=f%dxyz, x_cell=f%x_cell, y_cell=f%y_cell, z_cell=f%z_cell,                     &
                               ghost_maps_build=self%adam%maps%ghost_maps_build)
   endif
   allocate(ring_q(POLAR_NSAMP, pd%n_theta, pd%nr_bins, pd%nz_bins),         &
            spec(2, POLAR_NFLD, 0:pd%m_max, pd%nr_bins, pd%nz_bins),         &
            zmean(POLAR_NZM, pd%nr_bins, pd%nz_bins),                        &
            eddy(POLAR_NEDDY, pd%nr_bins, pd%nz_bins))
   call polar_diag_sample_rings_cpu(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, n_theta=pd%n_theta,            &
                                    nr_bins=pd%nr_bins, nz_bins=pd%nz_bins, is_2d=pd%is_2d, is_rsw=pd%is_rsw,        &
                                    is_conformal=p%is_conformal, hemisphere_sign=p%hemisphere_sign,                  &
                                    gamma=self%physics%gamma, R_gas=self%physics%R, p_ref=pd%p_ref,                  &
                                    x0=p%x0, y0=p%y0, inv_rmax2=p%inv_rmax2, two_omega_sgn=p%two_omega_sgn,          &
                                    cm=p%cm, cdm=p%cdm, cs=p%cs, dxyz=f%dxyz, x_cell=f%x_cell, y_cell=f%y_cell,      &
                                    z_cell=f%z_cell, ring_blk=pd%ring_blk, x_pt=pd%x_pt, y_pt=pd%y_pt,               &
                                    ct_pt=pd%ct_pt, st_pt=pd%st_pt, z_lev=pd%z_lev, q=self%q, ring_q=ring_q)
   call polar_diag_dft_cpu(n_theta=pd%n_theta, nr_bins=pd%nr_bins, nz_bins=pd%nz_bins, m_max=pd%m_max,               &
                           cos_tab=pd%cos_tab, sin_tab=pd%sin_tab, ring_q=ring_q, spec=spec, zmean=zmean)
   n_spec = 2_I4P * POLAR_NFLD * (pd%m_max + 1_I4P) * pd%nr_bins * pd%nz_bins
   n_zm   = POLAR_NZM * pd%nr_bins * pd%nz_bins
   n_ed   = POLAR_NEDDY * pd%nr_bins * pd%nz_bins
   call MPI_ALLREDUCE(MPI_IN_PLACE, spec,  n_spec, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call MPI_ALLREDUCE(MPI_IN_PLACE, zmean, n_zm,   MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call polar_diag_finalize_zmean(nr_bins=pd%nr_bins, nz_bins=pd%nz_bins, zmean=zmean)
   call polar_diag_eddy_cpu(n_theta=pd%n_theta, nr_bins=pd%nr_bins, nz_bins=pd%nz_bins, ring_blk=pd%ring_blk,        &
                            ring_q=ring_q, zmean=zmean, eddy=eddy)
   call MPI_ALLREDUCE(MPI_IN_PLACE, eddy, n_ed, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call pd%process_and_write(it=self%time%it, time=self%time%time, gz_code=self%physics%gravity%g_uniform(3),        &
                             units=self%units, spec_global=spec, zmean_global=zmean, eddy_global=eddy)
   deallocate(ring_q, spec, zmean, eddy)
   endassociate
   endsubroutine compute_polar_diagnostics

   subroutine compute_divb_history(self, realm)
   !< Compute and save the div(B) norms of the committed state on the diagnostics cadence (issue #41, D-10); a no-op
   !< for Euler. The ghost cells are refreshed first and, with sibling realms, the inter-realm seam ghosts are refilled
   !< from the peers (`update_ghost` does not fill them, issue #31): the stencils of the seam-local cells read them.
   class(flume_cpu_object), intent(inout)                   :: self     !< The equation.
   type(realm_pointer),     intent(inout), optional, target :: realm(:) !< Sibling realms.
   real(R8P)                                                :: norms(8) !< Norms of this rank (4-8: D_flux, #68 A2).

   if (is_hydrodynamic(self%physics%model)) return
   if (.not.self%time%is_to_save(cadence=self%diagnostics%conservation_history_save)) return
   call self%update_ghost(q=self%q)
   if (present(realm)) call seam_fill_all(self=self, realm=realm) ! local and cross-rank seam rows (issue #40)
   call self%set_divb_seam
   associate(hs=>self%fdv_half_stencils(1))
   if (hs > self%ngc) call mpih%error_stop(msg=': the div(B) stencil ([fdv].(fdv_order)) exceeds the ghost cells')
   select case(self%physics%model)
   case(MODEL_MHD)
      call compute_divb_norms_mhd(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                  hs=hs, band=self%ngc, dxyz=self%adam%field%dxyz, is_null=self%adam%grid%null_xyz,  &
                                  seam=self%divb_seam, q=self%q, divb_max=norms(1), divb_l1=norms(2),                &
                                  divb_seam_max=norms(3))
   case(MODEL_MHD_ISO) ! issue #100, P5
      call compute_divb_norms_mhd_iso(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                  hs=hs, band=self%ngc, dxyz=self%adam%field%dxyz, is_null=self%adam%grid%null_xyz,  &
                                  seam=self%divb_seam, q=self%q, divb_max=norms(1), divb_l1=norms(2),                &
                                  divb_seam_max=norms(3))
   case(MODEL_MHD_BARO) ! issue #100, P5
      call compute_divb_norms_mhd_baro(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                  hs=hs, band=self%ngc, dxyz=self%adam%field%dxyz, is_null=self%adam%grid%null_xyz,  &
                                  seam=self%divb_seam, q=self%q, divb_max=norms(1), divb_l1=norms(2),                &
                                  divb_seam_max=norms(3))
   case(MODEL_MHD_GLM)
      call compute_divb_norms_mhd_glm(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                             &
                                      blocks_number=self%blocks_number, hs=hs, band=self%ngc,                       &
                                      dxyz=self%adam%field%dxyz, is_null=self%adam%grid%null_xyz, seam=self%divb_seam, &
                                      q=self%q, divb_max=norms(1), divb_l1=norms(2), divb_seam_max=norms(3))
   case(MODEL_MHD_GLM_ISO) ! issue #100, P5
      call compute_divb_norms_mhd_glm_iso(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                             &
                                      blocks_number=self%blocks_number, hs=hs, band=self%ngc,                       &
                                      dxyz=self%adam%field%dxyz, is_null=self%adam%grid%null_xyz, seam=self%divb_seam, &
                                      q=self%q, divb_max=norms(1), divb_l1=norms(2), divb_seam_max=norms(3))
   case(MODEL_MHD_GLM_BARO) ! issue #100, P5
      call compute_divb_norms_mhd_glm_baro(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                             &
                                      blocks_number=self%blocks_number, hs=hs, band=self%ngc,                       &
                                      dxyz=self%adam%field%dxyz, is_null=self%adam%grid%null_xyz, seam=self%divb_seam, &
                                      q=self%q, divb_max=norms(1), divb_l1=norms(2), divb_seam_max=norms(3))
   case(MODEL_MHD_EGLM)
      call compute_divb_norms_mhd_eglm(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                             &
                                      blocks_number=self%blocks_number, hs=hs, band=self%ngc,                       &
                                      dxyz=self%adam%field%dxyz, is_null=self%adam%grid%null_xyz, seam=self%divb_seam, &
                                      q=self%q, divb_max=norms(1), divb_l1=norms(2), divb_seam_max=norms(3))
   case default
      call mpih%error_stop(msg=': no CPU kernels for physical model "'//self%physics%physical_model//'"')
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
   !< Compute the D_flux norms of the committed state (issue #68 A2): `max|D_flux|`, `sum |D_flux| dV`, the seam-local
   !< maximum, `max h|D_flux|` (h the smallest active spacing of the block) and `max|B|`.
   !<
   !< D_flux is the divergence the cleaning acts on: that of the interface normal field `B_n = F_psi / s` of the scheme's
   !< own psi face fluxes (`s = c_h^2` with GLM, `c_h` with EGLM), not the centred divergence of the cell values. One
   !< residual evaluation of the committed state gives the face fluxes: the state is copied into the stepper's first
   !< register, scratch between steps (the residual applies the floors and the immersed-boundary extrapolation to its
   !< argument), and the residual goes into the second (#132 rule 3: every Runge-Kutta form has at least two). Its seam face fluxes are accumulated, with weight 1, into the realm's copy of the
   !< forest's flux register and completed across the ranks; at the coarse side of an intra-realm 2:1 seam the coarse
   !< face flux is then replaced by the fine one, as the reflux does at the end of the step, so the sum of D_flux dV
   !< over a composite region is the flux of B_n through its boundary. An inter-realm seam keeps each side's own flux
   !< (its fine side belongs to another realm, whose residual is not evaluated here). The caller has refreshed the
   !< ghost cells of `q`.
   class(flume_cpu_object), intent(inout) :: self                    !< The equation.
   real(R8P),               intent(out)   :: norms(5)                !< The five norms of this rank.
   real(R8P), allocatable                 :: corr(:,:,:,:)           !< Reflux correction of the psi flux divergence.
   real(R8P)                              :: scale                   !< psi flux per unit B_n (c_h^2 or c_h).
   real(R8P)                              :: w(3)                    !< Direction weights: 1 active, 0 null.
   real(R8P)                              :: div                     !< psi flux divergence of one cell.
   real(R8P)                              :: dflux                   !< |D_flux| of one cell.
   real(R8P)                              :: h                       !< Smallest active spacing of a block.
   logical                                :: is_seam                 !< Seam-local cell.
   integer(I4P)                           :: f, c, axis, sgn         !< Register face, skin cell, face axis and side.
   integer(I4P)                           :: b, i, j, k              !< Counters.
   real(R8P), pointer                     :: q_s(:,:,:,:,:)          !< Copy of the committed state (scratch register).
   real(R8P), pointer                     :: dq_s(:,:,:,:,:)         !< Its residual (scratch register).

   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, nb=>self%blocks_number, dxyz=>self%adam%field%dxyz, &
             is_null=>self%adam%grid%null_xyz, reg=>self%flux_register_copy, band=>self%ngc)
   q_s => self%ts%scratch(1_I4P) ! the stepper's registers are scratch between steps (#132 rule 3)
   dq_s => self%ts%scratch(2_I4P)
   q_s(:,:,:,:,1:nb) = self%q(:,:,:,:,1:nb)
   call reg%reset
   call self%compute_residuals(q=q_s, dq=dq_s, flux_register=reg)
   if (self%numerics%reflux .and. reg%nfaces > 0_I4P) then
      call self%accumulate_seam_fluxes(s=1_I4P, flux_register=reg, weight=1._R8P)
      if (self%numerics%reflux_policy == REFLUX_POLICY_TROUBLED) call self%flag_troubled_seam_cells(flux_register=reg)
      call reg%reduce_fine_sums
   endif
   allocate(corr(ni,nj,nk,nb))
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
            corr(i,j,k,face%coarse_block) = corr(i,j,k,face%coarse_block) + real(sgn, R8P) / dxyz(axis,face%coarse_block) &
                                            * (face%F_coarse(IQ_PSI,c,1) - face%F_fine_sum(IQ_PSI,c,1))
         enddo
         endassociate
      enddo
   endif
   scale = merge(self%physics%mhd%glm_ch**2, self%physics%mhd%glm_ch, has_mixed_glm(self%physics%model))
   w = merge(0._R8P, 1._R8P, is_null)
   norms = 0._R8P
   do b=1, nb
      h = minval(dxyz(:,b), mask=.not.is_null)
      do k=1, nk
         do j=1, nj
            do i=1, ni
               div = w(1) * (self%flx_f(IQ_PSI,i,j,k,b) - self%flx_f(IQ_PSI,i-1,j,k,b)) / dxyz(1,b) + &
                     w(2) * (self%fly_f(IQ_PSI,i,j,k,b) - self%fly_f(IQ_PSI,i,j-1,k,b)) / dxyz(2,b) + &
                     w(3) * (self%flz_f(IQ_PSI,i,j,k,b) - self%flz_f(IQ_PSI,i,j,k-1,b)) / dxyz(3,b)
               dflux = abs(div - corr(i,j,k,b)) / scale
               norms(1) = max(norms(1), dflux)
               norms(2) = norms(2) + dflux * dxyz(1,b) * dxyz(2,b) * dxyz(3,b)
               is_seam = (self%divb_seam(b,1) /= 0_I4P .and. i <= band) .or.                                         &
                         (self%divb_seam(b,2) /= 0_I4P .and. i > ni - band) .or.                                    &
                         (self%divb_seam(b,3) /= 0_I4P .and. j <= band) .or.                                         &
                         (self%divb_seam(b,4) /= 0_I4P .and. j > nj - band) .or.                                    &
                         (self%divb_seam(b,5) /= 0_I4P .and. k <= band) .or.                                         &
                         (self%divb_seam(b,6) /= 0_I4P .and. k > nk - band)
               if (is_seam) norms(3) = max(norms(3), dflux)
               norms(4) = max(norms(4), h * dflux)
               norms(5) = max(norms(5), norm2(self%q(IQ_BX:IQ_BZ,i,j,k,b)))
            enddo
         enddo
      enddo
   enddo
   endassociate
   endsubroutine compute_dflux_norms

   subroutine compute_q_aux(self, q)
   !< Compute the auxiliary variables on every cell, ghost cells included.
   class(flume_cpu_object), intent(inout) :: self              !< The equation.
   real(R8P),               intent(in)    :: q(1:,         &
                                               1-self%ngc:,&
                                               1-self%ngc:,&
                                               1-self%ngc:,&
                                               1:)             !< Conservative variables.

   select case(self%physics%model)
   case(MODEL_EULER)
      call compute_q_aux_euler(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                               gamma=self%physics%gamma, R=self%physics%R, q=q, q_aux=self%q_aux)
   case(MODEL_EULER_ISO)
      call compute_q_aux_euler_iso(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                   gamma=self%physics%eos_arg, R=self%physics%R, q=q, q_aux=self%q_aux)
      if (self%physics%passive_scalars > 0_I4P) &
         call compute_inert_scalars_aux(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                        blocks_number=self%blocks_number, q=q, q_aux=self%q_aux)
   case(MODEL_EULER_BARO) ! issue #100, P3
      call compute_q_aux_euler_baro(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                   gamma=self%physics%eos_arg, R=self%physics%R, q=q, q_aux=self%q_aux)
      if (self%physics%passive_scalars > 0_I4P) &
         call compute_inert_scalars_aux(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                                        blocks_number=self%blocks_number, q=q, q_aux=self%q_aux)
   case(MODEL_EULER_PS)
      call compute_q_aux_euler_ps(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                               gamma=self%physics%gamma, R=self%physics%R, q=q, q_aux=self%q_aux)
   case(MODEL_EULER_DE_PS)
      call compute_q_aux_euler_de_ps(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                               gamma=self%physics%gamma, R=self%physics%R, q=q, q_aux=self%q_aux)
   case(MODEL_EULER_DE)
      call compute_q_aux_euler_de(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                               gamma=self%physics%gamma, R=self%physics%R, q=q, q_aux=self%q_aux)
   case(MODEL_MHD)
      call compute_q_aux_mhd(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                             gamma=self%physics%gamma, R=self%physics%R, q=q, q_aux=self%q_aux)
   case(MODEL_MHD_ISO) ! issue #100, P5
      call compute_q_aux_mhd_iso(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                             gamma=self%physics%eos_arg, R=self%physics%R, q=q, q_aux=self%q_aux)
   case(MODEL_MHD_BARO) ! issue #100, P5
      call compute_q_aux_mhd_baro(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                             gamma=self%physics%eos_arg, R=self%physics%R, q=q, q_aux=self%q_aux)
   case(MODEL_MHD_GLM)
      call compute_q_aux_mhd_glm(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                 gamma=self%physics%gamma, R=self%physics%R, q=q, q_aux=self%q_aux)
   case(MODEL_MHD_GLM_ISO) ! issue #100, P5
      call compute_q_aux_mhd_glm_iso(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                 gamma=self%physics%eos_arg, R=self%physics%R, q=q, q_aux=self%q_aux)
   case(MODEL_MHD_GLM_BARO) ! issue #100, P5
      call compute_q_aux_mhd_glm_baro(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                 gamma=self%physics%eos_arg, R=self%physics%R, q=q, q_aux=self%q_aux)
   case(MODEL_MHD_EGLM)
      call compute_q_aux_mhd_eglm(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                 gamma=self%physics%gamma, R=self%physics%R, q=q, q_aux=self%q_aux)
   case default
      call mpih%error_stop(msg=': no CPU kernels for physical model "'//self%physics%physical_model//'"')
   endselect
   endsubroutine compute_q_aux

   subroutine initialize_flume(self, filename, realms_number)
   !< Initialize the CPU backend: MPI, memory budget, common data, CPU data, dispatch.
   class(flume_cpu_object), intent(inout)        :: self           !< The equation.
   character(*),            intent(in)           :: filename       !< Input file name.
   integer(I4P),            intent(in), optional :: realms_number  !< Realm count; divides the per-process budget.
   integer(I4P)                                  :: realms_number_ !< Realm count, local variable.

   realms_number_ = 1_I4P ; if (present(realms_number)) realms_number_ = max(1_I4P, realms_number)
   call self%flume_common_object%initialize(filename=filename, memory_avail=host_memory_avail()*self%memory_share, &
                                            verbose=.true.)
   if (self%numerics%is_hybrid) then
      allocate(self%psi(1:1,1-self%ngc:self%ni+self%ngc,1-self%ngc:self%nj+self%ngc,1-self%ngc:self%nk+self%ngc,1:self%nb))
      self%psi = 0._R8P
   endif
   if (self%turbulence%is_active .or. self%has_wm_viscosity) then
      allocate(self%mu_t(1-self%ngc:self%ni+self%ngc,1-self%ngc:self%nj+self%ngc,1-self%ngc:self%nk+self%ngc,1:self%nb))
      self%mu_t = 0._R8P
   endif
   if (realms_number_ > 1_I4P .and. self%units%is_active) &
      call mpih%error_stop(msg=': [reference] is not supported on multi-realm runs (each realm converts its own '// &
                               'input and nothing yet checks that the realms share the references)')
   if (realms_number_ > 1_I4P .and. self%numerics%positivity_limiter == POSITIVITY_LIMITER_CELL) &
      call mpih%error_stop(msg=': [numerics].(positivity_limiter)=cell is not supported on multi-realm runs (the '// &
                               'inter-realm seam faces carry no limiting factor)')
   if (realms_number_ > 1_I4P .and. self%is_equilibrium_balanced()) &
      call mpih%error_stop(msg=': well-balanced equilibrium ([gravity] or [planetary]) is not supported on '// &
                               'multi-realm runs (the equilibrium residual would need peer realms at the seams)')
   if (realms_number_ > 1_I4P .and. self%physics%planetary%is_active) &
      call mpih%error_stop(msg=': [planetary] is not supported on multi-realm runs (issue #186)')
   if (realms_number_ > 1_I4P .and. self%physics%gravity%self_gravity) &
      call mpih%error_stop(msg=': [gravity].(self_gravity) is not supported on multi-realm runs (each realm would '// &
                               'solve its own Poisson equation; issue #81)')
   if (realms_number_ > 1_I4P .and. self%numerics%reflux_cadence == REFLUX_CADENCE_STAGE) &
      call mpih%error_stop(msg=': [numerics].(reflux_cadence) = stage is not supported on multi-realm runs (the '// &
                               'per-stage reflux corrects intra-realm 2:1 faces only; issue #81)')
   call self%allocate_cpu
   select case(self%numerics%scheme_space)
   case(SCHEME_SPACE_WENO)
      self%compute_residuals => compute_residuals_weno
   case(SCHEME_SPACE_WENO_RIEMANN)
      self%compute_residuals => compute_residuals_riemann
   case default
      call mpih%error_stop(msg=': no CPU space operator for scheme_space "'//self%numerics%scheme_space//'"')
   endselect
   ! the stepper's form picks the integrator (#134 D4; IMEX first: #186 3.3)
   if (self%ts%is_imex()) then
      self%integrate => integrate_rk_imex
   elseif (self%ts%is_two_register()) then
      self%integrate => integrate_rk_ls
   elseif (self%ts%is_butcher()) then
      self%integrate => integrate_rk_ssp
   else
      call mpih%error_stop(msg=': no CPU time integrator for [runge_kutta].(scheme) "'//trim(self%ts%scheme)//'"')
   endif
   endsubroutine initialize_flume

   subroutine limit_positivity(self, q, flux_register, s)
   !< Apply the positivity limiter to the face fluxes of the stage (issue #47, D-9): the cell factors of the model's
   !< kernel, their ghost exchange (intra-realm copies and MPI only: a ghost the exchange does not fill, at a physical
   !< boundary, keeps the factor 1 it was allocated with, so the face takes the interior cell's factor), the blending of
   !< the active directions. The limited faces and the cells with an inadmissible backbone are reduced over the ranks and
   !< logged. The forward-Euler step of the limiter is the stage's, `stage_euler_fraction(s) dt` (SELAH; `set_limiter_dt`,
   !< #134 D4): the largest step of the stage's residual in the Shu-Osher form of the scheme.
   !<
   !< With 2:1 AMR seams (an intra-realm face in the forest's register) the seam flux is synchronised at this stage
   !< (issue #50, D1; `adam_flume_seam_sync_object`): the fine seam faces take the coarse donor state as backbone outer
   !< state, the coarse seam cells' factors use the means of the fine fluxes, and both sides of a seam face blend with
   !< `theta_s = min(Lambda_C, min Lambda_f)`, so the coarse flux is the mean of the fine ones and every cell stays in its
   !< corner box; the end-of-step reflux then corrects round-off only.
   class(flume_cpu_object),     intent(inout)           :: self          !< The equation.
   real(R8P),                   intent(in)              :: q(1:,         &
                                                             1-self%ngc:,&
                                                             1-self%ngc:,&
                                                             1-self%ngc:,&
                                                             1:)         !< Conservative variables of the stage.
   class(flux_register_object), intent(in),    optional :: flux_register !< Forest's flux register.
   integer(I4P),                intent(in),    optional :: s             !< Stage (absent: the step dt).
   integer(I4P)                                         :: counts(5)     !< Inadmissible backbones, limited faces per
                                                                         !< direction, cells with a non-finite flux.
   integer(I4P), allocatable                            :: ridx(:,:)     !< Register index when the map is unallocated.
   logical                                              :: seam          !< The stage synchronises seam faces.
   integer(I4P)                                         :: d             !< Counter.

   call self%set_limiter_dt(s=s)
   counts = 0_I4P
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
   if (seam) call self%seam_sync_fluxes(q=q)
   ! the EOS parameter: c0^2 for the isothermal gas (issue #100), gamma otherwise
   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, ngc=>self%ngc, nb=>self%blocks_number,                    &
             gamma=>self%physics%eos_arg,        &
             ch=>self%physics%mhd%glm_ch, is_null=>self%adam%grid%null_xyz, dt=>self%limiter_dt, hs=>self%weno%S,    &
             dxyz=>self%adam%field%dxyz, g=>self%physics%gravity%g_uniform,                                      &
             has_phi=>self%physics%gravity%has_potential)
   select case(self%physics%model)
   case(MODEL_EULER)
      if (self%ib%solids_number > 0_I4P .and. self%ib%closure == 'silw') then ! solid cells not limited (#178 3.2, D5)
         call compute_positivity_factors_euler(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch,         &
                                               damping=0._R8P, hs=hs, dt=dt, g=g, has_phi=has_phi, phi=self%phi_grav,     &
                                               dxyz=dxyz, is_null=is_null, q=q,                                           &
                                               q_aux=self%q_aux, flx=self%flx_f, fly=self%fly_f, flz=self%flz_f,          &
                                               gc=self%gcor, lam=self%lam, bad=counts(1), nonfinite=counts(5),            &
                                               ib_phi=self%ib%phi)
      else
         call compute_positivity_factors_euler(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch,         &
                                               damping=0._R8P, hs=hs, dt=dt, g=g, has_phi=has_phi, phi=self%phi_grav,     &
                                               dxyz=dxyz, is_null=is_null, q=q,                                           &
                                               q_aux=self%q_aux, flx=self%flx_f, fly=self%fly_f, flz=self%flz_f,          &
                                               gc=self%gcor, lam=self%lam, bad=counts(1), nonfinite=counts(5))
      endif
   case(MODEL_EULER_PS)
      call compute_positivity_factors_euler_ps(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch,         &
                                            damping=0._R8P, hs=hs, dt=dt, g=g, has_phi=has_phi, phi=self%phi_grav,     &
                                            dxyz=dxyz, is_null=is_null, q=q,                                           &
                                            q_aux=self%q_aux, flx=self%flx_f, fly=self%fly_f, flz=self%flz_f,          &
                                            gc=self%gcor, lam=self%lam, bad=counts(1), nonfinite=counts(5))
   case(MODEL_EULER_DE_PS)
      call compute_positivity_factors_euler_de_ps(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch,         &
                                            damping=0._R8P, hs=hs, dt=dt, g=g, has_phi=has_phi, phi=self%phi_grav,     &
                                            dxyz=dxyz, is_null=is_null, q=q,                                           &
                                            q_aux=self%q_aux, flx=self%flx_f, fly=self%fly_f, flz=self%flz_f,          &
                                            gc=self%gcor, lam=self%lam, bad=counts(1), nonfinite=counts(5))
   case(MODEL_EULER_DE)
      call compute_positivity_factors_euler_de(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch,         &
                                            damping=0._R8P, hs=hs, dt=dt, g=g, has_phi=has_phi, phi=self%phi_grav,     &
                                            dxyz=dxyz, is_null=is_null, q=q,                                           &
                                            q_aux=self%q_aux, flx=self%flx_f, fly=self%fly_f, flz=self%flz_f,          &
                                            gc=self%gcor, lam=self%lam, bad=counts(1), nonfinite=counts(5))
   case(MODEL_EULER_ISO) ! issue #100, P4: the density-only limiter (internal_energy = rho)
      call compute_positivity_factors_euler_iso(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch,         &
                                            damping=0._R8P, hs=hs, dt=dt, g=g, has_phi=has_phi, phi=self%phi_grav,     &
                                            dxyz=dxyz, is_null=is_null, q=q,                                           &
                                            q_aux=self%q_aux, flx=self%flx_f, fly=self%fly_f, flz=self%flz_f,          &
                                            gc=self%gcor, lam=self%lam, bad=counts(1), nonfinite=counts(5))
   case(MODEL_EULER_BARO) ! issue #100, P4: the density-only limiter (internal_energy = rho)
      call compute_positivity_factors_euler_baro(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch,         &
                                            damping=0._R8P, hs=hs, dt=dt, g=g, has_phi=has_phi, phi=self%phi_grav,     &
                                            dxyz=dxyz, is_null=is_null, q=q,                                           &
                                            q_aux=self%q_aux, flx=self%flx_f, fly=self%fly_f, flz=self%flz_f,          &
                                            gc=self%gcor, lam=self%lam, bad=counts(1), nonfinite=counts(5))
   case(MODEL_MHD)
      call compute_positivity_factors_mhd(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch,           &
                                          damping=0._R8P, hs=hs, dt=dt, g=g, has_phi=has_phi, phi=self%phi_grav,       &
                                          dxyz=dxyz, is_null=is_null, q=q,                                             &
                                          q_aux=self%q_aux, flx=self%flx_f, fly=self%fly_f, flz=self%flz_f,            &
                                          gc=self%gcor, lam=self%lam, bad=counts(1), nonfinite=counts(5))
   case(MODEL_MHD_ISO) ! issue #100, P5
      call compute_positivity_factors_mhd_iso(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch,           &
                                          damping=0._R8P, hs=hs, dt=dt, g=g, has_phi=has_phi, phi=self%phi_grav,       &
                                          dxyz=dxyz, is_null=is_null, q=q,                                             &
                                          q_aux=self%q_aux, flx=self%flx_f, fly=self%fly_f, flz=self%flz_f,            &
                                          gc=self%gcor, lam=self%lam, bad=counts(1), nonfinite=counts(5))
   case(MODEL_MHD_BARO) ! issue #100, P5
      call compute_positivity_factors_mhd_baro(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch,           &
                                          damping=0._R8P, hs=hs, dt=dt, g=g, has_phi=has_phi, phi=self%phi_grav,       &
                                          dxyz=dxyz, is_null=is_null, q=q,                                             &
                                          q_aux=self%q_aux, flx=self%flx_f, fly=self%fly_f, flz=self%flz_f,            &
                                          gc=self%gcor, lam=self%lam, bad=counts(1), nonfinite=counts(5))
   case(MODEL_MHD_EGLM)
      call compute_positivity_factors_mhd_eglm(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch,      &
                                               damping=self%physics%mhd%glm_damping, hs=hs, dt=dt, g=g,                &
                                               has_phi=has_phi, phi=self%phi_grav, dxyz=dxyz,                               &
                                               is_null=is_null, q=q, q_aux=self%q_aux, flx=self%flx_f,                 &
                                               fly=self%fly_f, flz=self%flz_f, gc=self%gcor, lam=self%lam,             &
                                               bad=counts(1),                                                          &
                                               nonfinite=counts(5))
   case default
      call mpih%error_stop(msg=': no CPU positivity limiter for physical model "'//self%physics%physical_model//'"')
   endselect
   if (seam) call self%seam_sync_factors(q=q, dbad=counts(1), dnonfinite=counts(5))
   ! lam is not the state: no seam fill guard (issue #101; its lam(1) = 0 is a legitimate limiter factor)
   call self%adam%field%update_ghost_local(grid=self%adam%grid, maps=self%adam%maps, q=self%lam, seam_guard=.false.)
   call self%adam%field%update_ghost_mpi(grid=self%adam%grid, maps=self%adam%maps, q=self%lam, seam_guard=.false.)
   if (seam) call self%seam_sync_theta
   do d=1, 3
      if (is_null(d)) cycle
      select case(self%physics%model)
      case(MODEL_EULER)
         select case(d)
         case(1)
            call blend_positivity_fluxes_euler(d=d, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,      &
                                               blocks_number=nb, gamma=gamma, ch=ch, q=q, lam=self%lam,            &
                                               fl=self%flx_f, limited=counts(1+d))
         case(2)
            call blend_positivity_fluxes_euler(d=d, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,      &
                                               blocks_number=nb, gamma=gamma, ch=ch, q=q, lam=self%lam,            &
                                               fl=self%fly_f, limited=counts(1+d))
         case(3)
            call blend_positivity_fluxes_euler(d=d, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,      &
                                               blocks_number=nb, gamma=gamma, ch=ch, q=q, lam=self%lam,            &
                                               fl=self%flz_f, limited=counts(1+d))
         endselect
      case(MODEL_EULER_PS)
         select case(d)
         case(1)
            call blend_positivity_fluxes_euler_ps(d=d, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,      &
                                               blocks_number=nb, gamma=gamma, ch=ch, q=q, lam=self%lam,            &
                                               fl=self%flx_f, limited=counts(1+d))
         case(2)
            call blend_positivity_fluxes_euler_ps(d=d, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,      &
                                               blocks_number=nb, gamma=gamma, ch=ch, q=q, lam=self%lam,            &
                                               fl=self%fly_f, limited=counts(1+d))
         case(3)
            call blend_positivity_fluxes_euler_ps(d=d, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,      &
                                               blocks_number=nb, gamma=gamma, ch=ch, q=q, lam=self%lam,            &
                                               fl=self%flz_f, limited=counts(1+d))
         endselect
      case(MODEL_EULER_DE_PS)
         select case(d)
         case(1)
            call blend_positivity_fluxes_euler_de_ps(d=d, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,      &
                                               blocks_number=nb, gamma=gamma, ch=ch, q=q, lam=self%lam,            &
                                               fl=self%flx_f, limited=counts(1+d))
         case(2)
            call blend_positivity_fluxes_euler_de_ps(d=d, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,      &
                                               blocks_number=nb, gamma=gamma, ch=ch, q=q, lam=self%lam,            &
                                               fl=self%fly_f, limited=counts(1+d))
         case(3)
            call blend_positivity_fluxes_euler_de_ps(d=d, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,      &
                                               blocks_number=nb, gamma=gamma, ch=ch, q=q, lam=self%lam,            &
                                               fl=self%flz_f, limited=counts(1+d))
         endselect
      case(MODEL_EULER_DE)
         select case(d)
         case(1)
            call blend_positivity_fluxes_euler_de(d=d, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,      &
                                               blocks_number=nb, gamma=gamma, ch=ch, q=q, lam=self%lam,            &
                                               fl=self%flx_f, limited=counts(1+d))
         case(2)
            call blend_positivity_fluxes_euler_de(d=d, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,      &
                                               blocks_number=nb, gamma=gamma, ch=ch, q=q, lam=self%lam,            &
                                               fl=self%fly_f, limited=counts(1+d))
         case(3)
            call blend_positivity_fluxes_euler_de(d=d, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,      &
                                               blocks_number=nb, gamma=gamma, ch=ch, q=q, lam=self%lam,            &
                                               fl=self%flz_f, limited=counts(1+d))
         endselect
      case(MODEL_EULER_ISO) ! issue #100, P4: the density-only limiter (internal_energy = rho)
         select case(d)
         case(1)
            call blend_positivity_fluxes_euler_iso(d=d, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,      &
                                               blocks_number=nb, gamma=gamma, ch=ch, q=q, lam=self%lam,            &
                                               fl=self%flx_f, limited=counts(1+d))
         case(2)
            call blend_positivity_fluxes_euler_iso(d=d, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,      &
                                               blocks_number=nb, gamma=gamma, ch=ch, q=q, lam=self%lam,            &
                                               fl=self%fly_f, limited=counts(1+d))
         case(3)
            call blend_positivity_fluxes_euler_iso(d=d, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,      &
                                               blocks_number=nb, gamma=gamma, ch=ch, q=q, lam=self%lam,            &
                                               fl=self%flz_f, limited=counts(1+d))
         endselect
      case(MODEL_EULER_BARO) ! issue #100, P4: the density-only limiter (internal_energy = rho)
         select case(d)
         case(1)
            call blend_positivity_fluxes_euler_baro(d=d, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,      &
                                               blocks_number=nb, gamma=gamma, ch=ch, q=q, lam=self%lam,            &
                                               fl=self%flx_f, limited=counts(1+d))
         case(2)
            call blend_positivity_fluxes_euler_baro(d=d, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,      &
                                               blocks_number=nb, gamma=gamma, ch=ch, q=q, lam=self%lam,            &
                                               fl=self%fly_f, limited=counts(1+d))
         case(3)
            call blend_positivity_fluxes_euler_baro(d=d, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,      &
                                               blocks_number=nb, gamma=gamma, ch=ch, q=q, lam=self%lam,            &
                                               fl=self%flz_f, limited=counts(1+d))
         endselect
      case(MODEL_MHD)
         select case(d)
         case(1)
            call blend_positivity_fluxes_mhd(d=d, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,        &
                                             blocks_number=nb, gamma=gamma, ch=ch, q=q, lam=self%lam,              &
                                             fl=self%flx_f, limited=counts(1+d))
         case(2)
            call blend_positivity_fluxes_mhd(d=d, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,        &
                                             blocks_number=nb, gamma=gamma, ch=ch, q=q, lam=self%lam,              &
                                             fl=self%fly_f, limited=counts(1+d))
         case(3)
            call blend_positivity_fluxes_mhd(d=d, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,        &
                                             blocks_number=nb, gamma=gamma, ch=ch, q=q, lam=self%lam,              &
                                             fl=self%flz_f, limited=counts(1+d))
         endselect
      case(MODEL_MHD_ISO) ! issue #100, P5
         select case(d)
         case(1)
            call blend_positivity_fluxes_mhd_iso(d=d, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,        &
                                             blocks_number=nb, gamma=gamma, ch=ch, q=q, lam=self%lam,              &
                                             fl=self%flx_f, limited=counts(1+d))
         case(2)
            call blend_positivity_fluxes_mhd_iso(d=d, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,        &
                                             blocks_number=nb, gamma=gamma, ch=ch, q=q, lam=self%lam,              &
                                             fl=self%fly_f, limited=counts(1+d))
         case(3)
            call blend_positivity_fluxes_mhd_iso(d=d, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,        &
                                             blocks_number=nb, gamma=gamma, ch=ch, q=q, lam=self%lam,              &
                                             fl=self%flz_f, limited=counts(1+d))
         endselect
      case(MODEL_MHD_BARO) ! issue #100, P5
         select case(d)
         case(1)
            call blend_positivity_fluxes_mhd_baro(d=d, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,        &
                                             blocks_number=nb, gamma=gamma, ch=ch, q=q, lam=self%lam,              &
                                             fl=self%flx_f, limited=counts(1+d))
         case(2)
            call blend_positivity_fluxes_mhd_baro(d=d, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,        &
                                             blocks_number=nb, gamma=gamma, ch=ch, q=q, lam=self%lam,              &
                                             fl=self%fly_f, limited=counts(1+d))
         case(3)
            call blend_positivity_fluxes_mhd_baro(d=d, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,        &
                                             blocks_number=nb, gamma=gamma, ch=ch, q=q, lam=self%lam,              &
                                             fl=self%flz_f, limited=counts(1+d))
         endselect
      case(MODEL_MHD_EGLM)
         select case(d)
         case(1)
            call blend_positivity_fluxes_mhd_eglm(d=d, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,   &
                                                  blocks_number=nb, gamma=gamma, ch=ch, q=q, lam=self%lam,         &
                                                  fl=self%flx_f, limited=counts(1+d))
         case(2)
            call blend_positivity_fluxes_mhd_eglm(d=d, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,   &
                                                  blocks_number=nb, gamma=gamma, ch=ch, q=q, lam=self%lam,         &
                                                  fl=self%fly_f, limited=counts(1+d))
         case(3)
            call blend_positivity_fluxes_mhd_eglm(d=d, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,   &
                                                  blocks_number=nb, gamma=gamma, ch=ch, q=q, lam=self%lam,         &
                                                  fl=self%flz_f, limited=counts(1+d))
         endselect
      endselect
   enddo
   endassociate
   if (seam) call self%seam_sync_blend
   call MPI_ALLREDUCE(MPI_IN_PLACE, counts, 5, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   if (sum(counts) > 0_I4P .and. mpih%myrank == 0) &
      print '(A)', mpih%myrankstr//'positivity limiter: '//trim(str(sum(counts(2:4))))//' faces limited, '// &
                   trim(str(counts(1)))//' inadmissible backbones at step '//trim(str(self%time%it))
   if (counts(5) > 0_I4P .and. mpih%myrank == 0) &
      print '(A)', mpih%myrankstr//'positivity limiter (non-finite): '//trim(str(counts(5)))// &
                   ' cells with a non-finite high-order flux took the backbone at step '//trim(str(self%time%it))
   endsubroutine limit_positivity

   subroutine seam_sync_fluxes(self, q)
   !< Seam synchronisation, first phase (issue #50): publish the coarse donor states of the seam skins, then on every
   !< fine seam face compute the backbone with the donor state as outer state, keep it with the face's high-order flux,
   !< and accumulate the means of both into the coarse skins (2x2 fine faces per coarse face cell, 2x1 along the
   !< unrefined z of a quadtree, issue #46).
   class(flume_cpu_object), intent(inout) :: self                     !< The equation.
   real(R8P),               intent(in)    :: q(1:,         &
                                                 1-self%ngc:,&
                                                 1-self%ngc:,&
                                                 1-self%ngc:,&
                                                 1:)                    !< Conservative variables of the stage.
   real(R8P), allocatable                 :: qL(:,:), qR(:,:), fl(:,:) !< Face states, backbone fluxes.
   integer(I4P)                           :: b, fec, s, f, c, cc       !< Counters.
   integer(I4P)                           :: axis, sg, nc, off, foff   !< Face axis, side, cells, offsets.
   integer(I4P)                           :: ioff, joff                !< Fine quadrant offsets.
   integer(I4P)                           :: ratios(2)                 !< Tangential refinement ratios (inner, outer).
   real(R8P)                              :: w                         !< Mean weight, 1 / (ratios(1) ratios(2)).
   integer(I4P)                           :: i, j, k                   !< Cell indexes.

   if (.not.allocated(self%adam%maps%inter_realm_face_register_index)) then ! no block on this rank: collectives only
      call self%seam%reduce_states
      call self%seam%reduce_fluxes
      return
   endif
   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, nv=>self%physics%nv, idx=>self%adam%maps%inter_realm_face_register_index)
   do b=1, self%blocks_number
      do fec=1, 6
         s = idx(b, fec)
         if (s <= 0_I4P) cycle
         off = self%seam%off(s)
         if (off < 0_I4P) cycle
         axis = (fec + 1_I4P) / 2_I4P ; sg = merge(-1_I4P, 1_I4P, mod(fec, 2_I4P) == 1_I4P)
         do c=1, seam_face_cells(fec=fec, ni=ni, nj=nj, nk=nk)
            call seam_skin_cell(axis=axis, sgn=sg, ni=ni, nj=nj, nk=nk, c=c, i=i, j=j, k=k)
            self%seam%qc(1:nv,off+c) = q(1:nv,i,j,k,b)
         enddo
      enddo
   enddo
   call self%seam%reduce_states
   do b=1, self%blocks_number
      do fec=1, 6
         foff = self%seam%fine_off(b, fec)
         if (foff < 0_I4P) cycle
         f = -idx(b, fec) ; off = self%seam%off(f)
         axis = (fec + 1_I4P) / 2_I4P ; sg = merge(-1_I4P, 1_I4P, mod(fec, 2_I4P) == 1_I4P)
         ioff = 0_I4P ; joff = 0_I4P
         if (allocated(self%adam%maps%amr_seam_quadrant)) then
            ioff = self%adam%maps%amr_seam_quadrant(1, b, fec) ; joff = self%adam%maps%amr_seam_quadrant(2, b, fec)
         endif
         ratios = face_tangential_ratios(fec=fec, refine_ratio=self%adam%maps%refine_ratio)
         w = 1._R8P / real(ratios(1) * ratios(2), R8P)
         nc = seam_face_cells(fec=fec, ni=ni, nj=nj, nk=nk)
         allocate(qL(nv,nc), qR(nv,nc), fl(nv,nc))
         fl = 0._R8P
         do c=1, nc
            call seam_skin_cell(axis=axis, sgn=sg, ni=ni, nj=nj, nk=nk, c=c, i=i, j=j, k=k)
            cc = seam_fine_to_coarse(fec=fec, ni=ni, nj=nj, nk=nk, ioff=ioff, joff=joff, ri=ratios(1), ro=ratios(2), c=c)
            if (sg < 0_I4P) then
               qL(:,c) = self%seam%qc(1:nv,off+cc) ; qR(:,c) = q(1:nv,i,j,k,b)
            else
               qL(:,c) = q(1:nv,i,j,k,b) ; qR(:,c) = self%seam%qc(1:nv,off+cc)
            endif
            select case(axis)
            case(1)
               self%seam%fine_hi(1:nv,foff+c) = self%flx_f(1:nv,merge(0_I4P, ni, sg < 0_I4P),j,k,b)
            case(2)
               self%seam%fine_hi(1:nv,foff+c) = self%fly_f(1:nv,i,merge(0_I4P, nj, sg < 0_I4P),k,b)
            case default
               self%seam%fine_hi(1:nv,foff+c) = self%flz_f(1:nv,i,j,merge(0_I4P, nk, sg < 0_I4P),b)
            endselect
         enddo
         select case(self%physics%model)
         case(MODEL_EULER)
            call compute_backbone_fluxes_euler(n=nc, d=axis, gamma=self%physics%gamma, ch=self%physics%mhd%glm_ch, &
                                               qL=qL, qR=qR, flo=fl)
         case(MODEL_EULER_PS)
            call compute_backbone_fluxes_euler_ps(n=nc, d=axis, gamma=self%physics%gamma, ch=self%physics%mhd%glm_ch, &
                                               qL=qL, qR=qR, flo=fl)
         case(MODEL_EULER_DE_PS)
            call compute_backbone_fluxes_euler_de_ps(n=nc, d=axis, gamma=self%physics%gamma, ch=self%physics%mhd%glm_ch, &
                                               qL=qL, qR=qR, flo=fl)
         case(MODEL_EULER_DE)
            call compute_backbone_fluxes_euler_de(n=nc, d=axis, gamma=self%physics%gamma, ch=self%physics%mhd%glm_ch, &
                                               qL=qL, qR=qR, flo=fl)
         case(MODEL_EULER_ISO) ! issue #100, P4: the density-only limiter (internal_energy = rho)
            call compute_backbone_fluxes_euler_iso(n=nc, d=axis, gamma=self%physics%eos_arg, ch=self%physics%mhd%glm_ch, &
                                               qL=qL, qR=qR, flo=fl)
         case(MODEL_EULER_BARO) ! issue #100, P4: the density-only limiter (internal_energy = rho)
            call compute_backbone_fluxes_euler_baro(n=nc, d=axis, gamma=self%physics%eos_arg, ch=self%physics%mhd%glm_ch, &
                                               qL=qL, qR=qR, flo=fl)
         case(MODEL_MHD)
            call compute_backbone_fluxes_mhd(n=nc, d=axis, gamma=self%physics%gamma, ch=self%physics%mhd%glm_ch, &
                                             qL=qL, qR=qR, flo=fl)
         case(MODEL_MHD_ISO) ! issue #100, P5
            call compute_backbone_fluxes_mhd_iso(n=nc, d=axis, gamma=self%physics%eos_arg, ch=self%physics%mhd%glm_ch, &
                                             qL=qL, qR=qR, flo=fl)
         case(MODEL_MHD_BARO) ! issue #100, P5
            call compute_backbone_fluxes_mhd_baro(n=nc, d=axis, gamma=self%physics%eos_arg, ch=self%physics%mhd%glm_ch, &
                                             qL=qL, qR=qR, flo=fl)
         case(MODEL_MHD_EGLM)
            call compute_backbone_fluxes_mhd_eglm(n=nc, d=axis, gamma=self%physics%gamma, ch=self%physics%mhd%glm_ch, &
                                                  qL=qL, qR=qR, flo=fl)
         endselect
         do c=1, nc
            cc = seam_fine_to_coarse(fec=fec, ni=ni, nj=nj, nk=nk, ioff=ioff, joff=joff, ri=ratios(1), ro=ratios(2), c=c)
            self%seam%fine_lo(1:nv,foff+c) = fl(:,c)
            self%seam%flo(1:nv,off+cc) = self%seam%flo(1:nv,off+cc) + w * fl(:,c)
            self%seam%fhi(1:nv,off+cc) = self%seam%fhi(1:nv,off+cc) + w * self%seam%fine_hi(1:nv,foff+c)
         enddo
         deallocate(qL, qR, fl)
      enddo
   enddo
   endassociate
   call self%seam%reduce_fluxes
   endsubroutine seam_sync_fluxes

   subroutine seam_sync_factors(self, q, dbad, dnonfinite)
   !< Seam synchronisation, second phase (issue #50): recompute the factor of every cell beside a seam face with that
   !< face's pair overridden, the coarse side by the fine means, the fine side by its donor-state backbone (and its own
   !< high-order flux), and add the change of the counts.
   class(flume_cpu_object), intent(inout) :: self                     !< The equation.
   real(R8P),               intent(in)    :: q(1:,         &
                                                 1-self%ngc:,&
                                                 1-self%ngc:,&
                                                 1-self%ngc:,&
                                                 1:)                    !< Conservative variables of the stage.
   integer(I4P),            intent(inout) :: dbad                      !< Inadmissible backbones count.
   integer(I4P),            intent(inout) :: dnonfinite                !< Non-finite cells count.
   integer(I4P), allocatable              :: cell(:,:)                 !< Seam cells (i, j, k, b).
   logical,      allocatable              :: omask(:,:)                !< Overridden faces.
   real(R8P),    allocatable              :: olo(:,:,:), ohi(:,:,:)    !< Override fluxes.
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
         allocate(cell(4,max(1,n)), omask(6,max(1,n)), olo(nv,6,max(1,n)), ohi(nv,6,max(1,n)))
         olo = 0._R8P ; ohi = 0._R8P
      endif
   enddo
   endassociate
   if (n == 0) return
   ! the EOS parameter (issue #100): gamma, or c0^2 / the table id of a barotropic gas
   associate(ngc=>self%ngc, gamma=>self%physics%eos_arg, ch=>self%physics%mhd%glm_ch, is_null=>self%adam%grid%null_xyz, &
             dt=>self%limiter_dt, hs=>self%weno%S, dxyz=>self%adam%field%dxyz, g=>self%physics%gravity%g_uniform, &
             has_phi=>self%physics%gravity%has_potential)
   select case(self%physics%model)
   case(MODEL_EULER)
      call compute_seam_positivity_factors_euler(ngc=ngc, gamma=gamma, ch=ch, damping=0._R8P, hs=hs, dt=dt, g=g,        &
                                                 has_phi=has_phi, phi=self%phi_grav, dxyz=dxyz,                              &
                                                 is_null=is_null, q=q, q_aux=self%q_aux, flx=self%flx_f, fly=self%fly_f, &
                                                 flz=self%flz_f, gc=self%gcor, ncells=n, cell=cell, omask=omask,        &
                                                 olo=olo, ohi=ohi, lam=self%lam, dbad=db, dnonfinite=dn)
   case(MODEL_EULER_PS)
      call compute_seam_positivity_factors_euler_ps(ngc=ngc, gamma=gamma, ch=ch, damping=0._R8P, hs=hs, dt=dt, g=g,        &
                                                 has_phi=has_phi, phi=self%phi_grav, dxyz=dxyz,                              &
                                                 is_null=is_null, q=q, q_aux=self%q_aux, flx=self%flx_f, fly=self%fly_f, &
                                                 flz=self%flz_f, gc=self%gcor, ncells=n, cell=cell, omask=omask,        &
                                                 olo=olo, ohi=ohi, lam=self%lam, dbad=db, dnonfinite=dn)
   case(MODEL_EULER_DE_PS)
      call compute_seam_positivity_factors_euler_de_ps(ngc=ngc, gamma=gamma, ch=ch, damping=0._R8P, hs=hs, dt=dt, g=g,        &
                                                 has_phi=has_phi, phi=self%phi_grav, dxyz=dxyz,                              &
                                                 is_null=is_null, q=q, q_aux=self%q_aux, flx=self%flx_f, fly=self%fly_f, &
                                                 flz=self%flz_f, gc=self%gcor, ncells=n, cell=cell, omask=omask,        &
                                                 olo=olo, ohi=ohi, lam=self%lam, dbad=db, dnonfinite=dn)
   case(MODEL_EULER_DE)
      call compute_seam_positivity_factors_euler_de(ngc=ngc, gamma=gamma, ch=ch, damping=0._R8P, hs=hs, dt=dt, g=g,        &
                                                 has_phi=has_phi, phi=self%phi_grav, dxyz=dxyz,                              &
                                                 is_null=is_null, q=q, q_aux=self%q_aux, flx=self%flx_f, fly=self%fly_f, &
                                                 flz=self%flz_f, gc=self%gcor, ncells=n, cell=cell, omask=omask,        &
                                                 olo=olo, ohi=ohi, lam=self%lam, dbad=db, dnonfinite=dn)
   case(MODEL_EULER_ISO) ! issue #100, P4: the density-only limiter (internal_energy = rho)
      call compute_seam_positivity_factors_euler_iso(ngc=ngc, gamma=gamma, ch=ch, damping=0._R8P, hs=hs, dt=dt, g=g,        &
                                                 has_phi=has_phi, phi=self%phi_grav, dxyz=dxyz,                              &
                                                 is_null=is_null, q=q, q_aux=self%q_aux, flx=self%flx_f, fly=self%fly_f, &
                                                 flz=self%flz_f, gc=self%gcor, ncells=n, cell=cell, omask=omask,        &
                                                 olo=olo, ohi=ohi, lam=self%lam, dbad=db, dnonfinite=dn)
   case(MODEL_EULER_BARO) ! issue #100, P4: the density-only limiter (internal_energy = rho)
      call compute_seam_positivity_factors_euler_baro(ngc=ngc, gamma=gamma, ch=ch, damping=0._R8P, hs=hs, dt=dt, g=g,        &
                                                 has_phi=has_phi, phi=self%phi_grav, dxyz=dxyz,                              &
                                                 is_null=is_null, q=q, q_aux=self%q_aux, flx=self%flx_f, fly=self%fly_f, &
                                                 flz=self%flz_f, gc=self%gcor, ncells=n, cell=cell, omask=omask,        &
                                                 olo=olo, ohi=ohi, lam=self%lam, dbad=db, dnonfinite=dn)
   case(MODEL_MHD)
      call compute_seam_positivity_factors_mhd(ngc=ngc, gamma=gamma, ch=ch, damping=0._R8P, hs=hs, dt=dt, g=g,          &
                                               has_phi=has_phi, phi=self%phi_grav, dxyz=dxyz,                                &
                                               is_null=is_null, q=q, q_aux=self%q_aux, flx=self%flx_f, fly=self%fly_f, &
                                               flz=self%flz_f, gc=self%gcor, ncells=n, cell=cell, omask=omask,        &
                                               olo=olo, ohi=ohi, lam=self%lam, dbad=db, dnonfinite=dn)
   case(MODEL_MHD_ISO) ! issue #100, P5
      call compute_seam_positivity_factors_mhd_iso(ngc=ngc, gamma=gamma, ch=ch, damping=0._R8P, hs=hs, dt=dt, g=g,          &
                                               has_phi=has_phi, phi=self%phi_grav, dxyz=dxyz,                                &
                                               is_null=is_null, q=q, q_aux=self%q_aux, flx=self%flx_f, fly=self%fly_f, &
                                               flz=self%flz_f, gc=self%gcor, ncells=n, cell=cell, omask=omask,        &
                                               olo=olo, ohi=ohi, lam=self%lam, dbad=db, dnonfinite=dn)
   case(MODEL_MHD_BARO) ! issue #100, P5
      call compute_seam_positivity_factors_mhd_baro(ngc=ngc, gamma=gamma, ch=ch, damping=0._R8P, hs=hs, dt=dt, g=g,          &
                                               has_phi=has_phi, phi=self%phi_grav, dxyz=dxyz,                                &
                                               is_null=is_null, q=q, q_aux=self%q_aux, flx=self%flx_f, fly=self%fly_f, &
                                               flz=self%flz_f, gc=self%gcor, ncells=n, cell=cell, omask=omask,        &
                                               olo=olo, ohi=ohi, lam=self%lam, dbad=db, dnonfinite=dn)
   case(MODEL_MHD_EGLM)
      call compute_seam_positivity_factors_mhd_eglm(ngc=ngc, gamma=gamma, ch=ch, damping=self%physics%mhd%glm_damping, &
                                                    hs=hs, dt=dt, g=g, has_phi=has_phi, phi=self%phi_grav, dxyz=dxyz,       &
                                                    is_null=is_null, q=q, q_aux=self%q_aux,                            &
                                                    flx=self%flx_f, fly=self%fly_f, flz=self%flz_f, gc=self%gcor,      &
                                                    ncells=n,                                                          &
                                                    cell=cell, omask=omask, olo=olo, ohi=ohi, lam=self%lam, dbad=db,   &
                                                    dnonfinite=dn)
   endselect
   endassociate
   dbad = dbad + db
   dnonfinite = dnonfinite + dn
   endsubroutine seam_sync_factors

   subroutine seam_sync_theta(self)
   !< Seam synchronisation, third phase (issue #50): the smallest factor of the fine cells under every coarse skin cell,
   !< then the seam factor `theta_s = min(Lambda_C, min Lambda_f)` in [0, 1] written by the coarse owner.
   class(flume_cpu_object), intent(inout) :: self               !< The equation.
   integer(I4P)                           :: b, fec, s, c, cc   !< Counters.
   integer(I4P)                           :: axis, sg, off, foff !< Face axis, side, offsets.
   integer(I4P)                           :: ioff, joff, i, j, k !< Fine quadrant offsets, cell indexes.
   integer(I4P)                           :: ratios(2)          !< Tangential refinement ratios (inner, outer).

   if (.not.allocated(self%adam%maps%inter_realm_face_register_index)) then ! no block on this rank: collectives only
      call self%seam%reduce_factors
      call self%seam%reduce_theta
      return
   endif
   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, idx=>self%adam%maps%inter_realm_face_register_index)
   do b=1, self%blocks_number
      do fec=1, 6
         foff = self%seam%fine_off(b, fec)
         if (foff < 0_I4P) cycle
         off = self%seam%off(-idx(b, fec))
         axis = (fec + 1_I4P) / 2_I4P ; sg = merge(-1_I4P, 1_I4P, mod(fec, 2_I4P) == 1_I4P)
         ioff = 0_I4P ; joff = 0_I4P
         if (allocated(self%adam%maps%amr_seam_quadrant)) then
            ioff = self%adam%maps%amr_seam_quadrant(1, b, fec) ; joff = self%adam%maps%amr_seam_quadrant(2, b, fec)
         endif
         ratios = face_tangential_ratios(fec=fec, refine_ratio=self%adam%maps%refine_ratio)
         do c=1, seam_face_cells(fec=fec, ni=ni, nj=nj, nk=nk)
            call seam_skin_cell(axis=axis, sgn=sg, ni=ni, nj=nj, nk=nk, c=c, i=i, j=j, k=k)
            cc = seam_fine_to_coarse(fec=fec, ni=ni, nj=nj, nk=nk, ioff=ioff, joff=joff, ri=ratios(1), ro=ratios(2), &
                                     c=c)
            self%seam%lmin(off+cc) = min(self%seam%lmin(off+cc), self%lam(1,i,j,k,b))
         enddo
      enddo
   enddo
   call self%seam%reduce_factors
   do b=1, self%blocks_number
      do fec=1, 6
         s = idx(b, fec)
         if (s <= 0_I4P) cycle
         off = self%seam%off(s)
         if (off < 0_I4P) cycle
         axis = (fec + 1_I4P) / 2_I4P ; sg = merge(-1_I4P, 1_I4P, mod(fec, 2_I4P) == 1_I4P)
         do c=1, seam_face_cells(fec=fec, ni=ni, nj=nj, nk=nk)
            call seam_skin_cell(axis=axis, sgn=sg, ni=ni, nj=nj, nk=nk, c=c, i=i, j=j, k=k)
            self%seam%th(off+c) = max(0._R8P, min(1._R8P, self%lam(1,i,j,k,b), self%seam%lmin(off+c)))
         enddo
      enddo
   enddo
   endassociate
   call self%seam%reduce_theta
   endsubroutine seam_sync_theta

   subroutine seam_sync_blend(self)
   !< Seam synchronisation, last phase (issue #50): set the seam face fluxes with the seam factor, after the blend of
   !< the other faces. Coarse face `F_LF + theta_s (F_H - F_LF)` of the fine means, fine face the same of its own pair:
   !< the coarse flux is the mean of the fine ones (four, two on a quadtree face normal to x or y).
   class(flume_cpu_object), intent(inout) :: self                   !< The equation.
   real(R8P)                              :: fl(self%physics%nv)    !< Face flux.
   real(R8P)                              :: th                     !< Seam factor.
   integer(I4P)                           :: b, fec, s, c, cc       !< Counters.
   integer(I4P)                           :: axis, sg, off, foff    !< Face axis, side, offsets.
   integer(I4P)                           :: ioff, joff, i, j, k    !< Fine quadrant offsets, cell indexes.
   integer(I4P)                           :: ratios(2)              !< Tangential refinement ratios (inner, outer).

   if (.not.allocated(self%adam%maps%inter_realm_face_register_index)) return
   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, nv=>self%physics%nv, idx=>self%adam%maps%inter_realm_face_register_index)
   do b=1, self%blocks_number
      do fec=1, 6
         s = idx(b, fec)
         if (s == 0_I4P) cycle
         off = self%seam%off(abs(s))
         if (off < 0_I4P) cycle
         axis = (fec + 1_I4P) / 2_I4P ; sg = merge(-1_I4P, 1_I4P, mod(fec, 2_I4P) == 1_I4P)
         foff = self%seam%fine_off(b, fec)
         ioff = 0_I4P ; joff = 0_I4P
         if (s < 0_I4P .and. allocated(self%adam%maps%amr_seam_quadrant)) then
            ioff = self%adam%maps%amr_seam_quadrant(1, b, fec) ; joff = self%adam%maps%amr_seam_quadrant(2, b, fec)
         endif
         ratios = face_tangential_ratios(fec=fec, refine_ratio=self%adam%maps%refine_ratio)
         do c=1, seam_face_cells(fec=fec, ni=ni, nj=nj, nk=nk)
            call seam_skin_cell(axis=axis, sgn=sg, ni=ni, nj=nj, nk=nk, c=c, i=i, j=j, k=k)
            if (s > 0_I4P) then
               th = self%seam%th(off+c)
               fl = self%seam%flo(1:nv,off+c)
               if (th > 0._R8P) fl = fl + th * (self%seam%fhi(1:nv,off+c) - fl)
            else
               cc = seam_fine_to_coarse(fec=fec, ni=ni, nj=nj, nk=nk, ioff=ioff, joff=joff, ri=ratios(1), ro=ratios(2), &
                                        c=c)
               th = self%seam%th(off+cc)
               fl = self%seam%fine_lo(1:nv,foff+c)
               if (th > 0._R8P) fl = fl + th * (self%seam%fine_hi(1:nv,foff+c) - fl)
            endif
            select case(axis)
            case(1)
               self%flx_f(1:nv,merge(0_I4P, ni, sg < 0_I4P),j,k,b) = fl
            case(2)
               self%fly_f(1:nv,i,merge(0_I4P, nj, sg < 0_I4P),k,b) = fl
            case default
               self%flz_f(1:nv,i,j,merge(0_I4P, nk, sg < 0_I4P),b) = fl
            endselect
         enddo
      enddo
   enddo
   endassociate
   endsubroutine seam_sync_blend

   subroutine save_residuals(self)
   !< Save residuals history (L2 norm of dq, MPI-reduced, rank 0 writes).
   class(flume_cpu_object), intent(inout) :: self !< The equation.
   integer(I4P)                           :: v    !< Counter.

   if (.not.self%time%is_to_save(cadence=self%io%residuals_save)) return
   call self%adam%field%compute_normL2_residuals(grid=self%adam%grid, dq=self%dq, norm=self%adam%field%residuals)
   do v=1, self%nv
      call MPI_ALLREDUCE(MPI_IN_PLACE, self%adam%field%residuals(v), 1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
      self%adam%field%residuals(v) = sqrt(self%adam%field%residuals(v)) / sqrt(real(self%ni*self%nj*self%nk, R8P))
   enddo
   if (mpih%myrank == 0) call self%io%save_residuals(it=self%time%it, time=self%time%time*self%units%time_output(), &
                                                     blocks_number=self%blocks_number,                             &
                                                     residuals=self%adam%field%residuals*self%output_factors(self%dq_name))
   endsubroutine save_residuals

   subroutine save_simulation_data(self, realm)
   !< Save fields, restart, slices and conservation history, each on its own cadence (one predicate per output).
   class(flume_cpu_object), intent(inout)                   :: self      !< The equation.
   type(realm_pointer),     intent(inout), optional, target :: realm(:)  !< Sibling realms.
   logical                                                  :: is_slices !< Slices save step.

   is_slices = self%slices%is_to_save(it=self%time%it, it_max=self%time%it_max, time=self%time%time, &
                                      time_max=self%time%time_max)
   if (self%time%is_to_save(cadence=self%io%it_save) .or. self%time%is_to_save(cadence=self%io%restart_save) .or. &
       is_slices) then
      ! the stage order: inter-realm seams first, then the intra-realm ghosts and the boundary conditions, so that the
      ! saved ghosts (edges and corners included) are those the residual stencils read; with [diagnostics]
      ! ghost_poison every ghost is NaN before the fill, so one the fill misses or reads too early shows (issue #65)
      if (self%diagnostics%ghost_poison) call poison_ghosts(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,         &
                                                           blocks_number=self%blocks_number,                    &
                                                           is_null=self%adam%grid%null_xyz, q=self%q)
      if (present(realm)) call seam_fill_all(self=self, realm=realm)
      call self%update_ghost(q=self%q)
      if (self%time%is_to_save(cadence=self%io%it_save)) call self%save_xh5f(with_ghost=.true.)
      if (self%time%is_to_save(cadence=self%io%it_save)) call self%save_solid_loads ! issue #170, 4.3 (nothing without the key)
      if (self%time%is_to_save(cadence=self%io%restart_save)) call self%save_restart_files
      if (is_slices) call self%save_slices
   endif
   call self%compute_conservation
   call self%save_wall_history ! issue #119, T3.7 (nothing without the key)
   endsubroutine save_simulation_data

   subroutine set_boundary_conditions(self, q)
   !< Set boundary conditions on the crown maps, in three passes: the rows beyond one realm face, then beyond two (realm
   !< edges), then beyond three (realm corners).
   !<
   !< A row beyond one face applies that face's kind from the cell inward along its normal; the donor is interior or in
   !< a lower crown. This covers the face ghosts and the edge and corner ghosts whose other directions lead into
   !< another block (their tree boundary is a face). A row beyond several realm faces applies the kind of one physical
   !< face among them, inflow first, to the donor mirrored (wall) or clamped (extrapolation) along that face's axis.
   !< The donor lies beyond the other faces only, so it is a face ghost (for an edge row) or an edge ghost (for a
   !< corner row), already filled by the seams, the exchange or the earlier pass. The realm-edge ghosts then continue
   !< the face ghosts, as a cross derivative at a boundary face needs (issue #65 P0: the inward diagonal copy used
   !< before was off by O(1) at walls). A row beyond seams only lies outside the forest (a re-entrant corner of an
   !< L-shaped forest): it keeps a copy of its inward diagonal, finite, and read by no stencil of a fluid cell.
   !<
   !< Periodic faces have no crown rows: their ghosts are filled by the ghost exchange.
   class(flume_cpu_object), intent(inout) :: self                   !< The equation.
   real(R8P),               intent(inout) :: q(1:,         &
                                               1-self%ngc:,&
                                               1-self%ngc:,&
                                               1-self%ngc:,&
                                               1:)                  !< Conservative variables.
   integer(I4P)                           :: b, c, i, j, k          !< Counters.
   integer(I4P)                           :: idelta, jdelta, kdelta !< IJK inward step.
   integer(I4P)                           :: bc_type                !< Boundary condition type.
   integer(I4P)                           :: crown                  !< Crown counter.
   integer(I4P)                           :: fec                    !< Boundary fec (1 to 26).
   integer(I4P)                           :: face                   !< Boundary face (1 to 6).
   integer(I4P)                           :: iref, jref, kref       !< Donor indexes.
   integer(I4P)                           :: i1, j1, k1             !< Hydrostatic: first interior cell on the normal.
   integer(I4P)                           :: pass                   !< Pass: realm faces the row lies beyond.
   integer(I4P)                           :: face_kind(6)           !< Kind of each realm face, BC_SEAM for a seam.
   real(R8P)                              :: psi_energy             !< 1 if the total energy holds psi^2 / 2 (EGLM).

   if (.not.allocated(self%adam%maps%local_map_bc_crown)) return
   psi_energy = merge(1._R8P, 0._R8P, self%physics%model == MODEL_MHD_EGLM)
   face_kind = self%bc%bc_type
   where (self%adam%maps%seam_face) face_kind = BC_SEAM
   associate(crown_map=>self%adam%maps%local_map_bc_crown, ni=>self%ni, nj=>self%nj, nk=>self%nk)
   do pass=1, 3
      ! the digital-filter inflow (issue #119, T3.7): its face ghosts after the face pass, before the edge rows read them
      if (pass == 2_I4P .and. self%bc%df%is_active) then
         call self%bc%df%build_rows(crown_map=crown_map, x_cell=self%adam%field%x_cell, y_cell=self%adam%field%y_cell, &
                                    z_cell=self%adam%field%z_cell)
         do c=1, self%bc%df%nrows
            associate(r=>self%bc%df%rows(:,c))
            q(1:5,r(2),r(3),r(4),r(1)) = self%bc%df%q_rows(:,c)
            endassociate
         enddo
      endif
      ! the recycling inflow (issue #121, S5): the same, from the plane of the step (none before the first step's)
      if (pass == 2_I4P .and. self%bc%rr%is_active .and. self%bc%rr%has_plane) then
         call self%bc%rr%build_rows(crown_map=crown_map, x_cell=self%adam%field%x_cell, y_cell=self%adam%field%y_cell, &
                                    z_cell=self%adam%field%z_cell)
         do c=1, self%bc%rr%nrows
            associate(r=>self%bc%rr%rows(:,c))
            q(1:5,r(2),r(3),r(4),r(1)) = self%bc%rr%q_rows(:,c)
            endassociate
         enddo
      endif
      do crown=1, self%ngc
         do c=1, size(crown_map, dim=1)
            b = int(crown_map(c,1,crown), I4P)
            if (b <= 0_I4P) cycle
            fec = int(crown_map(c,9,crown), I4P)
            if (count(FEC_TO_DELTA(:,fec) /= 0_I4P) /= pass) cycle
            i       = int(crown_map(c,2,crown), I4P)
            j       = int(crown_map(c,3,crown), I4P)
            k       = int(crown_map(c,4,crown), I4P)
            idelta  = int(crown_map(c,5,crown), I4P)
            jdelta  = int(crown_map(c,6,crown), I4P)
            kdelta  = int(crown_map(c,7,crown), I4P)
            bc_type = int(crown_map(c,8,crown), I4P)
            if (pass > 1_I4P) then
               face = realm_edge_face(fec=fec, face_kind=face_kind)
               if (face == 0_I4P) then ! beyond seams only: outside the forest
                  q(:,i,j,k,b) = q(:,i-idelta,j-jdelta,k-kdelta,b)
                  cycle
               endif
               call realm_edge_donor(face=face, face_kind=face_kind(face), ni=ni, nj=nj, nk=nk, i=i, j=j, k=k, &
                                     iref=iref, jref=jref, kref=kref)
               select case(face_kind(face))
               case(BC_INFLOW)
                  q(:,i,j,k,b) = self%bc%q_inflow(:,face)
               case(BC_WALL_INVISCID)
                  q(:,i,j,k,b) = self%bc%wall_sign(:,(face+1)/2) * q(:,iref,jref,kref,b)
               case(BC_WALL_NOSLIP, BC_WALL_ISOTHERMAL)
                  call wall_noslip_ghost(nv=self%nv, nv_mhd=self%physics%nv_mhd, nv_entropy=self%physics%nv_entropy, &
                                         d=(face+1)/2, gamma=self%physics%gamma, &
                                         R=self%physics%R,           &
                                         psi_energy=psi_energy, isothermal=face_kind(face) == BC_WALL_ISOTHERMAL,        &
                                         wall_velocity=self%bc%wall_velocity(:,face),                                   &
                                         wall_temperature=self%bc%wall_temperature(face), q=q(:,iref,jref,kref,b),      &
                                         qg=q(:,i,j,k,b))
               case(BC_HYDROSTATIC)
                  call realm_edge_donor(face=face, face_kind=BC_EXTRAPOLATION, ni=ni, nj=nj, nk=nk, i=i, j=j, k=k, &
                                        iref=i1, jref=j1, kref=k1)
                  call hydrostatic_ghost_cell
               case(BC_DOUBLE_MACH)
                  call realm_edge_donor(face=face, face_kind=BC_WALL_INVISCID, ni=ni, nj=nj, nk=nk, i=i, j=j, k=k, &
                                        iref=iref, jref=jref, kref=kref)
                  call double_mach_ghost(face=face, par=self%bc%dm_par(:,face), time=self%bc%dm_time,        &
                                         x=self%adam%field%x_cell(i,b), y=self%adam%field%y_cell(j,b),       &
                                         wall_sign=self%bc%wall_sign(:,2), qm=q(:,iref,jref,kref,b), qg=q(:,i,j,k,b))
               case default ! BC_EXTRAPOLATION
                  q(:,i,j,k,b) = q(:,iref,jref,kref,b)
               endselect
               cycle
            endif
            face = FEC_1_6_ARRAY(fec)
            select case(bc_type)
            case(BC_EXTRAPOLATION)
               ! the first interior cell along the normal, not the previous ghost: the donor then lies beyond block
               ! interfaces only (filled by the exchange), never in a row of this pass (issue #65 P1: the chain
               ! raced on the device, and on the host relied on the row order)
               call realm_edge_donor(face=face, face_kind=BC_EXTRAPOLATION, ni=ni, nj=nj, nk=nk, i=i, j=j, k=k, &
                                     iref=iref, jref=jref, kref=kref)
               q(:,i,j,k,b) = q(:,iref,jref,kref,b)
            case(BC_INFLOW)
               q(:,i,j,k,b) = self%bc%q_inflow(:,face)
            case(BC_WALL_INVISCID)
               call compute_face_mirror_indexes(face=face, ni=ni, nj=nj, nk=nk, i_gc=i, j_gc=j, k_gc=k,                     &
                                                idelta=idelta, jdelta=jdelta, kdelta=kdelta, i_d=iref, j_d=jref, k_d=kref)
               q(:,i,j,k,b) = self%bc%wall_sign(:,(face+1)/2) * q(:,iref,jref,kref,b)
            case(BC_WALL_NOSLIP, BC_WALL_ISOTHERMAL)
               call compute_face_mirror_indexes(face=face, ni=ni, nj=nj, nk=nk, i_gc=i, j_gc=j, k_gc=k,                     &
                                                idelta=idelta, jdelta=jdelta, kdelta=kdelta, i_d=iref, j_d=jref, k_d=kref)
               call wall_noslip_ghost(nv=self%nv, nv_mhd=self%physics%nv_mhd, nv_entropy=self%physics%nv_entropy, &
                                      d=(face+1)/2, gamma=self%physics%gamma, &
                                         R=self%physics%R,                &
                                      psi_energy=psi_energy, isothermal=bc_type == BC_WALL_ISOTHERMAL,                     &
                                      wall_velocity=self%bc%wall_velocity(:,face),                                        &
                                      wall_temperature=self%bc%wall_temperature(face), q=q(:,iref,jref,kref,b),           &
                                      qg=q(:,i,j,k,b))
            case(BC_HYDROSTATIC)
               call compute_face_mirror_indexes(face=face, ni=ni, nj=nj, nk=nk, i_gc=i, j_gc=j, k_gc=k,                     &
                                                idelta=idelta, jdelta=jdelta, kdelta=kdelta, i_d=iref, j_d=jref, k_d=kref)
               call realm_edge_donor(face=face, face_kind=BC_EXTRAPOLATION, ni=ni, nj=nj, nk=nk, i=i, j=j, k=k, &
                                     iref=i1, jref=j1, kref=k1)
               call hydrostatic_ghost_cell
            case(BC_SEAM)
               ! inter-realm seam face: filled by the forest (fill_seam_from_peer_forest), nothing to do here
            case(BC_NONREFLECTING)
               ! the characteristic ghost from the first interior cell along the normal (issue #121, S2)
               call realm_edge_donor(face=face, face_kind=BC_EXTRAPOLATION, ni=ni, nj=nj, nk=nk, i=i, j=j, k=k, &
                                     iref=iref, jref=jref, kref=kref)
               call nonreflecting_ghost(gamma=self%physics%gamma, d=(face+1)/2, s=merge(1._R8P, -1._R8P, mod(face, 2_I4P) == 0_I4P), &
                                        dist=real(abs(i - iref) + abs(j - jref) + abs(k - kref), R8P) *                         &
                                             self%adam%field%dxyz((face+1)/2,b),                                                 &
                                        par=self%bc%nr_par(:,face), q1=q(1:5,iref,jref,kref,b), qg=q(1:5,i,j,k,b))
            case(BC_SHOCK_GENERATOR)
               ! the post-shock state where the shock enters, x in [x0, x1), extrapolation elsewhere (issue #121, S3)
               if (self%adam%field%x_cell(i,b) >= self%bc%sg_par(6,face) .and. &
                   self%adam%field%x_cell(i,b) < self%bc%sg_par(7,face)) then
                  q(1:5,i,j,k,b) = self%bc%sg_par(1:5,face)
               else
                  call realm_edge_donor(face=face, face_kind=BC_EXTRAPOLATION, ni=ni, nj=nj, nk=nk, i=i, j=j, k=k, &
                                        iref=iref, jref=jref, kref=kref)
                  q(:,i,j,k,b) = q(:,iref,jref,kref,b)
               endif
            case(BC_DOUBLE_MACH)
               ! the double Mach reflection faces at the stage time (issue #178, 3.7; Woodward & Colella 1984)
               call compute_face_mirror_indexes(face=face, ni=ni, nj=nj, nk=nk, i_gc=i, j_gc=j, k_gc=k,                     &
                                                idelta=idelta, jdelta=jdelta, kdelta=kdelta, i_d=iref, j_d=jref, k_d=kref)
               call double_mach_ghost(face=face, par=self%bc%dm_par(:,face), time=self%bc%dm_time,           &
                                      x=self%adam%field%x_cell(i,b), y=self%adam%field%y_cell(j,b),          &
                                      wall_sign=self%bc%wall_sign(:,2), qm=q(:,iref,jref,kref,b), qg=q(:,i,j,k,b))
            case(BC_INFLOW_DF, BC_INFLOW_RR)
               ! digital-filter and recycling inflows: written after this pass (issue #119, T3.7; #121, S5)
            case default
               call mpih%error_stop(msg=': unexpected boundary condition type '//trim(str(bc_type))//' on the crown map')
            endselect
         enddo
      enddo
   enddo
   endassociate
   contains
      subroutine hydrostatic_ghost_cell
      !< Fill the ghost `(i, j, k)` of block `b` beyond `face` from its mirror `(iref, jref, kref)` and the first
      !< interior cell `(i1, j1, k1)` along the normal (issue #73, M7-G0).
      integer(I4P) :: d     !< Normal axis.
      integer(I4P) :: dd(3) !< Index offset from the first interior cell to the ghost.

      real(R8P)    :: gs    !< The potential drop g . s from the first interior cell to the ghost.

      d = (face + 1_I4P) / 2_I4P
      dd = [i - i1, j - j1, k - k1]
      gs = self%physics%gravity%g_uniform(d) * real(dd(d), R8P) * self%adam%field%dxyz(d,b)
      ! with a cell potential (issue #81) its drop, exact whatever the potential: g . s = -(Phi_ghost - Phi_1)
      if (self%physics%gravity%has_potential) gs = gs - (self%phi_grav(i,j,k,b) - self%phi_grav(i1,j1,k1,b))
      call hydrostatic_ghost(nv=self%nv, nv_mhd=self%physics%nv_mhd, nv_entropy=self%physics%nv_entropy,            &
                             gamma=self%physics%gamma, psi_energy=psi_energy, &
                             gs=gs,                    &
                             wall_sign=self%bc%wall_sign(:,d), qm=q(:,iref,jref,kref,b), q1=q(:,i1,j1,k1,b),           &
                             qg=q(:,i,j,k,b))
      endsubroutine hydrostatic_ghost_cell
   endsubroutine set_boundary_conditions

   subroutine set_initial_conditions(self)
   !< Set initial conditions.
   class(flume_cpu_object), intent(inout) :: self !< The equation.

   call self%ic%set_initial_conditions(field=self%adam%field, q=self%q)
   endsubroutine set_initial_conditions

   subroutine update_ghost(self, q, ib_rows)
   !< Update ghost cells: intra-realm local copies, MPI exchange, boundary conditions, then the positivity blend of the
   !< inadmissible face ghosts (issue #50, D2: a coarse-to-fine seam interpolant of admissible states may be inadmissible;
   !< every other ghost is a copy or a boundary state, admissible, and untouched).
   !<
   !< Inter-realm seam ghosts are filled by the forest (`fill_seam_from_peer_forest`), not here. With `ib_rows`, the
   !< local copies and the MPI exchange fill only the ghost cells the eikonal sweeps read (`ib_maps`, #156 L2).
   class(flume_cpu_object), intent(inout)        :: self          !< The equation.
   real(R8P),               intent(inout)        :: q(1:,         &
                                                      1-self%ngc:,&
                                                      1-self%ngc:,&
                                                      1-self%ngc:,&
                                                      1:)         !< Conservative variables.
   logical,                 intent(in), optional :: ib_rows       !< Only the ghost cells of the eikonal sweeps.
   integer(I4P)                                  :: blended       !< Face ghosts blended toward the interior.
   logical                                       :: ib_rows_      !< Only the ghost cells of the eikonal sweeps, local.

   ib_rows_ = .false. ; if (present(ib_rows)) ib_rows_ = ib_rows
   ! restricted maps made from an older build of the ghost maps (a map change not followed by compute_phi): the full update
   if (ib_rows_) ib_rows_ = self%ib_maps%parent_build == self%adam%maps%ghost_maps_build
   if (ib_rows_) then
      call self%adam%field%update_ghost_local(grid=self%adam%grid, maps=self%ib_maps, q=q)
      call self%adam%field%update_ghost_mpi(grid=self%adam%grid, maps=self%ib_maps, q=q)
   else
      call self%adam%field%update_ghost_local(grid=self%adam%grid, maps=self%adam%maps, q=q)
      call self%adam%field%update_ghost_mpi(grid=self%adam%grid, maps=self%adam%maps, q=q)
   endif
   ! restricted: the boundary conditions only when a flagged cell is filled by no row; the blend only when a kept row is
   ! not a plain copy (it touches only inadmissible ghosts: the stale ones were blended when written)
   if (.not.ib_rows_ .or. self%ib_maps%restricted_uncovered) call self%set_boundary_conditions(q=q)
   if (ib_rows_ .and. .not.self%ib_maps%restricted_derived) return
   blended = 0_I4P
   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, ngc=>self%ngc, nb=>self%blocks_number, is_null=>self%adam%grid%null_xyz)
   if (has_inert_energy(self%physics%model) .and. self%physics%passive_scalars > 0_I4P) &
      call sanitize_inert_scalar_ghosts(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null, q=q)
   select case(self%physics%model)
   case(MODEL_EULER)
      call blend_inadmissible_ghosts_euler(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null, q=q, &
                                           to_anchor=.false., blended=blended)
   case(MODEL_EULER_ISO)
      call blend_inadmissible_ghosts_euler_iso(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null, q=q, &
                                               to_anchor=.true., blended=blended)
   case(MODEL_EULER_BARO) ! issue #100, P3
      call blend_inadmissible_ghosts_euler_baro(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null, q=q, &
                                               to_anchor=.true., blended=blended)
   case(MODEL_EULER_PS)
      call blend_inadmissible_ghosts_euler_ps(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null, q=q, &
                                           to_anchor=.false., blended=blended)
   case(MODEL_EULER_DE_PS)
      call blend_inadmissible_ghosts_euler_de_ps(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null, q=q, &
                                           to_anchor=.false., blended=blended)
   case(MODEL_EULER_DE)
      call blend_inadmissible_ghosts_euler_de(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null, q=q, &
                                           to_anchor=.false., blended=blended)
   case(MODEL_MHD)
      call blend_inadmissible_ghosts_mhd(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null, q=q, &
                                         to_anchor=.false., blended=blended)
   case(MODEL_MHD_ISO) ! issue #100, P5
      call blend_inadmissible_ghosts_mhd_iso(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null, q=q, &
                                         to_anchor=.true., blended=blended)
   case(MODEL_MHD_BARO) ! issue #100, P5
      call blend_inadmissible_ghosts_mhd_baro(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null, q=q, &
                                         to_anchor=.true., blended=blended)
   case(MODEL_MHD_GLM)
      call blend_inadmissible_ghosts_mhd_glm(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null, q=q, &
                                             to_anchor=.false., blended=blended)
   case(MODEL_MHD_GLM_ISO) ! issue #100, P5
      call blend_inadmissible_ghosts_mhd_glm_iso(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null, q=q, &
                                             to_anchor=.true., blended=blended)
   case(MODEL_MHD_GLM_BARO) ! issue #100, P5
      call blend_inadmissible_ghosts_mhd_glm_baro(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null, q=q, &
                                             to_anchor=.true., blended=blended)
   case(MODEL_MHD_EGLM)
      call blend_inadmissible_ghosts_mhd_eglm(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null, q=q, &
                                              to_anchor=.false., blended=blended)
   endselect
   endassociate
   if (blended > 0_I4P) print '(A)', mpih%myrankstr//'ghost positivity: '//trim(str(blended))// &
                                     ' inadmissible face ghosts blended toward the interior at step '//trim(str(self%time%it))
   endsubroutine update_ghost

   ! forest methods
   subroutine advance_one_step_forest(self, dt)
   !< Advance one full step of size `dt` (fast path: single realm, no AMR seam faces).
   class(flume_cpu_object), intent(inout) :: self !< The equation.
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
   call self%integrate
   self%time%time = self%time%time + self%time%dt
   call self%time%print_progress(nodes_number=self%adam%tree%nodes_number)
   endsubroutine advance_one_step_forest

   subroutine apply_reflux_to_stage_forest(self, stage, dt, flux_register)
   !< Apply the Berger-Colella reflux correction to the committed `q` (the forest calls it once per step, after
   !< `close_step_forest`, with the final stage).
   !<
   !< For every register face whose coarse side this realm and this rank own, the coarse skin cells receive
   !< `sgn dt / dx_coarse (F_coarse - F_fine_sum)`: the register holds the step fluxes `sum_s beta_s F_s` of both sides
   !< (`accumulate_seam_fluxes`), so the coarse flux the step used is replaced by the restricted fine one, and the
   !< coarse-fine interface conserves to round-off.
   !<
   !< The scale uses the step the update used, `time%dt`: on the last step of a time-driven run the realm caps it to
   !< land on `time_max`, and the forest's `dt` argument is the uncapped value (with it the correction was off by the
   !< ratio of the two, 1.3e-9 of the mass on sod-amr; issue #37).
   class(flume_cpu_object),     intent(inout) :: self          !< The equation.
   integer(I4P),                intent(in)    :: stage         !< Integrator stage.
   real(R8P),                   intent(in)    :: dt            !< Forest time step (unused: see the scale below).
   class(flux_register_object), intent(in)    :: flux_register !< Forest's flux register.
   real(R8P)                                  :: scale         !< Correction scale, sgn dt / dx_coarse.
   integer(I4P)                               :: f, c          !< Face, skin cell counters.
   integer(I4P)                               :: nflag, ncell  !< Troubled and owned face cells (#68 E1).
   logical                                    :: troubled_only !< Reflux policy `troubled`.
   real(R8P)                                  :: delta(1:self%nv) !< Flux mismatch of one face cell.
   integer(I4P)                               :: axis, sgn     !< Face normal axis and side.
   integer(I4P)                               :: i, j, k       !< Coarse cell indexes.
   logical                                    :: limit         !< Keep the corrected cells admissible (issue #88).
   real(R8P)                                  :: mag_w, psi_w  !< Magnetic and psi energy weights of the model.
   real(R8P)                                  :: theta         !< Admissible fraction of a cell's correction.
   integer(I4P)                               :: nclip         !< Cells whose correction was limited.
   real(R8P), allocatable                     :: q0(:,:,:,:,:) !< Interior state before the reflux (reflux_check, #172).

   if (.not.self%numerics%reflux) return
   if (.not.flux_register%is_initialized_) return
   if (flux_register%nfaces == 0_I4P) return
   if (.not.allocated(flux_register%face)) return
   if (stage /= self%ts%stages()) return
   if (self%numerics%reflux_cadence == REFLUX_CADENCE_STAGE) return ! corrected at every stage (reflux_stage)
   if (self%numerics%reflux_check) then ! the cell-by-cell check (issue #172): the state before the correction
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
      scale = real(sgn, R8P) * self%time%dt / self%adam%field%dxyz(axis,face%coarse_block)
      do c=1, face%nface_cells
         if (troubled_only) then ! reflux policy `troubled` (#68 E1): only the flagged cells are corrected
            ncell = ncell + 1_I4P
            if (.not.face%troubled(c)) cycle
            nflag = nflag + 1_I4P
         endif
         call seam_skin_cell(axis=axis, sgn=sgn, ni=self%ni, nj=self%nj, nk=self%nk, c=c, i=i, j=j, k=k)
         delta = face%F_coarse(1:self%nv,c,1) - face%F_fine_sum(1:self%nv,c,1)
         ! the well-balanced mode (issue #73, M7-G2b): the equilibrium's own mismatch is not refluxed
         if (allocated(self%seam_e)) then
            if (allocated(self%seam_e(f)%d)) delta = delta - self%seam_e(f)%d(:,c)
         endif
         ! EGLM (issue #68 G3b): B is not a conserved integral under the Derigs sources (-u div B), and refluxing it
         ! breaks the cancellation of the B_z the flux divergence generates (#78: 70 times the uniform level, 3.3
         ! without B in the reflux); rho, rho u, E and psi are refluxed
         if (self%physics%model == MODEL_MHD_EGLM) delta(IQ_BX:IQ_BZ) = 0._R8P
         if (self%physics%planetary%is_conformal) &
            call scale_conformal_reflux_delta(nv=self%nv, x=self%adam%field%x_cell(i,face%coarse_block),     &
                                              y=self%adam%field%y_cell(j,face%coarse_block),                 &
                                              x0=self%physics%planetary%x0, y0=self%physics%planetary%y0,    &
                                              inv_rmax2=self%physics%planetary%inv_rmax2,                    &
                                              cm=self%physics%planetary%cm, cdm=self%physics%planetary%cdm,  &
                                              cs=self%physics%planetary%cs, delta=delta)
         theta = 1._R8P
         if (limit) theta = reflux_positivity_theta(nv=self%nv, q=self%q(:,i,j,k,face%coarse_block), d=scale*delta, &
                                                    mag_w=mag_w, psi_w=psi_w,                                     &
                                                    cs2_inert=merge(self%physics%sound_speed**2, 0._R8P,         &
                                                                    has_inert_energy(self%physics%model)))
         if (theta < 1._R8P) then
            self%q(:,i,j,k,face%coarse_block) = self%q(:,i,j,k,face%coarse_block) + theta * (scale * delta)
            nclip = nclip + 1_I4P
         else
            self%q(:,i,j,k,face%coarse_block) = self%q(:,i,j,k,face%coarse_block) + scale * delta
         endif
      enddo
      endassociate
   enddo
   if (troubled_only .and. ncell > 0_I4P) call mpih%print_message('reflux troubled: +'//trim(str(nflag, .true.))// &
                                                                  ' of +'//trim(str(ncell, .true.))//' face cells')
   if (nclip > 0_I4P) call mpih%print_message('reflux positivity: +'//trim(str(nclip, .true.))//' coarse cells '// &
                                              'limited at step '//trim(str(self%time%it, .true.)))
   if (self%numerics%reflux_check) &
      call self%reflux_cell_check(flux_register=flux_register, q0=q0, &
                                  q1=self%q(:,1:self%ni,1:self%nj,1:self%nk,1:self%blocks_number))
   endsubroutine apply_reflux_to_stage_forest

   subroutine begin_stage_forest(self, k, K_total, dt, realm)
   !< Begin integrator stage `k` (staged path): publish the stage and compute its state.
   class(flume_cpu_object), intent(inout)                   :: self     !< The equation.
   integer(I4P),            intent(in)                      :: k        !< Stage index (1..K_total).
   integer(I4P),            intent(in)                      :: K_total  !< Forest-wide stage count for this step.
   real(R8P),               intent(in)                      :: dt       !< Time step from the forest.
   type(realm_pointer),     intent(inout), optional, target :: realm(:) !< Sibling realms (contract parity).

   self%stage_active = k
   call self%ts%begin_stage(k=k, field=self%adam%field, dt=self%time%dt, q=self%q, phi=self%ib%phi)
   if (self%ts%is_imex()) call self%solve_hevi_stage(s=k)
   ! the end_of_step seams (#132 rule 1): SELAH never writes a ghost cell, so the stage state, when it is not q itself,
   ! takes the seam ghosts of q, which hold the peer state of the step's alpha fill (#113)
   if (.not.self%ts%state_is_q(k)) call seam_ghosts_to_state(maps=self%adam%maps, cadence=CADENCE_END_OF_STEP, &
                                                            ngc=self%ngc, q=self%q, u=self%ts%stage_state())
   endsubroutine begin_stage_forest

   subroutine close_step_forest(self, dt)
   !< Close a step (staged path): assemble q, save residuals, advance time, clear the active stage.
   class(flume_cpu_object), intent(inout) :: self !< The equation.
   real(R8P),               intent(in)    :: dt   !< Time step from the forest (the local capped value is time%dt).

   call self%ts%finish_step(field=self%adam%field, dt=self%time%dt, q=self%q, dq=self%dq, phi=self%ib%phi)
   call self%save_residuals
   self%time%time = self%time%time + self%time%dt
   call self%time%print_progress(nodes_number=self%adam%tree%nodes_number)
   self%stage_active = 0_I4P
   endsubroutine close_step_forest

   subroutine compute_local_dt_forest(self, dt_local)
   !< Compute the local stability-limited time step, `dt = CFL / max(sum_d (|u_d| + a) / dx_d)` (no MPI reduction);
   !< with GLM, also `dt <= CFL / (c_h max sum_d 1 / dx_d)` (`glm_lambda`, issue #41, section 3.5). With dissipative
   !< terms the cell sum gains `2 nu sum_d 1 / dx_d^2`, `nu = max(4/3 mu / rho, gamma k / (rho cp), eta)` (issue #65,
   !< D-M4-3), and the first step logs which limit dominates.
   !<
   !< The auxiliary variables are recomputed from the committed `q` (not read from `q_aux`, which holds the last
   !< stage state); null directions do not contribute.
   class(flume_cpu_object), intent(in)  :: self        !< The equation.
   real(R8P),               intent(out) :: dt_local    !< Local stability-limited time step.
   real(R8P)                            :: lambda_max  !< Maximum of sum_d (|u_d| + a) / dx_d (+ the diffusive part).
   real(R8P)                            :: lambda_hyp  !< Maximum of the hyperbolic part (dissipative runs).
   real(R8P)                            :: lambda_dif  !< Maximum of the diffusive part (dissipative runs).
   real(R8P)                            :: re_cell_min !< Minimum cell Reynolds number (dissipative runs).
   real(R8P)                            :: tref, suth  !< Reference temperature, Sutherland constant (0: power law).
   real(R8P)                            :: omega_mu    !< Viscosity law exponent.
   real(R8P)                            :: omega_k     !< Conductivity law exponent.
   logical                              :: is_null_dt(3) !< Null axes for explicit dt (z excluded under 2D/3D HEVI).
   procedure(compute_lambda_max_dissipative_euler), pointer :: lambda_dissipative !< Kernel of the model.

   is_null_dt = [self%adam%grid%null_xyz(1), self%adam%grid%null_xyz(2),                                        &
                 self%adam%grid%null_xyz(3) .or.                                                                &
                 (self%physics%hevi%is_active .and. .not.(self%adam%grid%null_xyz(1) .and. self%adam%grid%null_xyz(2)))]
   if (self%physics%dissipation%is_active) then
      select case(self%physics%model)
      case(MODEL_EULER)
         lambda_dissipative => compute_lambda_max_dissipative_euler
      case(MODEL_EULER_PS)
         lambda_dissipative => compute_lambda_max_dissipative_euler_ps
      case(MODEL_EULER_DE_PS)
         lambda_dissipative => compute_lambda_max_dissipative_euler_de_ps
      case(MODEL_EULER_DE)
         lambda_dissipative => compute_lambda_max_dissipative_euler_de
      case(MODEL_MHD)
         lambda_dissipative => compute_lambda_max_dissipative_mhd
      case(MODEL_MHD_ISO) ! issue #100, P5
         lambda_dissipative => compute_lambda_max_dissipative_mhd_iso
      case(MODEL_MHD_BARO) ! issue #100, P5
         lambda_dissipative => compute_lambda_max_dissipative_mhd_baro
      case(MODEL_MHD_GLM)
         lambda_dissipative => compute_lambda_max_dissipative_mhd_glm
      case(MODEL_MHD_GLM_ISO) ! issue #100, P5
         lambda_dissipative => compute_lambda_max_dissipative_mhd_glm_iso
      case(MODEL_MHD_GLM_BARO) ! issue #100, P5
         lambda_dissipative => compute_lambda_max_dissipative_mhd_glm_baro
      case(MODEL_MHD_EGLM)
         lambda_dissipative => compute_lambda_max_dissipative_mhd_eglm
      case default
         call mpih%error_stop(msg=': no dissipative time step kernels for physical model "'// &
                                  self%physics%physical_model//'"')
      endselect
      call self%physics%dissipation%laws(tref=tref, suth=suth, omega_mu=omega_mu, omega_k=omega_k)
      call lambda_dissipative(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number,   &
                              gamma=self%physics%gamma, R=self%physics%R, cp=self%physics%cp,                       &
                              mu0=self%physics%dissipation%mu, k0=self%physics%dissipation%k,                       &
                              eta=self%physics%dissipation%eta, t_wall=self%wall_temperature_bound(), tref=tref, suth=suth,   &
                              omega_mu=omega_mu, omega_k=omega_k, dxyz=self%adam%field%dxyz, &
                                    is_null=is_null_dt, &
                              q=self%q, lambda_max=lambda_max, lambda_hyp=lambda_hyp, lambda_dif=lambda_dif,      &
                              re_cell_min=re_cell_min)
      if (self%time%it == 0_I4P) call self%log_dt_limit(lambda_hyp=lambda_hyp, lambda_dif=lambda_dif, &
                                                         re_cell_min=re_cell_min)
      if (has_mixed_glm(self%physics%model) .or. self%physics%model == MODEL_MHD_EGLM) &
         lambda_max = max(lambda_max, self%glm_lambda())
   else
      select case(self%physics%model)
      case(MODEL_EULER)
         if (self%ib%solids_number > 0_I4P .and. self%ib%closure == 'silw') then ! fluid cells only (#178 3.2, D5)
            call compute_lambda_max_euler(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                              &
                                          blocks_number=self%blocks_number, gamma=self%physics%gamma, R=self%physics%R, &
                                          dxyz=self%adam%field%dxyz, is_null=is_null_dt, q=self%q,                       &
                                          lambda_max=lambda_max, ib_phi=self%ib%phi)
         else
            call compute_lambda_max_euler(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                              &
                                          blocks_number=self%blocks_number, gamma=self%physics%gamma, R=self%physics%R, &
                                          dxyz=self%adam%field%dxyz, is_null=is_null_dt, q=self%q,                       &
                                          lambda_max=lambda_max)
         endif
      case(MODEL_EULER_ISO)
         call compute_lambda_max_euler_iso(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                          &
                                           blocks_number=self%blocks_number, gamma=self%physics%eos_arg, R=self%physics%R, &
                                           dxyz=self%adam%field%dxyz, is_null=self%adam%grid%null_xyz, q=self%q,     &
                                           lambda_max=lambda_max)
      case(MODEL_EULER_BARO) ! issue #100, P3
         call compute_lambda_max_euler_baro(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                          &
                                           blocks_number=self%blocks_number, gamma=self%physics%eos_arg, R=self%physics%R, &
                                           dxyz=self%adam%field%dxyz, is_null=self%adam%grid%null_xyz, q=self%q,     &
                                           lambda_max=lambda_max)
      case(MODEL_EULER_PS)
         call compute_lambda_max_euler_ps(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                              &
                                       blocks_number=self%blocks_number, gamma=self%physics%gamma, R=self%physics%R, &
                                       dxyz=self%adam%field%dxyz, is_null=is_null_dt, q=self%q,                       &
                                       lambda_max=lambda_max)
      case(MODEL_EULER_DE_PS)
         call compute_lambda_max_euler_de_ps(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                              &
                                       blocks_number=self%blocks_number, gamma=self%physics%gamma, R=self%physics%R, &
                                       dxyz=self%adam%field%dxyz, is_null=self%adam%grid%null_xyz, q=self%q,         &
                                       lambda_max=lambda_max)
      case(MODEL_EULER_DE)
         call compute_lambda_max_euler_de(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                              &
                                       blocks_number=self%blocks_number, gamma=self%physics%gamma, R=self%physics%R, &
                                       dxyz=self%adam%field%dxyz, is_null=self%adam%grid%null_xyz, q=self%q,         &
                                       lambda_max=lambda_max)
      case(MODEL_MHD)
         call compute_lambda_max_mhd(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                     gamma=self%physics%gamma, R=self%physics%R, dxyz=self%adam%field%dxyz,              &
                                     is_null=self%adam%grid%null_xyz, q=self%q, lambda_max=lambda_max)
      case(MODEL_MHD_ISO) ! issue #100, P5
         call compute_lambda_max_mhd_iso(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                     gamma=self%physics%eos_arg, R=self%physics%R, dxyz=self%adam%field%dxyz,              &
                                     is_null=self%adam%grid%null_xyz, q=self%q, lambda_max=lambda_max)
      case(MODEL_MHD_BARO) ! issue #100, P5
         call compute_lambda_max_mhd_baro(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=self%blocks_number, &
                                     gamma=self%physics%eos_arg, R=self%physics%R, dxyz=self%adam%field%dxyz,              &
                                     is_null=self%adam%grid%null_xyz, q=self%q, lambda_max=lambda_max)
      case(MODEL_MHD_GLM)
         call compute_lambda_max_mhd_glm(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                                &
                                         blocks_number=self%blocks_number, gamma=self%physics%gamma, R=self%physics%R, &
                                         dxyz=self%adam%field%dxyz, is_null=self%adam%grid%null_xyz, q=self%q,         &
                                         lambda_max=lambda_max)
         lambda_max = max(lambda_max, self%glm_lambda())
      case(MODEL_MHD_GLM_ISO) ! issue #100, P5
         call compute_lambda_max_mhd_glm_iso(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                                &
                                         blocks_number=self%blocks_number, gamma=self%physics%eos_arg, R=self%physics%R, &
                                         dxyz=self%adam%field%dxyz, is_null=self%adam%grid%null_xyz, q=self%q,         &
                                         lambda_max=lambda_max)
         lambda_max = max(lambda_max, self%glm_lambda())
      case(MODEL_MHD_GLM_BARO) ! issue #100, P5
         call compute_lambda_max_mhd_glm_baro(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                                &
                                         blocks_number=self%blocks_number, gamma=self%physics%eos_arg, R=self%physics%R, &
                                         dxyz=self%adam%field%dxyz, is_null=self%adam%grid%null_xyz, q=self%q,         &
                                         lambda_max=lambda_max)
         lambda_max = max(lambda_max, self%glm_lambda())
      case(MODEL_MHD_EGLM)
         call compute_lambda_max_mhd_eglm(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc,                                &
                                         blocks_number=self%blocks_number, gamma=self%physics%gamma, R=self%physics%R, &
                                         dxyz=self%adam%field%dxyz, is_null=self%adam%grid%null_xyz, q=self%q,         &
                                         lambda_max=lambda_max)
         lambda_max = max(lambda_max, self%glm_lambda())
      case default
         call mpih%error_stop(msg=': no CPU kernels for physical model "'//self%physics%physical_model//'"')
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
   if (self%sinks%is_active) dt_local = min(dt_local, self%sinks%dt_limit) ! half a cell per step (issue #94)
   endsubroutine compute_local_dt_forest

   subroutine end_stage_forest(self, k, K_total, dt, realm, flux_register)
   !< End integrator stage `k` (staged path): the residual of the stage state into the stepper's residual register (the
   !< per-stage reflux corrects it there), then the stepper closes the stage.
   class(flume_cpu_object),     intent(inout)                   :: self          !< The equation.
   integer(I4P),                intent(in)                      :: k             !< Stage index (1..K_total).
   integer(I4P),                intent(in)                      :: K_total       !< Forest-wide stage count.
   real(R8P),                   intent(in)                      :: dt            !< Time step from the forest.
   type(realm_pointer),         intent(inout), optional, target :: realm(:)      !< Sibling realms (parity only).
   class(flux_register_object), intent(inout), optional         :: flux_register !< Forest's flux register.
   real(R8P), pointer                                           :: u(:,:,:,:,:)  !< State of the stage.
   real(R8P), pointer                                           :: r(:,:,:,:,:)  !< Residual register of the stage.

   r => self%ts%rhs_register()
   if (self%ts%stage_uses_explicit_residual(k)) then
      if (self%ts%state_is_q(k)) then
         if (present(flux_register)) then
            call self%compute_residuals(q=self%q, dq=r, s=k, flux_register=flux_register)
         else
            call self%compute_residuals(q=self%q, dq=r, s=k)
         endif
      else
         u => self%ts%stage_state()
         if (present(flux_register)) then
            call self%compute_residuals(q=u, dq=r, s=k, flux_register=flux_register)
         else
            call self%compute_residuals(q=u, dq=r, s=k)
         endif
      endif
      if (present(flux_register) .and. self%numerics%reflux .and. self%numerics%reflux_cadence == REFLUX_CADENCE_STAGE) &
         call self%reflux_stage(s=k, dq=r)
   endif
   if (self%ts%is_low_storage_imex() .and. k == 1_I4P .and. self%time%is_to_save(cadence=self%io%residuals_save)) &
      self%dq(:,:,:,:,1:self%blocks_number) = r(:,:,:,:,1:self%blocks_number)
   call self%ts%end_stage(k=k, field=self%adam%field, dt=self%time%dt, q=self%q, phi=self%ib%phi)
   endsubroutine end_stage_forest

   subroutine reflux_stage(self, s, dq)
   !< The per-stage reflux (`[numerics] reflux_cadence = stage`, issue #81 P5c): the seam fluxes of stage `s`, with the
   !< seam gravity work of self-gravity, accumulated with weight 1 into the realm's copy of the forest's flux register,
   !< completed across the ranks, and the residual of every coarse seam cell corrected by `sgn (F_coarse - F_fine) / H`:
   !< the stage then advances the coarse cells with the restricted fine fluxes, the conservative composite scheme at
   !< every stage, and the end-of-step reflux is skipped (`apply_reflux_to_stage_forest`). Intra-realm 2:1 faces only
   !< (multi-realm runs refuse the stage cadence). The exceptions of the end-of-step reflux apply unchanged: the
   !< equilibrium's own mismatch (well-balanced mode), B under EGLM, the flagged cells only under `troubled`.
   class(flume_cpu_object), intent(inout) :: self                                     !< The equation.
   integer(I4P),            intent(in)    :: s                                        !< Runge-Kutta stage.
   real(R8P),               intent(inout) :: dq(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:) !< Stage residual.
   real(R8P)                              :: delta(1:self%nv)                         !< Flux mismatch of one face cell.
   integer(I4P)                           :: f, c, axis, sgn, i, j, k                 !< Counters, face axis and side.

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
      do c=1, face%nface_cells
         if (self%numerics%reflux_policy == REFLUX_POLICY_TROUBLED) then
            if (.not.face%troubled(c)) cycle
         endif
         call seam_skin_cell(axis=axis, sgn=sgn, ni=self%ni, nj=self%nj, nk=self%nk, c=c, i=i, j=j, k=k)
         delta = face%F_coarse(1:self%nv,c,1) - face%F_fine_sum(1:self%nv,c,1)
         if (allocated(self%seam_e)) then
            if (allocated(self%seam_e(f)%d)) delta = delta - self%seam_e(f)%d(:,c)
         endif
         if (self%physics%model == MODEL_MHD_EGLM) delta(IQ_BX:IQ_BZ) = 0._R8P
         if (self%physics%planetary%is_conformal) &
            call scale_conformal_reflux_delta(nv=self%nv, x=self%adam%field%x_cell(i,face%coarse_block),     &
                                              y=self%adam%field%y_cell(j,face%coarse_block),                 &
                                              x0=self%physics%planetary%x0, y0=self%physics%planetary%y0,    &
                                              inv_rmax2=self%physics%planetary%inv_rmax2,                    &
                                              cm=self%physics%planetary%cm, cdm=self%physics%planetary%cdm,  &
                                              cs=self%physics%planetary%cs, delta=delta)
         dq(:,i,j,k,face%coarse_block) = dq(:,i,j,k,face%coarse_block) + &
                                         real(sgn, R8P) / self%adam%field%dxyz(axis,face%coarse_block) * delta
      enddo
      endassociate
   enddo
   endassociate
   endsubroutine reflux_stage

   subroutine fill_seam_from_peer_forest(self, peer, p_idx)
   !< Fill this realm's seam ghosts for peer slot `p_idx` from the peer's interior, on the active buffers of both realms
   !< (#132 rule 2): the stepper's stage state while a stage is open and its state is not `q` itself, else `q`.
   class(flume_cpu_object), intent(inout)         :: self                           !< The equation.
   class(realm_object),     intent(in),    target :: peer                           !< Peer realm.
   integer(I4P),            intent(in)            :: p_idx                          !< Peer slot.
   integer(I4P)                                   :: c, row_start, row_count, row   !< Counters and seam map rows.
   integer(I4P)                                   :: b_send, i_send, j_send, k_send !< Peer interior cell.
   integer(I4P)                                   :: b_recv, i_recv, j_recv, k_recv !< Own seam ghost cell.
   logical                                        :: on_stage, peer_on_stage        !< Active buffer is a stage state.
   real(R8P), pointer                             :: u(:,:,:,:,:), u_peer(:,:,:,:,:) !< The stage states.

   row_start = self%adam%maps%seam_local_peer_row_start(p_idx)
   row_count = self%adam%maps%seam_local_peer_row_count(p_idx)
   select type(peer)
   class is(flume_cpu_object)
      on_stage = .false. ; peer_on_stage = .false.
      if (self%stage_active > 0_I4P) on_stage = .not.self%ts%state_is_q(self%stage_active)
      if (peer%stage_active > 0_I4P) peer_on_stage = .not.peer%ts%state_is_q(peer%stage_active)
      if (on_stage) u => self%ts%stage_state()
      if (peer_on_stage) u_peer => peer%ts%stage_state()
      associate(rows=>self%adam%maps%seam_local_map_ghost_cell)
      do c=1_I4P, row_count
         row = row_start + c - 1_I4P
         b_send = rows(row,2) ; i_send = rows(row,4) ; j_send = rows(row,5) ; k_send = rows(row,6)
         b_recv = rows(row,3) ; i_recv = rows(row,7) ; j_recv = rows(row,8) ; k_recv = rows(row,9)
         if (on_stage) then
            if (peer_on_stage) then
               u(:,i_recv,j_recv,k_recv,b_recv) = u_peer(:,i_send,j_send,k_send,b_send)
            else
               u(:,i_recv,j_recv,k_recv,b_recv) = peer%q(:,i_send,j_send,k_send,b_send)
            endif
         else
            if (peer_on_stage) then
               self%q(:,i_recv,j_recv,k_recv,b_recv) = u_peer(:,i_send,j_send,k_send,b_send)
            else
               self%q(:,i_recv,j_recv,k_recv,b_recv) = peer%q(:,i_send,j_send,k_send,b_send)
            endif
         endif
      enddo
      endassociate
   class default
      call mpih%error_stop(msg=': flume_cpu_object%fill_seam_from_peer_forest: peer realm is not a flume_cpu_object')
   endselect
   endsubroutine fill_seam_from_peer_forest

   subroutine pack_seam_cells_forest(self, p_idx, buf)
   !< Pack the ghost values of the cross-rank seam send rows of peer slot `p_idx` from the active buffer (#132 rule 2:
   !< the stepper's stage state while a stage is open and its state is not `q`, else `q`): cell copies, or the 2:1
   !< interpolations and restrictions of a refined seam (issues #40, #52; `adam_seam_exchange%pack_seam_rows`).
   class(flume_cpu_object), intent(in)  :: self          !< The realm.
   integer(I4P),            intent(in)  :: p_idx         !< Peer slot (the realm owning the ghosts).
   real(R8P),               intent(out) :: buf(:)        !< Packed values.
   real(R8P), pointer                   :: u(:,:,:,:,:)  !< Stage state.
   logical                              :: on_stage      !< The active buffer is the stage state.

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
   class(flume_cpu_object), intent(inout) :: self         !< The realm.
   integer(I4P),            intent(in)    :: p_idx        !< Peer slot (the realm owning the cells).
   real(R8P),               intent(in)    :: buf(:)       !< Packed values.
   real(R8P), pointer                     :: u(:,:,:,:,:) !< Stage state.
   logical                                :: on_stage     !< The active buffer is the stage state.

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

   subroutine finalize_forest(self)
   !< Finalize the realm: close the output files and free the data (MPI is finalized once by the forest).
   class(flume_cpu_object), intent(inout) :: self !< The equation.
   integer(I8P)                           :: n(2) !< Sharp-closure fallbacks and switches over the ranks.
   real(R8P)                              :: dmax !< Largest corrected wall defect over the ranks.

   if (self%ib%solids_number > 0_I4P .and. self%ib%closure == 'silw') then ! issue #178 3.3
      n = [self%silw_fallbacks, self%silw_switches]
      call MPI_ALLREDUCE(MPI_IN_PLACE, n, 2, MPI_INTEGER8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
      if (mpih%myrank == 0) then
         print '(A,I0,A)', 'sharp closure: ', n(1), ' ghost-point fallbacks to the wall state over the run (silw_fallbacks)'
         print '(A,I0,A)', 'sharp closure: ', n(2), ' ghost-point fills with the nonlinear weights over the run '// &
                           '(silw_switches, silw_extrapolation = '//trim(self%ib%silw_extrapolation)//')'
      endif
      dmax = self%silw_defect_max
      call MPI_ALLREDUCE(MPI_IN_PLACE, dmax, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)
      if (mpih%myrank == 0 .and. self%ib%silw_conservative) print '(A,ES10.3,A)', 'sharp closure: wall mass defect '// &
         'corrected, largest |R| / S over the stages ', dmax, ' (silw_conservative, #178 3.6)'
   endif
   call self%io%close_file_residuals
   call self%diagnostics%close_file
   call self%polar_diag%close_files
   call self%destroy_common
   if (allocated(self%flx_f)) deallocate(self%flx_f)
   if (allocated(self%fly_f)) deallocate(self%fly_f)
   if (allocated(self%flz_f)) deallocate(self%flz_f)
   if (allocated(self%lam)) deallocate(self%lam)
   nullify(self%compute_residuals)
   nullify(self%integrate)
   endsubroutine finalize_forest

   ! hooks of the library initialize_forest template (#80 P3; issue #35, section 6.1)
   subroutine initialize_app_forest(self, filename, realms_number)
   !< Template hook: the CPU backend, then the potential (the grid exists: the boundary conditions may read it, #81).
   class(flume_cpu_object), intent(inout)        :: self          !< The equation.
   character(*),            intent(in)           :: filename      !< Input file name.
   integer(I4P),            intent(in), optional :: realms_number !< Realm count; divides the per-process budget.

   call self%initialize_flume(filename=filename, realms_number=realms_number)
   call self%set_potential
   endsubroutine initialize_app_forest

   subroutine restart_state_forest(self)
   !< Template hook: the state from the restart files, the solids distance and the potential on it.
   class(flume_cpu_object), intent(inout) :: self !< The equation.

   call mpih%print_message('restart simulation from "'//trim(self%io%restart_basename)//'" files')
   call self%load_restart_files(t=self%time%it, time=self%time%time)
   call self%compute_phi
   call self%set_potential
   endsubroutine restart_state_forest

   subroutine amr_update_initial_forest(self)
   !< Template hook: one initial regrid, then the potential of the new grid.
   class(flume_cpu_object), intent(inout) :: self !< The equation.

   call self%amr_update
   call self%set_potential
   endsubroutine amr_update_initial_forest

   subroutine rebalance_initial_forest(self)
   !< Template hook: a static grid is never derefined again: balance its blocks by count, sibling sets split (issue #123,
   !< key [amr] balance_static, default on); the initial conditions are imposed on the final layout after it, and the
   !< potential (the self-gravity solver's setup is built per layout) is set again on it, as after every amr_update.
   class(flume_cpu_object), intent(inout) :: self !< The equation.

   if (self%amr%frequency == 0_I4P .and. self%amr%balance_static) then
      call self%adam%rebalance(q=self%q)
      call self%set_potential
   endif
   endsubroutine rebalance_initial_forest

   subroutine post_initial_state_forest(self)
   !< Template hook: the self-gravity potential and the sinks of the initial state, ghost update, auxiliary fields, the
   !< faces of the wall model and of the hybrid scheme, the output files, the initial output, the AMR lock.
   class(flume_cpu_object), intent(inout) :: self !< The equation.

   call self%silw_check_points ! the default's fallback, before the first time step (#178 3.4)
   if (self%physics%gravity%self_gravity) call self%solve_potential(q=self%q) ! the final initial state (issue #81)
   if (self%sinks%is_active) then ! the sinks' first kick needs their acceleration (issue #94)
      call self%compute_sink_accelerations
      self%sinks%dt_limit = self%sinks_dt_limit()
   endif
   call self%set_glm_damping
   call self%update_ghost(q=self%q)
   call self%compute_q_aux(q=self%q)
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
   class(flume_cpu_object), intent(in)  :: self !< The equation.
   logical,                 intent(out) :: done !< True if the realm is done.

   done = self%time%is_done()
   endsubroutine is_done_forest

   subroutine open_step_forest(self, dt)
   !< Open a step (staged path): time bookkeeping and Runge-Kutta stages initialization.
   class(flume_cpu_object), intent(inout) :: self !< The equation.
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
   ! the end_of_step seams: every stage reads the peer state of the last exchange, held by the ghosts of q (#113); the
   ! stage states take them at begin_stage_forest (#132 rule 1)
   call self%ts%begin_step(field=self%adam%field, q=self%q, phi=self%ib%phi)
   endsubroutine open_step_forest

   subroutine post_step_forest(self, dt, t, it, do_save_state, do_save_residuals, do_save_restart, do_amr, realm)
   !< Post-step work: the non-finite state check, the GLM c_h check, the div(B) history (MHD), fields, restart and
   !< conservation history on their cadence.
   class(flume_cpu_object), intent(inout)                   :: self              !< The equation.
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
         ! sinks (issue #94): creation (the ghost cells and the potential of the committed state), accretion, mergers,
         ! then kick-drift-kick (SELAH's Strang), the potential re-solved at the new positions
         if (self%sinks%creation) then
            call self%update_ghost(q=self%q)
            call self%solve_potential(q=self%q)
            call self%create_sinks
         endif
         if (self%sinks%accretion .or. self%sinks%creation) call self%accrete_sinks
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
   if (self%ib%conservation_history .and. self%ib_monitor_started) call self%ib_monitor_save(q=self%q) ! #178 5.1
   call self%save_simulation_data(realm=realm)
   endsubroutine post_step_forest

   subroutine sync_dual_energy(self)
   !< Synchronise the total energy and the advected entropy of the committed state, once per step (issue #91, D-M9-1).
   !<
   !< On every interior cell, with `e = E - |rho u|^2 / (2 rho)`: where `e < eta E` (`eta = [physics].(dual_energy_eta)`,
   !< the pressure-selection test of Bryan et al. 2014, eq. 43, cell-local) the internal energy is a small difference of
   !< large numbers, and the entropy is its floor: `e = max(e, e_s)`, `e_s = rho s rho^(gamma-1) / (gamma - 1)`, `E`
   !< rebuilt from it. Numerical dissipation only raises the entropy, so a cell below its adiabat (`e < e_s`) was drained
   !< by the truncation error of the total-energy scheme and is lifted back; a cell above it was heated (a shock, which
   !< the advected entropy does not see) and keeps its energy (a plain reset to `e_s` removed the heat of the cold Noh
   !< shock and blew it up). A non-positive `rho s` is never used. Then everywhere the entropy follows the energy,
   !< `rho s = (gamma - 1) e rho^(1-gamma)`. The floor only adds energy: the change and the number of lifted cells are
   !< summed over the ranks and logged when nonzero.
   class(flume_cpu_object), intent(inout) :: self      !< The equation.
   real(R8P)                              :: ke, e, p  !< Kinetic and internal energy, pressure of one cell.
   real(R8P)                              :: e_new     !< Total energy from the entropy.
   real(R8P)                              :: sums(2)   !< Total energy change times volume, lifted cells number.
   integer(I4P)                           :: b, i, j, k !< Counters.

   sums = 0._R8P
   associate(q=>self%q, gamma=>self%physics%gamma, eta=>self%physics%dual_energy_eta, dxyz=>self%adam%field%dxyz)
   !$omp parallel do collapse(4) default(shared) private(b, i, j, k, ke, e, p, e_new) reduction(+:sums)
   do b=1, self%blocks_number
      do k=1, self%nk
         do j=1, self%nj
            do i=1, self%ni
               ke = 0.5_R8P * (q(IQ_RU,i,j,k,b)**2 + q(IQ_RV,i,j,k,b)**2 + q(IQ_RW,i,j,k,b)**2) / q(IQ_R,i,j,k,b)
               e = q(IQ_RE,i,j,k,b) - ke
               if (e < eta * q(IQ_RE,i,j,k,b) .and. q(IQ_S,i,j,k,b) > 0._R8P) then
                  p = q(IQ_S,i,j,k,b) * q(IQ_R,i,j,k,b)**(gamma - 1._R8P)
                  if (e < p / (gamma - 1._R8P)) then ! below the adiabat: drained, lifted to it
                     e_new = ke + p / (gamma - 1._R8P)
                     sums(1) = sums(1) + (e_new - q(IQ_RE,i,j,k,b)) * product(dxyz(:,b))
                     sums(2) = sums(2) + 1._R8P
                     q(IQ_RE,i,j,k,b) = e_new
                     e = p / (gamma - 1._R8P)
                  endif
               endif
               q(IQ_S,i,j,k,b) = (gamma - 1._R8P) * e * q(IQ_R,i,j,k,b)**(1._R8P - gamma)
            enddo
         enddo
      enddo
   enddo
   !$omp end parallel do
   endassociate
   call MPI_ALLREDUCE(MPI_IN_PLACE, sums, 2, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   if (sums(2) > 0._R8P .and. mpih%myrank == 0) &
      print '(A)', 'dual energy: '//trim(str(nint(sums(2), I8P)))//' cold cells lifted to their adiabat at step '// &
                   trim(str(self%time%it))//', total energy raised by '//trim(str(sums(1)))
   endsubroutine sync_dual_energy

   subroutine apply_cooling(self, dt)
   !< Cool the committed state over the step just advanced, once per step (issue #93, D-M11-1: operator split).
   !<
   !< On every interior cell the internal energy `e = E - |rho u|^2 / (2 rho)` is cooled isochorically by Townsend's
   !< exact integration over `dt` (`cooled_internal_energy`) and `E` drops by the same amount; density and momentum are
   !< untouched. With the advected entropy (euler-de) the cooled cells take `rho s = (gamma - 1) e rho^(1-gamma)`:
   !< radiation lowers the entropy for real, and an entropy left on the old adiabat would let the next dual-energy
   !< floor lift a cold cooled cell back to it. The call follows `sync_dual_energy`, so every cell leaves the step with
   !< its entropy consistent with its energy, as the sync itself leaves it. The radiated energy is summed over the
   !< ranks into `cooling%radiated` (the conservation history adds it back to `E`).
   class(flume_cpu_object), intent(inout) :: self      !< The equation.
   real(R8P),               intent(in)    :: dt        !< Time step just advanced.
   real(R8P)                              :: ke, e     !< Kinetic and internal energy of one cell.
   real(R8P)                              :: e_new     !< Internal energy after the cooling.
   real(R8P)                              :: radiated  !< Energy radiated by this rank over the step.
   integer(I4P)                           :: b, i, j, k !< Counters.

   radiated = 0._R8P
   associate(q=>self%q, gamma=>self%physics%gamma, R=>self%physics%R, c=>self%physics%cooling, &
             dxyz=>self%adam%field%dxyz)
   if (has_entropy(self%physics%model)) then
      !$omp parallel do collapse(4) default(shared) private(b, i, j, k, ke, e, e_new) reduction(+:radiated)
      do b=1, self%blocks_number
         do k=1, self%nk
            do j=1, self%nj
               do i=1, self%ni
                  ke = 0.5_R8P * (q(IQ_RU,i,j,k,b)**2 + q(IQ_RV,i,j,k,b)**2 + q(IQ_RW,i,j,k,b)**2) / q(IQ_R,i,j,k,b)
                  e = q(IQ_RE,i,j,k,b) - ke
                  e_new = cooled_internal_energy(n_nodes=c%n_nodes, t_nodes=c%t_nodes, l_nodes=c%l_nodes,      &
                                                 alpha=c%alpha, y_nodes=c%y_nodes, gamma=gamma, R=R,            &
                                                 dy_rate=c%dy_rate, dt=dt, rho=q(IQ_R,i,j,k,b), e=e)
                  if (e_new < e) then
                     radiated = radiated + (e - e_new) * product(dxyz(:,b))
                     q(IQ_RE,i,j,k,b) = ke + e_new
                     ! the entropy of the internal energy the stored E holds, (ke + e_new) - ke, as the next sync reads
                     ! it: from e_new itself, one ulp of rounding in E would leave the cell below its adiabat
                     e_new = q(IQ_RE,i,j,k,b) - ke
                     q(IQ_S,i,j,k,b) = (gamma - 1._R8P) * e_new * q(IQ_R,i,j,k,b)**(1._R8P - gamma)
                  endif
               enddo
            enddo
         enddo
      enddo
      !$omp end parallel do
   else
      !$omp parallel do collapse(4) default(shared) private(b, i, j, k, ke, e, e_new) reduction(+:radiated)
      do b=1, self%blocks_number
         do k=1, self%nk
            do j=1, self%nj
               do i=1, self%ni
                  ke = 0.5_R8P * (q(IQ_RU,i,j,k,b)**2 + q(IQ_RV,i,j,k,b)**2 + q(IQ_RW,i,j,k,b)**2) / q(IQ_R,i,j,k,b)
                  e = q(IQ_RE,i,j,k,b) - ke
                  e_new = cooled_internal_energy(n_nodes=c%n_nodes, t_nodes=c%t_nodes, l_nodes=c%l_nodes,      &
                                                 alpha=c%alpha, y_nodes=c%y_nodes, gamma=gamma, R=R,            &
                                                 dy_rate=c%dy_rate, dt=dt, rho=q(IQ_R,i,j,k,b), e=e)
                  if (e_new < e) then
                     radiated = radiated + (e - e_new) * product(dxyz(:,b))
                     q(IQ_RE,i,j,k,b) = ke + e_new
                  endif
               enddo
            enddo
         enddo
      enddo
      !$omp end parallel do
   endif
   endassociate
   call MPI_ALLREDUCE(MPI_IN_PLACE, radiated, 1, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   self%physics%cooling%radiated = self%physics%cooling%radiated + radiated
   endsubroutine apply_cooling

   subroutine apply_planetary_cayley(self, dt_sub)
   !< Apply exact orthogonal 2x2 Cayley rotation over `dt_sub` to `(IQ_RU, IQ_RV)` on the host (issue #186, 1.1).
   class(flume_cpu_object), intent(inout) :: self   !< The equation.
   real(R8P),               intent(in)    :: dt_sub !< Substep duration.
   real(R8P)                              :: mc, mxc, myc, fc, ru0, rv0, ru1, rv1, dx_c, dy_c
   integer(I4P)                           :: b, i, j, k

   associate(p=>self%physics%planetary, x=>self%adam%field%x_cell, y=>self%adam%field%y_cell, q=>self%q)
   !$omp parallel do collapse(4) default(shared) private(b,i,j,k,mc,mxc,myc,fc,ru0,rv0,ru1,rv1,dx_c,dy_c)
   do b=1, self%blocks_number
      do k=1, self%nk
         do j=1, self%nj
            do i=1, self%ni
               if (p%has_sponge) then
                  dx_c = x(i,b) - p%x0
                  dy_c = y(j,b) - p%y0
                  if (dx_c * dx_c + dy_c * dy_c >= p%sp_r_out2) cycle
               endif
               call planetary_metric_point(x=x(i,b), y=y(j,b), x0=p%x0, y0=p%y0, inv_rmax2=p%inv_rmax2,           &
                                           two_omega_sgn=p%two_omega_sgn, is_conformal=p%is_conformal, cm=p%cm,   &
                                           cdm=p%cdm, cs=p%cs, m_map=mc, mx=mxc, my=myc, f_cor=fc)
               ru0 = q(IQ_RU,i,j,k,b)
               rv0 = q(IQ_RV,i,j,k,b)
               call planetary_cayley_pair(ru_in=ru0, rv_in=rv0, alpha=0.5_R8P * fc * dt_sub, ru_out=ru1, rv_out=rv1)
               q(IQ_RU,i,j,k,b) = ru1
               q(IQ_RV,i,j,k,b) = rv1
            enddo
         enddo
      enddo
   enddo
   !$omp end parallel do
   endassociate
   endsubroutine apply_planetary_cayley

   function cooling_time_min(self) result(t_cool)
   !< Return the shortest cooling time of the committed state on this rank, `t_cool = rho e / (n^2 Lambda(T))`
   !< (`huge` where nothing cools), for the `[cooling].(dt_factor)` limiter (issue #93).
   class(flume_cpu_object), intent(in) :: self       !< The equation.
   real(R8P)                           :: t_cool     !< Shortest cooling time.
   real(R8P)                           :: e, lambda  !< Internal energy and cooling function of one cell.
   integer(I4P)                        :: b, i, j, k !< Counters.

   t_cool = huge(1._R8P)
   associate(q=>self%q, gamma=>self%physics%gamma, R=>self%physics%R, c=>self%physics%cooling)
   !$omp parallel do collapse(4) default(shared) private(b, i, j, k, e, lambda) reduction(min:t_cool)
   do b=1, self%blocks_number
      do k=1, self%nk
         do j=1, self%nj
            do i=1, self%ni
               e = q(IQ_RE,i,j,k,b) - 0.5_R8P * (q(IQ_RU,i,j,k,b)**2 + q(IQ_RV,i,j,k,b)**2 + q(IQ_RW,i,j,k,b)**2) / &
                   q(IQ_R,i,j,k,b)
               lambda = cooling_function(n_nodes=c%n_nodes, t_nodes=c%t_nodes, l_nodes=c%l_nodes, alpha=c%alpha, &
                                         temperature=(gamma - 1._R8P) * e / (q(IQ_R,i,j,k,b) * R))
               if (lambda > 0._R8P) t_cool = min(t_cool, e * c%particle_mass**2 / (q(IQ_R,i,j,k,b)**2 * lambda))
            enddo
         enddo
      enddo
   enddo
   !$omp end parallel do
   endassociate
   endfunction cooling_time_min

   subroutine regrid_forest(self, regridded)
   !< Regrid the realm on the cadence of `[amr] frequency` (issue #74, M5-P2); the forest calls it after every step,
   !< before `post_step`, on the committed state (single realm: a multi-realm forest calls the phases itself, #110).
   !<
   !< On a regrid step, up to `[amr] iters` sweeps, each: the ghost cells refreshed (the markers and the prolongation
   !< read them), the markers combined into one set of flags (`mark_runtime`), the library regrid
   !< (`adam_object%amr_update`: 2:1 balance, prolongation by `[amr] regrid_prolongation`, mean restriction,
   !< redistribution, maps), and on a changed grid the solids' distance function recomputed (the solid marker of the
   !< next sweep and the immersed boundary read it); a sweep that changes nothing ends the regrid. The new state is then
   !< checked (`check_regridded_state`) and its ghosts and auxiliary variables refreshed. `regridded` tells the forest
   !< to rebuild the 2:1 flux register; the grid is replicated, so every rank returns the same value. The phases are
   !< `regrid_begin_forest`, `regrid_mark_forest` and `regrid_apply_forest` per sweep, `regrid_end_forest`.
   class(flume_cpu_object), intent(inout) :: self      !< The equation.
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
   class(flume_cpu_object), intent(inout) :: self   !< The equation.
   logical,                 intent(out)   :: active !< The realm marks its blocks at this step.

   self%regrid_phase = regrid_phases_t()
   self%regrid_phase%active = self%is_regrid_step()
   self%regrid_phase%blocks = self%blocks_number
   active = self%regrid_phase%active
   endsubroutine regrid_begin_forest

   subroutine regrid_mark_forest(self, sweep, marked)
   !< Sweep `sweep` of a regrid step: refresh the ghosts, mark, gather the marks on the replicated tree (issue #110).
   class(flume_cpu_object), intent(inout) :: self   !< The equation.
   integer(I4P),            intent(in)    :: sweep  !< Sweep, from 1.
   logical,                 intent(out)   :: marked !< The realm marked its blocks.

   marked = self%regrid_phase%active .and. sweep <= self%amr%iters
   self%regrid_phase%marked = marked
   if (.not.marked) return
   call self%update_ghost(q=self%q)
   call self%mark_runtime
   call self%adam%mpi_gather_refinement_needed(is_marked_by_field=.true.)
   endsubroutine regrid_mark_forest

   subroutine regrid_apply_forest(self, changed)
   !< Adapt to the marks on the replicated tree (`adam_object%amr_update_apply`); on a changed grid, recompute what
   !< depends on it: the solids' distance function, the potential, the sinks' gravity (issue #110).
   class(flume_cpu_object), intent(inout) :: self    !< The equation.
   logical,                 intent(out)   :: changed !< The tree changed.

   ! the prolongation reads the ghost cells: a realm that did not mark (forced by a peer) refreshes them here
   if (.not.self%regrid_phase%marked) call self%update_ghost(q=self%q)
   call self%adam%amr_update_apply(q=self%q, do_mpi_redistribute=.true., do_blocks_reorder=.false., &
                                   is_grid_changed=changed, prolongation=self%amr%regrid_prolongation)
   if (.not.changed) return
   self%regrid_phase%sweeps    = self%regrid_phase%sweeps    + 1_I4P
   self%regrid_phase%refined   = self%regrid_phase%refined   + int(size(self%adam%tree%node_to_refine,   dim=1), I4P)
   self%regrid_phase%coarsened = self%regrid_phase%coarsened + &
                                 int(size(self%adam%tree%node_to_derefine, dim=1), I4P) / self%adam%tree%ratio
   call self%compute_phi
   call self%set_potential ! the potential of the new grid (issue #81)
   call self%compute_sink_accelerations ! the gravity of the new grid at the sinks (issue #94)
   endsubroutine regrid_apply_forest

   subroutine regrid_end_forest(self, regridded)
   !< End a regrid: on a changed grid, check the new state and refresh its ghosts and auxiliary variables (issue #110).
   class(flume_cpu_object), intent(inout) :: self      !< The equation.
   logical,                 intent(out)   :: regridded !< The grid changed in some sweep.
   integer(I4P)                           :: blocks(2) !< Blocks over the ranks, before and after.

   regridded = self%regrid_phase%sweeps > 0_I4P
   if (.not.regridded) return
   self%equilibrium_stale = .true. ! the equilibrium residual of the new grid (M7-G2b), at the next step
   self%rho_eq_valid = .false.
   self%wm_filter_fresh = .true. ! the blocks moved: the wall-model averages restart from the next sample (#119)
   blocks = [self%regrid_phase%blocks, self%blocks_number]
   call MPI_ALLREDUCE(MPI_IN_PLACE, blocks, 2, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   call self%update_ghost(q=self%q)
   call self%check_regridded_state
   call self%compute_q_aux(q=self%q)
   if (mpih%myrank == 0) print '(A)', 'flume: regrid at step '//trim(str(self%time%it, .true.))//': blocks '// &
                                      trim(str(blocks(1), .true.))//' -> '//trim(str(blocks(2), .true.))//', '//  &
                                      trim(str(self%regrid_phase%refined, .true.))//' refined, '//                &
                                      trim(str(self%regrid_phase%coarsened, .true.))//' coarsened, '//            &
                                      trim(str(self%regrid_phase%sweeps, .true.))//' sweeps'
   endsubroutine regrid_end_forest

   function stages_per_step_forest(self) result(K)
   !< Return the integrator stages per step: only the Butcher form is stage-splittable (staged path).
   class(flume_cpu_object), intent(in) :: self !< The equation.
   integer(I4P)                        :: K    !< Integrator stages per step.

   K = 0_I4P
   if (self%ts%is_butcher() .or. self%ts%is_imex()) then
      K = self%ts%stages()
   else
      call mpih%error_stop(msg=': RK scheme "'//trim(self%ts%scheme)//'" is not stage-splittable: the staged forest '// &
                               'path (multi-realm, or AMR seam faces) requires a stage-splittable scheme')
   endif
   endfunction stages_per_step_forest

   ! private procedures
   subroutine compute_face_mirror_indexes(face, ni, nj, nk, i_gc, j_gc, k_gc, idelta, jdelta, kdelta, i_d, j_d, k_d)
   !< Return the donor indexes mirrored across a boundary face.
   integer(I4P), intent(in)  :: face                   !< Face index, 1 to 6.
   integer(I4P), intent(in)  :: ni, nj, nk             !< Grid dimensions.
   integer(I4P), intent(in)  :: i_gc, j_gc, k_gc       !< Ghost cell indexes.
   integer(I4P), intent(in)  :: idelta, jdelta, kdelta !< Inward steps.
   integer(I4P), intent(out) :: i_d, j_d, k_d          !< Mirrored donor indexes.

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
      call mpih%error_stop(msg=': compute_face_mirror_indexes: invalid face index '//trim(str(face)))
   endselect
   endsubroutine compute_face_mirror_indexes

   subroutine compute_flux_difference(nv, ni, nj, nk, ngc, blocks_number, is_null, freeze, dxyz, flx, fly, flz, dq, phi)
   !< Compute the residuals from the face fluxes, `dq = -sum_d (F_{d,i+1/2} - F_{d,i-1/2}) / dx_d`.
   !<
   !< A null direction weighs zero, and the residual of the variable it freezes, `freeze(d)` (0: none), is zero: the
   !< normal momentum for Euler (CHASE semantics, issue #35, section 3.4), none for MHD (issue #41, M2-P3).
   !< With immersed solids (`phi` present, its last slot the all-solids summary), the spacing of a fluid cell is cut by
   !< the solid surface (`ib_cut_spacing`, CHASE semantics, D-9).
   integer(I4P), intent(in)           :: nv                              !< Conservative variables number.
   integer(I4P), intent(in)           :: ni, nj, nk, ngc                 !< Grid dimensions.
   integer(I4P), intent(in)           :: blocks_number                   !< Actual blocks number.
   logical,      intent(in)           :: is_null(3)                      !< Null directions.
   integer(I4P), intent(in)           :: freeze(3)                       !< Variable frozen by each null direction.
   real(R8P),    intent(in)           :: dxyz(1:,1:)                     !< Blocks space steps [3, nb].
   real(R8P),    intent(in)           :: flx(1:,0:,1:,1:,1:)             !< X-face fluxes.
   real(R8P),    intent(in)           :: fly(1:,1:,0:,1:,1:)             !< Y-face fluxes.
   real(R8P),    intent(in)           :: flz(1:,1:,1:,0:,1:)             !< Z-face fluxes.
   real(R8P),    intent(inout)        :: dq(1:,1-ngc:,1-ngc:,1-ngc:,1:)  !< Residuals.
   real(R8P),    intent(in), optional :: phi(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Immersed solids distance function.
   real(R8P)                          :: wx, wy, wz                      !< Direction weights: 1 active, 0 null.
   real(R8P)                          :: dx, dy, dz                      !< Cell spacings.
   integer(I4P)                       :: ns                              !< All-solids summary slot of phi.
   integer(I4P)                       :: b, i, j, k, v                   !< Counters.

   wx = merge(0._R8P, 1._R8P, is_null(1))
   wy = merge(0._R8P, 1._R8P, is_null(2))
   wz = merge(0._R8P, 1._R8P, is_null(3))
   ns = 0_I4P ; if (present(phi)) ns = ubound(phi, dim=1)
   !$omp parallel do collapse(4) default(firstprivate) shared(dxyz, flx, fly, flz, dq, phi)
   do b=1, blocks_number
      do k=1, nk
         do j=1, nj
            do i=1, ni
               dx = dxyz(1,b) ; dy = dxyz(2,b) ; dz = dxyz(3,b)
               if (ns > 0_I4P) then
                  dx = ib_cut_spacing(phi_c=phi(ns,i,j,k,b), phi_m=phi(ns,i-1,j,k,b), phi_p=phi(ns,i+1,j,k,b), ds=dx)
                  dy = ib_cut_spacing(phi_c=phi(ns,i,j,k,b), phi_m=phi(ns,i,j-1,k,b), phi_p=phi(ns,i,j+1,k,b), ds=dy)
                  dz = ib_cut_spacing(phi_c=phi(ns,i,j,k,b), phi_m=phi(ns,i,j,k-1,b), phi_p=phi(ns,i,j,k+1,b), ds=dz)
               endif
               do v=1, nv
                  dq(v,i,j,k,b) = -(wx * (flx(v,i,j,k,b) - flx(v,i-1,j,k,b)) / dx + &
                                    wy * (fly(v,i,j,k,b) - fly(v,i,j-1,k,b)) / dy + &
                                    wz * (flz(v,i,j,k,b) - flz(v,i,j,k-1,b)) / dz)
               enddo
               if (freeze(1) > 0_I4P) dq(freeze(1),i,j,k,b) = 0._R8P
               if (freeze(2) > 0_I4P) dq(freeze(2),i,j,k,b) = 0._R8P
               if (freeze(3) > 0_I4P) dq(freeze(3),i,j,k,b) = 0._R8P
            enddo
         enddo
      enddo
   enddo
   !$omp end parallel do
   endsubroutine compute_flux_difference

   pure subroutine scale_conformal_reflux_delta(nv, x, y, x0, y0, inv_rmax2, cm, cdm, cs, delta)
   !< Scale coarse-cell reflux mismatch `delta` by `m_map^2` (scalars) and `m_map` (`IQ_RU, IQ_RV`) (issue #186, 1.1).
   integer(I4P), intent(in)    :: nv
   real(R8P),    intent(in)    :: x, y, x0, y0, inv_rmax2
   real(R8P),    intent(in)    :: cm(PLANETARY_NCOEF), cdm(PLANETARY_NCOEF), cs(PLANETARY_NCOEF)
   real(R8P),    intent(inout) :: delta(nv)
   real(R8P)                   :: mc, mc2, mxc, myc, fc
   integer(I4P)                :: v

   call planetary_metric_point(x=x, y=y, x0=x0, y0=y0, inv_rmax2=inv_rmax2, two_omega_sgn=0._R8P, &
                               is_conformal=.true., cm=cm, cdm=cdm, cs=cs, m_map=mc, mx=mxc, my=myc, f_cor=fc)
   mc2 = mc * mc
   do v=1, nv
      if (v == IQ_RU .or. v == IQ_RV) then
         delta(v) = delta(v) * mc
      else
         delta(v) = delta(v) * mc2
      endif
   enddo
   endsubroutine scale_conformal_reflux_delta

   subroutine scale_conformal_scalar_fluxes(nv, ni, nj, nk, ngc, blocks_number, x0, y0, inv_rmax2, cm, cdm, cs, &
                                            dxyz, x_cell, y_cell, flx, fly)
   !< Divide horizontal scalar face fluxes (`v /= IQ_RU, IQ_RV`) by `m_map` on the host (issue #186, 1.1).
   integer(I4P), intent(in)    :: nv, ni, nj, nk, ngc, blocks_number
   real(R8P),    intent(in)    :: x0, y0, inv_rmax2
   real(R8P),    intent(in)    :: cm(PLANETARY_NCOEF), cdm(PLANETARY_NCOEF), cs(PLANETARY_NCOEF)
   real(R8P),    intent(in)    :: dxyz(1:,1:), x_cell(1-ngc:,1:), y_cell(1-ngc:,1:)
   real(R8P),    intent(inout) :: flx(1:,0:,1:,1:,1:), fly(1:,1:,0:,1:,1:)
   real(R8P)                   :: xf, yf, mf, mx, my, fc, inv_m
   integer(I4P)                :: b, i, j, k, v

   !$omp parallel do collapse(4) default(shared) private(b,i,j,k,v,xf,mf,mx,my,fc,inv_m)
   do b=1, blocks_number
      do k=1, nk
         do j=1, nj
            do i=0, ni
               xf = x_cell(i,b) + 0.5_R8P * dxyz(1,b)
               call planetary_metric_point(x=xf, y=y_cell(j,b), x0=x0, y0=y0, inv_rmax2=inv_rmax2, two_omega_sgn=0._R8P, &
                                           is_conformal=.true., cm=cm, cdm=cdm, cs=cs, m_map=mf, mx=mx, my=my, f_cor=fc)
               inv_m = 1._R8P / mf
               do v=1, nv
                  if (v /= IQ_RU .and. v /= IQ_RV) flx(v,i,j,k,b) = flx(v,i,j,k,b) * inv_m
               enddo
            enddo
         enddo
      enddo
   enddo
   !$omp end parallel do

   !$omp parallel do collapse(4) default(shared) private(b,i,j,k,v,yf,mf,mx,my,fc,inv_m)
   do b=1, blocks_number
      do k=1, nk
         do j=0, nj
            do i=1, ni
               yf = y_cell(j,b) + 0.5_R8P * dxyz(2,b)
               call planetary_metric_point(x=x_cell(i,b), y=yf, x0=x0, y0=y0, inv_rmax2=inv_rmax2, two_omega_sgn=0._R8P, &
                                           is_conformal=.true., cm=cm, cdm=cdm, cs=cs, m_map=mf, mx=mx, my=my, f_cor=fc)
               inv_m = 1._R8P / mf
               do v=1, nv
                  if (v /= IQ_RU .and. v /= IQ_RV) fly(v,i,j,k,b) = fly(v,i,j,k,b) * inv_m
               enddo
            enddo
         enddo
      enddo
   enddo
   !$omp end parallel do
   endsubroutine scale_conformal_scalar_fluxes

   subroutine compute_conformal_flux_difference(nv, ni, nj, nk, ngc, blocks_number, is_null, freeze, x0, y0, inv_rmax2, &
                                                cm, cdm, cs, dxyz, x_cell, y_cell, q, flx, fly, flz, dq)
   !< Conformal polar stereographic flux difference + horizontal momentum curvature source on the host (issue #186, 1.1).
   integer(I4P), intent(in)    :: nv, ni, nj, nk, ngc, blocks_number
   logical,      intent(in)    :: is_null(3)
   integer(I4P), intent(in)    :: freeze(3)
   real(R8P),    intent(in)    :: x0, y0, inv_rmax2
   real(R8P),    intent(in)    :: cm(PLANETARY_NCOEF), cdm(PLANETARY_NCOEF), cs(PLANETARY_NCOEF)
   real(R8P),    intent(in)    :: dxyz(1:,1:), x_cell(1-ngc:,1:), y_cell(1-ngc:,1:)
   real(R8P),    intent(in)    :: q(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(in)    :: flx(1:,0:,1:,1:,1:), fly(1:,1:,0:,1:,1:), flz(1:,1:,1:,0:,1:)
   real(R8P),    intent(inout) :: dq(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P)                   :: wx, wy, wz, dx, dy, dz, mc, mc2, mxc, myc, fc, inv_rho, ru, rv, ruu_rvv, two_ruv
   integer(I4P)                :: b, i, j, k, v

   wx = merge(0._R8P, 1._R8P, is_null(1))
   wy = merge(0._R8P, 1._R8P, is_null(2))
   wz = merge(0._R8P, 1._R8P, is_null(3))
   !$omp parallel do collapse(4) default(firstprivate) shared(dxyz,x_cell,y_cell,q,flx,fly,flz,dq,cm,cdm,cs)
   do b=1, blocks_number
      do k=1, nk
         do j=1, nj
            do i=1, ni
               dx = dxyz(1,b) ; dy = dxyz(2,b) ; dz = dxyz(3,b)
               call planetary_metric_point(x=x_cell(i,b), y=y_cell(j,b), x0=x0, y0=y0, inv_rmax2=inv_rmax2, &
                                           two_omega_sgn=0._R8P, is_conformal=.true., cm=cm, cdm=cdm, cs=cs, &
                                           m_map=mc, mx=mxc, my=myc, f_cor=fc)
               mc2 = mc * mc
               do v=1, nv
                  if (v == IQ_RU .or. v == IQ_RV) then
                     dq(v,i,j,k,b) = -(mc * (wx * (flx(v,i,j,k,b) - flx(v,i-1,j,k,b)) / dx + &
                                             wy * (fly(v,i,j,k,b) - fly(v,i,j-1,k,b)) / dy) + &
                                       wz * (flz(v,i,j,k,b) - flz(v,i,j,k-1,b)) / dz)
                  else
                     dq(v,i,j,k,b) = -(mc2 * (wx * (flx(v,i,j,k,b) - flx(v,i-1,j,k,b)) / dx + &
                                              wy * (fly(v,i,j,k,b) - fly(v,i,j-1,k,b)) / dy) + &
                                       wz * (flz(v,i,j,k,b) - flz(v,i,j,k-1,b)) / dz)
                  endif
               enddo
               ru      = q(IQ_RU,i,j,k,b)
               rv      = q(IQ_RV,i,j,k,b)
               inv_rho = 1._R8P / q(IQ_R,i,j,k,b)
               ruu_rvv = (ru * ru - rv * rv) * inv_rho
               two_ruv = 2._R8P * ru * rv * inv_rho
               dq(IQ_RU,i,j,k,b) = dq(IQ_RU,i,j,k,b) + ruu_rvv * mxc + two_ruv * myc
               dq(IQ_RV,i,j,k,b) = dq(IQ_RV,i,j,k,b) - ruu_rvv * myc + two_ruv * mxc
               if (freeze(1) > 0_I4P) dq(freeze(1),i,j,k,b) = 0._R8P
               if (freeze(2) > 0_I4P) dq(freeze(2),i,j,k,b) = 0._R8P
               if (freeze(3) > 0_I4P) dq(freeze(3),i,j,k,b) = 0._R8P
            enddo
         enddo
      enddo
   enddo
   !$omp end parallel do
   endsubroutine compute_conformal_flux_difference

   subroutine add_planetary_coriolis(ni, nj, nk, ngc, blocks_number, x0, y0, inv_rmax2, two_omega_sgn, is_conformal, &
                                     cm, cdm, cs, x_cell, y_cell, q, dq)
   !< Add explicit stage Coriolis source `( +f_cor rho v, -f_cor rho u )` on the host (issue #186, 1.1).
   integer(I4P), intent(in)    :: ni, nj, nk, ngc, blocks_number
   real(R8P),    intent(in)    :: x0, y0, inv_rmax2, two_omega_sgn
   logical,      intent(in)    :: is_conformal
   real(R8P),    intent(in)    :: cm(PLANETARY_NCOEF), cdm(PLANETARY_NCOEF), cs(PLANETARY_NCOEF)
   real(R8P),    intent(in)    :: x_cell(1-ngc:,1:), y_cell(1-ngc:,1:)
   real(R8P),    intent(in)    :: q(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(inout) :: dq(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P)                   :: mc, mxc, myc, fc
   integer(I4P)                :: b, i, j, k

   !$omp parallel do collapse(4) default(shared) private(b,i,j,k,mc,mxc,myc,fc)
   do b=1, blocks_number
      do k=1, nk
         do j=1, nj
            do i=1, ni
               call planetary_metric_point(x=x_cell(i,b), y=y_cell(j,b), x0=x0, y0=y0, inv_rmax2=inv_rmax2, &
                                           two_omega_sgn=two_omega_sgn, is_conformal=is_conformal, cm=cm,   &
                                           cdm=cdm, cs=cs, m_map=mc, mx=mxc, my=myc, f_cor=fc)
               dq(IQ_RU,i,j,k,b) = dq(IQ_RU,i,j,k,b) + fc * q(IQ_RV,i,j,k,b)
               dq(IQ_RV,i,j,k,b) = dq(IQ_RV,i,j,k,b) - fc * q(IQ_RU,i,j,k,b)
            enddo
         enddo
      enddo
   enddo
   !$omp end parallel do
   endsubroutine add_planetary_coriolis

   subroutine add_planetary_basal_source(ni, nj, nk, ngc, blocks_number, x0, y0, inv_rmax2, is_conformal, g_reduced, &
                                         topo_amp, topo_rad, topo_wid, has_deep_cheb, cm, cdm, cs, chb, cdhb,        &
                                         x_cell, y_cell, q, dq)
   !< Add 1.5-layer basal topography / deep-wind geopotential source `-g' rho m_map grad h_B` to `(IQ_RU, IQ_RV)` (#186, 1.2).
   integer(I4P), intent(in)    :: ni, nj, nk, ngc, blocks_number
   real(R8P),    intent(in)    :: x0, y0, inv_rmax2, g_reduced, topo_amp, topo_rad, topo_wid
   logical,      intent(in)    :: is_conformal, has_deep_cheb
   real(R8P),    intent(in)    :: cm(PLANETARY_NCOEF), cdm(PLANETARY_NCOEF), cs(PLANETARY_NCOEF)
   real(R8P),    intent(in)    :: chb(PLANETARY_DEEP_NCOEF), cdhb(PLANETARY_DEEP_NCOEF)
   real(R8P),    intent(in)    :: x_cell(1-ngc:,1:), y_cell(1-ngc:,1:)
   real(R8P),    intent(in)    :: q(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(inout) :: dq(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P)                   :: mc, mxc, myc, fc, hb, hbx, hby, fac
   integer(I4P)                :: b, i, j, k

   !$omp parallel do collapse(4) default(shared) private(b,i,j,k,mc,mxc,myc,fc,hb,hbx,hby,fac)
   do b=1, blocks_number
      do k=1, nk
         do j=1, nj
            do i=1, ni
               call planetary_metric_point(x=x_cell(i,b), y=y_cell(j,b), x0=x0, y0=y0, inv_rmax2=inv_rmax2,    &
                                           two_omega_sgn=0._R8P, is_conformal=is_conformal, cm=cm, cdm=cdm,    &
                                           cs=cs, m_map=mc, mx=mxc, my=myc, f_cor=fc)
               call planetary_topo_point(x=x_cell(i,b), y=y_cell(j,b), x0=x0, y0=y0, inv_rmax2=inv_rmax2,      &
                                         topo_amp=topo_amp, topo_rad=topo_rad, topo_wid=topo_wid,              &
                                         has_deep_cheb=has_deep_cheb, chb=chb, cdhb=cdhb, hb=hb, hbx=hbx, hby=hby)
               fac = -g_reduced * mc * q(IQ_R,i,j,k,b)
               dq(IQ_RU,i,j,k,b) = dq(IQ_RU,i,j,k,b) + fac * hbx
               dq(IQ_RV,i,j,k,b) = dq(IQ_RV,i,j,k,b) + fac * hby
            enddo
         enddo
      enddo
   enddo
   !$omp end parallel do
   endsubroutine add_planetary_basal_source

   subroutine add_hyperviscosity(ni, nj, nk, ngc, blocks_number, nu4, is_null, freeze, is_conformal, x0, y0, &
                                 inv_rmax2, cm, cdm, cs, dxyz, x_cell, y_cell, q, q_aux, dq)
   !< Add isotropic mirror-symmetric biharmonic momentum hyperviscosity `-nu_4 rho m_map^4 Delta^2 u` (#186, 1.2).
   integer(I4P), intent(in)    :: ni, nj, nk, ngc, blocks_number
   real(R8P),    intent(in)    :: nu4, x0, y0, inv_rmax2
   logical,      intent(in)    :: is_null(3), is_conformal
   integer(I4P), intent(in)    :: freeze(3)
   real(R8P),    intent(in)    :: cm(PLANETARY_NCOEF), cdm(PLANETARY_NCOEF), cs(PLANETARY_NCOEF)
   real(R8P),    intent(in)    :: dxyz(1:,1:), x_cell(1-ngc:,1:), y_cell(1-ngc:,1:)
   real(R8P),    intent(in)    :: q(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(in)    :: q_aux(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(inout) :: dq(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   logical                     :: ax, ay, az
   integer(I4P)                :: ia_comp(3), iq_comp(3), c, ia, b, i, j, k
   real(R8P)                   :: idx2, idy2, idz2, idx4, idy4, idz4, mc, mxc, myc, fc, m4, coef, u0, bih

   ax = .not.is_null(1) ; ay = .not.is_null(2) ; az = .not.is_null(3)
   ia_comp = [IA_U, IA_V, IA_W]
   iq_comp = [IQ_RU, IQ_RV, IQ_RW]
   !$omp parallel do collapse(4) default(shared) &
   !$omp& private(b,i,j,k,c,ia,idx2,idy2,idz2,idx4,idy4,idz4,mc,mxc,myc,fc,m4,coef,u0,bih)
   do b=1, blocks_number
      do k=1, nk
         do j=1, nj
            do i=1, ni
               idx2 = 1._R8P / (dxyz(1,b) * dxyz(1,b)) ; idx4 = idx2 * idx2
               idy2 = 1._R8P / (dxyz(2,b) * dxyz(2,b)) ; idy4 = idy2 * idy2
               idz2 = 1._R8P / (dxyz(3,b) * dxyz(3,b)) ; idz4 = idz2 * idz2
               m4 = 1._R8P
               if (is_conformal) then
                  call planetary_metric_point(x=x_cell(i,b), y=y_cell(j,b), x0=x0, y0=y0, inv_rmax2=inv_rmax2, &
                                              two_omega_sgn=0._R8P, is_conformal=.true., cm=cm, cdm=cdm,       &
                                              cs=cs, m_map=mc, mx=mxc, my=myc, f_cor=fc)
                  m4 = (mc * mc) * (mc * mc)
               endif
               coef = -nu4 * m4 * q(IQ_R,i,j,k,b)
               do c=1, 3
                  if (freeze(c) > 0_I4P) cycle
                  ia  = ia_comp(c)
                  u0  = q_aux(ia,i,j,k,b)
                  bih = 0._R8P
                  if (ax) bih = bih + (((q_aux(ia,i+2,j,k,b) + q_aux(ia,i-2,j,k,b)) - &
                                       4._R8P * (q_aux(ia,i+1,j,k,b) + q_aux(ia,i-1,j,k,b))) + 6._R8P * u0) * idx4
                  if (ay) bih = bih + (((q_aux(ia,i,j+2,k,b) + q_aux(ia,i,j-2,k,b)) - &
                                       4._R8P * (q_aux(ia,i,j+1,k,b) + q_aux(ia,i,j-1,k,b))) + 6._R8P * u0) * idy4
                  if (az) bih = bih + (((q_aux(ia,i,j,k+2,b) + q_aux(ia,i,j,k-2,b)) - &
                                       4._R8P * (q_aux(ia,i,j,k+1,b) + q_aux(ia,i,j,k-1,b))) + 6._R8P * u0) * idz4
                  if (ax .and. ay) bih = bih + 2._R8P * ((((q_aux(ia,i+1,j+1,k,b) + q_aux(ia,i-1,j-1,k,b)) +   &
                                                           (q_aux(ia,i+1,j-1,k,b) + q_aux(ia,i-1,j+1,k,b))) -  &
                                                          2._R8P * ((q_aux(ia,i+1,j,k,b) + q_aux(ia,i-1,j,k,b)) + &
                                                                    (q_aux(ia,i,j+1,k,b) + q_aux(ia,i,j-1,k,b)))) + &
                                                         4._R8P * u0) * (idx2 * idy2)
                  if (ax .and. az) bih = bih + 2._R8P * ((((q_aux(ia,i+1,j,k+1,b) + q_aux(ia,i-1,j,k-1,b)) +   &
                                                           (q_aux(ia,i+1,j,k-1,b) + q_aux(ia,i-1,j,k+1,b))) -  &
                                                          2._R8P * ((q_aux(ia,i+1,j,k,b) + q_aux(ia,i-1,j,k,b)) + &
                                                                    (q_aux(ia,i,j,k+1,b) + q_aux(ia,i,j,k-1,b)))) + &
                                                         4._R8P * u0) * (idx2 * idz2)
                  if (ay .and. az) bih = bih + 2._R8P * ((((q_aux(ia,i,j+1,k+1,b) + q_aux(ia,i,j-1,k-1,b)) +   &
                                                           (q_aux(ia,i,j+1,k-1,b) + q_aux(ia,i,j-1,k+1,b))) -  &
                                                          2._R8P * ((q_aux(ia,i,j+1,k,b) + q_aux(ia,i,j-1,k,b)) + &
                                                                    (q_aux(ia,i,j,k+1,b) + q_aux(ia,i,j,k-1,b)))) + &
                                                         4._R8P * u0) * (idy2 * idz2)
                  dq(iq_comp(c),i,j,k,b) = dq(iq_comp(c),i,j,k,b) + coef * bih
               enddo
            enddo
         enddo
      enddo
   enddo
   !$omp end parallel do
   endsubroutine add_hyperviscosity

   subroutine add_planetary_sponge(nv, ni, nj, nk, ngc, blocks_number, iq_s1, x0, y0, r_in2, r_out2, inv_dr2_out, &
                                   inv_span2, sponge_rate, ch_sp, com_sp, chq_sp, x_cell, y_cell, q, dq)
   !< Apply axisymmetric circular outer sponge relaxation (`r_in < r < r_out`) and clamped equilibrium collar
   !< (`dq = 0` for `r >= r_out`) on the host (#186, G1).
   integer(I4P), intent(in)    :: nv, ni, nj, nk, ngc, blocks_number, iq_s1
   real(R8P),    intent(in)    :: x0, y0, r_in2, r_out2, inv_dr2_out, inv_span2, sponge_rate
   real(R8P),    intent(in)    :: ch_sp(PLANETARY_SPONGE_NCOEF)
   real(R8P),    intent(in)    :: com_sp(PLANETARY_SPONGE_NCOEF)
   real(R8P),    intent(in)    :: chq_sp(PLANETARY_SPONGE_NCOEF)
   real(R8P),    intent(in)    :: x_cell(1-ngc:,1:), y_cell(1-ngc:,1:)
   real(R8P),    intent(in)    :: q(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(inout) :: dq(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P), parameter        :: HALF_PI = 0.5_R8P * acos(-1._R8P)
   real(R8P)                   :: dx, dy, r2, h_eq, ru_eq, rv_eq, hq_eq, s_sp, sig
   integer(I4P)                :: b, i, j, k, v

   !$omp parallel do collapse(4) default(shared) private(b,i,j,k,v,dx,dy,r2,h_eq,ru_eq,rv_eq,hq_eq,s_sp,sig)
   do b=1, blocks_number
      do k=1, nk
         do j=1, nj
            do i=1, ni
               dx = x_cell(i,b) - x0
               dy = y_cell(j,b) - y0
               r2 = dx * dx + dy * dy
               if (r2 > r_in2) then
                  if (r2 >= r_out2) then
                     do v=1, nv
                        dq(v,i,j,k,b) = 0._R8P
                     enddo
                  else
                     call planetary_sponge_point(x=x_cell(i,b), y=y_cell(j,b), x0=x0, y0=y0, r_in2=r_in2,          &
                                                 inv_span2=inv_span2, ch_sp=ch_sp, com_sp=com_sp, chq_sp=chq_sp,   &
                                                 h_eq=h_eq, ru_eq=ru_eq, rv_eq=rv_eq, hq_eq=hq_eq)
                     s_sp = sin(HALF_PI * (r2 - r_in2) * inv_dr2_out)
                     sig  = sponge_rate * (s_sp * s_sp)
                     dq(IQ_R,i,j,k,b)  = dq(IQ_R,i,j,k,b)  - sig * (q(IQ_R,i,j,k,b)  - h_eq)
                     dq(IQ_RU,i,j,k,b) = dq(IQ_RU,i,j,k,b) - sig * (q(IQ_RU,i,j,k,b) - ru_eq)
                     dq(IQ_RV,i,j,k,b) = dq(IQ_RV,i,j,k,b) - sig * (q(IQ_RV,i,j,k,b) - rv_eq)
                     if (iq_s1 > 0_I4P) dq(iq_s1,i,j,k,b) = dq(iq_s1,i,j,k,b) - sig * (q(iq_s1,i,j,k,b) - hq_eq)
                  endif
               endif
            enddo
         enddo
      enddo
   enddo
   !$omp end parallel do
   endsubroutine add_planetary_sponge

   subroutine compute_inert_scalars_aux(ni, nj, nk, ngc, blocks_number, q, q_aux)
   !< Populate specific passive scalars `q_aux(IA_S..IA_S+NS_MAX-1) = q(NV_EULER+1..NV_EULER+NS_MAX) / q(IQ_R)` (#186, 1.2).
   integer(I4P), intent(in)    :: ni, nj, nk, ngc, blocks_number
   real(R8P),    intent(in)    :: q(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(inout) :: q_aux(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P)                   :: inv_r
   integer(I4P)                :: b, i, j, k, s

   !$omp parallel do collapse(4) default(shared) private(b,i,j,k,s,inv_r)
   do b=1, blocks_number
      do k=1-ngc, nk+ngc
         do j=1-ngc, nj+ngc
            do i=1-ngc, ni+ngc
               inv_r = 1._R8P / q(IQ_R,i,j,k,b)
               do s=1, NS_MAX
                  q_aux(IA_S+s-1,i,j,k,b) = q(NV_EULER+s,i,j,k,b) * inv_r
               enddo
            enddo
         enddo
      enddo
   enddo
   !$omp end parallel do
   endsubroutine compute_inert_scalars_aux

   subroutine compute_inert_scalar_fluxes(di, dj, dk, ni, nj, nk, ngc, blocks_number, nscalars, S, eps, sigma, q_aux, fl)
   !< Compute conservative mass-flux-upwind WENO face fluxes for passive scalars `NV_EULER+1..NV_EULER+NS_MAX` (#186, 1.2).
   integer(I4P), intent(in)    :: di, dj, dk, ni, nj, nk, ngc, blocks_number, nscalars, S
   real(R8P),    intent(in)    :: eps, sigma
   real(R8P),    intent(in)    :: q_aux(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(inout) :: fl(1:,1-di:,1-dj:,1-dk:,1:)
   real(R8P)                   :: s_sten(1-S_MAX:S_MAX), mf
   integer(I4P)                :: b, i, j, k, m, ns

   !$omp parallel do collapse(4) default(shared) private(b,i,j,k,m,ns,s_sten,mf)
   do b=1, blocks_number
      do k=1-dk, nk
         do j=1-dj, nj
            do i=1-di, ni
               mf        = fl(IQ_R,i,j,k,b)
               s_sten    = 0._R8P
               do ns=1, nscalars
                  do m=1-S, S
                     s_sten(m) = q_aux(IA_S+ns-1,i+m*di,j+m*dj,k+m*dk,b)
                  enddo
                  fl(NV_EULER+ns,i,j,k,b) = inert_scalar_flux_1d(S=S, eps=eps, sigma=sigma, s_sten=s_sten, mass_flux=mf)
               enddo
               do ns=nscalars+1, NS_MAX
                  fl(NV_EULER+ns,i,j,k,b) = 0._R8P
               enddo
            enddo
         enddo
      enddo
   enddo
   !$omp end parallel do
   endsubroutine compute_inert_scalar_fluxes

   subroutine count_nonfinite_inert_scalars(ni, nj, nk, ngc, blocks_number, q, n)
   !< Add non-finite count over passive scalar slots `NV_EULER+1..NV_EULER+NS_MAX` on barotropic/isothermal Euler (#186).
   integer(I4P), intent(in)    :: ni, nj, nk, ngc, blocks_number
   real(R8P),    intent(in)    :: q(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   integer(I8P), intent(inout) :: n
   integer(I8P), parameter     :: EXPONENT_MASK = 2047_I8P
   integer(I8P)                :: n_s
   integer(I4P)                :: b, i, j, k, v

   n_s = 0_I8P
   !$omp parallel do collapse(4) default(shared) private(b,i,j,k,v) reduction(+:n_s)
   do b=1, blocks_number
      do k=1, nk
         do j=1, nj
            do i=1, ni
               do v=NV_EULER+1, NV_EULER+NS_MAX
                  if (iand(ishft(transfer(q(v,i,j,k,b), 0_I8P), -52), EXPONENT_MASK) == EXPONENT_MASK) n_s = n_s + 1_I8P
               enddo
            enddo
         enddo
      enddo
   enddo
   !$omp end parallel do
   n = n + n_s
   endsubroutine count_nonfinite_inert_scalars

   subroutine sanitize_inert_scalar_ghosts(ni, nj, nk, ngc, blocks_number, is_null, q)
   !< Copy passive scalar slots `NV_EULER+1..NV_EULER+NS_MAX` from the interior anchor whenever a face ghost is
   !< inadmissible (`q(IQ_R) <= 0` or non-finite), matching `blend_inadmissible_ghosts` with `to_anchor = .true.` (#186).
   integer(I4P), intent(in)    :: ni, nj, nk, ngc, blocks_number
   logical,      intent(in)    :: is_null(3)
   real(R8P),    intent(inout) :: q(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   integer(I8P), parameter     :: EXPONENT_MASK = 2047_I8P
   integer(I4P)                :: lo(3), hi(3), ia(3), ii, jj, kk, b, i, j, k, d, s, g, v
   logical                     :: bad

   do d=1, 3
      if (is_null(d)) cycle
      do s=0, 1
         do g=1, ngc
            lo = 1_I4P ; hi = [ni, nj, nk] ; ia = 0_I4P
            ia(d) = merge(1_I4P, hi(d), s == 0)
            lo(d) = merge(1_I4P - g, hi(d) + g, s == 0)
            hi(d) = lo(d)
            !$omp parallel do collapse(4) default(shared) private(b,i,j,k,v,ii,jj,kk,bad)
            do b=1, blocks_number
               do k=lo(3), hi(3)
                  do j=lo(2), hi(2)
                     do i=lo(1), hi(1)
                        ii  = merge(ia(1), i, d == 1)
                        jj  = merge(ia(2), j, d == 2)
                        kk  = merge(ia(3), k, d == 3)
                        bad = .not.(q(IQ_R,i,j,k,b) > 0._R8P)
                        do v=1, NV_EULER+NS_MAX
                           if (iand(ishft(transfer(q(v,i,j,k,b), 0_I8P), -52), EXPONENT_MASK) == EXPONENT_MASK) bad = .true.
                        enddo
                        if (bad) q(NV_EULER+1:NV_EULER+NS_MAX,i,j,k,b) = q(NV_EULER+1:NV_EULER+NS_MAX,ii,jj,kk,b)
                     enddo
                  enddo
               enddo
            enddo
            !$omp end parallel do
         enddo
      enddo
   enddo
   endsubroutine sanitize_inert_scalar_ghosts

   subroutine add_gravity_sources(ni, nj, nk, ngc, blocks_number, g, q, flx, fly, flz, gc, dq)
   !< Add the external gravity sources (issue #73, M7-G1): `rho g` to the momentum and, from the face mass fluxes the
   !< continuity equation used, `1/2 sum_d g_d (F^rho_{d,i+1/2} + F^rho_{d,i-1/2})` to the energy (Mikami et al. 2008,
   !< Mullen et al. 2021: with a static potential the total energy `E + rho Phi` is then conserved exactly, while the
   !< cell-centred `rho u . g` is not), plus its fourth-order correction `gc` (M7-G2a, `compute_gravity_correction`).
   !< A component of g along a null direction is refused at initialisation.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc                 !< Grid dimensions.
   integer(I4P), intent(in)    :: blocks_number                   !< Actual blocks number.
   real(R8P),    intent(in)    :: g(3)                            !< Gravity.
   real(R8P),    intent(in)    :: q(1:,1-ngc:,1-ngc:,1-ngc:,1:)   !< Conservative variables.
   real(R8P),    intent(in)    :: flx(1:,0:,1:,1:,1:)             !< X-face fluxes.
   real(R8P),    intent(in)    :: fly(1:,1:,0:,1:,1:)             !< Y-face fluxes.
   real(R8P),    intent(in)    :: flz(1:,1:,1:,0:,1:)             !< Z-face fluxes.
   real(R8P),    intent(in)    :: gc(1:,1-ngc:,1-ngc:,1-ngc:,1:)  !< Fourth-order correction of the energy source.
   real(R8P),    intent(inout) :: dq(1:,1-ngc:,1-ngc:,1-ngc:,1:)  !< Residuals.
   integer(I4P)                :: b, i, j, k                      !< Counters.

   !$omp parallel do collapse(4) default(firstprivate) shared(q, flx, fly, flz, gc, dq)
   do b=1, blocks_number
      do k=1, nk
         do j=1, nj
            do i=1, ni
               dq(IQ_RU:IQ_RW,i,j,k,b) = dq(IQ_RU:IQ_RW,i,j,k,b) + q(IQ_R,i,j,k,b) * g
               dq(IQ_RE,i,j,k,b) = dq(IQ_RE,i,j,k,b) + 0.5_R8P * (g(1) * (flx(IQ_R,i,j,k,b) + flx(IQ_R,i-1,j,k,b)) + &
                                                                  g(2) * (fly(IQ_R,i,j,k,b) + fly(IQ_R,i,j-1,k,b)) + &
                                                                  g(3) * (flz(IQ_R,i,j,k,b) + flz(IQ_R,i,j,k-1,b))) + &
                                 gc(1,i,j,k,b)
            enddo
         enddo
      enddo
   enddo
   !$omp end parallel do
   endsubroutine add_gravity_sources

   subroutine add_potential_sources(ni, nj, nk, ngc, blocks_number, is_null, dxyz, phi, q, flx, fly, flz, dq)
   !< Add the gravity of the cell potential (issue #81, M8-P1). The face gravity is `g_{d,i+1/2} = -(Phi_{i+1} - Phi_i)
   !< / dx_d`, the cell gravity the mean of the cell's two faces; the momentum gains `rho` times the cell gravity, the
   !< energy `1/2 sum_d (g_{d,i+1/2} F^rho_{d,i+1/2} + g_{d,i-1/2} F^rho_{d,i-1/2})` from the face mass fluxes of the
   !< continuity equation: the face form of `add_gravity_sources` with a gravity per face. Summed over the cells the
   !< energy source is `sum_i Phi_i (F_{i+1/2} - F_{i-1/2}) / dx`, so with a static potential `E + rho Phi` is conserved
   !< exactly, and with a self-gravitating one (a symmetric discrete Laplacian) `E + rho Phi / 2` (Mullen et al. 2021).
   !< Second order: no fourth-order correction (issue #81, D-81-4).
   integer(I4P), intent(in)    :: ni, nj, nk, ngc                 !< Grid dimensions.
   integer(I4P), intent(in)    :: blocks_number                   !< Actual blocks number.
   logical,      intent(in)    :: is_null(3)                      !< Null directions.
   real(R8P),    intent(in)    :: dxyz(1:,1:)                     !< Blocks space steps [3, nb].
   real(R8P),    intent(in)    :: phi(1-ngc:,1-ngc:,1-ngc:,1:)    !< Gravitational potential, ghosts filled.
   real(R8P),    intent(in)    :: q(1:,1-ngc:,1-ngc:,1-ngc:,1:)   !< Conservative variables.
   real(R8P),    intent(in)    :: flx(1:,0:,1:,1:,1:)             !< X-face fluxes.
   real(R8P),    intent(in)    :: fly(1:,1:,0:,1:,1:)             !< Y-face fluxes.
   real(R8P),    intent(in)    :: flz(1:,1:,1:,0:,1:)             !< Z-face fluxes.
   real(R8P),    intent(inout) :: dq(1:,1-ngc:,1-ngc:,1-ngc:,1:)  !< Residuals.
   real(R8P)                   :: gr, gl                          !< Gravity of the right and left faces.
   real(R8P)                   :: gm(3)                           !< Cell gravity.
   real(R8P)                   :: se                              !< Energy source.
   integer(I4P)                :: b, i, j, k                      !< Counters.

   !$omp parallel do collapse(4) default(firstprivate) shared(dxyz, phi, q, flx, fly, flz, dq)
   do b=1, blocks_number
      do k=1, nk
         do j=1, nj
            do i=1, ni
               gm = 0._R8P
               se = 0._R8P
               if (.not.is_null(1)) then
                  gr = -(phi(i+1,j,k,b) - phi(i,j,k,b)) / dxyz(1,b)
                  gl = -(phi(i,j,k,b) - phi(i-1,j,k,b)) / dxyz(1,b)
                  gm(1) = 0.5_R8P * (gr + gl)
                  se = se + 0.5_R8P * (gr * flx(IQ_R,i,j,k,b) + gl * flx(IQ_R,i-1,j,k,b))
               endif
               if (.not.is_null(2)) then
                  gr = -(phi(i,j+1,k,b) - phi(i,j,k,b)) / dxyz(2,b)
                  gl = -(phi(i,j,k,b) - phi(i,j-1,k,b)) / dxyz(2,b)
                  gm(2) = 0.5_R8P * (gr + gl)
                  se = se + 0.5_R8P * (gr * fly(IQ_R,i,j,k,b) + gl * fly(IQ_R,i,j-1,k,b))
               endif
               if (.not.is_null(3)) then
                  gr = -(phi(i,j,k+1,b) - phi(i,j,k,b)) / dxyz(3,b)
                  gl = -(phi(i,j,k,b) - phi(i,j,k-1,b)) / dxyz(3,b)
                  gm(3) = 0.5_R8P * (gr + gl)
                  se = se + 0.5_R8P * (gr * flz(IQ_R,i,j,k,b) + gl * flz(IQ_R,i,j,k-1,b))
               endif
               dq(IQ_RU:IQ_RW,i,j,k,b) = dq(IQ_RU:IQ_RW,i,j,k,b) + q(IQ_R,i,j,k,b) * gm
               dq(IQ_RE,i,j,k,b) = dq(IQ_RE,i,j,k,b) + se
            enddo
         enddo
      enddo
   enddo
   !$omp end parallel do
   endsubroutine add_potential_sources

   subroutine clear_inert_energy(ni, nj, nk, ngc, blocks_number, dq)
   !< Clear the energy residual of a barotropic gas (issue #100, P4): the gravity sources give the energy row the work
   !< of gravity, which a gas without an energy equation does not have; its energy slot stays inert (D-M13-1).
   integer(I4P), intent(in)    :: ni, nj, nk, ngc                !< Grid dimensions.
   integer(I4P), intent(in)    :: blocks_number                  !< Actual blocks number.
   real(R8P),    intent(inout) :: dq(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Residuals.
   integer(I4P)                :: b, i, j, k                     !< Counters.

   !$omp parallel do collapse(4) default(firstprivate) shared(dq)
   do b=1, blocks_number
      do k=1, nk
         do j=1, nj
            do i=1, ni
               dq(IQ_RE,i,j,k,b) = 0._R8P
            enddo
         enddo
      enddo
   enddo
   !$omp end parallel do
   endsubroutine clear_inert_energy

   subroutine add_gravity_limited_correction(ni, nj, nk, ngc, blocks_number, lam, dq)
   !< Remove from the gravity energy source of each cell `(1 - Lambda) L` (issue #73, M7-G1, option B): `Lambda` and
   !< `L` (`lam(1)`, `lam(2)`) from the positivity limiter, which gave the backbone the time-centred energy and limited
   !< the face-form excess `L` by `Lambda`; where `Lambda = 1` nothing changes.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc                 !< Grid dimensions.
   integer(I4P), intent(in)    :: blocks_number                   !< Actual blocks number.
   real(R8P),    intent(in)    :: lam(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Cell factors (1) and gravity excess (2).
   real(R8P),    intent(inout) :: dq(1:,1-ngc:,1-ngc:,1-ngc:,1:)  !< Residuals.
   integer(I4P)                :: b, i, j, k                      !< Counters.

   !$omp parallel do collapse(4) default(firstprivate) shared(lam, dq)
   do b=1, blocks_number
      do k=1, nk
         do j=1, nj
            do i=1, ni
               dq(IQ_RE,i,j,k,b) = dq(IQ_RE,i,j,k,b) - (1._R8P - lam(1,i,j,k,b)) * lam(2,i,j,k,b)
            enddo
         enddo
      enddo
   enddo
   !$omp end parallel do
   endsubroutine add_gravity_limited_correction

   subroutine subtract_equilibrium_residual(nv, ni, nj, nk, ngc, blocks_number, dq_e, dq)
   !< Subtract the residual of the hydrostatic equilibrium from the residual of the stage (issue #73, M7-G2b, the
   !< well-balanced mode: the deviation method, Edelmann et al. 2021 section 4.3): at the equilibrium the two are the
   !< same operator on the same state, so the residual vanishes to round-off.
   integer(I4P), intent(in)    :: nv                               !< Variables number.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc                  !< Grid dimensions.
   integer(I4P), intent(in)    :: blocks_number                    !< Actual blocks number.
   real(R8P),    intent(in)    :: dq_e(1:,1-ngc:,1-ngc:,1-ngc:,1:) !< Equilibrium residual.
   real(R8P),    intent(inout) :: dq(1:,1-ngc:,1-ngc:,1-ngc:,1:)   !< Residuals.
   integer(I4P)                :: b, i, j, k                       !< Counters.

   !$omp parallel do collapse(4) default(firstprivate) shared(dq_e, dq)
   do b=1, blocks_number
      do k=1, nk
         do j=1, nj
            do i=1, ni
               dq(1:nv,i,j,k,b) = dq(1:nv,i,j,k,b) - dq_e(1:nv,i,j,k,b)
            enddo
         enddo
      enddo
   enddo
   !$omp end parallel do
   endsubroutine subtract_equilibrium_residual

   subroutine compute_gravity_correction_faces(ni, nj, nk, ngc, blocks_number, g, flx, fly, flz, gc)
   !< Set the fourth-order correction of the gravity energy source (issue #73, M7-G2a) from the faces the block holds:
   !< `gc = sum_d g_d (-F_{i-3/2} + F_{i-1/2} + F_{i+1/2} - F_{i+3/2}) / 24` (`F` the high-order mass flux along `d`),
   !< so that the face form plus `gc` is `sum_d g_d (-F_{i-3/2} + 13 F_{i-1/2} + 13 F_{i+1/2} - F_{i+3/2}) / 24`, the
   !< cell value of the point values `F^rho = rho u_d` that the finite-difference fluxes are the primitive function of
   !< (fourth order; the face form alone is second order). Each face's weights sum to zero over the cells, so `E + rho
   !< Phi` stays conserved. The faces beyond the block (cells 1 and `n_d`) are added by `add_gravity_edge_correction`.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc                 !< Grid dimensions.
   integer(I4P), intent(in)    :: blocks_number                   !< Actual blocks number.
   real(R8P),    intent(in)    :: g(3)                            !< Gravity.
   real(R8P),    intent(in)    :: flx(1:,0:,1:,1:,1:)             !< X-face fluxes.
   real(R8P),    intent(in)    :: fly(1:,1:,0:,1:,1:)             !< Y-face fluxes.
   real(R8P),    intent(in)    :: flz(1:,1:,1:,0:,1:)             !< Z-face fluxes.
   real(R8P),    intent(inout) :: gc(1:,1-ngc:,1-ngc:,1-ngc:,1:)  !< Gravity energy correction [1, ...].
   real(R8P)                   :: c, t                            !< Correction, one direction's term.
   integer(I4P)                :: b, i, j, k                      !< Counters.

   !$omp parallel do collapse(4) default(firstprivate) shared(flx, fly, flz, gc)
   do b=1, blocks_number
      do k=1, nk
         do j=1, nj
            do i=1, ni
               c = 0._R8P
               if (g(1) /= 0._R8P) then
                  t = flx(IQ_R,i-1,j,k,b) + flx(IQ_R,i,j,k,b)
                  if (i > 1)  t = t - flx(IQ_R,i-2,j,k,b)
                  if (i < ni) t = t - flx(IQ_R,i+1,j,k,b)
                  c = c + g(1) * t
               endif
               if (g(2) /= 0._R8P) then
                  t = fly(IQ_R,i,j-1,k,b) + fly(IQ_R,i,j,k,b)
                  if (j > 1)  t = t - fly(IQ_R,i,j-2,k,b)
                  if (j < nj) t = t - fly(IQ_R,i,j+1,k,b)
                  c = c + g(2) * t
               endif
               if (g(3) /= 0._R8P) then
                  t = flz(IQ_R,i,j,k-1,b) + flz(IQ_R,i,j,k,b)
                  if (k > 1)  t = t - flz(IQ_R,i,j,k-2,b)
                  if (k < nk) t = t - flz(IQ_R,i,j,k+1,b)
                  c = c + g(3) * t
               endif
               gc(1,i,j,k,b) = c / 24._R8P
            enddo
         enddo
      enddo
   enddo
   !$omp end parallel do
   endsubroutine compute_gravity_correction_faces

   subroutine poison_ghosts(ni, nj, nk, ngc, blocks_number, is_null, q)
   !< Set every ghost cell a fill is responsible for to a quiet NaN (verification instrument, `[diagnostics]
   !< ghost_poison`, issue #65): not those beyond a null axis, which no fill writes and no result depends on (#146).
   integer(I4P), intent(in)    :: ni, nj, nk, ngc                 !< Grid dimensions.
   integer(I4P), intent(in)    :: blocks_number                   !< Actual blocks number.
   logical,      intent(in)    :: is_null(3)                      !< Null directions.
   real(R8P),    intent(inout) :: q(1:,1-ngc:,1-ngc:,1-ngc:,1:)   !< Conservative variables.
   real(R8P)                   :: nan                             !< Quiet NaN.
   integer(I4P)                :: b, i, j, k                      !< Counters.

   nan = ieee_value(nan, ieee_quiet_nan)
   do b=1, blocks_number
      do k=1-ngc, nk+ngc
         do j=1-ngc, nj+ngc
            do i=1-ngc, ni+ngc
               if ((is_null(1) .and. (i < 1 .or. i > ni)) .or. (is_null(2) .and. (j < 1 .or. j > nj)) .or. &
                   (is_null(3) .and. (k < 1 .or. k > nk))) cycle
               if (i < 1 .or. i > ni .or. j < 1 .or. j > nj .or. k < 1 .or. k > nk) q(:,i,j,k,b) = nan
            enddo
         enddo
      enddo
   enddo
   endsubroutine poison_ghosts

   subroutine refresh_equilibrium_residual(self)
   !< Recompute the residual of the hydrostatic equilibrium when the grid it describes is gone (initialisation,
   !< restart, regrid; issue #73, M7-G2b), at the start of a step: the forest's flux register is then the current
   !< grid's.
   !<
   !< The equilibrium (`ic%set_equilibrium`) goes into the stepper's first register (scratch between steps, #132 rule
   !< 3) and its residual into `dq_e`, with
   !< the space operator of the run (ghosts, boundary conditions, seam fill, limiter, every source): at the equilibrium
   !< every stage residual then vanishes, at AMR 2:1 seams too (the seam ghosts of the two states are the same). The
   !< end-of-step reflux replaces the coarse face flux with the fine one, which at the equilibrium would add
   !< `sgn dt / dx (F_coarse - F_fine)`: the equilibrium's seam fluxes are accumulated with weight 1 into the realm's
   !< copy of the register and their mismatch stored per face (`seam_e`), and the reflux subtracts it. (Folding it into
   !< `dq_e` instead leaves the coarse seam cells a non-zero stage residual: the stages leave the equilibrium, the fine
   !< ghosts prolonged from them follow, and the end-of-step reflux fixes the coarse cells' net change only.) The reflux
   !< and the residual each conserve, for the state and for the equilibrium, so the difference does.
   class(flume_cpu_object), intent(inout) :: self          !< The equation.
   integer(I4P)                           :: f             !< Register face counter.
   real(R8P), pointer                     :: q_e(:,:,:,:,:) !< The equilibrium (a scratch register).

   if (.not.self%is_equilibrium_balanced()) return
   if (.not.self%equilibrium_stale) return
   q_e => self%ts%scratch(1_I4P)
   associate(nb=>self%blocks_number, reg=>self%flux_register_copy)
   q_e(:,:,:,:,1:nb) = 0._R8P
   call self%ic%set_equilibrium(field=self%adam%field, q=q_e)
   if (self%physics%hevi%is_active .and. self%physics%gravity%is_balanced) then
      call hevi_build_equilibrium_cpu(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, blocks_number=nb,        &
                                      gamma=self%physics%gamma, R_gas=self%physics%R,                            &
                                      g_z=self%physics%gravity%g_uniform(3),                                     &
                                      alpha_ac=self%physics%hevi%acoustic_damping, dxyz=self%adam%field%dxyz,    &
                                      q_eq=q_e, dp_eq=self%hevi_dp_eq, s_eq=self%hevi_s_eq, t_eq=self%hevi_t_eq)
      if (self%physics%hevi%thermal_eq_3d) &
         call self%ic%set_polar_jet_3d_teq(field=self%adam%field, transposed=.false., t_eq=self%hevi_t_eq)
   endif
   self%dq_e = 0._R8P
   if (allocated(self%seam_e)) deallocate(self%seam_e)
   self%equilibrium_computing = .true.
   if (self%numerics%reflux .and. reg%is_initialized_ .and. reg%nfaces > 0_I4P) then
      call reg%reset
      call self%compute_residuals(q=q_e, dq=self%dq_e, flux_register=reg)
      call self%accumulate_seam_fluxes(s=1_I4P, flux_register=reg, weight=1._R8P)
      call reg%reduce_fine_sums
      allocate(self%seam_e(reg%nfaces))
      if (allocated(reg%face)) then
         do f=1, reg%nfaces
            associate(face=>reg%face(f))
            if (face%coarse_realm /= self%realm_index .or. face%coarse_rank /= mpih%myrank) cycle
            if (.not.(allocated(face%F_coarse) .and. allocated(face%F_fine_sum))) cycle
            self%seam_e(f)%d = face%F_coarse(1:self%nv,1:face%nface_cells,1) - &
                               face%F_fine_sum(1:self%nv,1:face%nface_cells,1)
            endassociate
         enddo
      endif
      call reg%reset
   else
      call self%compute_residuals(q=q_e, dq=self%dq_e)
   endif
   self%equilibrium_computing = .false.
   self%equilibrium_stale = .false.
   if (self%physics%gravity%is_balanced .and. allocated(self%rho_eq)) then
      self%rho_eq(:,:,:,1:nb) = q_e(IQ_R,:,:,:,1:nb)
      self%rho_eq_valid = .true.
   endif
   endassociate
   endsubroutine refresh_equilibrium_residual

   subroutine compute_gravity_correction(self, q)
   !< Compute the fourth-order correction of the gravity energy source into `gcor` (issue #73, M7-G2a) from the
   !< high-order face fluxes of the stage, before any blending: the faces of the block, then the face beyond each end
   !< of every direction with gravity, by the edge kernel of the space operator's face (the model's, and with
   !< `weno-riemann` the solver's), selected here outside the loops.
   class(flume_cpu_object), intent(inout) :: self                                                 !< The equation.
   real(R8P),               intent(in)    :: q(1:,1-self%ngc:,1-self%ngc:,1-self%ngc:,1:)         !< Conservative variables.
   procedure(add_gravity_edge_correction_euler),     pointer :: edge_split   !< Edge kernel, `weno`.
   procedure(add_gravity_edge_correction_euler_llf), pointer :: edge_riemann !< Edge kernel, `weno-riemann`.
   logical                                :: is_char                                              !< Characteristic flag.
   real(R8P)                              :: cc(3)                                                !< Correction coefficients.
   real(R8P)                              :: tau                                                  !< Correction threshold.
   integer(I4P)                           :: ids(3,3)                                             !< Unit steps.
   integer(I4P)                           :: d                                                    !< Counter.

   edge_split => null()
   edge_riemann => null()
   ids = reshape([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
   is_char = self%numerics%reconstruction_variables == RECON_CHARACTERISTIC
   ! the EOS parameter: c0^2 for the isothermal gas (issue #100), gamma otherwise
   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, ngc=>self%ngc, nb=>self%blocks_number,                    &
             gamma=>self%physics%eos_arg,        &
             ch=>self%physics%mhd%glm_ch, g=>self%physics%gravity%g_uniform)
   call compute_gravity_correction_faces(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, g=g, flx=self%flx_f, &
                                         fly=self%fly_f, flz=self%flz_f, gc=self%gcor)
   if (self%numerics%scheme_space == SCHEME_SPACE_WENO_RIEMANN) then
      cc = self%numerics%correction_coefficients()
      tau = self%numerics%correction_threshold()
      select case(self%physics%model)
      case(MODEL_EULER)
         select case(self%numerics%riemann_solver)
         case(RIEMANN_SOLVER_LLF)
            edge_riemann => add_gravity_edge_correction_euler_llf
         case(RIEMANN_SOLVER_HLL)
            edge_riemann => add_gravity_edge_correction_euler_hll
         case(RIEMANN_SOLVER_HLLC, RIEMANN_SOLVER_HLLC_THORNBER, RIEMANN_SOLVER_HLLC_APC)
            edge_riemann => add_gravity_edge_correction_euler_hllc
         endselect
      case(MODEL_EULER_PS)
         select case(self%numerics%riemann_solver)
         case(RIEMANN_SOLVER_LLF)
            edge_riemann => add_gravity_edge_correction_euler_ps_llf
         case(RIEMANN_SOLVER_HLL)
            edge_riemann => add_gravity_edge_correction_euler_ps_hll
         case(RIEMANN_SOLVER_HLLC, RIEMANN_SOLVER_HLLC_THORNBER, RIEMANN_SOLVER_HLLC_APC)
            edge_riemann => add_gravity_edge_correction_euler_ps_hllc
         endselect
      case(MODEL_EULER_DE_PS)
         select case(self%numerics%riemann_solver)
         case(RIEMANN_SOLVER_LLF)
            edge_riemann => add_gravity_edge_correction_euler_de_ps_llf
         case(RIEMANN_SOLVER_HLL)
            edge_riemann => add_gravity_edge_correction_euler_de_ps_hll
         case(RIEMANN_SOLVER_HLLC, RIEMANN_SOLVER_HLLC_THORNBER, RIEMANN_SOLVER_HLLC_APC)
            edge_riemann => add_gravity_edge_correction_euler_de_ps_hllc
         endselect
      case(MODEL_EULER_DE)
         select case(self%numerics%riemann_solver)
         case(RIEMANN_SOLVER_LLF)
            edge_riemann => add_gravity_edge_correction_euler_de_llf
         case(RIEMANN_SOLVER_HLL)
            edge_riemann => add_gravity_edge_correction_euler_de_hll
         case(RIEMANN_SOLVER_HLLC, RIEMANN_SOLVER_HLLC_THORNBER, RIEMANN_SOLVER_HLLC_APC)
            edge_riemann => add_gravity_edge_correction_euler_de_hllc
         endselect
      case(MODEL_MHD)
         select case(self%numerics%riemann_solver)
         case(RIEMANN_SOLVER_LLF)  ; edge_riemann => add_gravity_edge_correction_mhd_llf
         case(RIEMANN_SOLVER_HLL)  ; edge_riemann => add_gravity_edge_correction_mhd_hll
         case(RIEMANN_SOLVER_HLLD) ; edge_riemann => add_gravity_edge_correction_mhd_hlld
         endselect
      case(MODEL_MHD_ISO) ! issue #100, P5
         select case(self%numerics%riemann_solver)
         case(RIEMANN_SOLVER_LLF)  ; edge_riemann => add_gravity_edge_correction_mhd_iso_llf
         case(RIEMANN_SOLVER_HLL)  ; edge_riemann => add_gravity_edge_correction_mhd_iso_hll
         case(RIEMANN_SOLVER_HLLD) ; edge_riemann => add_gravity_edge_correction_mhd_iso_hlld
         endselect
      case(MODEL_MHD_BARO) ! issue #100, P5
         select case(self%numerics%riemann_solver)
         case(RIEMANN_SOLVER_LLF)  ; edge_riemann => add_gravity_edge_correction_mhd_baro_llf
         case(RIEMANN_SOLVER_HLL)  ; edge_riemann => add_gravity_edge_correction_mhd_baro_hll
         case(RIEMANN_SOLVER_HLLD) ; edge_riemann => add_gravity_edge_correction_mhd_baro_hlld
         endselect
      case(MODEL_MHD_GLM)
         select case(self%numerics%riemann_solver)
         case(RIEMANN_SOLVER_LLF)  ; edge_riemann => add_gravity_edge_correction_mhd_glm_llf
         case(RIEMANN_SOLVER_HLL)  ; edge_riemann => add_gravity_edge_correction_mhd_glm_hll
         case(RIEMANN_SOLVER_HLLD) ; edge_riemann => add_gravity_edge_correction_mhd_glm_hlld
         endselect
      case(MODEL_MHD_GLM_ISO) ! issue #100, P5
         select case(self%numerics%riemann_solver)
         case(RIEMANN_SOLVER_LLF)  ; edge_riemann => add_gravity_edge_correction_mhd_glm_iso_llf
         case(RIEMANN_SOLVER_HLL)  ; edge_riemann => add_gravity_edge_correction_mhd_glm_iso_hll
         case(RIEMANN_SOLVER_HLLD) ; edge_riemann => add_gravity_edge_correction_mhd_glm_iso_hlld
         endselect
      case(MODEL_MHD_GLM_BARO) ! issue #100, P5
         select case(self%numerics%riemann_solver)
         case(RIEMANN_SOLVER_LLF)  ; edge_riemann => add_gravity_edge_correction_mhd_glm_baro_llf
         case(RIEMANN_SOLVER_HLL)  ; edge_riemann => add_gravity_edge_correction_mhd_glm_baro_hll
         case(RIEMANN_SOLVER_HLLD) ; edge_riemann => add_gravity_edge_correction_mhd_glm_baro_hlld
         endselect
      case(MODEL_MHD_EGLM)
         select case(self%numerics%riemann_solver)
         case(RIEMANN_SOLVER_LLF)  ; edge_riemann => add_gravity_edge_correction_mhd_eglm_llf
         case(RIEMANN_SOLVER_HLL)  ; edge_riemann => add_gravity_edge_correction_mhd_eglm_hll
         case(RIEMANN_SOLVER_HLLD) ; edge_riemann => add_gravity_edge_correction_mhd_eglm_hlld
         endselect
      endselect
      if (.not.associated(edge_riemann)) call mpih%error_stop(msg=': no CPU gravity edge kernel for the model and '// &
                                                                  'Riemann solver')
      do d=1, 3
         if (g(d) /= 0._R8P) call edge_riemann(d=d, di=ids(1,d), dj=ids(2,d), dk=ids(3,d), ni=ni, nj=nj, nk=nk,    &
                                               ngc=ngc, blocks_number=nb,                                           &
                                               solver=riemann_hllc_kind(self%numerics%riemann_solver), gamma=gamma, &
                                               ch=ch, is_characteristic=is_char, weno=self%weno, cc=cc, tau=tau,    &
                                               ir=IQ_R, gd=g(d), q=q, q_aux=self%q_aux, gc=self%gcor)
      enddo
   elseif (self%numerics%is_hybrid) then
      do d=1, 3
         if (g(d) /= 0._R8P)                                                                                         &
            call add_gravity_edge_correction_hybrid_euler(d=d, di=ids(1,d), dj=ids(2,d), dk=ids(3,d), ni=ni, nj=nj,  &
                                                          nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch,      &
                                                          is_characteristic=is_char, weno=self%weno,                 &
                                                          threshold=self%numerics%hybrid_threshold,                  &
                                                          faces=self%hybrid_faces, psi=self%psi, ir=IQ_R, gd=g(d),   &
                                                          q=q, q_aux=self%q_aux, gc=self%gcor)
      enddo
   else
      select case(self%physics%model)
      case(MODEL_EULER)    ; edge_split => add_gravity_edge_correction_euler
      case(MODEL_EULER_PS)    ; edge_split => add_gravity_edge_correction_euler_ps
      case(MODEL_EULER_DE_PS)    ; edge_split => add_gravity_edge_correction_euler_de_ps
      case(MODEL_EULER_DE)    ; edge_split => add_gravity_edge_correction_euler_de
      case(MODEL_MHD)      ; edge_split => add_gravity_edge_correction_mhd
      case(MODEL_MHD_ISO)      ; edge_split => add_gravity_edge_correction_mhd_iso ! issue #100, P5
      case(MODEL_MHD_BARO)      ; edge_split => add_gravity_edge_correction_mhd_baro ! issue #100, P5
      case(MODEL_MHD_GLM)  ; edge_split => add_gravity_edge_correction_mhd_glm
      case(MODEL_MHD_GLM_ISO)  ; edge_split => add_gravity_edge_correction_mhd_glm_iso ! issue #100, P5
      case(MODEL_MHD_GLM_BARO)  ; edge_split => add_gravity_edge_correction_mhd_glm_baro ! issue #100, P5
      case(MODEL_MHD_EGLM) ; edge_split => add_gravity_edge_correction_mhd_eglm
      endselect
      if (.not.associated(edge_split)) call mpih%error_stop(msg=': no CPU gravity edge kernel for the model')
      do d=1, 3
         if (g(d) /= 0._R8P) call edge_split(d=d, di=ids(1,d), dj=ids(2,d), dk=ids(3,d), ni=ni, nj=nj, nk=nk,      &
                                             ngc=ngc, blocks_number=nb, gamma=gamma, ch=ch,                         &
                                             is_characteristic=is_char, weno=self%weno, ir=IQ_R, gd=g(d), q=q,     &
                                             q_aux=self%q_aux, gc=self%gcor)
      enddo
   endif
   endassociate
   endsubroutine compute_gravity_correction

   subroutine compute_residuals_weno(self, q, dq, s, flux_register)
   !< Compute the residuals with the WENO space operator: ghost update, auxiliary variables, face fluxes of the active
   !< directions, flux difference, and with GLM the psi damping source.
   !<
   !< The face fluxes of a null direction are never computed: they keep their zero initialization. On the staged path
   !< (AMR seam faces), the seam face fluxes of every stage are accumulated into the forest's flux register. With
   !< immersed solids, the eikonal extrapolation fills the solid cells first (`n_eikonal` Jacobi sweeps, each but the last followed by
   !< a ghost exchange, then the wall inversion), and the flux difference uses the spacing cut by the surface.
   class(flume_cpu_object),     intent(inout)           :: self          !< The equation.
   real(R8P),                   intent(inout)           :: q(1:,         &
                                                             1-self%ngc:,&
                                                             1-self%ngc:,&
                                                             1-self%ngc:,&
                                                             1:)         !< Conservative variables.
   real(R8P),                   intent(inout)           :: dq(1:,         &
                                                              1-self%ngc:,&
                                                              1-self%ngc:,&
                                                              1-self%ngc:,&
                                                              1:)         !< Residuals.
   integer(I4P),                intent(in),    optional :: s             !< Runge-Kutta stage.
   class(flux_register_object), intent(inout), optional :: flux_register !< Forest's flux register for reflux.
   logical                                              :: is_char       !< Characteristic reconstruction flag.
   logical                                              :: skip_central  !< Hybrid: skip WENO on central faces (#186, 2.2).
   logical                                              :: is_null_sp(3) !< Explicit spatial null axes (z skipped under HEVI).
   real(R8P)                                            :: g_sp(3)       !< Explicit stage gravity (g_z = 0 under HEVI).
   logical                                              :: has_g_sp      !< Non-zero explicit stage uniform gravity.
   integer(I4P)                                         :: e             !< Eikonal iterations counter.

   is_null_sp = [self%adam%grid%null_xyz(1), self%adam%grid%null_xyz(2), &
                 self%adam%grid%null_xyz(3) .or. self%physics%hevi%is_active]
   g_sp       = [self%physics%gravity%g_uniform(1), self%physics%gravity%g_uniform(2), &
                 merge(0._R8P, self%physics%gravity%g_uniform(3), self%physics%hevi%is_active)]
   has_g_sp   = self%physics%gravity%is_active .and. (.not.self%physics%hevi%is_active .or. any(g_sp /= 0._R8P))

   ! the time of the ghosts of time-dependent faces (double Mach, issue #178 3.7): the stage's
   self%bc%dm_time = self%time%time
   if (present(s)) self%bc%dm_time = self%time%time + self%ts%stage_time(s) * self%time%dt
   if (.not.self%silw_checked) call self%silw_check_points ! the default's fallback (#178 3.4)
   ! the conservation monitors start on the committed state, before any fill of the stage (#178 5.1; the FNL backend's
   ! state too), after the check: their own fill of the sharp closure meets complete point sets (#178 5.3)
   if (self%ib%conservation_history .and. present(s) .and. .not.self%ib_monitor_started) call self%ib_monitor_save(q=self%q)
   if (self%ib%solids_number > 0_I4P .and. self%ib%closure == 'silw') then
      ! the sharp closure (issue #178 3.1): the clouds read interior cells only (local, or gathered from their ranks), so
      ! no exchange precedes the fill; the main exchange below publishes the filled solid cells
      call self%silw_fill(q=q)
   elseif (self%ib%solids_number > 0_I4P) then
      ! the sweeps read only the ghost cells next to a solid cell on a block face: the exchanges before and between them
      ! fill those (ib_maps); the main exchange below fills every ghost (issue #156, lever 2)
      call self%update_ghost(q=q, ib_rows=.true.)
      do e=1, self%ib%n_eikonal
         call self%ib%evolve_eikonal(field=self%adam%field, grid=self%adam%grid, q=q, dq=dq)
         ! the exchange after the last sweep is the main one below: invert_eikonal and apply_floors are pointwise on
         ! the interior cells and read no ghost cell, so the main update_ghost fills the same ghosts (issue #156, lever 2)
         if (e < self%ib%n_eikonal) call self%update_ghost(q=q, ib_rows=.true.)
      enddo
      call self%ib%invert_eikonal(field=self%adam%field, grid=self%adam%grid, q=q)
   endif
   call self%apply_floors(q=q)
   call self%update_ghost(q=q)
   if (self%equilibrium_computing .and. self%physics%gravity%is_balanced .and. allocated(self%rho_eq)) then
      self%rho_eq(:,:,:,1:self%blocks_number) = q(IQ_R,:,:,:,1:self%blocks_number)
      self%rho_eq_valid = .true.
   endif
   if (self%physics%gravity%self_gravity) call self%solve_potential(q=q) ! Phi of this stage (issue #81)
   call self%compute_q_aux(q=q)
   is_char = self%numerics%reconstruction_variables == RECON_CHARACTERISTIC
   ! the EOS parameter: c0^2 for the isothermal gas (issue #100), gamma otherwise
   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, ngc=>self%ngc, nb=>self%blocks_number,                    &
             gamma=>self%physics%eos_arg,        &
             is_null=>is_null_sp)
   skip_central = .false.
   if (self%numerics%is_hybrid) then
      call self%update_hybrid_sensor
      skip_central = self%physics%model == MODEL_EULER
   endif
   select case(self%physics%model)
   case(MODEL_EULER)
      if (skip_central) then
         if (.not.is_null(1)) call compute_face_fluxes_hybrid_euler(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni,   &
                                     nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,                           &
                                     ch=self%physics%mhd%glm_ch, is_characteristic=is_char, weno=self%weno,          &
                                     threshold=self%numerics%hybrid_threshold, faces=self%hybrid_faces,              &
                                     psi=self%psi, q=q, q_aux=self%q_aux, fl=self%flx_f)
         if (.not.is_null(2)) call compute_face_fluxes_hybrid_euler(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni,   &
                                     nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,                           &
                                     ch=self%physics%mhd%glm_ch, is_characteristic=is_char, weno=self%weno,          &
                                     threshold=self%numerics%hybrid_threshold, faces=self%hybrid_faces,              &
                                     psi=self%psi, q=q, q_aux=self%q_aux, fl=self%fly_f)
         if (.not.is_null(3)) call compute_face_fluxes_hybrid_euler(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni,   &
                                     nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,                           &
                                     ch=self%physics%mhd%glm_ch, is_characteristic=is_char, weno=self%weno,          &
                                     threshold=self%numerics%hybrid_threshold, faces=self%hybrid_faces,              &
                                     psi=self%psi, q=q, q_aux=self%q_aux, fl=self%flz_f)
      else
         if (.not.is_null(1)) call compute_face_fluxes_euler(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni,          &
                                                             nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                             ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                             weno=self%weno, q=q, q_aux=self%q_aux, fl=self%flx_f)
         if (.not.is_null(2)) call compute_face_fluxes_euler(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni,          &
                                                             nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                             ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                             weno=self%weno, q=q, q_aux=self%q_aux, fl=self%fly_f)
         if (.not.is_null(3)) call compute_face_fluxes_euler(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni,          &
                                                             nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                             ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                             weno=self%weno, q=q, q_aux=self%q_aux, fl=self%flz_f)
      endif
   case(MODEL_EULER_ISO)
      if (.not.is_null(1)) call compute_face_fluxes_euler_iso(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni,          &
                                                          nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                          ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                          weno=self%weno, q=q, q_aux=self%q_aux, fl=self%flx_f)
      if (.not.is_null(2)) call compute_face_fluxes_euler_iso(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni,          &
                                                          nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                          ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                          weno=self%weno, q=q, q_aux=self%q_aux, fl=self%fly_f)
      if (.not.is_null(3)) call compute_face_fluxes_euler_iso(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni,          &
                                                          nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                          ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                          weno=self%weno, q=q, q_aux=self%q_aux, fl=self%flz_f)
   case(MODEL_EULER_BARO) ! issue #100, P3; issue #186, 2.1 (`rsw-ec6`)
      if (self%numerics%is_rsw_ec6) then
         if (.not.is_null(1)) call compute_rsw_ec6_face_fluxes(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni, nj=nj,   &
                                                               nk=nk, ngc=ngc, blocks_number=nb,                      &
                                                               k_rsw=eos_tables_k(1,nint(gamma, I4P)),                &
                                                               q_aux=self%q_aux, fl=self%flx_f)
         if (.not.is_null(2)) call compute_rsw_ec6_face_fluxes(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni, nj=nj,   &
                                                               nk=nk, ngc=ngc, blocks_number=nb,                      &
                                                               k_rsw=eos_tables_k(1,nint(gamma, I4P)),                &
                                                               q_aux=self%q_aux, fl=self%fly_f)
         if (.not.is_null(3)) call compute_rsw_ec6_face_fluxes(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni, nj=nj,   &
                                                               nk=nk, ngc=ngc, blocks_number=nb,                      &
                                                               k_rsw=eos_tables_k(1,nint(gamma, I4P)),                &
                                                               q_aux=self%q_aux, fl=self%flz_f)
      else
         if (.not.is_null(1)) call compute_face_fluxes_euler_baro(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni,       &
                                                             nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,    &
                                                             ch=self%physics%mhd%glm_ch, is_characteristic=is_char,   &
                                                             weno=self%weno, q=q, q_aux=self%q_aux, fl=self%flx_f)
         if (.not.is_null(2)) call compute_face_fluxes_euler_baro(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni,       &
                                                             nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,    &
                                                             ch=self%physics%mhd%glm_ch, is_characteristic=is_char,   &
                                                             weno=self%weno, q=q, q_aux=self%q_aux, fl=self%fly_f)
         if (.not.is_null(3)) call compute_face_fluxes_euler_baro(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni,       &
                                                             nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,    &
                                                             ch=self%physics%mhd%glm_ch, is_characteristic=is_char,   &
                                                             weno=self%weno, q=q, q_aux=self%q_aux, fl=self%flz_f)
      endif
   case(MODEL_EULER_PS)
      if (.not.is_null(1)) call compute_face_fluxes_euler_ps(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni,          &
                                                          nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                          ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                          weno=self%weno, q=q, q_aux=self%q_aux, fl=self%flx_f)
      if (.not.is_null(2)) call compute_face_fluxes_euler_ps(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni,          &
                                                          nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                          ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                          weno=self%weno, q=q, q_aux=self%q_aux, fl=self%fly_f)
      if (.not.is_null(3)) call compute_face_fluxes_euler_ps(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni,          &
                                                          nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                          ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                          weno=self%weno, q=q, q_aux=self%q_aux, fl=self%flz_f)
   case(MODEL_EULER_DE_PS)
      if (.not.is_null(1)) call compute_face_fluxes_euler_de_ps(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni,          &
                                                          nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                          ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                          weno=self%weno, q=q, q_aux=self%q_aux, fl=self%flx_f)
      if (.not.is_null(2)) call compute_face_fluxes_euler_de_ps(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni,          &
                                                          nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                          ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                          weno=self%weno, q=q, q_aux=self%q_aux, fl=self%fly_f)
      if (.not.is_null(3)) call compute_face_fluxes_euler_de_ps(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni,          &
                                                          nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                          ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                          weno=self%weno, q=q, q_aux=self%q_aux, fl=self%flz_f)
   case(MODEL_EULER_DE)
      if (.not.is_null(1)) call compute_face_fluxes_euler_de(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni,          &
                                                          nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                          ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                          weno=self%weno, q=q, q_aux=self%q_aux, fl=self%flx_f)
      if (.not.is_null(2)) call compute_face_fluxes_euler_de(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni,          &
                                                          nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                          ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                          weno=self%weno, q=q, q_aux=self%q_aux, fl=self%fly_f)
      if (.not.is_null(3)) call compute_face_fluxes_euler_de(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni,          &
                                                          nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                          ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                          weno=self%weno, q=q, q_aux=self%q_aux, fl=self%flz_f)
   case(MODEL_MHD)
      if (.not.is_null(1)) call compute_face_fluxes_mhd(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni,          &
                                                        nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                        ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                        weno=self%weno, q=q, q_aux=self%q_aux, fl=self%flx_f)
      if (.not.is_null(2)) call compute_face_fluxes_mhd(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni,          &
                                                        nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                        ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                        weno=self%weno, q=q, q_aux=self%q_aux, fl=self%fly_f)
      if (.not.is_null(3)) call compute_face_fluxes_mhd(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni,          &
                                                        nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                        ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                        weno=self%weno, q=q, q_aux=self%q_aux, fl=self%flz_f)
   case(MODEL_MHD_ISO) ! issue #100, P5
      if (.not.is_null(1)) call compute_face_fluxes_mhd_iso(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni,          &
                                                        nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                        ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                        weno=self%weno, q=q, q_aux=self%q_aux, fl=self%flx_f)
      if (.not.is_null(2)) call compute_face_fluxes_mhd_iso(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni,          &
                                                        nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                        ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                        weno=self%weno, q=q, q_aux=self%q_aux, fl=self%fly_f)
      if (.not.is_null(3)) call compute_face_fluxes_mhd_iso(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni,          &
                                                        nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                        ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                        weno=self%weno, q=q, q_aux=self%q_aux, fl=self%flz_f)
   case(MODEL_MHD_BARO) ! issue #100, P5
      if (.not.is_null(1)) call compute_face_fluxes_mhd_baro(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni,          &
                                                        nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                        ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                        weno=self%weno, q=q, q_aux=self%q_aux, fl=self%flx_f)
      if (.not.is_null(2)) call compute_face_fluxes_mhd_baro(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni,          &
                                                        nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                        ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                        weno=self%weno, q=q, q_aux=self%q_aux, fl=self%fly_f)
      if (.not.is_null(3)) call compute_face_fluxes_mhd_baro(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni,          &
                                                        nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                        ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                        weno=self%weno, q=q, q_aux=self%q_aux, fl=self%flz_f)
   case(MODEL_MHD_GLM)
      if (.not.is_null(1)) call compute_face_fluxes_mhd_glm(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni,          &
                                                            nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                            ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                            weno=self%weno, q=q, q_aux=self%q_aux, fl=self%flx_f)
      if (.not.is_null(2)) call compute_face_fluxes_mhd_glm(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni,          &
                                                            nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                            ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                            weno=self%weno, q=q, q_aux=self%q_aux, fl=self%fly_f)
      if (.not.is_null(3)) call compute_face_fluxes_mhd_glm(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni,          &
                                                            nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                            ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                            weno=self%weno, q=q, q_aux=self%q_aux, fl=self%flz_f)
   case(MODEL_MHD_GLM_ISO) ! issue #100, P5
      if (.not.is_null(1)) call compute_face_fluxes_mhd_glm_iso(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni,          &
                                                            nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                            ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                            weno=self%weno, q=q, q_aux=self%q_aux, fl=self%flx_f)
      if (.not.is_null(2)) call compute_face_fluxes_mhd_glm_iso(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni,          &
                                                            nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                            ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                            weno=self%weno, q=q, q_aux=self%q_aux, fl=self%fly_f)
      if (.not.is_null(3)) call compute_face_fluxes_mhd_glm_iso(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni,          &
                                                            nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                            ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                            weno=self%weno, q=q, q_aux=self%q_aux, fl=self%flz_f)
   case(MODEL_MHD_GLM_BARO) ! issue #100, P5
      if (.not.is_null(1)) call compute_face_fluxes_mhd_glm_baro(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni,          &
                                                            nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                            ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                            weno=self%weno, q=q, q_aux=self%q_aux, fl=self%flx_f)
      if (.not.is_null(2)) call compute_face_fluxes_mhd_glm_baro(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni,          &
                                                            nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                            ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                            weno=self%weno, q=q, q_aux=self%q_aux, fl=self%fly_f)
      if (.not.is_null(3)) call compute_face_fluxes_mhd_glm_baro(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni,          &
                                                            nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                            ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                            weno=self%weno, q=q, q_aux=self%q_aux, fl=self%flz_f)
   case(MODEL_MHD_EGLM)
      if (.not.is_null(1)) call compute_face_fluxes_mhd_eglm(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni,          &
                                                            nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                            ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                            weno=self%weno, q=q, q_aux=self%q_aux, fl=self%flx_f)
      if (.not.is_null(2)) call compute_face_fluxes_mhd_eglm(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni,          &
                                                            nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                            ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                            weno=self%weno, q=q, q_aux=self%q_aux, fl=self%fly_f)
      if (.not.is_null(3)) call compute_face_fluxes_mhd_eglm(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni,          &
                                                            nj=nj, nk=nk, ngc=ngc, blocks_number=nb, gamma=gamma,  &
                                                            ch=self%physics%mhd%glm_ch, is_characteristic=is_char, &
                                                            weno=self%weno, q=q, q_aux=self%q_aux, fl=self%flz_f)
   case default
      call mpih%error_stop(msg=': no CPU kernels for physical model "'//self%physics%physical_model//'"')
   endselect
   if (self%numerics%is_hybrid) call self%overwrite_hybrid_fluxes
   if (self%has_noslip) call self%close_noslip_fluxes ! before the gravity correction, which reads the face mass fluxes
   if (has_g_sp .and. .not.has_inert_energy(self%physics%model)) &
      call self%compute_gravity_correction(q=q)
   if (self%physics%dissipation%is_active) call self%add_dissipative_fluxes
   ! the sharp closure's conservative wall fluxes (#178 3.6): before the positivity limiter, which keeps the stage
   ! admissible (scaling the mass and energy fluxes of a face apart after it emptied wall cells of the Mach 3 cylinder)
   if (self%ib%solids_number > 0_I4P .and. self%ib%closure == 'silw' .and. self%ib%silw_conservative) &
      call self%close_silw_wall_fluxes
   if (self%numerics%positivity_limiter == POSITIVITY_LIMITER_CELL) call self%limit_positivity(q=q, &
                                                                                         flux_register=flux_register, s=s)
   if (has_inert_energy(self%physics%model) .and. self%physics%passive_scalars > 0_I4P) then
      if (.not.is_null(1)) call compute_inert_scalar_fluxes(di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc, &
                                                            blocks_number=nb, nscalars=self%physics%passive_scalars,    &
                                                            S=self%weno%S, eps=self%weno%eps, sigma=self%weno%sigma,    &
                                                            q_aux=self%q_aux, fl=self%flx_f)
      if (.not.is_null(2)) call compute_inert_scalar_fluxes(di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc, &
                                                            blocks_number=nb, nscalars=self%physics%passive_scalars,    &
                                                            S=self%weno%S, eps=self%weno%eps, sigma=self%weno%sigma,    &
                                                            q_aux=self%q_aux, fl=self%fly_f)
      if (.not.is_null(3)) call compute_inert_scalar_fluxes(di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc, &
                                                            blocks_number=nb, nscalars=self%physics%passive_scalars,    &
                                                            S=self%weno%S, eps=self%weno%eps, sigma=self%weno%sigma,    &
                                                            q_aux=self%q_aux, fl=self%flz_f)
   endif
   if (self%physics%planetary%is_conformal)                                                                              &
      call scale_conformal_scalar_fluxes(nv=self%physics%nv, ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,             &
                                         x0=self%physics%planetary%x0, y0=self%physics%planetary%y0,                     &
                                         inv_rmax2=self%physics%planetary%inv_rmax2, cm=self%physics%planetary%cm,       &
                                         cdm=self%physics%planetary%cdm, cs=self%physics%planetary%cs,                   &
                                         dxyz=self%adam%field%dxyz, x_cell=self%adam%field%x_cell,                       &
                                         y_cell=self%adam%field%y_cell, flx=self%flx_f, fly=self%fly_f)
   if (present(flux_register) .and. present(s) .and. self%numerics%reflux) then
      if (flux_register%nfaces > 0_I4P) call self%accumulate_seam_fluxes(s=s, flux_register=flux_register)
      if (flux_register%nfaces > 0_I4P .and. self%numerics%reflux_policy == REFLUX_POLICY_TROUBLED) &
         call self%flag_troubled_seam_cells(flux_register=flux_register)
   endif
   ! the conservation monitors of the solids (#178 5.1): the final face fluxes of the stage
   if (self%ib%conservation_history .and. present(s)) call self%ib_monitor_stage(q=q, s=s)
   if (self%physics%planetary%is_conformal) then
      call compute_conformal_flux_difference(nv=self%physics%nv, ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,         &
                                             is_null=is_null, freeze=self%null_freeze(), x0=self%physics%planetary%x0,   &
                                             y0=self%physics%planetary%y0, inv_rmax2=self%physics%planetary%inv_rmax2,   &
                                             cm=self%physics%planetary%cm, cdm=self%physics%planetary%cdm,               &
                                             cs=self%physics%planetary%cs, dxyz=self%adam%field%dxyz,                    &
                                             x_cell=self%adam%field%x_cell, y_cell=self%adam%field%y_cell, q=q,          &
                                             flx=self%flx_f, fly=self%fly_f, flz=self%flz_f, dq=dq)
   elseif (self%ib%closure == 'silw') then ! the sharp closure: no cut spacing (#178 D5)
      call compute_flux_difference(nv=self%physics%nv, ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null,  &
                                   freeze=self%null_freeze(),                                                           &
                                   dxyz=self%adam%field%dxyz, flx=self%flx_f, fly=self%fly_f, flz=self%flz_f, dq=dq)
   else
      call compute_flux_difference(nv=self%physics%nv, ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null,  &
                                   freeze=self%null_freeze(),                                                           &
                                   dxyz=self%adam%field%dxyz, flx=self%flx_f, fly=self%fly_f, flz=self%flz_f, dq=dq, &
                                   phi=self%ib%phi)
   endif
   if (self%physics%planetary%is_active .and. .not.self%physics%planetary%is_cayley)                                     &
      call add_planetary_coriolis(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, x0=self%physics%planetary%x0,          &
                                  y0=self%physics%planetary%y0, inv_rmax2=self%physics%planetary%inv_rmax2,              &
                                  two_omega_sgn=self%physics%planetary%two_omega_sgn,                                    &
                                  is_conformal=self%physics%planetary%is_conformal, cm=self%physics%planetary%cm,        &
                                  cdm=self%physics%planetary%cdm, cs=self%physics%planetary%cs,                          &
                                  x_cell=self%adam%field%x_cell, y_cell=self%adam%field%y_cell, q=q, dq=dq)
   if (self%physics%planetary%is_active .and. self%physics%planetary%has_basal)                                          &
      call add_planetary_basal_source(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, x0=self%physics%planetary%x0,      &
                                      y0=self%physics%planetary%y0, inv_rmax2=self%physics%planetary%inv_rmax2,          &
                                      is_conformal=self%physics%planetary%is_conformal,                                  &
                                      g_reduced=self%physics%planetary%g_reduced,                                        &
                                      topo_amp=self%physics%planetary%topo_amplitude,                                    &
                                      topo_rad=self%physics%planetary%topo_radius,                                       &
                                      topo_wid=self%physics%planetary%topo_width,                                        &
                                      has_deep_cheb=self%physics%planetary%has_deep_cheb,                                &
                                      cm=self%physics%planetary%cm, cdm=self%physics%planetary%cdm,                      &
                                      cs=self%physics%planetary%cs, chb=self%physics%planetary%chb,                      &
                                      cdhb=self%physics%planetary%cdhb, x_cell=self%adam%field%x_cell,                   &
                                      y_cell=self%adam%field%y_cell, q=q, dq=dq)
   if (self%physics%dissipation%has_hyperviscosity)                                                                      &
      call add_hyperviscosity(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, nu4=self%physics%dissipation%nu4,          &
                              is_null=is_null, freeze=self%null_freeze(),                                                &
                              is_conformal=self%physics%planetary%is_active .and. self%physics%planetary%is_conformal,   &
                              x0=self%physics%planetary%x0, y0=self%physics%planetary%y0,                                &
                              inv_rmax2=self%physics%planetary%inv_rmax2, cm=self%physics%planetary%cm,                  &
                              cdm=self%physics%planetary%cdm, cs=self%physics%planetary%cs,                              &
                              dxyz=self%adam%field%dxyz, x_cell=self%adam%field%x_cell, y_cell=self%adam%field%y_cell,   &
                              q=q, q_aux=self%q_aux, dq=dq)
   if (has_g_sp) call add_gravity_sources(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,                              &
                                          g=g_sp, q=q, flx=self%flx_f,                                                 &
                                          fly=self%fly_f, flz=self%flz_f, gc=self%gcor, dq=dq)
   if (self%physics%gravity%has_potential) call add_potential_sources(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,   &
                                                                      is_null=is_null, dxyz=self%adam%field%dxyz,     &
                                                                      phi=self%phi_grav, q=q, flx=self%flx_f,              &
                                                                      fly=self%fly_f, flz=self%flz_f, dq=dq)
   if (has_g_sp .and. self%numerics%positivity_limiter == POSITIVITY_LIMITER_CELL) &
      call add_gravity_limited_correction(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, lam=self%lam, dq=dq)
   ! a barotropic gas (issue #100, P4): gravity acts on the momentum only, the energy slot stays inert
   if (has_g_sp .and. has_inert_energy(self%physics%model)) &
      call clear_inert_energy(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, dq=dq)
   if (has_mixed_glm(self%physics%model)) call add_glm_damping(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,           &
                                                                  damping=self%physics%mhd%glm_damping, q=q, dq=dq)
   if (self%physics%model == MODEL_MHD_EGLM) then
      call add_glm_damping_eglm(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, damping=self%physics%mhd%glm_damping, &
                                q=q, dq=dq)
      if (self%numerics%positivity_limiter == POSITIVITY_LIMITER_CELL) then
         call add_eglm_sources_limited(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, hs=self%weno%S,              &
                                       dxyz=self%adam%field%dxyz, is_null=is_null, q=q, q_aux=self%q_aux,         &
                                       lam=self%lam, dq=dq)
      else
         call add_eglm_sources(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, hs=self%weno%S,                      &
                               dxyz=self%adam%field%dxyz, is_null=is_null, q=q, q_aux=self%q_aux, dq=dq)
      endif
   endif
   if (self%is_equilibrium_balanced() .and. .not.self%equilibrium_computing) &
      call subtract_equilibrium_residual(nv=self%physics%nv, ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, &
                                         dq_e=self%dq_e, dq=dq)
   if (self%physics%planetary%is_active .and. self%physics%planetary%has_sponge)                                       &
      call add_planetary_sponge(nv=self%physics%nv, ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,                    &
                                iq_s1=self%physics%planetary%sp_iq_s1, x0=self%physics%planetary%x0,                   &
                                y0=self%physics%planetary%y0, r_in2=self%physics%planetary%sp_r_in2,                   &
                                r_out2=self%physics%planetary%sp_r_out2,                                               &
                                inv_dr2_out=self%physics%planetary%sp_inv_dr2_out,                                     &
                                inv_span2=self%physics%planetary%sp_inv_span2,                                         &
                                sponge_rate=self%physics%planetary%sponge_rate, ch_sp=self%physics%planetary%ch_sp,    &
                                com_sp=self%physics%planetary%com_sp, chq_sp=self%physics%planetary%chq_sp,            &
                                x_cell=self%adam%field%x_cell, y_cell=self%adam%field%y_cell, q=q, dq=dq)
   if (.not.self%equilibrium_computing .and. self%physics%hevi%is_storm_active(t=self%bc%dm_time))                     &
      call add_hevi_storm_heating_cpu(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,                                  &
                                      q_pref=self%physics%hevi%storm_heating_prefactor(t=self%bc%dm_time,              &
                                             R_gas=self%physics%R, gamma=self%physics%gamma),                          &
                                      xs=self%physics%hevi%storm_x, ys=self%physics%hevi%storm_y,                      &
                                      zs=self%physics%hevi%storm_z,                                                    &
                                      inv_2sxy2=0.5_R8P / (self%physics%hevi%storm_radius_xy**2),                      &
                                      inv_2sz2=0.5_R8P / (self%physics%hevi%storm_radius_z**2),                        &
                                      x_cell=self%adam%field%x_cell, y_cell=self%adam%field%y_cell,                    &
                                      z_cell=self%adam%field%z_cell, q=q, dq=dq)
   endassociate
   endsubroutine compute_residuals_weno

   subroutine compute_residuals_riemann(self, q, dq, s, flux_register)
   !< Compute the residuals with the `weno-riemann` space operator (issue #47): as `compute_residuals_weno`, with the
   !< face fluxes of the WENO interpolation, the Riemann solver and the high-order correction.
   !<
   !< The host selects the kernel of the (model, solver) pair; a pair without kernels is fatal. The pre-steps (immersed
   !< solids, floors, ghosts, auxiliary variables) and the post-steps (seam accumulation, flux difference, GLM damping,
   !< EGLM damping and sources) are those of `compute_residuals_weno`.
   class(flume_cpu_object),     intent(inout)           :: self          !< The equation.
   real(R8P),                   intent(inout)           :: q(1:,         &
                                                             1-self%ngc:,&
                                                             1-self%ngc:,&
                                                             1-self%ngc:,&
                                                             1:)         !< Conservative variables.
   real(R8P),                   intent(inout)           :: dq(1:,         &
                                                              1-self%ngc:,&
                                                              1-self%ngc:,&
                                                              1-self%ngc:,&
                                                              1:)         !< Residuals.
   integer(I4P),                intent(in),    optional :: s             !< Runge-Kutta stage.
   class(flux_register_object), intent(inout), optional :: flux_register !< Forest's flux register for reflux.
   logical                                              :: is_char       !< Characteristic interpolation flag.
   real(R8P)                                            :: cc(3)         !< Correction coefficients.
   real(R8P)                                            :: tau           !< Correction sensor threshold.
   integer(I4P)                                         :: e             !< Eikonal iterations counter.
   procedure(compute_riemann_face_fluxes_euler_llf), pointer :: face_fluxes !< Kernel of the (model, solver) pair.
   integer(I4P)                                         :: fallbacks(3)  !< Riemann solver fallbacks per direction.
   logical                                              :: is_null_sp(3) !< Explicit spatial null axes (z skipped under HEVI).
   real(R8P)                                            :: g_sp(3)       !< Explicit stage gravity (g_z = 0 under HEVI).
   logical                                              :: has_g_sp      !< Non-zero explicit stage uniform gravity.

   is_null_sp = [self%adam%grid%null_xyz(1), self%adam%grid%null_xyz(2), &
                 self%adam%grid%null_xyz(3) .or. self%physics%hevi%is_active]
   g_sp       = [self%physics%gravity%g_uniform(1), self%physics%gravity%g_uniform(2), &
                 merge(0._R8P, self%physics%gravity%g_uniform(3), self%physics%hevi%is_active)]
   has_g_sp   = self%physics%gravity%is_active .and. (.not.self%physics%hevi%is_active .or. any(g_sp /= 0._R8P))

   ! the time of the ghosts of time-dependent faces (double Mach, issue #178 3.7): the stage's
   self%bc%dm_time = self%time%time
   if (present(s)) self%bc%dm_time = self%time%time + self%ts%stage_time(s) * self%time%dt
   if (.not.self%silw_checked) call self%silw_check_points ! the default's fallback (#178 3.4)
   ! the conservation monitors start on the committed state, before any fill of the stage (#178 5.1; the FNL backend's
   ! state too), after the check: their own fill of the sharp closure meets complete point sets (#178 5.3)
   if (self%ib%conservation_history .and. present(s) .and. .not.self%ib_monitor_started) call self%ib_monitor_save(q=self%q)
   if (self%ib%solids_number > 0_I4P .and. self%ib%closure == 'silw') then
      ! the sharp closure (issue #178 3.1): the clouds read interior cells only (local, or gathered from their ranks), so
      ! no exchange precedes the fill; the main exchange below publishes the filled solid cells
      call self%silw_fill(q=q)
   elseif (self%ib%solids_number > 0_I4P) then
      ! the sweeps read only the ghost cells next to a solid cell on a block face: the exchanges before and between them
      ! fill those (ib_maps); the main exchange below fills every ghost (issue #156, lever 2)
      call self%update_ghost(q=q, ib_rows=.true.)
      do e=1, self%ib%n_eikonal
         call self%ib%evolve_eikonal(field=self%adam%field, grid=self%adam%grid, q=q, dq=dq)
         ! the exchange after the last sweep is the main one below: invert_eikonal and apply_floors are pointwise on
         ! the interior cells and read no ghost cell, so the main update_ghost fills the same ghosts (issue #156, lever 2)
         if (e < self%ib%n_eikonal) call self%update_ghost(q=q, ib_rows=.true.)
      enddo
      call self%ib%invert_eikonal(field=self%adam%field, grid=self%adam%grid, q=q)
   endif
   call self%apply_floors(q=q)
   call self%update_ghost(q=q)
   if (self%equilibrium_computing .and. self%physics%gravity%is_balanced .and. allocated(self%rho_eq)) then
      self%rho_eq(:,:,:,1:self%blocks_number) = q(IQ_R,:,:,:,1:self%blocks_number)
      self%rho_eq_valid = .true.
   endif
   if (self%physics%gravity%self_gravity) call self%solve_potential(q=q) ! Phi of this stage (issue #81)
   call self%compute_q_aux(q=q)
   is_char = self%numerics%reconstruction_variables == RECON_CHARACTERISTIC
   cc = self%numerics%correction_coefficients()
   tau = self%numerics%correction_threshold()
   ! the EOS parameter: c0^2 for the isothermal gas (issue #100), gamma otherwise
   associate(ni=>self%ni, nj=>self%nj, nk=>self%nk, ngc=>self%ngc, nb=>self%blocks_number,                    &
             gamma=>self%physics%eos_arg,        &
             ch=>self%physics%mhd%glm_ch, is_null=>is_null_sp)
   face_fluxes => null()
   if (self%physics%model == MODEL_EULER) then
      select case(self%numerics%riemann_solver)
      case(RIEMANN_SOLVER_LLF)
         face_fluxes => compute_riemann_face_fluxes_euler_llf
      case(RIEMANN_SOLVER_HLL)
         face_fluxes => compute_riemann_face_fluxes_euler_hll
      case(RIEMANN_SOLVER_HLLC, RIEMANN_SOLVER_HLLC_THORNBER, RIEMANN_SOLVER_HLLC_APC)
         face_fluxes => compute_riemann_face_fluxes_euler_hllc
      endselect
   elseif (self%physics%model == MODEL_EULER_ISO) then
      select case(self%numerics%riemann_solver)
      case(RIEMANN_SOLVER_LLF)
         face_fluxes => compute_riemann_face_fluxes_euler_iso_llf
      case(RIEMANN_SOLVER_HLL)
         face_fluxes => compute_riemann_face_fluxes_euler_iso_hll
      case(RIEMANN_SOLVER_HLLC, RIEMANN_SOLVER_HLLC_THORNBER, RIEMANN_SOLVER_HLLC_APC)
         face_fluxes => compute_riemann_face_fluxes_euler_iso_hllc
      endselect
   elseif (self%physics%model == MODEL_EULER_BARO) then ! issue #100, P3
      select case(self%numerics%riemann_solver)
      case(RIEMANN_SOLVER_LLF)
         face_fluxes => compute_riemann_face_fluxes_euler_baro_llf
      case(RIEMANN_SOLVER_HLL)
         face_fluxes => compute_riemann_face_fluxes_euler_baro_hll
      case(RIEMANN_SOLVER_HLLC, RIEMANN_SOLVER_HLLC_THORNBER, RIEMANN_SOLVER_HLLC_APC)
         face_fluxes => compute_riemann_face_fluxes_euler_baro_hllc
      endselect
   elseif (self%physics%model == MODEL_EULER_DE) then
      select case(self%numerics%riemann_solver)
      case(RIEMANN_SOLVER_LLF)
         face_fluxes => compute_riemann_face_fluxes_euler_de_llf
      case(RIEMANN_SOLVER_HLL)
         face_fluxes => compute_riemann_face_fluxes_euler_de_hll
      case(RIEMANN_SOLVER_HLLC, RIEMANN_SOLVER_HLLC_THORNBER, RIEMANN_SOLVER_HLLC_APC)
         face_fluxes => compute_riemann_face_fluxes_euler_de_hllc
      endselect
   elseif (self%physics%model == MODEL_EULER_PS) then
      select case(self%numerics%riemann_solver)
      case(RIEMANN_SOLVER_LLF)
         face_fluxes => compute_riemann_face_fluxes_euler_ps_llf
      case(RIEMANN_SOLVER_HLL)
         face_fluxes => compute_riemann_face_fluxes_euler_ps_hll
      case(RIEMANN_SOLVER_HLLC, RIEMANN_SOLVER_HLLC_THORNBER, RIEMANN_SOLVER_HLLC_APC)
         face_fluxes => compute_riemann_face_fluxes_euler_ps_hllc
      endselect
   elseif (self%physics%model == MODEL_EULER_DE_PS) then
      select case(self%numerics%riemann_solver)
      case(RIEMANN_SOLVER_LLF)
         face_fluxes => compute_riemann_face_fluxes_euler_de_ps_llf
      case(RIEMANN_SOLVER_HLL)
         face_fluxes => compute_riemann_face_fluxes_euler_de_ps_hll
      case(RIEMANN_SOLVER_HLLC, RIEMANN_SOLVER_HLLC_THORNBER, RIEMANN_SOLVER_HLLC_APC)
         face_fluxes => compute_riemann_face_fluxes_euler_de_ps_hllc
      endselect
   elseif (self%physics%model == MODEL_MHD) then
      select case(self%numerics%riemann_solver)
      case(RIEMANN_SOLVER_LLF)
         face_fluxes => compute_riemann_face_fluxes_mhd_llf
      case(RIEMANN_SOLVER_HLL)
         face_fluxes => compute_riemann_face_fluxes_mhd_hll
      case(RIEMANN_SOLVER_HLLD)
         face_fluxes => compute_riemann_face_fluxes_mhd_hlld
      endselect
   elseif (self%physics%model == MODEL_MHD_ISO) then ! issue #100, P5
      select case(self%numerics%riemann_solver)
      case(RIEMANN_SOLVER_LLF)
         face_fluxes => compute_riemann_face_fluxes_mhd_iso_llf
      case(RIEMANN_SOLVER_HLL)
         face_fluxes => compute_riemann_face_fluxes_mhd_iso_hll
      case(RIEMANN_SOLVER_HLLD)
         face_fluxes => compute_riemann_face_fluxes_mhd_iso_hlld
      endselect
   elseif (self%physics%model == MODEL_MHD_BARO) then ! issue #100, P5
      select case(self%numerics%riemann_solver)
      case(RIEMANN_SOLVER_LLF)
         face_fluxes => compute_riemann_face_fluxes_mhd_baro_llf
      case(RIEMANN_SOLVER_HLL)
         face_fluxes => compute_riemann_face_fluxes_mhd_baro_hll
      case(RIEMANN_SOLVER_HLLD)
         face_fluxes => compute_riemann_face_fluxes_mhd_baro_hlld
      endselect
   elseif (self%physics%model == MODEL_MHD_GLM) then
      select case(self%numerics%riemann_solver)
      case(RIEMANN_SOLVER_LLF)
         face_fluxes => compute_riemann_face_fluxes_mhd_glm_llf
      case(RIEMANN_SOLVER_HLL)
         face_fluxes => compute_riemann_face_fluxes_mhd_glm_hll
      case(RIEMANN_SOLVER_HLLD)
         face_fluxes => compute_riemann_face_fluxes_mhd_glm_hlld
      endselect
   elseif (self%physics%model == MODEL_MHD_GLM_ISO) then ! issue #100, P5
      select case(self%numerics%riemann_solver)
      case(RIEMANN_SOLVER_LLF)
         face_fluxes => compute_riemann_face_fluxes_mhd_glm_iso_llf
      case(RIEMANN_SOLVER_HLL)
         face_fluxes => compute_riemann_face_fluxes_mhd_glm_iso_hll
      case(RIEMANN_SOLVER_HLLD)
         face_fluxes => compute_riemann_face_fluxes_mhd_glm_iso_hlld
      endselect
   elseif (self%physics%model == MODEL_MHD_GLM_BARO) then ! issue #100, P5
      select case(self%numerics%riemann_solver)
      case(RIEMANN_SOLVER_LLF)
         face_fluxes => compute_riemann_face_fluxes_mhd_glm_baro_llf
      case(RIEMANN_SOLVER_HLL)
         face_fluxes => compute_riemann_face_fluxes_mhd_glm_baro_hll
      case(RIEMANN_SOLVER_HLLD)
         face_fluxes => compute_riemann_face_fluxes_mhd_glm_baro_hlld
      endselect
   elseif (self%physics%model == MODEL_MHD_EGLM) then
      select case(self%numerics%riemann_solver)
      case(RIEMANN_SOLVER_LLF)
         face_fluxes => compute_riemann_face_fluxes_mhd_eglm_llf
      case(RIEMANN_SOLVER_HLL)
         face_fluxes => compute_riemann_face_fluxes_mhd_eglm_hll
      case(RIEMANN_SOLVER_HLLD)
         face_fluxes => compute_riemann_face_fluxes_mhd_eglm_hlld
      endselect
   endif
   if (.not.associated(face_fluxes)) call mpih%error_stop(msg=': no CPU weno-riemann kernels yet for '//          &
                                                              '[physics].(physical_model)='//                     &
                                                              self%physics%physical_model//                       &
                                                              ' with [numerics].(riemann_solver)='//              &
                                                              self%numerics%riemann_solver)
   fallbacks = 0_I4P
   if (.not.is_null(1)) call face_fluxes(d=1_I4P, di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,         &
                                         blocks_number=nb, solver=riemann_hllc_kind(self%numerics%riemann_solver),    &
                                         gamma=gamma, ch=ch, is_characteristic=is_char, weno=self%weno, cc=cc,        &
                                         tau=tau, q=q, q_aux=self%q_aux, fl=self%flx_f, fallbacks=fallbacks(1))
   if (.not.is_null(2)) call face_fluxes(d=2_I4P, di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,         &
                                         blocks_number=nb, solver=riemann_hllc_kind(self%numerics%riemann_solver),    &
                                         gamma=gamma, ch=ch, is_characteristic=is_char, weno=self%weno, cc=cc,        &
                                         tau=tau, q=q, q_aux=self%q_aux, fl=self%fly_f, fallbacks=fallbacks(2))
   if (.not.is_null(3)) call face_fluxes(d=3_I4P, di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc,         &
                                         blocks_number=nb, solver=riemann_hllc_kind(self%numerics%riemann_solver),    &
                                         gamma=gamma, ch=ch, is_characteristic=is_char, weno=self%weno, cc=cc,        &
                                         tau=tau, q=q, q_aux=self%q_aux, fl=self%flz_f, fallbacks=fallbacks(3))
   if (self%numerics%riemann_solver == RIEMANN_SOLVER_HLLD) then
      call MPI_ALLREDUCE(MPI_IN_PLACE, fallbacks, 3, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, mpih%error)
      if (sum(fallbacks) > 0_I4P .and. mpih%myrank == 0) &
         print '(A)', mpih%myrankstr//'HLLD fallbacks to HLL: '//trim(str(sum(fallbacks)))//' faces at step '// &
                      trim(str(self%time%it))
   endif
   if (self%has_noslip) call self%close_noslip_fluxes ! before the gravity correction, which reads the face mass fluxes
   if (has_g_sp .and. .not.has_inert_energy(self%physics%model)) &
      call self%compute_gravity_correction(q=q)
   if (self%has_noslip) call self%close_noslip_fluxes
   if (self%physics%dissipation%is_active) call self%add_dissipative_fluxes
   ! the sharp closure's conservative wall fluxes (#178 3.6): before the positivity limiter, which keeps the stage
   ! admissible (scaling the mass and energy fluxes of a face apart after it emptied wall cells of the Mach 3 cylinder)
   if (self%ib%solids_number > 0_I4P .and. self%ib%closure == 'silw' .and. self%ib%silw_conservative) &
      call self%close_silw_wall_fluxes
   if (self%numerics%positivity_limiter == POSITIVITY_LIMITER_CELL) call self%limit_positivity(q=q, &
                                                                                         flux_register=flux_register, s=s)
   if (has_inert_energy(self%physics%model) .and. self%physics%passive_scalars > 0_I4P) then
      if (.not.is_null(1)) call compute_inert_scalar_fluxes(di=1_I4P, dj=0_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc, &
                                                            blocks_number=nb, nscalars=self%physics%passive_scalars,    &
                                                            S=self%weno%S, eps=self%weno%eps, sigma=self%weno%sigma,    &
                                                            q_aux=self%q_aux, fl=self%flx_f)
      if (.not.is_null(2)) call compute_inert_scalar_fluxes(di=0_I4P, dj=1_I4P, dk=0_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc, &
                                                            blocks_number=nb, nscalars=self%physics%passive_scalars,    &
                                                            S=self%weno%S, eps=self%weno%eps, sigma=self%weno%sigma,    &
                                                            q_aux=self%q_aux, fl=self%fly_f)
      if (.not.is_null(3)) call compute_inert_scalar_fluxes(di=0_I4P, dj=0_I4P, dk=1_I4P, ni=ni, nj=nj, nk=nk, ngc=ngc, &
                                                            blocks_number=nb, nscalars=self%physics%passive_scalars,    &
                                                            S=self%weno%S, eps=self%weno%eps, sigma=self%weno%sigma,    &
                                                            q_aux=self%q_aux, fl=self%flz_f)
   endif
   if (self%physics%planetary%is_conformal)                                                                              &
      call scale_conformal_scalar_fluxes(nv=self%physics%nv, ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,             &
                                         x0=self%physics%planetary%x0, y0=self%physics%planetary%y0,                     &
                                         inv_rmax2=self%physics%planetary%inv_rmax2, cm=self%physics%planetary%cm,       &
                                         cdm=self%physics%planetary%cdm, cs=self%physics%planetary%cs,                   &
                                         dxyz=self%adam%field%dxyz, x_cell=self%adam%field%x_cell,                       &
                                         y_cell=self%adam%field%y_cell, flx=self%flx_f, fly=self%fly_f)
   if (present(flux_register) .and. present(s) .and. self%numerics%reflux) then
      if (flux_register%nfaces > 0_I4P) call self%accumulate_seam_fluxes(s=s, flux_register=flux_register)
      if (flux_register%nfaces > 0_I4P .and. self%numerics%reflux_policy == REFLUX_POLICY_TROUBLED) &
         call self%flag_troubled_seam_cells(flux_register=flux_register)
   endif
   ! the conservation monitors of the solids (#178 5.1): the final face fluxes of the stage
   if (self%ib%conservation_history .and. present(s)) call self%ib_monitor_stage(q=q, s=s)
   if (self%physics%planetary%is_conformal) then
      call compute_conformal_flux_difference(nv=self%physics%nv, ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,         &
                                             is_null=is_null, freeze=self%null_freeze(), x0=self%physics%planetary%x0,   &
                                             y0=self%physics%planetary%y0, inv_rmax2=self%physics%planetary%inv_rmax2,   &
                                             cm=self%physics%planetary%cm, cdm=self%physics%planetary%cdm,               &
                                             cs=self%physics%planetary%cs, dxyz=self%adam%field%dxyz,                    &
                                             x_cell=self%adam%field%x_cell, y_cell=self%adam%field%y_cell, q=q,          &
                                             flx=self%flx_f, fly=self%fly_f, flz=self%flz_f, dq=dq)
   elseif (self%ib%closure == 'silw') then ! the sharp closure: no cut spacing (#178 D5)
      call compute_flux_difference(nv=self%physics%nv, ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null,  &
                                   freeze=self%null_freeze(),                                                           &
                                   dxyz=self%adam%field%dxyz, flx=self%flx_f, fly=self%fly_f, flz=self%flz_f, dq=dq)
   else
      call compute_flux_difference(nv=self%physics%nv, ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, is_null=is_null,  &
                                   freeze=self%null_freeze(),                                                           &
                                   dxyz=self%adam%field%dxyz, flx=self%flx_f, fly=self%fly_f, flz=self%flz_f, dq=dq, &
                                   phi=self%ib%phi)
   endif
   if (self%physics%planetary%is_active .and. .not.self%physics%planetary%is_cayley)                                     &
      call add_planetary_coriolis(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, x0=self%physics%planetary%x0,          &
                                  y0=self%physics%planetary%y0, inv_rmax2=self%physics%planetary%inv_rmax2,              &
                                  two_omega_sgn=self%physics%planetary%two_omega_sgn,                                    &
                                  is_conformal=self%physics%planetary%is_conformal, cm=self%physics%planetary%cm,        &
                                  cdm=self%physics%planetary%cdm, cs=self%physics%planetary%cs,                          &
                                  x_cell=self%adam%field%x_cell, y_cell=self%adam%field%y_cell, q=q, dq=dq)
   if (self%physics%planetary%is_active .and. self%physics%planetary%has_basal)                                          &
      call add_planetary_basal_source(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, x0=self%physics%planetary%x0,      &
                                      y0=self%physics%planetary%y0, inv_rmax2=self%physics%planetary%inv_rmax2,          &
                                      is_conformal=self%physics%planetary%is_conformal,                                  &
                                      g_reduced=self%physics%planetary%g_reduced,                                        &
                                      topo_amp=self%physics%planetary%topo_amplitude,                                    &
                                      topo_rad=self%physics%planetary%topo_radius,                                       &
                                      topo_wid=self%physics%planetary%topo_width,                                        &
                                      has_deep_cheb=self%physics%planetary%has_deep_cheb,                                &
                                      cm=self%physics%planetary%cm, cdm=self%physics%planetary%cdm,                      &
                                      cs=self%physics%planetary%cs, chb=self%physics%planetary%chb,                      &
                                      cdhb=self%physics%planetary%cdhb, x_cell=self%adam%field%x_cell,                   &
                                      y_cell=self%adam%field%y_cell, q=q, dq=dq)
   if (self%physics%dissipation%has_hyperviscosity)                                                                      &
      call add_hyperviscosity(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, nu4=self%physics%dissipation%nu4,          &
                              is_null=is_null, freeze=self%null_freeze(),                                                &
                              is_conformal=self%physics%planetary%is_active .and. self%physics%planetary%is_conformal,   &
                              x0=self%physics%planetary%x0, y0=self%physics%planetary%y0,                                &
                              inv_rmax2=self%physics%planetary%inv_rmax2, cm=self%physics%planetary%cm,                  &
                              cdm=self%physics%planetary%cdm, cs=self%physics%planetary%cs,                              &
                              dxyz=self%adam%field%dxyz, x_cell=self%adam%field%x_cell, y_cell=self%adam%field%y_cell,   &
                              q=q, q_aux=self%q_aux, dq=dq)
   if (has_g_sp) call add_gravity_sources(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,                              &
                                          g=g_sp, q=q, flx=self%flx_f,                                                 &
                                          fly=self%fly_f, flz=self%flz_f, gc=self%gcor, dq=dq)
   if (self%physics%gravity%has_potential) call add_potential_sources(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,   &
                                                                      is_null=is_null, dxyz=self%adam%field%dxyz,     &
                                                                      phi=self%phi_grav, q=q, flx=self%flx_f,              &
                                                                      fly=self%fly_f, flz=self%flz_f, dq=dq)
   if (has_g_sp .and. self%numerics%positivity_limiter == POSITIVITY_LIMITER_CELL) &
      call add_gravity_limited_correction(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, lam=self%lam, dq=dq)
   ! a barotropic gas (issue #100, P4): gravity acts on the momentum only, the energy slot stays inert
   if (has_g_sp .and. has_inert_energy(self%physics%model)) &
      call clear_inert_energy(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, dq=dq)
   if (has_mixed_glm(self%physics%model)) call add_glm_damping(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,           &
                                                                  damping=self%physics%mhd%glm_damping, q=q, dq=dq)
   if (self%physics%model == MODEL_MHD_EGLM) then
      call add_glm_damping_eglm(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, damping=self%physics%mhd%glm_damping, &
                                q=q, dq=dq)
      if (self%numerics%positivity_limiter == POSITIVITY_LIMITER_CELL) then
         call add_eglm_sources_limited(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, hs=self%weno%S,              &
                                       dxyz=self%adam%field%dxyz, is_null=is_null, q=q, q_aux=self%q_aux,         &
                                       lam=self%lam, dq=dq)
      else
         call add_eglm_sources(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, hs=self%weno%S,                      &
                               dxyz=self%adam%field%dxyz, is_null=is_null, q=q, q_aux=self%q_aux, dq=dq)
      endif
   endif
   if (self%is_equilibrium_balanced() .and. .not.self%equilibrium_computing) &
      call subtract_equilibrium_residual(nv=self%physics%nv, ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb, &
                                         dq_e=self%dq_e, dq=dq)
   if (self%physics%planetary%is_active .and. self%physics%planetary%has_sponge)                                       &
      call add_planetary_sponge(nv=self%physics%nv, ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,                    &
                                iq_s1=self%physics%planetary%sp_iq_s1, x0=self%physics%planetary%x0,                   &
                                y0=self%physics%planetary%y0, r_in2=self%physics%planetary%sp_r_in2,                   &
                                r_out2=self%physics%planetary%sp_r_out2,                                               &
                                inv_dr2_out=self%physics%planetary%sp_inv_dr2_out,                                     &
                                inv_span2=self%physics%planetary%sp_inv_span2,                                         &
                                sponge_rate=self%physics%planetary%sponge_rate, ch_sp=self%physics%planetary%ch_sp,    &
                                com_sp=self%physics%planetary%com_sp, chq_sp=self%physics%planetary%chq_sp,            &
                                x_cell=self%adam%field%x_cell, y_cell=self%adam%field%y_cell, q=q, dq=dq)
   if (.not.self%equilibrium_computing .and. self%physics%hevi%is_storm_active(t=self%bc%dm_time))                     &
      call add_hevi_storm_heating_cpu(ni=ni, nj=nj, nk=nk, ngc=ngc, blocks_number=nb,                                  &
                                      q_pref=self%physics%hevi%storm_heating_prefactor(t=self%bc%dm_time,              &
                                             R_gas=self%physics%R, gamma=self%physics%gamma),                          &
                                      xs=self%physics%hevi%storm_x, ys=self%physics%hevi%storm_y,                      &
                                      zs=self%physics%hevi%storm_z,                                                    &
                                      inv_2sxy2=0.5_R8P / (self%physics%hevi%storm_radius_xy**2),                      &
                                      inv_2sz2=0.5_R8P / (self%physics%hevi%storm_radius_z**2),                        &
                                      x_cell=self%adam%field%x_cell, y_cell=self%adam%field%y_cell,                    &
                                      z_cell=self%adam%field%z_cell, q=q, dq=dq)
   endassociate
   endsubroutine compute_residuals_riemann

   subroutine integrate_rk_ls(self)
   !< Integrate one time step with a low-storage Runge-Kutta scheme: SELAH's two-register form, every stage on `q`.
   !<
   !< The residual of each stage goes into `dq` (the step's residual log is the first stage's, the residual fields the
   !< last stage's, as before #132) and is copied into the stepper's residual register, which the stage update reads.
   class(flume_cpu_object), intent(inout) :: self !< The equation.
   integer(I4P)                           :: s    !< Counter.

   call self%ts%begin_step(field=self%adam%field, q=self%q, phi=self%ib%phi)
   do s=1, self%ts%stages()
      call self%ts%begin_stage(k=s, field=self%adam%field, dt=self%time%dt, q=self%q, phi=self%ib%phi)
      call self%compute_residuals(q=self%q, dq=self%dq, s=s)
      if (s == 1) call self%save_residuals
      call self%ts%set_rhs(field=self%adam%field, dq=self%dq) ! SELAH's copy, as the FNL backend and RIPPLE (#134)
      call self%ts%end_stage(k=s, field=self%adam%field, dt=self%time%dt, q=self%q, phi=self%ib%phi)
   enddo
   call self%ts%finish_step(field=self%adam%field, dt=self%time%dt, q=self%q, phi=self%ib%phi)
   endsubroutine integrate_rk_ls

   subroutine integrate_rk_ssp(self)
   !< Integrate one time step with a strong stability preserving Runge-Kutta scheme: SELAH's Butcher form, each stage
   !< state on the stepper's register, its residual written into the stepper's residual register; the step closes with
   !< the step residual `dq = sum_s b_s R_s` (0 in the solid cells, #128 D4).
   class(flume_cpu_object), intent(inout) :: self         !< The equation.
   real(R8P), pointer                     :: u(:,:,:,:,:) !< State of the stage.
   real(R8P), pointer                     :: r(:,:,:,:,:) !< Residual register of the stage.
   integer(I4P)                           :: s            !< Counter.

   call self%ts%begin_step(field=self%adam%field, q=self%q, phi=self%ib%phi)
   do s=1, self%ts%stages()
      call self%ts%begin_stage(k=s, field=self%adam%field, dt=self%time%dt, q=self%q, phi=self%ib%phi)
      u => self%ts%stage_state()
      r => self%ts%rhs_register()
      call self%compute_residuals(q=u, dq=r, s=s)
      call self%ts%end_stage(k=s, field=self%adam%field, dt=self%time%dt, q=self%q, phi=self%ib%phi)
   enddo
   call self%ts%finish_step(field=self%adam%field, dt=self%time%dt, q=self%q, dq=self%dq, phi=self%ib%phi)
   call self%save_residuals
   endsubroutine integrate_rk_ssp

   subroutine solve_hevi_stage(self, s)
   !< Execute the vertical HEVI stage `s` on CPU (issue #186, 3.3): solve `Y - tau * R^I(Y) = E` in place on
   !< `stage_state()` when `stage_gamma(s) > 0`, or evaluate `R^I(stage_state())` into `rhs_implicit_register()` on
   !< explicit rows where `stage_needs_residual(s)` is true.
   class(flume_cpu_object), intent(inout) :: self !< The equation.
   integer(I4P),            intent(in)    :: s    !< Stage index.
   real(R8P), pointer                     :: u(:,:,:,:,:), e_st(:,:,:,:,:), ri(:,:,:,:,:)
   real(R8P)                              :: gam, tau

   u   => self%ts%stage_state()
   gam =  self%ts%stage_gamma(s)
   associate(h=>self%physics%hevi, p=>self%physics%planetary, f=>self%adam%field)
   if (gam > 0._R8P) then
      tau  = gam * self%time%dt
      e_st => self%ts%explicit_part()
      call hevi_solve_columns_cpu(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, nv=self%nv,                    &
                                  blocks_number=self%blocks_number, nscalars=self%physics%passive_scalars,         &
                                  iq_scalar1=self%physics%iq_scalar1, newton_iters=h%newton_iters,                 &
                                  gamma=self%physics%gamma, R_gas=self%physics%R,                                  &
                                  g_z=self%physics%gravity%g_uniform(3), alpha_ac=h%acoustic_damping, tau=tau,     &
                                  is_balanced=self%physics%gravity%is_balanced, has_sponge=h%has_sponge,           &
                                  sponge_rate=h%sponge_rate, sponge_z_start=h%sponge_z_start,                      &
                                  inv_sponge_thick=h%inv_sponge_thick, has_thermal=h%has_thermal_relax,            &
                                  thermal_rate=h%thermal_relax_rate, thermal_t_const=h%thermal_eq_temperature,     &
                                  has_drag=h%has_basal_drag, drag_rate=h%basal_drag_rate, z_min=h%z_min,           &
                                  basal_z_end=h%basal_z_end, inv_basal_depth=h%inv_basal_depth,                    &
                                  has_drag_prof=h%has_drag_profile, x0=p%x0, y0=p%y0, inv_rmax2=p%inv_rmax2,       &
                                  com_drag=h%com_drag, dxyz=f%dxyz, x_cell=f%x_cell, y_cell=f%y_cell,              &
                                  z_cell=f%z_cell, dp_eq=self%hevi_dp_eq, s_eq=self%hevi_s_eq,                     &
                                  t_eq=self%hevi_t_eq, e_stage=e_st, u=u)
   endif
   if (self%ts%stage_uses_implicit_residual(s)) then
      ri => self%ts%rhs_implicit_register()
      call hevi_eval_columns_cpu(ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, nv=self%nv,                     &
                                 blocks_number=self%blocks_number, nscalars=self%physics%passive_scalars,          &
                                 iq_scalar1=self%physics%iq_scalar1, gamma=self%physics%gamma,                     &
                                 R_gas=self%physics%R, g_z=self%physics%gravity%g_uniform(3),                      &
                                 alpha_ac=h%acoustic_damping, is_balanced=self%physics%gravity%is_balanced,        &
                                 has_sponge=h%has_sponge, sponge_rate=h%sponge_rate,                               &
                                 sponge_z_start=h%sponge_z_start, inv_sponge_thick=h%inv_sponge_thick,             &
                                 has_thermal=h%has_thermal_relax, thermal_rate=h%thermal_relax_rate,               &
                                 thermal_t_const=h%thermal_eq_temperature, has_drag=h%has_basal_drag,              &
                                 drag_rate=h%basal_drag_rate, z_min=h%z_min, basal_z_end=h%basal_z_end,            &
                                 inv_basal_depth=h%inv_basal_depth, has_drag_prof=h%has_drag_profile,              &
                                 x0=p%x0, y0=p%y0, inv_rmax2=p%inv_rmax2, com_drag=h%com_drag, dxyz=f%dxyz,        &
                                 x_cell=f%x_cell, y_cell=f%y_cell, z_cell=f%z_cell, dp_eq=self%hevi_dp_eq,         &
                                 s_eq=self%hevi_s_eq, t_eq=self%hevi_t_eq, u=u, ri=ri)
   endif
   endassociate
   endsubroutine solve_hevi_stage

   subroutine integrate_rk_imex(self)
   !< Integrate one time step with a SELAH IMEX Runge-Kutta pair (`[hevi] active = .true.`, issue #186, 3.3).
   class(flume_cpu_object), intent(inout) :: self         !< The equation.
   real(R8P), pointer                     :: u(:,:,:,:,:) !< State of the stage.
   real(R8P), pointer                     :: r(:,:,:,:,:) !< Explicit residual register of the stage.
   integer(I4P)                           :: s            !< Counter.

   call self%ts%begin_step(field=self%adam%field, q=self%q, phi=self%ib%phi)
   do s = 1, self%ts%stages()
      call self%ts%begin_stage(k=s, field=self%adam%field, dt=self%time%dt, q=self%q, phi=self%ib%phi)
      call self%solve_hevi_stage(s=s)
      u => self%ts%stage_state()
      r => self%ts%rhs_register()
      if (self%ts%stage_uses_explicit_residual(s)) call self%compute_residuals(q=u, dq=r, s=s)
      if (self%ts%is_low_storage_imex() .and. s == 1_I4P .and. self%time%is_to_save(cadence=self%io%residuals_save)) &
         self%dq(:,:,:,:,1:self%blocks_number) = r(:,:,:,:,1:self%blocks_number)
      call self%ts%end_stage(k=s, field=self%adam%field, dt=self%time%dt, q=self%q, phi=self%ib%phi)
   enddo
   call self%ts%finish_step(field=self%adam%field, dt=self%time%dt, q=self%q, dq=self%dq, phi=self%ib%phi)
   call self%save_residuals
   endsubroutine integrate_rk_imex

endmodule adam_flume_cpu_object
