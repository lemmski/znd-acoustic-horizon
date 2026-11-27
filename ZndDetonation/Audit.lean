import ZndDetonation.RankineHugoniotCJ
import ZndDetonation.AcousticHorizon
import ZndDetonation.PathologicalFrobenius

/-!
# Independent Lean 4 Kernel Axiom Audit (`Audit.lean`)

Imports all three formalization modules (`RankineHugoniotCJ`, `AcousticHorizon`,
`PathologicalFrobenius`) and prints the exact kernel axiom dependencies of every
public theorem and lemma (114 declarations total) to certify that every proof
depends strictly on Lean's standard axioms (`propext`, `Classical.choice`, `Quot.sound`)
with zero `sorryAx`, zero custom axioms, and zero `Lean.ofReduceBool` (`native_decide`).
-/

-- ============================================================================
-- 1. ZndDetonation.RankineHugoniotCJ (37 theorems)
-- ============================================================================
#print axioms ZndDetonation.RankineHugoniotCJ.rh_enthalpy_iff_internal_energy
#print axioms ZndDetonation.RankineHugoniotCJ.rh_from_conservation
#print axioms ZndDetonation.RankineHugoniotCJ.rayleigh_forbidden_region
#print axioms ZndDetonation.RankineHugoniotCJ.rayleigh_forbidden_arc_AB
#print axioms ZndDetonation.RankineHugoniotCJ.polytropic_hugoniot_hyperbola
#print axioms ZndDetonation.RankineHugoniotCJ.polytropic_hugoniot_compression_bound
#print axioms ZndDetonation.RankineHugoniotCJ.hugoniot_anchor_A
#print axioms ZndDetonation.RankineHugoniotCJ.hugoniot_anchor_B
#print axioms ZndDetonation.RankineHugoniotCJ.hugoniot_anchor_C
#print axioms ZndDetonation.RankineHugoniotCJ.hugoniot_origin_iff_inert
#print axioms ZndDetonation.RankineHugoniotCJ.vN_on_rayleigh_and_inert_hugoniot
#print axioms ZndDetonation.RankineHugoniotCJ.CJ_on_rayleigh_and_sonic
#print axioms ZndDetonation.RankineHugoniotCJ.vN_overpressure_double_CJ
#print axioms ZndDetonation.RankineHugoniotCJ.vN_volume_compression_double_CJ
#print axioms ZndDetonation.RankineHugoniotCJ.vN_to_CJ_pressure_ratio
#print axioms ZndDetonation.RankineHugoniotCJ.vN_to_CJ_pressure_ratio_tendsto
#print axioms ZndDetonation.RankineHugoniotCJ.T_CJ_minus_T_vN_factorization
#print axioms ZndDetonation.RankineHugoniotCJ.T_CJ_to_T_vN_tendsto
#print axioms ZndDetonation.RankineHugoniotCJ.T_CJ_to_T_vN_limit_gt_one_iff
#print axioms ZndDetonation.RankineHugoniotCJ.T_CJ_gt_T_vN_iff
#print axioms ZndDetonation.RankineHugoniotCJ.hasDerivAt_T_rayleigh
#print axioms ZndDetonation.RankineHugoniotCJ.rayleigh_temp_max
#print axioms ZndDetonation.RankineHugoniotCJ.K_param_pos
#print axioms ZndDetonation.RankineHugoniotCJ.M_CJ_reciprocal_symmetry
#print axioms ZndDetonation.RankineHugoniotCJ.CJ_state_on_hugoniot
#print axioms ZndDetonation.RankineHugoniotCJ.w_CJ_particle_speed_symmetry
#print axioms ZndDetonation.RankineHugoniotCJ.deflagration_CJ_pressure_lower_bound
#print axioms ZndDetonation.RankineHugoniotCJ.universal_entropy_ordering
#print axioms ZndDetonation.RankineHugoniotCJ.general_eos_cj_first_deriv
#print axioms ZndDetonation.RankineHugoniotCJ.general_eos_cj_tangency_iff
#print axioms ZndDetonation.RankineHugoniotCJ.general_eos_entropy_mach_identity
#print axioms ZndDetonation.RankineHugoniotCJ.secant_slope_deriv_zero_at_tangency
#print axioms ZndDetonation.RankineHugoniotCJ.general_eos_cj_first_deriv_eventually
#print axioms ZndDetonation.RankineHugoniotCJ.general_eos_cj_second_deriv
#print axioms ZndDetonation.RankineHugoniotCJ.general_eos_cj_sonic_and_second_deriv
#print axioms ZndDetonation.RankineHugoniotCJ.polytropic_gruneisen_bracket_pos
#print axioms ZndDetonation.RankineHugoniotCJ.general_eos_subbranch_mach_classification

-- ============================================================================
-- 2. ZndDetonation.AcousticHorizon (19 main theorems + 9 supporting lemmas)
-- ============================================================================
#print axioms ZndDetonation.AcousticHorizon.Pi_CJ_pos
#print axioms ZndDetonation.AcousticHorizon.G_ideal_pos
#print axioms ZndDetonation.AcousticHorizon.sigma_ideal_pos
#print axioms ZndDetonation.AcousticHorizon.eta_ideal_denom_pos
#print axioms ZndDetonation.AcousticHorizon.ideal_gas_eta_exact
#print axioms ZndDetonation.AcousticHorizon.ideal_gas_eta_sqrt_asymptotic
#print axioms ZndDetonation.AcousticHorizon.rayleigh_eta_deriv_at_cj
#print axioms ZndDetonation.AcousticHorizon.rayleigh_eta_deriv_tendsto
#print axioms ZndDetonation.AcousticHorizon.general_eos_eta_sq_deriv
#print axioms ZndDetonation.AcousticHorizon.general_eos_sqrt_law
#print axioms ZndDetonation.AcousticHorizon.general_eos_sqrt_law_from_znd
#print axioms ZndDetonation.AcousticHorizon.surface_gravity_c_cancellation
#print axioms ZndDetonation.AcousticHorizon.tendsto_rpow_pos_nhdsGT_zero
#print axioms ZndDetonation.AcousticHorizon.tendsto_rpow_neg_nhdsGT_zero
#print axioms ZndDetonation.AcousticHorizon.surface_gravity_trichotomy
#print axioms ZndDetonation.AcousticHorizon.rpow_neg_integral_eq_of_ne_one
#print axioms ZndDetonation.AcousticHorizon.rpow_neg_one_integral_eq
#print axioms ZndDetonation.AcousticHorizon.rpow_neg_integral_trichotomy
#print axioms ZndDetonation.AcousticHorizon.reaction_length_trichotomy
#print axioms ZndDetonation.AcousticHorizon.acoustic_return_time_trichotomy
#print axioms ZndDetonation.AcousticHorizon.finite_length_extremal_window
#print axioms ZndDetonation.AcousticHorizon.shrinking_sphere_finite_length_extremal
#print axioms ZndDetonation.AcousticHorizon.peano_nonuniqueness_nu_zero
#print axioms ZndDetonation.AcousticHorizon.curved_saddle_balance_exists
#print axioms ZndDetonation.AcousticHorizon.curved_surface_gravity_exact_formula
#print axioms ZndDetonation.AcousticHorizon.beta_K_specializations
#print axioms ZndDetonation.AcousticHorizon.kappa_curved_nu_half_planar
#print axioms ZndDetonation.AcousticHorizon.spontaneous_extremality_breaking

-- ============================================================================
-- 3. ZndDetonation.PathologicalFrobenius (49 theorems)
-- ============================================================================
#print axioms ZndDetonation.PathologicalFrobenius.sequential_saddle_identities
#print axioms ZndDetonation.PathologicalFrobenius.sequential_alpha_chem_pos
#print axioms ZndDetonation.PathologicalFrobenius.sequential_saddle_lam1_formula
#print axioms ZndDetonation.PathologicalFrobenius.sequential_alpha_chem_scaled_pos
#print axioms ZndDetonation.PathologicalFrobenius.vieta_saddle_sum_prod
#print axioms ZndDetonation.PathologicalFrobenius.vieta_hyperbolic_saddle_iff
#print axioms ZndDetonation.PathologicalFrobenius.vieta_hyperbolic_saddle_roots_iff
#print axioms ZndDetonation.PathologicalFrobenius.kappa_gen_zero_eq_b0
#print axioms ZndDetonation.PathologicalFrobenius.kappa_gt_mu_unconditional_b_zero
#print axioms ZndDetonation.PathologicalFrobenius.kappa_gt_mu_general_b
#print axioms ZndDetonation.PathologicalFrobenius.kappa_gen_pos_iff
#print axioms ZndDetonation.PathologicalFrobenius.kappa_gen_pos_of_nonneg_mu_or_nonpos_b
#print axioms ZndDetonation.PathologicalFrobenius.kappa_gen_neg_counterexample
#print axioms ZndDetonation.PathologicalFrobenius.l2_crossing_threshold_iff
#print axioms ZndDetonation.PathologicalFrobenius.sn_ia_photodisintegration_regime
#print axioms ZndDetonation.PathologicalFrobenius.high_E1_condensation_l2_window
#print axioms ZndDetonation.PathologicalFrobenius.s_Linf_gen_eq_sub_X
#print axioms ZndDetonation.PathologicalFrobenius.r_Frob_gen_zero_eq
#print axioms ZndDetonation.PathologicalFrobenius.r_Frob_gen_zero_pos_iff
#print axioms ZndDetonation.PathologicalFrobenius.s_Linf_gen_pos_iff
#print axioms ZndDetonation.PathologicalFrobenius.s_Linf_gen_neg_of_b_nonneg_or_mu_nonpos
#print axioms ZndDetonation.PathologicalFrobenius.s_Linf_gen_pos_witness_table4b
#print axioms ZndDetonation.PathologicalFrobenius.c_minus_background_gradient_identity
#print axioms ZndDetonation.PathologicalFrobenius.P_4x4_mul_Q_4x4
#print axioms ZndDetonation.PathologicalFrobenius.Q_4x4_mul_P_4x4
#print axioms ZndDetonation.PathologicalFrobenius.det_Q_4x4
#print axioms ZndDetonation.PathologicalFrobenius.det_P_4x4
#print axioms ZndDetonation.PathologicalFrobenius.isUnit_det_P_4x4
#print axioms ZndDetonation.PathologicalFrobenius.Q_4x4_mul_A_4x4_mul_P_4x4
#print axioms ZndDetonation.PathologicalFrobenius.A_4x4_mul_inv
#print axioms ZndDetonation.PathologicalFrobenius.det_sub_conj
#print axioms ZndDetonation.PathologicalFrobenius.C_pole_from_primitive_B_pole
#print axioms ZndDetonation.PathologicalFrobenius.frobenius_4x4_nu_half_spectrum_field
#print axioms ZndDetonation.PathologicalFrobenius.frobenius_4x4_nu_half_spectrum
#print axioms ZndDetonation.PathologicalFrobenius.frobenius_4x4_nu_half_spectrum_complex
#print axioms ZndDetonation.PathologicalFrobenius.P_5x5_mul_Q_5x5
#print axioms ZndDetonation.PathologicalFrobenius.Q_5x5_mul_P_5x5
#print axioms ZndDetonation.PathologicalFrobenius.Q_5x5_mul_A_5x5_mul_P_5x5
#print axioms ZndDetonation.PathologicalFrobenius.A_5x5_mul_inv
#print axioms ZndDetonation.PathologicalFrobenius.frobenius_5x5_pathological_spectrum_field
#print axioms ZndDetonation.PathologicalFrobenius.frobenius_5x5_pathological_spectrum
#print axioms ZndDetonation.PathologicalFrobenius.frobenius_5x5_pathological_spectrum_complex
#print axioms ZndDetonation.PathologicalFrobenius.frobenius_4x4_curved_spectrum_field
#print axioms ZndDetonation.PathologicalFrobenius.frobenius_4x4_curved_spectrum
#print axioms ZndDetonation.PathologicalFrobenius.frobenius_4x4_curved_spectrum_complex
#print axioms ZndDetonation.PathologicalFrobenius.tendsto_xi_smul_A_4x4_inv
#print axioms ZndDetonation.PathologicalFrobenius.tendsto_xi_smul_A_5x5_inv
#print axioms ZndDetonation.PathologicalFrobenius.tendsto_xi_smul_A_5x5_inv_mul
#print axioms ZndDetonation.PathologicalFrobenius.tendsto_xi_smul_A_4x4_inv_mul
