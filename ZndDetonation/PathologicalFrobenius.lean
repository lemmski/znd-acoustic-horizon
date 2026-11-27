module

public import Mathlib.Analysis.Real.Sqrt
public import Mathlib.Basic.Complex.Basic
public import Mathlib.Data.Matrix.Basic
public import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
public import Mathlib.Topology.Instances.Real.Lemmas
import Mathlib.LinearAlgebra.Matrix.Block
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Pathological ZND Detonation Bounds and Exact 4×4 / 5×5 Frobenius Spectra

This module formalizes Theorem 4 (Parts 4a–4d) and the exact symbolic `4×4` and `5×5`
linearized reactive-Euler Frobenius residue spectra (Eqs. 9, 13, 13b, 17) from
`docs/novel_observation.md`.

All theorems are proved cleanly with zero `sorry`, zero `admit`, zero custom axioms,
and standard Lean axioms only.

## Main Results
1. **Theorem 4a (`sequential_alpha_chem_pos`, `vieta_hyperbolic_saddle_iff`)**:
   Unconditional positivity of `α_chem > 0` for sequential `A → B → C` pathological
   detonations with heat-release overshoot, and exact Vieta hyperbolic-saddle equivalence.
2. **Theorem 4b (`kappa_gt_mu_unconditional_b_zero`, `kappa_gt_mu_general_b`, `kappa_gen_pos_iff`)**:
   Universal thermoacoustic horizon bound `κ_* > μ_chem` for all `b, μ : ℝ` (with `G, α > 0`),
   unconditional `L^∞` protection `s_{L^∞} < 0` for `b = 0`, and the exact sharp criterion
   `κ_* > 0 ↔ (μ ≥ 0 ∨ G * α + b * μ > 0)` (together with an explicit counterexample showing
   `κ_* < 0` when `μ < 0, b > 0, G * α + b * μ ≤ 0`).
3. **Theorem 4c (`l2_crossing_threshold_iff`, `sn_ia_photodisintegration_regime`,
   `high_E1_condensation_l2_window`)**:
   Exact `L^2`-regularity crossing threshold `s_{L^2} > 0 ↔ r_Frob(0) > -1/2 ↔
   (μ > 0 ∧ μ > (1/2) * √(G * α))` and regime sign characterizations.
4. **Theorem 4d (`s_Linf_gen_pos_iff`, `r_Frob_gen_zero_pos_iff`,
   `s_Linf_gen_neg_of_b_nonneg_or_mu_nonpos`, `s_Linf_gen_pos_witness_table4b`)**:
   Exact composition-dependent sound-speed (`b_* ≠ 0`) shift, crossing equivalence
   `s_{L^∞} > 0 ↔ (μ > 0 ∧ G * α + b * μ < 0)`, and exact verified rational witness
   matching Table 4B.
5. **Exact Symbolic `4×4` & `5×5` Linearized Reactive-Euler Frobenius Spectra**:
   - Exact characteristic bases `P_4x4, Q_4x4` and `P_5x5, Q_5x5` with invertibility,
     flux-Jacobian diagonalization, and `Filter.Tendsto` proofs of `lim_{ξ→0+} ξ A(c - κ ξ)⁻¹ = L`.
   - `c_minus_background_gradient_identity` deriving the `+(κ + b/2) ψ_-` shift.
   - `frobenius_4x4_nu_half_spectrum` (Eq. 9): exact spectrum `{-1 - s/κ, +1, 0, 0}`.
   - `frobenius_5x5_pathological_spectrum` (Eqs. 13 & 13b): exact spectrum `{-1 - (s - μ + b/2)/κ, 0, 0, 0, 0}`.
   - `frobenius_4x4_curved_spectrum` (Eq. 17): exact spectrum `{-1 - (s - μ_curved)/κ, 0, 0, 0}`.
-/

namespace ZndDetonation.PathologicalFrobenius

open Matrix Filter Topology Set

@[expose] public section

/-! ### Section 1: Theorem 4a — Sequential `A → B → C` Positivity & Vieta Hyperbolic Saddle -/

/-- Exact algebraic factorization identities at a sequential `A → B → C` pathological
thermicity-balance point `q1 * r1 = q2 * r2`. -/
theorem sequential_saddle_identities
    (q1 q2 kf1 kf2 lam1 lam2 : ℝ)
    (hbal : q1 * (kf1 * (1 - lam1)) = q2 * (kf2 * (lam1 - lam2))) :
    (q1 * kf1 - kf2 * (q1 - q2)) * (1 - lam1) =
      kf2 * ((q1 * lam1 - q2 * lam2) - (q1 - q2)) ∧
    q1 * kf1 * (kf1 * (1 - lam1)) +
      q2 * kf2 * (kf1 * (1 - lam1) - kf2 * (lam1 - lam2)) =
      kf1 * kf2 * ((q1 * lam1 - q2 * lam2) - (q1 - q2)) := by
  constructor
  · linear_combination hbal
  · linear_combination (kf1 + kf2) * hbal

/-- **Theorem 4a (Part 1)**: Unconditional positivity of `α_chem > 0` for sequential
`A → B → C` pathological detonations with heat-release overshoot `q1*λ1 - q2*λ2 > q1 - q2`. -/
theorem sequential_alpha_chem_pos
    (q1 q2 kf1 kf2 lam1 lam2 : ℝ)
    (hq12 : q1 > q2) (hq2 : q2 > 0)
    (hkf1 : kf1 > 0) (hkf2 : kf2 > 0)
    (hlam1_pos : 0 < lam1) (hlam1_lt : lam1 < 1)
    (hlam2_nonneg : 0 ≤ lam2) (hlam2_le : lam2 ≤ 1)
    (hbal : q1 * (kf1 * (1 - lam1)) = q2 * (kf2 * (lam1 - lam2)))
    (hovershoot : q1 * lam1 - q2 * lam2 > q1 - q2) :
    q1 - (kf2 / kf1) * (q1 - q2) > 0 ∧
    q1 * kf1 * (kf1 * (1 - lam1)) +
      q2 * kf2 * (kf1 * (1 - lam1) - kf2 * (lam1 - lam2)) > 0 := by
  have _ : q1 > 0 := by linarith
  have _ : lam1 - lam2 > 0 := by
    have hr1 : q1 * (kf1 * (1 - lam1)) > 0 := by
      have h1 : 1 - lam1 > 0 := by linarith
      positivity
    have hq2r2 : q2 * (kf2 * (lam1 - lam2)) > 0 := by linarith
    have hprod : q2 * kf2 > 0 := by positivity
    nlinarith
  have _ : 0 < lam1 ∧ lam2 ≤ 1 ∧ 0 ≤ lam2 := ⟨hlam1_pos, hlam2_le, hlam2_nonneg⟩
  obtain ⟨hid1, hid2⟩ := sequential_saddle_identities q1 q2 kf1 kf2 lam1 lam2 hbal
  have h1ml : 1 - lam1 > 0 := by linarith
  have hdiff : (q1 * lam1 - q2 * lam2) - (q1 - q2) > 0 := by linarith
  have hnum_pos : q1 * kf1 - kf2 * (q1 - q2) > 0 := by
    have hprod_pos : (q1 * kf1 - kf2 * (q1 - q2)) * (1 - lam1) > 0 := by
      rw [hid1]; positivity
    nlinarith
  constructor
  · have hdiv : (q1 * kf1 - kf2 * (q1 - q2)) / kf1 > 0 := div_pos hnum_pos hkf1
    have heq : q1 - (kf2 / kf1) * (q1 - q2) = (q1 * kf1 - kf2 * (q1 - q2)) / kf1 := by
      field_simp
    linarith
  · rw [hid2]
    positivity

/-- Exact closed-form saddle coordinate `λ_1 = (q_1 - (k_{f2}/k_{f1}) Q_*) /
(q_1 - (k_{f2}/k_{f1}) (q_1 - q_2))` for sequential `A → B → C` kinetics. -/
theorem sequential_saddle_lam1_formula
    (q1 q2 kf1 kf2 lam1 lam2 : ℝ)
    (hq12 : q1 > q2) (hq2 : q2 > 0)
    (hkf1 : kf1 > 0) (hkf2 : kf2 > 0)
    (hlam1_pos : 0 < lam1) (hlam1_lt : lam1 < 1)
    (hlam2_nonneg : 0 ≤ lam2) (hlam2_le : lam2 ≤ 1)
    (hbal : q1 * (kf1 * (1 - lam1)) = q2 * (kf2 * (lam1 - lam2)))
    (hovershoot : q1 * lam1 - q2 * lam2 > q1 - q2) :
    lam1 = (q1 - (kf2 / kf1) * (q1 * lam1 - q2 * lam2)) /
           (q1 - (kf2 / kf1) * (q1 - q2)) := by
  have hden := (sequential_alpha_chem_pos q1 q2 kf1 kf2 lam1 lam2 hq12 hq2 hkf1 hkf2
    hlam1_pos hlam1_lt hlam2_nonneg hlam2_le hbal hovershoot).1
  have hden_ne : q1 - (kf2 / kf1) * (q1 - q2) ≠ 0 := ne_of_gt hden
  have hkf1_ne : kf1 ≠ 0 := ne_of_gt hkf1
  rw [eq_div_iff hden_ne]
  field_simp [hkf1_ne]
  linarith

/-- Scaled chemical curvature parameter `α_chem = ((γ - 1) / c^2) * (q1 k1 r1 + q2 k2 (r1 - r2))`
is strictly positive for any ideal gas `γ > 1, c > 0`. -/
theorem sequential_alpha_chem_scaled_pos
    (γ c q1 q2 kf1 kf2 lam1 lam2 : ℝ)
    (hγ : γ > 1) (hc : c > 0)
    (hq12 : q1 > q2) (hq2 : q2 > 0)
    (hkf1 : kf1 > 0) (hkf2 : kf2 > 0)
    (hlam1_pos : 0 < lam1) (hlam1_lt : lam1 < 1)
    (hlam2_nonneg : 0 ≤ lam2) (hlam2_le : lam2 ≤ 1)
    (hbal : q1 * (kf1 * (1 - lam1)) = q2 * (kf2 * (lam1 - lam2)))
    (hovershoot : q1 * lam1 - q2 * lam2 > q1 - q2) :
    ((γ - 1) / c ^ 2) *
      (q1 * kf1 * (kf1 * (1 - lam1)) +
        q2 * kf2 * (kf1 * (1 - lam1) - kf2 * (lam1 - lam2))) > 0 := by
  have hpos := (sequential_alpha_chem_pos q1 q2 kf1 kf2 lam1 lam2 hq12 hq2 hkf1 hkf2
    hlam1_pos hlam1_lt hlam2_nonneg hlam2_le hbal hovershoot).2
  have hpref : (γ - 1) / c ^ 2 > 0 := by
    have hγ1 : γ - 1 > 0 := by linarith
    positivity
  positivity

/-- Vieta sum and product identities for any two distinct real roots of the general
pathological-saddle quadratic `2 X^2 - (2 μ + b) X - G α = 0`. -/
theorem vieta_saddle_sum_prod
    (μ b G α X1 X2 : ℝ)
    (hne : X1 ≠ X2)
    (h1 : 2 * X1 ^ 2 - (2 * μ + b) * X1 - G * α = 0)
    (h2 : 2 * X2 ^ 2 - (2 * μ + b) * X2 - G * α = 0) :
    X1 + X2 = (2 * μ + b) / 2 ∧ X1 * X2 = -(G * α) / 2 := by
  have hdiff : (X1 - X2) * (2 * (X1 + X2) - (2 * μ + b)) = 0 := by linarith
  have hsub_ne : X1 - X2 ≠ 0 := sub_ne_zero.mpr hne
  have hsum2 : 2 * (X1 + X2) - (2 * μ + b) = 0 := (mul_eq_zero.mp hdiff).resolve_left hsub_ne
  have hsum : X1 + X2 = (2 * μ + b) / 2 := by linarith
  constructor
  · exact hsum
  · linear_combination -(1 / 2 : ℝ) * h1 + X1 * hsum

/-- **Theorem 4a (Part 2)**: Exact Vieta hyperbolic-saddle equivalence.
For `G > 0`, the quadratic `2 X^2 - (2 μ + b) X - G α = 0` has two real roots of strictly
opposite sign (`X_pos > 0 ∧ X_neg < 0`) if and only if `α > 0`, and whenever such roots
exist their exact Vieta product is `X_pos * X_neg = -(G * α) / 2`. -/
theorem vieta_hyperbolic_saddle_iff
    (μ b G α : ℝ) (hG : G > 0) :
    (∃ X_pos X_neg : ℝ,
      X_pos > 0 ∧ X_neg < 0 ∧
      2 * X_pos ^ 2 - (2 * μ + b) * X_pos - G * α = 0 ∧
      2 * X_neg ^ 2 - (2 * μ + b) * X_neg - G * α = 0 ∧
      X_pos * X_neg = -(G * α) / 2) ↔ α > 0 := by
  constructor
  · rintro ⟨Xp, Xn, hXp, hXn, _, _, hprod⟩
    have hneg : Xp * Xn < 0 := mul_neg_of_pos_of_neg hXp hXn
    have hGa : G * α > 0 := by linarith
    nlinarith
  · intro hα
    set D : ℝ := (2 * μ + b) ^ 2 + 8 * G * α
    have hD_pos : D > 0 := by
      have h8 : 8 * G * α > 0 := by positivity
      have hsq : (2 * μ + b) ^ 2 ≥ 0 := sq_nonneg _
      linarith
    have hsqrt_sq : Real.sqrt D ^ 2 = D := Real.sq_sqrt (le_of_lt hD_pos)
    have hgt_abs : Real.sqrt D > |2 * μ + b| := by
      rw [gt_iff_lt, Real.lt_sqrt (abs_nonneg _), sq_abs]
      have h8 : 8 * G * α > 0 := by positivity
      dsimp [D]
      linarith
    have hgt_pos : Real.sqrt D > 2 * μ + b := lt_of_le_of_lt (le_abs_self _) hgt_abs
    have hgt_neg : Real.sqrt D > -(2 * μ + b) := lt_of_le_of_lt (neg_le_abs _) hgt_abs
    refine ⟨((2 * μ + b) + Real.sqrt D) / 4, ((2 * μ + b) - Real.sqrt D) / 4,
      ?_, ?_, ?_, ?_, ?_⟩
    · linarith
    · linarith
    · nlinarith [hsqrt_sq]
    · nlinarith [hsqrt_sq]
    · nlinarith [hsqrt_sq]

/-- Variant of `vieta_hyperbolic_saddle_iff` without assuming the Vieta product inside
the existential (showing the opposite-sign root existence alone is equivalent to `α > 0`). -/
theorem vieta_hyperbolic_saddle_roots_iff
    (μ b G α : ℝ) (hG : G > 0) :
    (∃ X_pos X_neg : ℝ,
      X_pos > 0 ∧ X_neg < 0 ∧
      2 * X_pos ^ 2 - (2 * μ + b) * X_pos - G * α = 0 ∧
      2 * X_neg ^ 2 - (2 * μ + b) * X_neg - G * α = 0) ↔ α > 0 := by
  constructor
  · rintro ⟨Xp, Xn, hXp, hXn, h1, h2⟩
    have hne : Xp ≠ Xn := ne_of_gt (lt_trans hXn hXp)
    have hprod := (vieta_saddle_sum_prod μ b G α Xp Xn hne h1 h2).2
    exact (vieta_hyperbolic_saddle_iff μ b G α hG).mp ⟨Xp, Xn, hXp, hXn, h1, h2, hprod⟩
  · intro hα
    obtain ⟨Xp, Xn, hXp, hXn, h1, h2, _⟩ := (vieta_hyperbolic_saddle_iff μ b G α hG).mpr hα
    exact ⟨Xp, Xn, hXp, hXn, h1, h2⟩

/-! ### Section 2: Theorem 4b — Universal Thermoacoustic Horizon Bound (`κ_* > μ_chem`) -/

/-- Acoustic surface gravity at a pathological sonic saddle when `b_* = 0`. -/
noncomputable def kappa_b0 (G α μ : ℝ) : ℝ :=
  (μ + Real.sqrt (μ ^ 2 + 2 * G * α)) / 2

/-- `L^∞` spectral stability boundary when `b_* = 0`: `s_{L^∞} = μ - κ`. -/
noncomputable def s_Linf_b0 (G α μ : ℝ) : ℝ :=
  μ - kappa_b0 G α μ

/-- Frobenius exponent at `b_* = 0`: `r_Frob(s) = -1 - (s - μ) / κ`. -/
noncomputable def r_Frob_b0 (G α μ s : ℝ) : ℝ :=
  -1 - (s - μ) / kappa_b0 G α μ

/-- Positive velocity-gradient root `X = G * u_{x,*}` of `2 X^2 - (2 μ + b) X - G α = 0`. -/
noncomputable def X_gen (G α μ b : ℝ) : ℝ :=
  ((2 * μ + b) + Real.sqrt ((2 * μ + b) ^ 2 + 8 * G * α)) / 4

/-- General acoustic surface gravity `κ_* = X - b / 2 = G * u_{x,*} - b / 2`. -/
noncomputable def kappa_gen (G α μ b : ℝ) : ℝ :=
  X_gen G α μ b - b / 2

/-- Specialization lemma: `kappa_gen` reduces identically to `kappa_b0` at `b = 0`. -/
theorem kappa_gen_zero_eq_b0 (G α μ : ℝ) :
    kappa_gen G α μ 0 = kappa_b0 G α μ := by
  unfold kappa_gen X_gen kappa_b0
  have h1 : (2 * μ + 0) ^ 2 + 8 * G * α = 4 * (μ ^ 2 + 2 * G * α) := by ring
  rw [h1, Real.sqrt_mul (by norm_num : (0 : ℝ) ≤ 4)]
  have h4 : Real.sqrt (4 : ℝ) = 2 := by
    rw [show (4 : ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
  rw [h4]
  ring

/-- **Theorem 4b (Part 1, `b_* = 0`)**: Universal thermoacoustic horizon bound and
strict `L^∞` protection when `b_* = 0`. -/
theorem kappa_gt_mu_unconditional_b_zero
    (G α μ : ℝ) (hG : G > 0) (hα : α > 0) :
    let κ := kappa_b0 G α μ
    κ > 0 ∧
    κ ^ 2 - μ * κ - G * α / 2 = 0 ∧
    κ > μ ∧
    s_Linf_b0 G α μ < 0 ∧
    r_Frob_b0 G α μ 0 = -1 + μ / κ ∧
    r_Frob_b0 G α μ 0 < 0 := by
  intro κ
  set D : ℝ := μ ^ 2 + 2 * G * α
  have h2Ga : 2 * G * α > 0 := by positivity
  have hD_pos : D > 0 := by nlinarith [sq_nonneg μ]
  have hsqrt_sq : Real.sqrt D ^ 2 = D := Real.sq_sqrt (le_of_lt hD_pos)
  have hgt_abs : Real.sqrt D > |μ| := by
    rw [gt_iff_lt, Real.lt_sqrt (abs_nonneg _), sq_abs]
    dsimp [D]
    linarith
  have hgt_pos : Real.sqrt D > μ := lt_of_le_of_lt (le_abs_self _) hgt_abs
  have hgt_neg : Real.sqrt D > -μ := lt_of_le_of_lt (neg_le_abs _) hgt_abs
  have hκ_pos : κ > 0 := by dsimp [κ, kappa_b0]; linarith
  have hκ_quad : κ ^ 2 - μ * κ - G * α / 2 = 0 := by
    dsimp [κ, kappa_b0]
    nlinarith [hsqrt_sq]
  have hκ_gt_μ : κ > μ := by dsimp [κ, kappa_b0]; linarith
  have hs_neg : s_Linf_b0 G α μ < 0 := by
    unfold s_Linf_b0
    linarith
  have hr0_eq : r_Frob_b0 G α μ 0 = -1 + μ / κ := by
    unfold r_Frob_b0
    dsimp [κ]
    ring
  have hr0_neg : r_Frob_b0 G α μ 0 < 0 := by
    rw [hr0_eq]
    have hdiv : μ / κ < 1 := (div_lt_one hκ_pos).mpr hκ_gt_μ
    linarith
  exact ⟨hκ_pos, hκ_quad, hκ_gt_μ, hs_neg, hr0_eq, hr0_neg⟩

/-- **Theorem 4b (Part 2, general `b_* : ℝ`)**: `X > 0`, exact saddle quadratic, exact
factorization `2 (κ - μ) (κ + b/2) = G α`, and unconditional horizon bound `κ > μ`
for ALL `b, μ : ℝ`. -/
theorem kappa_gt_mu_general_b
    (G α μ b : ℝ) (hG : G > 0) (hα : α > 0) :
    let X := X_gen G α μ b
    let κ := kappa_gen G α μ b
    X > 0 ∧
    2 * X ^ 2 - (2 * μ + b) * X - G * α = 0 ∧
    2 * (κ - μ) * (κ + b / 2) = G * α ∧
    κ > μ := by
  intro X κ
  set D : ℝ := (2 * μ + b) ^ 2 + 8 * G * α
  have h8Ga : 8 * G * α > 0 := by positivity
  have hD_pos : D > 0 := by nlinarith [sq_nonneg (2 * μ + b)]
  have hsqrt_sq : Real.sqrt D ^ 2 = D := Real.sq_sqrt (le_of_lt hD_pos)
  have hgt_abs : Real.sqrt D > |2 * μ + b| := by
    rw [gt_iff_lt, Real.lt_sqrt (abs_nonneg _), sq_abs]
    dsimp [D]
    linarith
  have hgt_neg : Real.sqrt D > -(2 * μ + b) := lt_of_le_of_lt (neg_le_abs _) hgt_abs
  have hX_pos : X > 0 := by dsimp [X, X_gen]; linarith
  have hX_quad : 2 * X ^ 2 - (2 * μ + b) * X - G * α = 0 := by
    dsimp [X, X_gen]
    nlinarith [hsqrt_sq]
  have hfac : 2 * (κ - μ) * (κ + b / 2) = G * α := by
    have hκX : κ = X - b / 2 := rfl
    rw [hκX]
    linarith
  have hκ_gt_μ : κ > μ := by
    have hκ_add : κ + b / 2 = X := by dsimp [κ, kappa_gen]; ring
    have hprod : 2 * (κ - μ) * X = G * α := by rw [← hκ_add]; exact hfac
    have hGa : G * α > 0 := by positivity
    nlinarith
  exact ⟨hX_pos, hX_quad, hfac, hκ_gt_μ⟩

/-- Exact sharp characterization of positive surface gravity `κ_* > 0` for general `b_* ∈ ℝ`:
while `κ_* > μ` holds unconditionally for all `(b, μ)`, positivity `κ_* > 0` (subsonic
approach `c - u = κ_* ξ > 0` upstream of the sonic point) holds if and only if
`μ ≥ 0 ∨ G * α + b * μ > 0`. -/
theorem kappa_gen_pos_iff
    (G α μ b : ℝ) (hG : G > 0) (hα : α > 0) :
    kappa_gen G α μ b > 0 ↔ (μ ≥ 0 ∨ G * α + b * μ > 0) := by
  set D : ℝ := (2 * μ + b) ^ 2 + 8 * G * α
  have h8Ga : 8 * G * α > 0 := by positivity
  have hD_pos : D > 0 := by nlinarith [sq_nonneg (2 * μ + b)]
  have hsqrt_pos : Real.sqrt D > 0 := Real.sqrt_pos.mpr hD_pos
  have hκ_gt_μ : kappa_gen G α μ b > μ := (kappa_gt_mu_general_b G α μ b hG hα).2.2.2
  have hκ_eq : kappa_gen G α μ b = (2 * μ - b + Real.sqrt D) / 4 := by
    unfold kappa_gen X_gen
    ring
  constructor
  · intro hκ_pos
    by_cases hμ : μ ≥ 0
    · exact Or.inl hμ
    · right
      push Not at hμ
      by_cases hb : b ≤ 0
      · have hbm : b * μ ≥ 0 := mul_nonneg_of_nonpos_of_nonpos hb (le_of_lt hμ)
        have hGa : G * α > 0 := by positivity
        linarith
      · push Not at hb
        have hlt : b - 2 * μ < Real.sqrt D := by rw [hκ_eq] at hκ_pos; linarith
        have hbm_pos : 0 ≤ b - 2 * μ := by linarith
        have hsq : (b - 2 * μ) ^ 2 < D := (Real.lt_sqrt hbm_pos).mp hlt
        dsimp [D] at hsq
        linarith
  · rintro (hμ | hcrit)
    · linarith
    · rw [hκ_eq]
      by_cases hsign : b - 2 * μ ≤ 0
      · linarith
      · push Not at hsign
        have hsq : (b - 2 * μ) ^ 2 < D := by dsimp [D]; linarith
        have hlt : b - 2 * μ < Real.sqrt D := (Real.lt_sqrt (le_of_lt hsign)).mpr hsq
        linarith

/-- Whenever `μ ≥ 0` or `b ≤ 0`, `κ_* > 0` holds automatically for all `G > 0, α > 0`. -/
theorem kappa_gen_pos_of_nonneg_mu_or_nonpos_b
    (G α μ b : ℝ) (hG : G > 0) (hα : α > 0) (h : μ ≥ 0 ∨ b ≤ 0) :
    kappa_gen G α μ b > 0 := by
  rw [kappa_gen_pos_iff G α μ b hG hα]
  rcases h with hμ | hb
  · exact Or.inl hμ
  · by_cases hμ : μ ≥ 0
    · exact Or.inl hμ
    · right
      push Not at hμ
      have hbm : b * μ ≥ 0 := mul_nonneg_of_nonpos_of_nonpos hb (le_of_lt hμ)
      have hGa : G * α > 0 := by positivity
      linarith

/-- Explicit counterexample showing `κ_* < 0` is algebraically possible when `b > 0`, `μ < 0`,
and `G * α + b * μ ≤ 0` (non-subsonic approach): at `G = 1, α = 1, μ = -1, b = 2`, we still
have `X > 0` and `κ > μ`, yet `κ = √2 / 2 - 1 < 0`. -/
theorem kappa_gen_neg_counterexample :
    X_gen 1 1 (-1) 2 > 0 ∧
    kappa_gen 1 1 (-1) 2 > -1 ∧
    kappa_gen 1 1 (-1) 2 < 0 := by
  have hbase := kappa_gt_mu_general_b 1 1 (-1) 2 (by norm_num) (by norm_num)
  refine ⟨hbase.1, hbase.2.2.2, ?_⟩
  unfold kappa_gen X_gen
  have h8 : (2 * (-1 : ℝ) + 2) ^ 2 + 8 * 1 * 1 = 8 := by norm_num
  rw [h8]
  have hsq : Real.sqrt 8 < 4 := by
    rw [Real.sqrt_lt' (by norm_num)]
    norm_num
  linarith

/-! ### Section 3: Theorem 4c — Exact `L^2`-Regularity Crossing Threshold (Eq. 15) -/

/-- `L^2` acoustic-energy spectral boundary when `b_* = 0`: `s_{L^2} = μ - κ / 2`. -/
noncomputable def s_L2_b0 (G α μ : ℝ) : ℝ :=
  μ - kappa_b0 G α μ / 2

/-- Static (`s = 0`) Frobenius exponent when `b_* = 0`: `r_Frob(0) = -1 + μ / κ`. -/
noncomputable def r_Frob_zero_b0 (G α μ : ℝ) : ℝ :=
  -1 + μ / kappa_b0 G α μ

/-- **Theorem 4c**: Exact `L^2`-regularity crossing threshold (Strong Cosmic Censorship
exponent analogue, Eq. 15) for `b_* = 0`. -/
theorem l2_crossing_threshold_iff
    (G α μ : ℝ) (hG : G > 0) (hα : α > 0) :
    (s_L2_b0 G α μ > 0 ↔ r_Frob_zero_b0 G α μ > -(1 / 2)) ∧
    (r_Frob_zero_b0 G α μ > -(1 / 2) ↔ (μ > 0 ∧ μ > (1 / 2) * Real.sqrt (G * α))) ∧
    ((μ > 0 ∧ μ > (1 / 2) * Real.sqrt (G * α)) ↔ (μ > 0 ∧ 4 * μ ^ 2 > G * α)) := by
  have hκ_pos : kappa_b0 G α μ > 0 := (kappa_gt_mu_unconditional_b_zero G α μ hG hα).1
  have hGa : G * α > 0 := by positivity
  have h1 : s_L2_b0 G α μ > 0 ↔ r_Frob_zero_b0 G α μ > -(1 / 2) := by
    unfold s_L2_b0 r_Frob_zero_b0
    constructor
    · intro hs
      have hμ : μ > kappa_b0 G α μ / 2 := by linarith
      have hdiv : μ / kappa_b0 G α μ > 1 / 2 := by
        rw [gt_iff_lt, lt_div_iff₀ hκ_pos]
        linarith
      linarith
    · intro hr
      have hdiv : μ / kappa_b0 G α μ > 1 / 2 := by linarith
      have hμ : μ > kappa_b0 G α μ / 2 := by
        have := (lt_div_iff₀ hκ_pos).mp hdiv
        linarith
      linarith
  have h3 : (μ > 0 ∧ μ > (1 / 2) * Real.sqrt (G * α)) ↔ (μ > 0 ∧ 4 * μ ^ 2 > G * α) := by
    constructor
    · rintro ⟨hμ, hgt⟩
      refine ⟨hμ, ?_⟩
      have h2μ : Real.sqrt (G * α) < 2 * μ := by linarith
      have hsq : G * α < (2 * μ) ^ 2 := (Real.sqrt_lt' (by linarith)).mp h2μ
      linarith
    · rintro ⟨hμ, hsq⟩
      refine ⟨hμ, ?_⟩
      have h2μ : Real.sqrt (G * α) < 2 * μ := by
        rw [Real.sqrt_lt' (by linarith)]
        linarith
      linarith
  have h13 : s_L2_b0 G α μ > 0 ↔ (μ > 0 ∧ 4 * μ ^ 2 > G * α) := by
    unfold s_L2_b0 kappa_b0
    set D : ℝ := μ ^ 2 + 2 * G * α
    have hD_pos : D > 0 := by nlinarith [sq_nonneg μ]
    have hsqrt_pos : Real.sqrt D > 0 := Real.sqrt_pos.mpr hD_pos
    constructor
    · intro hs
      have hlt : Real.sqrt D < 3 * μ := by linarith
      have hμ_pos : μ > 0 := by linarith
      have hsq : D < (3 * μ) ^ 2 := (Real.sqrt_lt' (by linarith)).mp hlt
      dsimp [D] at hsq
      exact ⟨hμ_pos, by linarith⟩
    · rintro ⟨hμ_pos, hsq⟩
      have hlt : Real.sqrt D < 3 * μ := by
        rw [Real.sqrt_lt' (by linarith)]
        dsimp [D]
        linarith
      linarith
  refine ⟨h1, ?_, h3⟩
  rw [← h1, h13, ← h3]

/-- SN Ia photodisintegration regime (`μ < 0`, i.e., `E_2 > E_1`): the static Frobenius
exponent satisfies `r_Frob(0) < -1` and the spectral gap widens strictly (`s_{L^∞} < -κ`). -/
theorem sn_ia_photodisintegration_regime
    (G α μ : ℝ) (hG : G > 0) (hα : α > 0) (hμ : μ < 0) :
    r_Frob_zero_b0 G α μ < -1 ∧ s_Linf_b0 G α μ < -kappa_b0 G α μ := by
  have hκ_pos : kappa_b0 G α μ > 0 := (kappa_gt_mu_unconditional_b_zero G α μ hG hα).1
  constructor
  · unfold r_Frob_zero_b0
    have hdiv : μ / kappa_b0 G α μ < 0 := div_neg_of_neg_of_pos hμ hκ_pos
    linarith
  · unfold s_Linf_b0
    linarith

/-- High-`E_1` condensation sink regime (`μ > (1/2) √(G α)`): `r_Frob(0) ∈ (-1/2, 0)`,
so the static acoustic mode is `L^2`-integrable yet `L^∞`-divergent at the sonic horizon. -/
theorem high_E1_condensation_l2_window
    (G α μ : ℝ) (hG : G > 0) (hα : α > 0)
    (hμ : μ > (1 / 2) * Real.sqrt (G * α)) :
    -(1 / 2 : ℝ) < r_Frob_zero_b0 G α μ ∧ r_Frob_zero_b0 G α μ < 0 := by
  have hGa : G * α > 0 := by positivity
  have hμ_pos : μ > 0 := by
    have hsq : Real.sqrt (G * α) > 0 := Real.sqrt_pos.mpr hGa
    linarith
  have hlo : r_Frob_zero_b0 G α μ > -(1 / 2) :=
    (l2_crossing_threshold_iff G α μ hG hα).2.1.mpr ⟨hμ_pos, hμ⟩
  have hbase := kappa_gt_mu_unconditional_b_zero G α μ hG hα
  have hhi : r_Frob_zero_b0 G α μ < 0 := by
    unfold r_Frob_zero_b0
    rw [← hbase.2.2.2.2.1]
    exact hbase.2.2.2.2.2
  exact ⟨hlo, hhi⟩

/-! ### Section 4: Theorem 4d — Composition-Dependent Sound Speed (`b_* ≠ 0`) Shift (Eq. 13b) -/

/-- General `L^∞` spectral boundary for `b_* ≠ 0`: `s_{L^∞} = μ - (κ + b / 2) = μ - X`. -/
noncomputable def s_Linf_gen (G α μ b : ℝ) : ℝ :=
  μ - (kappa_gen G α μ b + b / 2)

/-- General Frobenius exponent for `b_* ≠ 0` (Eq. 13b):
`r_Frob(s) = -1 - (s - μ + b / 2) / κ`. -/
noncomputable def r_Frob_gen (G α μ b s : ℝ) : ℝ :=
  -1 - (s - μ + b / 2) / kappa_gen G α μ b

theorem s_Linf_gen_eq_sub_X (G α μ b : ℝ) :
    s_Linf_gen G α μ b = μ - X_gen G α μ b := by
  unfold s_Linf_gen kappa_gen
  ring

theorem r_Frob_gen_zero_eq (G α μ b : ℝ) (hκ : kappa_gen G α μ b ≠ 0) :
    r_Frob_gen G α μ b 0 = s_Linf_gen G α μ b / kappa_gen G α μ b := by
  unfold r_Frob_gen s_Linf_gen
  field_simp [hκ]
  ring

/-- **Theorem 4d (Part 1)**: Under the physical subsonic-approach condition `κ_* > 0`
(equivalently `μ ≥ 0 ∨ G * α + b * μ > 0`), `r_Frob_gen 0 > 0 ↔ s_Linf_gen > 0`. -/
theorem r_Frob_gen_zero_pos_iff
    (G α μ b : ℝ) (hκ : kappa_gen G α μ b > 0) :
    r_Frob_gen G α μ b 0 > 0 ↔ s_Linf_gen G α μ b > 0 := by
  rw [r_Frob_gen_zero_eq G α μ b (ne_of_gt hκ)]
  exact div_pos_iff_of_pos_right hκ

/-- **Theorem 4d (Part 2)**: Exact `s_{L^∞} > 0` crossing equivalence (Eq. 13b),
holding unconditionally for all `b, μ : ℝ` with `G > 0, α > 0`. -/
theorem s_Linf_gen_pos_iff
    (G α μ b : ℝ) (hG : G > 0) (hα : α > 0) :
    s_Linf_gen G α μ b > 0 ↔ (μ > 0 ∧ G * α + b * μ < 0) := by
  rw [s_Linf_gen_eq_sub_X]
  unfold X_gen
  set D : ℝ := (2 * μ + b) ^ 2 + 8 * G * α
  have h8Ga : 8 * G * α > 0 := by positivity
  have hD_pos : D > 0 := by nlinarith [sq_nonneg (2 * μ + b)]
  have hsqrt_pos : Real.sqrt D > 0 := Real.sqrt_pos.mpr hD_pos
  constructor
  · intro hs
    have hlt : Real.sqrt D < 2 * μ - b := by linarith
    have h2mb_pos : 2 * μ - b > 0 := by linarith
    have hsq : D < (2 * μ - b) ^ 2 := (Real.sqrt_lt' h2mb_pos).mp hlt
    dsimp [D] at hsq
    have hcrit : G * α + b * μ < 0 := by linarith
    have hbm_neg : b * μ < 0 := by
      have hGa : G * α > 0 := by positivity
      linarith
    have hμ_pos : μ > 0 := by
      by_contra hμ_le
      push Not at hμ_le
      have hb_pos : b > 0 := by
        by_contra hb_le
        push Not at hb_le
        have : b * μ ≥ 0 := mul_nonneg_of_nonpos_of_nonpos hb_le hμ_le
        linarith
      linarith
    exact ⟨hμ_pos, hcrit⟩
  · rintro ⟨hμ_pos, hcrit⟩
    have hGa : G * α > 0 := by positivity
    have hbm_neg : b * μ < 0 := by linarith
    have hb_neg : b < 0 := by
      by_contra hb_ge
      push Not at hb_ge
      have : b * μ ≥ 0 := mul_nonneg hb_ge (le_of_lt hμ_pos)
      linarith
    have h2mb_pos : 2 * μ - b > 0 := by linarith
    have hlt : Real.sqrt D < 2 * μ - b := by
      rw [Real.sqrt_lt' h2mb_pos]
      dsimp [D]
      linarith
    linarith

/-- **Theorem 4d (Part 3a)**: If `b ≥ 0` or `μ ≤ 0`, then `s_{L^∞} < 0` strictly ALWAYS. -/
theorem s_Linf_gen_neg_of_b_nonneg_or_mu_nonpos
    (G α μ b : ℝ) (hG : G > 0) (hα : α > 0) (h : b ≥ 0 ∨ μ ≤ 0) :
    s_Linf_gen G α μ b < 0 := by
  have hX_pos : X_gen G α μ b > 0 := (kappa_gt_mu_general_b G α μ b hG hα).1
  rw [s_Linf_gen_eq_sub_X]
  rcases h with hb | hμ
  · by_cases hμ : μ ≤ 0
    · linarith
    · push Not at hμ
      have hbm : b * μ ≥ 0 := mul_nonneg hb (le_of_lt hμ)
      have hGa : G * α > 0 := by positivity
      have hnot_gt : ¬ (s_Linf_gen G α μ b > 0) := by
        rw [s_Linf_gen_pos_iff G α μ b hG hα]
        rintro ⟨_, hlt⟩
        linarith
      rw [s_Linf_gen_eq_sub_X] at hnot_gt
      have hne : μ - X_gen G α μ b ≠ 0 := by
        intro heq
        have hXμ : X_gen G α μ b = μ := by linarith
        have hquad := (kappa_gt_mu_general_b G α μ b hG hα).2.1
        rw [hXμ] at hquad
        linarith
      have hle : μ - X_gen G α μ b ≤ 0 := by linarith
      exact lt_of_le_of_ne hle hne
  · linarith

/-- **Theorem 4d (Part 3b)**: Explicit verified witness matching Table 4B of
`docs/novel_observation.md` (`γ_* = 7/5`, `G = 6/5`, `g_1 = -7/20`, `g_2 = -1/10`,
`λ_1* = 13/20`, `λ_2* = 9/20`, `θ_1 = 15`):
`α = 233971 / 1752320 > 0`, `μ = 94437 / 41440 > 0`, `b = -24 / 185 < 0`,
achieving a genuine hyperbolic saddle with `κ_* > 0`, `s_{L^∞} ∈ (0.029, 0.030) > 0`,
and `r_Frob(0) ∈ (0.0126, 0.0127) > 0`. -/
theorem s_Linf_gen_pos_witness_table4b :
    let G : ℝ := 6 / 5
    let α : ℝ := 233971 / 1752320
    let μ : ℝ := 94437 / 41440
    let b : ℝ := -(24 / 185)
    G > 0 ∧ α > 0 ∧ b < 0 ∧ μ > 0 ∧
    (-b) * μ > G * α ∧
    kappa_gen G α μ b > 0 ∧
    s_Linf_gen G α μ b > 0 ∧
    r_Frob_gen G α μ b 0 > 0 ∧
    (29 / 1000 : ℝ) < s_Linf_gen G α μ b ∧ s_Linf_gen G α μ b < 30 / 1000 ∧
    (126 / 10000 : ℝ) < r_Frob_gen G α μ b 0 ∧ r_Frob_gen G α μ b 0 < 127 / 10000 := by
  intro G α μ b
  have hG : G > 0 := by norm_num [G]
  have hα : α > 0 := by norm_num [α]
  have hb : b < 0 := by norm_num [b]
  have hμ : μ > 0 := by norm_num [μ]
  have hcross : (-b) * μ > G * α := by norm_num [G, α, μ, b]
  have hκ_pos : kappa_gen G α μ b > 0 :=
    kappa_gen_pos_of_nonneg_mu_or_nonpos_b G α μ b hG hα (Or.inl (le_of_lt hμ))
  have hs_pos : s_Linf_gen G α μ b > 0 :=
    (s_Linf_gen_pos_iff G α μ b hG hα).mpr ⟨hμ, by linarith⟩
  have hr_pos : r_Frob_gen G α μ b 0 > 0 :=
    (r_Frob_gen_zero_pos_iff G α μ b hκ_pos).mpr hs_pos
  set D : ℝ := (2 * μ + b) ^ 2 + 8 * G * α
  have hD_lo : (45704 / 10000 : ℝ) < Real.sqrt D := by
    rw [Real.lt_sqrt (by norm_num)]
    norm_num [D, G, α, μ, b]
  have hD_hi : Real.sqrt D < (45705 / 10000 : ℝ) := by
    rw [Real.sqrt_lt' (by norm_num)]
    norm_num [D, G, α, μ, b]
  have hs_lo : (29 / 1000 : ℝ) < s_Linf_gen G α μ b := by
    rw [s_Linf_gen_eq_sub_X]
    unfold X_gen
    dsimp only [G, α, μ, b] at hD_hi ⊢
    linarith
  have hs_hi : s_Linf_gen G α μ b < (30 / 1000 : ℝ) := by
    rw [s_Linf_gen_eq_sub_X]
    unfold X_gen
    dsimp only [G, α, μ, b] at hD_lo ⊢
    linarith
  have hκ_lo : (23144 / 10000 : ℝ) < kappa_gen G α μ b := by
    unfold kappa_gen X_gen
    dsimp only [G, α, μ, b] at hD_lo ⊢
    linarith
  have hκ_hi : kappa_gen G α μ b < (23146 / 10000 : ℝ) := by
    unfold kappa_gen X_gen
    dsimp only [G, α, μ, b] at hD_hi ⊢
    linarith
  have hs_tight_lo : (2924 / 100000 : ℝ) < s_Linf_gen G α μ b := by
    rw [s_Linf_gen_eq_sub_X]
    unfold X_gen
    dsimp only [G, α, μ, b] at hD_hi ⊢
    linarith
  have hs_tight_hi : s_Linf_gen G α μ b < (2928 / 100000 : ℝ) := by
    rw [s_Linf_gen_eq_sub_X]
    unfold X_gen
    dsimp only [G, α, μ, b] at hD_lo ⊢
    linarith
  have hr_lo : (126 / 10000 : ℝ) < r_Frob_gen G α μ b 0 := by
    rw [r_Frob_gen_zero_eq G α μ b (ne_of_gt hκ_pos), lt_div_iff₀ hκ_pos]
    linarith
  have hr_hi : r_Frob_gen G α μ b 0 < (127 / 10000 : ℝ) := by
    rw [r_Frob_gen_zero_eq G α μ b (ne_of_gt hκ_pos), div_lt_iff₀ hκ_pos]
    linarith
  exact ⟨hG, hα, hb, hμ, hcross, hκ_pos, hs_pos, hr_pos, hs_lo, hs_hi, hr_lo, hr_hi⟩

/-! ### Section 5: Exact Symbolic `4×4` & `5×5` Linearized Reactive-Euler Frobenius Spectra -/

section LinearizedEuler

variable {𝕜 : Type*} [Field 𝕜] [CharZero 𝕜]

/-! #### 5.1: Exact `C_-` Background-Gradient Identity (Derivation of the `b/2` Shift) -/

/-- Exact `C_-` background-gradient identity deriving the `+(κ + b/2) ψ_-` shift in
the linearized characteristic equation (Eq. 13b):
with steady momentum `p̄' = -ρ̄ c̄ ū'`, `C_-` polarization `p̂ + ρ̄ c̄ û = 0`,
isentropic density perturbation `p̂ = c̄^2 ρ̂`, `ψ_- = p̂ - ρ̄ c̄ û`,
sound-speed perturbation `ĉ = ((G - 1) c̄ / ρ̄) ρ̂`, and `G ū' = κ + b / 2`,
we obtain `(û - ĉ) (p̄' - ρ̄ c̄ ū') = G ū' ψ_- = (κ + b / 2) ψ_-`. -/
theorem c_minus_background_gradient_identity
    (ρ c G u_x κ b p_x rho_hat u_hat p_hat c_hat psi_minus : 𝕜)
    (hρ : ρ ≠ 0) (hc : c ≠ 0)
    (hmom : p_x = -(ρ * c * u_x))
    (hplus : p_hat + ρ * c * u_hat = 0)
    (hisent : p_hat = c ^ 2 * rho_hat)
    (hpsi : psi_minus = p_hat - ρ * c * u_hat)
    (hchat : c_hat = (G - 1) * c / ρ * rho_hat)
    (hκ : G * u_x = κ + b / 2) :
    (u_hat - c_hat) * (p_x - ρ * c * u_x) = G * u_x * psi_minus ∧
    (u_hat - c_hat) * (p_x - ρ * c * u_x) = (κ + b / 2) * psi_minus := by
  have hp_val : p_hat = psi_minus / 2 := by
    have h2p : 2 * p_hat = psi_minus := by linear_combination -hpsi + hplus
    linear_combination h2p / 2
  have hu_val : u_hat = -(psi_minus / (2 * ρ * c)) := by
    have h2u : -(2 * ρ * c * u_hat) = psi_minus := by linear_combination -hpsi - hplus
    field_simp [hρ, hc]
    linear_combination -h2u
  have hrho_val : rho_hat = psi_minus / (2 * c ^ 2) := by
    have h2r : 2 * c ^ 2 * rho_hat = psi_minus := by linear_combination -2 * hisent + 2 * hp_val
    field_simp [hc]
    linear_combination h2r
  have h1 : (u_hat - c_hat) * (p_x - ρ * c * u_x) = G * u_x * psi_minus := by
    rw [hmom, hu_val, hchat, hrho_val]
    field_simp [hρ, hc]
    ring
  exact ⟨h1, by rw [h1, hκ]⟩

/-! #### 5.2: Exact `4×4` Characteristic Basis, Flux Diagonalization, and Limit `lim_{ξ→0+} ξ A⁻¹` -/

/-- Primitive-variable `4×4` reactive-Euler flux Jacobian `A` in coordinates `(ρ̂, û, p̂, λ̂)`. -/
def A_4x4 (ρ u c : 𝕜) : Matrix (Fin 4) (Fin 4) 𝕜 :=
  !![u, ρ, 0, 0;
     0, u, 1 / ρ, 0;
     0, ρ * c ^ 2, u, 0;
     0, 0, 0, u]

/-- Right characteristic eigenvector matrix `P` mapping `(ψ_-, ψ_+, ψ_0, λ̂)` to `(ρ̂, û, p̂, λ̂)`. -/
def P_4x4 (ρ c : 𝕜) : Matrix (Fin 4) (Fin 4) 𝕜 :=
  !![1 / (2 * c ^ 2), 1 / (2 * c ^ 2), -(1 / c ^ 2), 0;
     -(1 / (2 * ρ * c)), 1 / (2 * ρ * c), 0, 0;
     1 / 2, 1 / 2, 0, 0;
     0, 0, 0, 1]

/-- Left characteristic eigenrow matrix `Q = P⁻¹` mapping `(ρ̂, û, p̂, λ̂)` to `(ψ_-, ψ_+, ψ_0, λ̂)`. -/
def Q_4x4 (ρ c : 𝕜) : Matrix (Fin 4) (Fin 4) 𝕜 :=
  !![0, -(ρ * c), 1, 0;
     0, ρ * c, 1, 0;
     -(c ^ 2), 0, 1, 0;
     0, 0, 0, 1]

/-- Exact symbolic inverse `A_4x4⁻¹` for `u ≠ 0, u ≠ c, u ≠ -c`. -/
def A_4x4_inv (ρ u c : 𝕜) : Matrix (Fin 4) (Fin 4) 𝕜 :=
  P_4x4 ρ c * Matrix.diagonal ![1 / (u - c), 1 / (u + c), 1 / u, 1 / u] * Q_4x4 ρ c

/-- Exact sonic-horizon residue operator `L_4x4 = lim_{ξ→0+} ξ A_4x4(c - κ ξ)⁻¹`. -/
def L_4x4 (ρ c κ : 𝕜) : Matrix (Fin 4) (Fin 4) 𝕜 :=
  P_4x4 ρ c * Matrix.diagonal ![-(1 / κ), 0, 0, 0] * Q_4x4 ρ c

theorem P_4x4_mul_Q_4x4 (ρ c : 𝕜) (hρ : ρ ≠ 0) (hc : c ≠ 0) :
    P_4x4 ρ c * Q_4x4 ρ c = 1 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [P_4x4, Q_4x4, Matrix.mul_apply, Fin.sum_univ_four] <;>
    field_simp [hρ, hc] <;> ring

theorem Q_4x4_mul_P_4x4 (ρ c : 𝕜) (hρ : ρ ≠ 0) (hc : c ≠ 0) :
    Q_4x4 ρ c * P_4x4 ρ c = 1 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [P_4x4, Q_4x4, Matrix.mul_apply, Fin.sum_univ_four] <;>
    field_simp [hρ, hc] <;> ring

omit [CharZero 𝕜] in
theorem det_Q_4x4 (ρ c : 𝕜) :
    (Q_4x4 ρ c).det = 2 * ρ * c ^ 3 := by
  simp [Q_4x4, Matrix.det_succ_row_zero, Fin.sum_univ_four, Fin.sum_univ_three,
    Fin.sum_univ_two, Matrix.submatrix, Fin.succAbove]
  ring

theorem det_P_4x4 (ρ c : 𝕜) (hρ : ρ ≠ 0) (hc : c ≠ 0) :
    (P_4x4 ρ c).det = 1 / (2 * ρ * c ^ 3) := by
  have h1 : (P_4x4 ρ c * Q_4x4 ρ c).det = 1 := by
    rw [P_4x4_mul_Q_4x4 ρ c hρ hc, Matrix.det_one]
  rw [Matrix.det_mul, det_Q_4x4] at h1
  have hne : (2 : 𝕜) * ρ * c ^ 3 ≠ 0 := by
    have h2 : (2 : 𝕜) ≠ 0 := by norm_num
    exact mul_ne_zero (mul_ne_zero h2 hρ) (pow_ne_zero 3 hc)
  rw [eq_div_iff hne]
  exact h1

theorem isUnit_det_P_4x4 (ρ c : 𝕜) (hρ : ρ ≠ 0) (hc : c ≠ 0) :
    IsUnit (P_4x4 ρ c).det := by
  rw [det_P_4x4 ρ c hρ hc]
  have h2 : (2 : 𝕜) ≠ 0 := by norm_num
  have hne : (2 : 𝕜) * ρ * c ^ 3 ≠ 0 :=
    mul_ne_zero (mul_ne_zero h2 hρ) (pow_ne_zero 3 hc)
  exact isUnit_iff_ne_zero.mpr (div_ne_zero one_ne_zero hne)

theorem Q_4x4_mul_A_4x4_mul_P_4x4 (ρ u c : 𝕜) (hρ : ρ ≠ 0) (hc : c ≠ 0) :
    Q_4x4 ρ c * A_4x4 ρ u c * P_4x4 ρ c = Matrix.diagonal ![u - c, u + c, u, u] := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Q_4x4, A_4x4, P_4x4, Matrix.mul_apply, Fin.sum_univ_four] <;>
    field_simp [hρ, hc] <;> ring

theorem A_4x4_mul_inv (ρ u c : 𝕜)
    (hρ : ρ ≠ 0) (hc : c ≠ 0) (hu : u ≠ 0) (huc : u - c ≠ 0) (hup : u + c ≠ 0) :
    A_4x4 ρ u c * A_4x4_inv ρ u c = 1 := by
  have hA : A_4x4 ρ u c = P_4x4 ρ c * Matrix.diagonal ![u - c, u + c, u, u] * Q_4x4 ρ c := by
    calc A_4x4 ρ u c
        = 1 * A_4x4 ρ u c * 1 := by simp
      _ = (P_4x4 ρ c * Q_4x4 ρ c) * A_4x4 ρ u c * (P_4x4 ρ c * Q_4x4 ρ c) := by
            rw [P_4x4_mul_Q_4x4 ρ c hρ hc]
      _ = P_4x4 ρ c * (Q_4x4 ρ c * A_4x4 ρ u c * P_4x4 ρ c) * Q_4x4 ρ c := by
            simp only [Matrix.mul_assoc]
      _ = P_4x4 ρ c * Matrix.diagonal ![u - c, u + c, u, u] * Q_4x4 ρ c := by
            rw [Q_4x4_mul_A_4x4_mul_P_4x4 ρ u c hρ hc]
  unfold A_4x4_inv
  rw [hA]
  calc P_4x4 ρ c * Matrix.diagonal ![u - c, u + c, u, u] * Q_4x4 ρ c *
        (P_4x4 ρ c * Matrix.diagonal ![1 / (u - c), 1 / (u + c), 1 / u, 1 / u] * Q_4x4 ρ c)
      = P_4x4 ρ c * Matrix.diagonal ![u - c, u + c, u, u] * (Q_4x4 ρ c * P_4x4 ρ c) *
        Matrix.diagonal ![1 / (u - c), 1 / (u + c), 1 / u, 1 / u] * Q_4x4 ρ c := by
          simp only [Matrix.mul_assoc]
    _ = P_4x4 ρ c * (Matrix.diagonal ![u - c, u + c, u, u] *
        Matrix.diagonal ![1 / (u - c), 1 / (u + c), 1 / u, 1 / u]) * Q_4x4 ρ c := by
          rw [Q_4x4_mul_P_4x4 ρ c hρ hc, Matrix.mul_one]
          simp only [Matrix.mul_assoc]
    _ = P_4x4 ρ c * 1 * Q_4x4 ρ c := by
          have hd : Matrix.diagonal ![u - c, u + c, u, u] *
              Matrix.diagonal ![1 / (u - c), 1 / (u + c), 1 / u, 1 / u] = 1 := by
            ext i j
            fin_cases i <;> fin_cases j <;>
              simp [Matrix.mul_apply, Fin.sum_univ_four] <;>
              field_simp [hu, huc, hup]
          rw [hd]
    _ = 1 := by rw [Matrix.mul_one, P_4x4_mul_Q_4x4 ρ c hρ hc]

omit [CharZero 𝕜] in
/-- Conjugation preserves characteristic determinants: `det(r • 1 - P M Q) = det(r • 1 - M)`
whenever `P * Q = 1`. -/
theorem det_sub_conj {n : Type*} [Fintype n] [DecidableEq n]
    (P Q M : Matrix n n 𝕜) (hPQ : P * Q = 1) (r : 𝕜) :
    (r • (1 : Matrix n n 𝕜) - P * M * Q).det = (r • (1 : Matrix n n 𝕜) - M).det := by
  have hrew : r • (1 : Matrix n n 𝕜) - P * M * Q = P * (r • (1 : Matrix n n 𝕜) - M) * Q := by
    rw [Matrix.mul_sub, Matrix.sub_mul, Matrix.mul_smul, Matrix.smul_mul,
      Matrix.mul_one, hPQ]
  rw [hrew, Matrix.det_mul, Matrix.det_mul]
  have hdetPQ : P.det * Q.det = 1 := by
    rw [← Matrix.det_mul, hPQ, Matrix.det_one]
  calc P.det * (r • (1 : Matrix n n 𝕜) - M).det * Q.det
      = (P.det * Q.det) * (r • (1 : Matrix n n 𝕜) - M).det := by ring
    _ = (r • (1 : Matrix n n 𝕜) - M).det := by rw [hdetPQ, one_mul]

/-! #### 5.3: Exact `4×4` `ν = 1/2` CJ Horizon Frobenius Spectrum (Eq. 9) -/

/-- Exact `4×4` hydrodynamic primitive-variable matrix `B_hyd = s I_4 + J_Ay` at the
`ν = 1/2` CJ horizon (`u = c`, `p_x = -ρ c u_x`, `ρ_x = -ρ u_x / c`, `r = O(ξ) → 0`). -/
def B_4x4_nu_half_hyd (s ρ c u_x c_ρ c_p : 𝕜) : Matrix (Fin 4) (Fin 4) 𝕜 :=
  !![s + u_x, -(ρ * u_x / c), 0, 0;
     c * u_x / ρ, s + u_x, 0, 0;
     u_x * c_ρ, -(ρ * c * u_x), s + u_x * c_p, 0;
     0, 0, 0, s]

/-- Primitive-variable `1/ξ` reaction-pole matrix `B_pole` arising from `dr/dλ = -c / ξ`
in `J_S` at the critical `ν = 1/2` CJ horizon (`J_S[2, 3] = -ρ c^3 σ / ξ`, `J_S[3, 3] = -c / ξ`). -/
def B_4x4_nu_half_pole (ρ c σ : 𝕜) : Matrix (Fin 4) (Fin 4) 𝕜 :=
  !![0, 0, 0, 0;
     0, 0, 0, 0;
     0, 0, 0, ρ * c ^ 3 * σ;
     0, 0, 0, c]

/-- Reaction pole column `C_pole` in characteristic coordinates `(ψ_-, ψ_+, ψ_0, λ̂)`
arising from `dr/dλ = -c / ξ` at the critical `ν = 1/2` CJ horizon. -/
def C_pole_4x4_nu_half (ρ c σ g_lam : 𝕜) : Matrix (Fin 4) (Fin 4) 𝕜 :=
  !![0, 0, 0, g_lam;
     0, 0, 0, (1 / 2) * ρ * c ^ 2 * σ;
     0, 0, 0, ρ * c ^ 2 * σ;
     0, 0, 0, 1]

/-- Exact derivation of `C_pole_4x4_nu_half` from the primitive-variable reaction-pole
matrix `B_4x4_nu_half_pole` conjugated into characteristic coordinates:
`diag(g_0, 1/(2c), 1/c, 1/c) * (Q * B_pole * P) = C_pole(g_lam = g_0 * ρ c^3 σ)`. -/
theorem C_pole_from_primitive_B_pole (ρ c σ g_0 : 𝕜) (hc : c ≠ 0) :
    Matrix.diagonal ![g_0, 1 / (2 * c), 1 / c, 1 / c] *
      (Q_4x4 ρ c * B_4x4_nu_half_pole ρ c σ * P_4x4 ρ c) =
    C_pole_4x4_nu_half ρ c σ (g_0 * (ρ * c ^ 3 * σ)) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Q_4x4, B_4x4_nu_half_pole, P_4x4, C_pole_4x4_nu_half,
      Matrix.mul_apply, Fin.sum_univ_four] <;>
    field_simp [hc]

/-- Exact `4×4` Frobenius residue matrix `M_char` in characteristic coordinates
`(ψ_-, ψ_+, ψ_0, λ̂)` at the `ν = 1/2` CJ horizon. -/
def M_4x4_nu_half_char (s ρ c κ u_x c_ρ c_p σ g_lam : 𝕜) : Matrix (Fin 4) (Fin 4) 𝕜 :=
  Matrix.diagonal ![-(1 / κ), 0, 0, 0] *
      (Q_4x4 ρ c * B_4x4_nu_half_hyd s ρ c u_x c_ρ c_p * P_4x4 ρ c) +
    C_pole_4x4_nu_half ρ c σ g_lam

/-- Exact `4×4` Frobenius residue matrix `M_ξ = P M_char Q` in primitive coordinates
`(ρ̂, û, p̂, λ̂)` at the `ν = 1/2` CJ horizon. -/
def M_4x4_nu_half_prim (s ρ c κ u_x c_ρ c_p σ g_lam : 𝕜) : Matrix (Fin 4) (Fin 4) 𝕜 :=
  P_4x4 ρ c * M_4x4_nu_half_char s ρ c κ u_x c_ρ c_p σ g_lam * Q_4x4 ρ c

/-- **Eq. (9) — Exact Symbolic `4×4` `ν = 1/2` Frobenius Residue Spectrum (over any field `𝕜`)**:
For general regular EOS (`c_ρ / c^2 + c_p = 2 G - 1`, `G * u_x = κ`), the `4×4`
primitive-variable residue matrix `M_ξ = P M_char Q` has exact characteristic determinant
`det (r • 1 - M_ξ) = (r - (-1 - s / κ)) * (r - 1) * r ^ 2`, giving the exact spectrum
`{-1 - s / κ, +1, 0, 0}` independent of `E`, `σ`, and `g_lam`. -/
theorem frobenius_4x4_nu_half_spectrum_field
    (r s ρ c κ G u_x c_ρ c_p σ g_lam : 𝕜)
    (hρ : ρ ≠ 0) (hc : c ≠ 0) (hκ : κ ≠ 0)
    (hEOS : c_ρ / c ^ 2 + c_p = 2 * G - 1)
    (hGu : G * u_x = κ) :
    (r • (1 : Matrix (Fin 4) (Fin 4) 𝕜) -
      M_4x4_nu_half_prim s ρ c κ u_x c_ρ c_p σ g_lam).det =
    (r - (-1 - s / κ)) * (r - 1) * r ^ 2 := by
  unfold M_4x4_nu_half_prim
  rw [det_sub_conj (P_4x4 ρ c) (Q_4x4 ρ c) _ (P_4x4_mul_Q_4x4 ρ c hρ hc) r]
  set M := r • (1 : Matrix (Fin 4) (Fin 4) 𝕜) - M_4x4_nu_half_char s ρ c κ u_x c_ρ c_p σ g_lam
  have htri : M.BlockTriangular id := by
    intro i j hij
    fin_cases i <;> fin_cases j <;> simp_all [M, M_4x4_nu_half_char, C_pole_4x4_nu_half,
      Matrix.mul_apply, Fin.sum_univ_four]
  rw [Matrix.det_of_isUpperTriangular htri, Fin.prod_univ_four]
  have h00 : M 0 0 = r - (-1 - s / κ) := by
    simp only [M, M_4x4_nu_half_char, C_pole_4x4_nu_half, Q_4x4, B_4x4_nu_half_hyd, P_4x4,
      Matrix.sub_apply, Matrix.smul_apply, Matrix.one_apply_eq, smul_eq_mul, mul_one,
      Matrix.add_apply, Matrix.mul_apply, Fin.sum_univ_four]
    simp only [Matrix.diagonal_apply_eq, Matrix.diagonal_apply_ne, ne_eq,
      Fin.isValue, Fin.reduceEq, not_false_eq_true, Matrix.of_apply,
      Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val,
      zero_mul, mul_zero, one_mul, add_zero, zero_add]
    have hcr : c_ρ = (2 * G - 1 - c_p) * c ^ 2 := by
      field_simp [hc] at hEOS ⊢
      linear_combination hEOS
    rw [hcr]
    congr 1
    field_simp [hρ, hc, hκ]
    linear_combination -2 * hGu
  have h11 : M 1 1 = r := by
    simp [M, M_4x4_nu_half_char, C_pole_4x4_nu_half, Matrix.mul_apply, Fin.sum_univ_four]
  have h22 : M 2 2 = r := by
    simp [M, M_4x4_nu_half_char, C_pole_4x4_nu_half, Matrix.mul_apply, Fin.sum_univ_four]
  have h33 : M 3 3 = r - 1 := by
    simp [M, M_4x4_nu_half_char, C_pole_4x4_nu_half, Matrix.mul_apply, Fin.sum_univ_four]
  rw [h00, h11, h22, h33]
  ring

/-- **Eq. (9) over `ℝ`**: Exact symbolic `4×4` `ν = 1/2` Frobenius determinant factorization
and eigenvalue characterization for all `s, κ ≠ 0, ρ > 0, c > 0`. -/
theorem frobenius_4x4_nu_half_spectrum
    (r s ρ c κ G u_x c_ρ c_p σ g_lam : ℝ)
    (hρ : ρ > 0) (hc : c > 0) (hκ : κ ≠ 0)
    (hEOS : c_ρ / c ^ 2 + c_p = 2 * G - 1)
    (hGu : G * u_x = κ) :
    IsUnit (P_4x4 ρ c).det ∧
    (r • (1 : Matrix (Fin 4) (Fin 4) ℝ) -
      M_4x4_nu_half_prim s ρ c κ u_x c_ρ c_p σ g_lam).det =
      (r - (-1 - s / κ)) * (r - 1) * r ^ 2 ∧
    ((r • (1 : Matrix (Fin 4) (Fin 4) ℝ) -
      M_4x4_nu_half_prim s ρ c κ u_x c_ρ c_p σ g_lam).det = 0 ↔
      r = -1 - s / κ ∨ r = 1 ∨ r = 0) := by
  have hρ' : ρ ≠ 0 := ne_of_gt hρ
  have hc' : c ≠ 0 := ne_of_gt hc
  have hdet := frobenius_4x4_nu_half_spectrum_field r s ρ c κ G u_x c_ρ c_p σ g_lam
    hρ' hc' hκ hEOS hGu
  refine ⟨isUnit_det_P_4x4 ρ c hρ' hc', hdet, ?_⟩
  rw [hdet]
  constructor
  · intro h0
    rcases mul_eq_zero.mp h0 with h12 | h3
    · rcases mul_eq_zero.mp h12 with h1 | h2
      · exact Or.inl (sub_eq_zero.mp h1)
      · exact Or.inr (Or.inl (sub_eq_zero.mp h2))
    · exact Or.inr (Or.inr (sq_eq_zero_iff.mp h3))
  · rintro (rfl | rfl | rfl) <;> ring

/-- **Eq. (9) over `ℂ`**: Exact symbolic `4×4` `ν = 1/2` Frobenius spectrum for complex
Laplace frequency `s : ℂ` and exponent `r : ℂ`. -/
theorem frobenius_4x4_nu_half_spectrum_complex
    (r s ρ c κ G u_x c_ρ c_p σ g_lam : ℂ)
    (hρ : ρ ≠ 0) (hc : c ≠ 0) (hκ : κ ≠ 0)
    (hEOS : c_ρ / c ^ 2 + c_p = 2 * G - 1)
    (hGu : G * u_x = κ) :
    (r • (1 : Matrix (Fin 4) (Fin 4) ℂ) -
      M_4x4_nu_half_prim s ρ c κ u_x c_ρ c_p σ g_lam).det =
    (r - (-1 - s / κ)) * (r - 1) * r ^ 2 :=
  frobenius_4x4_nu_half_spectrum_field r s ρ c κ G u_x c_ρ c_p σ g_lam hρ hc hκ hEOS hGu

/-! #### 5.4: Exact `5×5` Pathological Detonation Frobenius Spectrum (Eqs. 13 & 13b) -/

/-- Primitive-variable `5×5` reactive-Euler flux Jacobian `A` in `(ρ̂, û, p̂, λ̂_1, λ̂_2)`. -/
def A_5x5 (ρ u c : 𝕜) : Matrix (Fin 5) (Fin 5) 𝕜 :=
  !![u, ρ, 0, 0, 0;
     0, u, 1 / ρ, 0, 0;
     0, ρ * c ^ 2, u, 0, 0;
     0, 0, 0, u, 0;
     0, 0, 0, 0, u]

/-- Right `5×5` characteristic eigenvector matrix `P_5`. -/
def P_5x5 (ρ c : 𝕜) : Matrix (Fin 5) (Fin 5) 𝕜 :=
  !![1 / (2 * c ^ 2), 1 / (2 * c ^ 2), -(1 / c ^ 2), 0, 0;
     -(1 / (2 * ρ * c)), 1 / (2 * ρ * c), 0, 0, 0;
     1 / 2, 1 / 2, 0, 0, 0;
     0, 0, 0, 1, 0;
     0, 0, 0, 0, 1]

/-- Left `5×5` characteristic eigenrow matrix `Q_5 = P_5⁻¹`. -/
def Q_5x5 (ρ c : 𝕜) : Matrix (Fin 5) (Fin 5) 𝕜 :=
  !![0, -(ρ * c), 1, 0, 0;
     0, ρ * c, 1, 0, 0;
     -(c ^ 2), 0, 1, 0, 0;
     0, 0, 0, 1, 0;
     0, 0, 0, 0, 1]

/-- Exact symbolic inverse `A_5x5⁻¹` for `u ≠ 0, u ≠ c, u ≠ -c`. -/
def A_5x5_inv (ρ u c : 𝕜) : Matrix (Fin 5) (Fin 5) 𝕜 :=
  P_5x5 ρ c * Matrix.diagonal ![1 / (u - c), 1 / (u + c), 1 / u, 1 / u, 1 / u] * Q_5x5 ρ c

/-- Exact sonic-horizon residue operator `L_5x5 = lim_{ξ→0+} ξ A_5x5(c - κ ξ)⁻¹`. -/
def L_5x5 (ρ c κ : 𝕜) : Matrix (Fin 5) (Fin 5) 𝕜 :=
  P_5x5 ρ c * Matrix.diagonal ![-(1 / κ), 0, 0, 0, 0] * Q_5x5 ρ c

theorem P_5x5_mul_Q_5x5 (ρ c : 𝕜) (hρ : ρ ≠ 0) (hc : c ≠ 0) :
    P_5x5 ρ c * Q_5x5 ρ c = 1 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [P_5x5, Q_5x5, Matrix.mul_apply, Fin.sum_univ_five] <;>
    field_simp [hρ, hc] <;> ring

theorem Q_5x5_mul_P_5x5 (ρ c : 𝕜) (hρ : ρ ≠ 0) (hc : c ≠ 0) :
    Q_5x5 ρ c * P_5x5 ρ c = 1 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [P_5x5, Q_5x5, Matrix.mul_apply, Fin.sum_univ_five] <;>
    field_simp [hρ, hc] <;> ring

theorem Q_5x5_mul_A_5x5_mul_P_5x5 (ρ u c : 𝕜) (hρ : ρ ≠ 0) (hc : c ≠ 0) :
    Q_5x5 ρ c * A_5x5 ρ u c * P_5x5 ρ c = Matrix.diagonal ![u - c, u + c, u, u, u] := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Q_5x5, A_5x5, P_5x5, Matrix.mul_apply, Fin.sum_univ_five] <;>
    field_simp [hρ, hc] <;> ring

theorem A_5x5_mul_inv (ρ u c : 𝕜)
    (hρ : ρ ≠ 0) (hc : c ≠ 0) (hu : u ≠ 0) (huc : u - c ≠ 0) (hup : u + c ≠ 0) :
    A_5x5 ρ u c * A_5x5_inv ρ u c = 1 := by
  have hA : A_5x5 ρ u c = P_5x5 ρ c * Matrix.diagonal ![u - c, u + c, u, u, u] * Q_5x5 ρ c := by
    calc A_5x5 ρ u c
        = 1 * A_5x5 ρ u c * 1 := by simp
      _ = (P_5x5 ρ c * Q_5x5 ρ c) * A_5x5 ρ u c * (P_5x5 ρ c * Q_5x5 ρ c) := by
            rw [P_5x5_mul_Q_5x5 ρ c hρ hc]
      _ = P_5x5 ρ c * (Q_5x5 ρ c * A_5x5 ρ u c * P_5x5 ρ c) * Q_5x5 ρ c := by
            simp only [Matrix.mul_assoc]
      _ = P_5x5 ρ c * Matrix.diagonal ![u - c, u + c, u, u, u] * Q_5x5 ρ c := by
            rw [Q_5x5_mul_A_5x5_mul_P_5x5 ρ u c hρ hc]
  unfold A_5x5_inv
  rw [hA]
  calc P_5x5 ρ c * Matrix.diagonal ![u - c, u + c, u, u, u] * Q_5x5 ρ c *
        (P_5x5 ρ c * Matrix.diagonal ![1 / (u - c), 1 / (u + c), 1 / u, 1 / u, 1 / u] * Q_5x5 ρ c)
      = P_5x5 ρ c * Matrix.diagonal ![u - c, u + c, u, u, u] * (Q_5x5 ρ c * P_5x5 ρ c) *
        Matrix.diagonal ![1 / (u - c), 1 / (u + c), 1 / u, 1 / u, 1 / u] * Q_5x5 ρ c := by
          simp only [Matrix.mul_assoc]
    _ = P_5x5 ρ c * (Matrix.diagonal ![u - c, u + c, u, u, u] *
        Matrix.diagonal ![1 / (u - c), 1 / (u + c), 1 / u, 1 / u, 1 / u]) * Q_5x5 ρ c := by
          rw [Q_5x5_mul_P_5x5 ρ c hρ hc, Matrix.mul_one]
          simp only [Matrix.mul_assoc]
    _ = P_5x5 ρ c * 1 * Q_5x5 ρ c := by
          have hd : Matrix.diagonal ![u - c, u + c, u, u, u] *
              Matrix.diagonal ![1 / (u - c), 1 / (u + c), 1 / u, 1 / u, 1 / u] = 1 := by
            ext i j
            fin_cases i <;> fin_cases j <;>
              simp [Matrix.mul_apply, Fin.sum_univ_five] <;>
              field_simp [hu, huc, hup]
          rw [hd]
    _ = 1 := by rw [Matrix.mul_one, P_5x5_mul_Q_5x5 ρ c hρ hc]

/-- Exact `5×5` linearized reactive-Euler operator `B_* = s I_5 + J_Ay - J_S` in primitive
variables `(ρ̂, û, p̂, λ̂_1, λ̂_2)` at a general-EOS pathological sonic saddle (`u = c`,
`p_x = -ρ c u_x`, `ρ_x = -ρ u_x / c`, thermicity source `F(ρ, p, λ_1, λ_2)` with `F_* = 0`,
and composition-dependent `ρ c^2` derivatives `c_ρ, c_p, c_{λ1}, c_{λ2}`). -/
def B_5x5_pathological
    (s ρ c u_x c_ρ c_p c_l1 c_l2 F_ρ F_p F_l1 F_l2
     l1_x l2_x dr1_ρ dr1_p dr1_l1 dr2_ρ dr2_p dr2_l1 dr2_l2 : 𝕜) :
    Matrix (Fin 5) (Fin 5) 𝕜 :=
  !![s + u_x, -(ρ * u_x / c), 0, 0, 0;
     c * u_x / ρ, s + u_x, 0, 0, 0;
     u_x * c_ρ - F_ρ, -(ρ * c * u_x), s + u_x * c_p - F_p, u_x * c_l1 - F_l1, u_x * c_l2 - F_l2;
     -dr1_ρ, l1_x, -dr1_p, s - dr1_l1, 0;
     -dr2_ρ, l2_x, -dr2_p, -dr2_l1, s - dr2_l2]

/-- Exact `5×5` pathological Frobenius residue matrix `M_ξ = L_5x5 * B_5x5_pathological`
in primitive variables `(ρ̂, û, p̂, λ̂_1, λ̂_2)`. -/
def M_5x5_pathological
    (s ρ c κ u_x c_ρ c_p c_l1 c_l2 F_ρ F_p F_l1 F_l2
     l1_x l2_x dr1_ρ dr1_p dr1_l1 dr2_ρ dr2_p dr2_l1 dr2_l2 : 𝕜) :
    Matrix (Fin 5) (Fin 5) 𝕜 :=
  L_5x5 ρ c κ *
    B_5x5_pathological s ρ c u_x c_ρ c_p c_l1 c_l2 F_ρ F_p F_l1 F_l2
      l1_x l2_x dr1_ρ dr1_p dr1_l1 dr2_ρ dr2_p dr2_l1 dr2_l2

/-- **Eqs. (13) & (13b) — Exact Symbolic `5×5` Pathological Frobenius Spectrum (over any field `𝕜`)**:
For general EOS (`c_ρ / c^2 + c_p = 2 G - 1`), general chemical Rayleigh shift
`(F_p + F_ρ / c^2) / 2 = μ`, and general composition sound-speed derivative `b`
(`G * u_x = κ + b / 2`), the exact primitive-variable `5×5` residue matrix
`M_ξ = L_5x5 * B_5x5_pathological` satisfies:
`det (r • 1 - M_ξ) = (r - (-1 - (s - μ + b / 2) / κ)) * r ^ 4`. -/
theorem frobenius_5x5_pathological_spectrum_field
    (r s ρ c κ G μ b u_x c_ρ c_p c_l1 c_l2 F_ρ F_p F_l1 F_l2
     l1_x l2_x dr1_ρ dr1_p dr1_l1 dr2_ρ dr2_p dr2_l1 dr2_l2 : 𝕜)
    (hρ : ρ ≠ 0) (hc : c ≠ 0) (hκ : κ ≠ 0)
    (hEOS : c_ρ / c ^ 2 + c_p = 2 * G - 1)
    (hμ : (1 / 2) * F_p + (1 / (2 * c ^ 2)) * F_ρ = μ)
    (hX : G * u_x = κ + b / 2) :
    (r • (1 : Matrix (Fin 5) (Fin 5) 𝕜) -
      M_5x5_pathological s ρ c κ u_x c_ρ c_p c_l1 c_l2 F_ρ F_p F_l1 F_l2
        l1_x l2_x dr1_ρ dr1_p dr1_l1 dr2_ρ dr2_p dr2_l1 dr2_l2).det =
    (r - (-1 - (s - μ + b / 2) / κ)) * r ^ 4 := by
  set B := B_5x5_pathological s ρ c u_x c_ρ c_p c_l1 c_l2 F_ρ F_p F_l1 F_l2
    l1_x l2_x dr1_ρ dr1_p dr1_l1 dr2_ρ dr2_p dr2_l1 dr2_l2
  set M_char : Matrix (Fin 5) (Fin 5) 𝕜 :=
    Matrix.diagonal ![-(1 / κ), 0, 0, 0, 0] * (Q_5x5 ρ c * B * P_5x5 ρ c)
  have hM_eq : M_5x5_pathological s ρ c κ u_x c_ρ c_p c_l1 c_l2 F_ρ F_p F_l1 F_l2
      l1_x l2_x dr1_ρ dr1_p dr1_l1 dr2_ρ dr2_p dr2_l1 dr2_l2 =
      P_5x5 ρ c * M_char * Q_5x5 ρ c := by
    unfold M_5x5_pathological L_5x5
    dsimp only [M_char, B]
    calc P_5x5 ρ c * Matrix.diagonal ![-(1 / κ), 0, 0, 0, 0] * Q_5x5 ρ c * B
        = P_5x5 ρ c * Matrix.diagonal ![-(1 / κ), 0, 0, 0, 0] * Q_5x5 ρ c * B *
            (P_5x5 ρ c * Q_5x5 ρ c) := by
          rw [P_5x5_mul_Q_5x5 ρ c hρ hc, Matrix.mul_one]
      _ = P_5x5 ρ c * (Matrix.diagonal ![-(1 / κ), 0, 0, 0, 0] *
            (Q_5x5 ρ c * B * P_5x5 ρ c)) * Q_5x5 ρ c := by
          simp only [Matrix.mul_assoc]
  rw [hM_eq, det_sub_conj (P_5x5 ρ c) (Q_5x5 ρ c) M_char (P_5x5_mul_Q_5x5 ρ c hρ hc) r]
  set N := r • (1 : Matrix (Fin 5) (Fin 5) 𝕜) - M_char
  have htri : N.BlockTriangular id := by
    intro i j hij
    fin_cases i <;> fin_cases j <;>
      simp_all [N, M_char, Matrix.mul_apply, Fin.sum_univ_five]
  rw [Matrix.det_of_isUpperTriangular htri, Fin.prod_univ_five]
  have h00 : N 0 0 = r - (-1 - (s - μ + b / 2) / κ) := by
    simp only [N, M_char, B, Q_5x5, B_5x5_pathological, P_5x5,
      Matrix.sub_apply, Matrix.smul_apply, Matrix.one_apply_eq, smul_eq_mul, mul_one,
      Matrix.mul_apply, Fin.sum_univ_five]
    simp only [Matrix.diagonal_apply_eq, Matrix.diagonal_apply_ne, ne_eq,
      Fin.isValue, Fin.reduceEq, not_false_eq_true, Matrix.of_apply,
      Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val,
      zero_mul, mul_zero, one_mul, add_zero, zero_add]
    have hcr : c_ρ = (2 * G - 1 - c_p) * c ^ 2 := by
      field_simp [hc] at hEOS ⊢
      linear_combination hEOS
    have hFr : F_ρ = (2 * μ - F_p) * c ^ 2 := by
      field_simp [hc] at hμ ⊢
      linear_combination hμ
    rw [hcr, hFr]
    congr 1
    field_simp [hρ, hc, hκ]
    linear_combination -2 * hX
  have h11 : N 1 1 = r := by simp [N, M_char, Matrix.mul_apply, Fin.sum_univ_five]
  have h22 : N 2 2 = r := by simp [N, M_char, Matrix.mul_apply, Fin.sum_univ_five]
  have h33 : N 3 3 = r := by simp [N, M_char, Matrix.mul_apply, Fin.sum_univ_five]
  have h44 : N 4 4 = r := by simp [N, M_char, Matrix.mul_apply, Fin.sum_univ_five]
  rw [h00, h11, h22, h33, h44]
  ring

/-- **Eqs. (13) & (13b) over `ℝ`**: Exact symbolic `5×5` pathological Frobenius determinant
factorization and spectrum `{-1 - (s - μ + b/2)/κ, 0, 0, 0, 0}`. -/
theorem frobenius_5x5_pathological_spectrum
    (r s ρ c κ G μ b u_x c_ρ c_p c_l1 c_l2 F_ρ F_p F_l1 F_l2
     l1_x l2_x dr1_ρ dr1_p dr1_l1 dr2_ρ dr2_p dr2_l1 dr2_l2 : ℝ)
    (hρ : ρ > 0) (hc : c > 0) (hκ : κ ≠ 0)
    (hEOS : c_ρ / c ^ 2 + c_p = 2 * G - 1)
    (hμ : (1 / 2) * F_p + (1 / (2 * c ^ 2)) * F_ρ = μ)
    (hX : G * u_x = κ + b / 2) :
    (r • (1 : Matrix (Fin 5) (Fin 5) ℝ) -
      M_5x5_pathological s ρ c κ u_x c_ρ c_p c_l1 c_l2 F_ρ F_p F_l1 F_l2
        l1_x l2_x dr1_ρ dr1_p dr1_l1 dr2_ρ dr2_p dr2_l1 dr2_l2).det =
      (r - (-1 - (s - μ + b / 2) / κ)) * r ^ 4 ∧
    ((r • (1 : Matrix (Fin 5) (Fin 5) ℝ) -
      M_5x5_pathological s ρ c κ u_x c_ρ c_p c_l1 c_l2 F_ρ F_p F_l1 F_l2
        l1_x l2_x dr1_ρ dr1_p dr1_l1 dr2_ρ dr2_p dr2_l1 dr2_l2).det = 0 ↔
      r = -1 - (s - μ + b / 2) / κ ∨ r = 0) := by
  have hdet := frobenius_5x5_pathological_spectrum_field r s ρ c κ G μ b u_x
    c_ρ c_p c_l1 c_l2 F_ρ F_p F_l1 F_l2 l1_x l2_x dr1_ρ dr1_p dr1_l1 dr2_ρ dr2_p dr2_l1 dr2_l2
    (ne_of_gt hρ) (ne_of_gt hc) hκ hEOS hμ hX
  refine ⟨hdet, ?_⟩
  rw [hdet]
  constructor
  · intro h0
    rcases mul_eq_zero.mp h0 with h1 | h2
    · exact Or.inl (sub_eq_zero.mp h1)
    · exact Or.inr (eq_zero_of_pow_eq_zero h2)
  · rintro (rfl | rfl) <;> ring

/-- **Eqs. (13) & (13b) over `ℂ`**: Exact symbolic `5×5` pathological Frobenius spectrum
for complex Laplace frequency `s : ℂ` and exponent `r : ℂ`. -/
theorem frobenius_5x5_pathological_spectrum_complex
    (r s ρ c κ G μ b u_x c_ρ c_p c_l1 c_l2 F_ρ F_p F_l1 F_l2
     l1_x l2_x dr1_ρ dr1_p dr1_l1 dr2_ρ dr2_p dr2_l1 dr2_l2 : ℂ)
    (hρ : ρ ≠ 0) (hc : c ≠ 0) (hκ : κ ≠ 0)
    (hEOS : c_ρ / c ^ 2 + c_p = 2 * G - 1)
    (hμ : (1 / 2) * F_p + (1 / (2 * c ^ 2)) * F_ρ = μ)
    (hX : G * u_x = κ + b / 2) :
    (r • (1 : Matrix (Fin 5) (Fin 5) ℂ) -
      M_5x5_pathological s ρ c κ u_x c_ρ c_p c_l1 c_l2 F_ρ F_p F_l1 F_l2
        l1_x l2_x dr1_ρ dr1_p dr1_l1 dr2_ρ dr2_p dr2_l1 dr2_l2).det =
    (r - (-1 - (s - μ + b / 2) / κ)) * r ^ 4 :=
  frobenius_5x5_pathological_spectrum_field r s ρ c κ G μ b u_x
    c_ρ c_p c_l1 c_l2 F_ρ F_p F_l1 F_l2 l1_x l2_x dr1_ρ dr1_p dr1_l1 dr2_ρ dr2_p dr2_l1 dr2_l2
    hρ hc hκ hEOS hμ hX

/-! #### 5.5: Exact `4×4` Curved-Detonation Frobenius Spectrum (Eq. 17) -/

/-- Exact curved-detonation Rayleigh-curvature shift `μ_curved` (Eq. 17). -/
def mu_curved (K D c γ E T : 𝕜) : 𝕜 :=
  (1 / 2) * K * (D - c) * ((γ - 1) * (E / T - 1) - 1) - (1 / 2) * K * c

/-- Exact `4×4` linearized quasi-1D curved reactive-Euler matrix `B_curved = s I_4 + J_Ay - J_S`
in primitive variables `(ρ̂, û, p̂, λ̂)` at the curved sonic saddle (`u = c`, ideal gas
`p = ρ T`, `c^2 = γ T`, Arrhenius derivatives `dr/dρ = -r E / p`, `dr/dp = r E ρ / p^2`). -/
def B_4x4_curved
    (s ρ c p γ q E K D u_x r_chem dr_dl : 𝕜) : Matrix (Fin 4) (Fin 4) 𝕜 :=
  let ρ_x := -(ρ * u_x + K * ρ * (D - c)) / c
  let p_x := -(ρ * c * u_x)
  let lam_x := r_chem / c
  let dr_dρ := r_chem * (-E / p)
  let dr_dp := r_chem * (E * ρ / p ^ 2)
  !![s + u_x + K * (D - c), ρ_x - K * ρ, 0, 0;
     c * u_x / ρ, s + u_x, 0, 0;
     -((γ - 1) * q * (r_chem + ρ * dr_dρ)), p_x - γ * p * K,
       s + γ * u_x - ((γ - 1) * q * ρ * dr_dp - γ * K * (D - c)),
       -((γ - 1) * q * ρ * dr_dl);
     -dr_dρ, lam_x, -dr_dp, s - dr_dl]

/-- Exact `4×4` curved-detonation Frobenius residue matrix `M_ξ = L_4x4 * B_4x4_curved`
in primitive variables `(ρ̂, û, p̂, λ̂)`. -/
def M_4x4_curved
    (s ρ c p γ q E K D κ u_x r_chem dr_dl : 𝕜) : Matrix (Fin 4) (Fin 4) 𝕜 :=
  L_4x4 ρ c κ * B_4x4_curved s ρ c p γ q E K D u_x r_chem dr_dl

/-- **Eq. (17) — Exact Symbolic `4×4` Curved-Detonation Frobenius Spectrum (over any field `𝕜`)**:
At the curved sonic saddle (`p = ρ T`, `c^2 = γ T`, `(γ - 1) q r_chem = c^2 K (D - c)`,
`((γ + 1)/2) u_x = κ + (1/2) K (D - c)`), the exact primitive-variable `4×4` residue matrix
`M_ξ = L_4x4 * B_4x4_curved` satisfies:
`det (r • 1 - M_ξ) = (r - (-1 - (s - μ_curved) / κ)) * r ^ 3`,
holding identically for ANY reaction order `ν` (arbitrary `dr_dl : 𝕜`)! -/
theorem frobenius_4x4_curved_spectrum_field
    (r s ρ c p T γ q E K D κ u_x r_chem dr_dl : 𝕜)
    (hρ : ρ ≠ 0) (hc : c ≠ 0) (hp : p ≠ 0) (hT : T ≠ 0) (hκ : κ ≠ 0)
    (hEOS_p : p = ρ * T)
    (hEOS_c : c ^ 2 = γ * T)
    (hbal : (γ - 1) * q * r_chem = c ^ 2 * K * (D - c))
    (hκ_def : ((γ + 1) / 2) * u_x = κ + (1 / 2) * K * (D - c)) :
    (r • (1 : Matrix (Fin 4) (Fin 4) 𝕜) -
      M_4x4_curved s ρ c p γ q E K D κ u_x r_chem dr_dl).det =
    (r - (-1 - (s - mu_curved K D c γ E T) / κ)) * r ^ 3 := by
  set B := B_4x4_curved s ρ c p γ q E K D u_x r_chem dr_dl
  set M_char : Matrix (Fin 4) (Fin 4) 𝕜 :=
    Matrix.diagonal ![-(1 / κ), 0, 0, 0] * (Q_4x4 ρ c * B * P_4x4 ρ c)
  have hM_eq : M_4x4_curved s ρ c p γ q E K D κ u_x r_chem dr_dl =
      P_4x4 ρ c * M_char * Q_4x4 ρ c := by
    unfold M_4x4_curved L_4x4
    dsimp only [M_char, B]
    calc P_4x4 ρ c * Matrix.diagonal ![-(1 / κ), 0, 0, 0] * Q_4x4 ρ c * B
        = P_4x4 ρ c * Matrix.diagonal ![-(1 / κ), 0, 0, 0] * Q_4x4 ρ c * B *
            (P_4x4 ρ c * Q_4x4 ρ c) := by
          rw [P_4x4_mul_Q_4x4 ρ c hρ hc, Matrix.mul_one]
      _ = P_4x4 ρ c * (Matrix.diagonal ![-(1 / κ), 0, 0, 0] *
            (Q_4x4 ρ c * B * P_4x4 ρ c)) * Q_4x4 ρ c := by
          simp only [Matrix.mul_assoc]
  rw [hM_eq, det_sub_conj (P_4x4 ρ c) (Q_4x4 ρ c) M_char (P_4x4_mul_Q_4x4 ρ c hρ hc) r]
  set N := r • (1 : Matrix (Fin 4) (Fin 4) 𝕜) - M_char
  have htri : N.BlockTriangular id := by
    intro i j hij
    fin_cases i <;> fin_cases j <;>
      simp_all [N, M_char, Matrix.mul_apply, Fin.sum_univ_four]
  rw [Matrix.det_of_isUpperTriangular htri, Fin.prod_univ_four]
  have h00 : N 0 0 = r - (-1 - (s - mu_curved K D c γ E T) / κ) := by
    simp only [N, M_char, B, Q_4x4, B_4x4_curved, P_4x4, mu_curved,
      Matrix.sub_apply, Matrix.smul_apply, Matrix.one_apply_eq, smul_eq_mul, mul_one,
      Matrix.mul_apply, Fin.sum_univ_four]
    simp only [Matrix.diagonal_apply_eq, Matrix.diagonal_apply_ne, ne_eq,
      Fin.isValue, Fin.reduceEq, not_false_eq_true, Matrix.of_apply,
      Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val,
      zero_mul, mul_zero, one_mul, add_zero, zero_add]
    congr 1
    subst hEOS_p
    have hρT_ne : ρ * T ≠ 0 := hp
    field_simp [hρ, hc, hT, hκ, hρT_ne]
    rw [hbal]
    linear_combination -2 * c ^ 2 * T ^ 2 * hκ_def + K * (c * T ^ 2 + c ^ 2 * E * (D - c)) * hEOS_c
  have h11 : N 1 1 = r := by simp [N, M_char, Matrix.mul_apply, Fin.sum_univ_four]
  have h22 : N 2 2 = r := by simp [N, M_char, Matrix.mul_apply, Fin.sum_univ_four]
  have h33 : N 3 3 = r := by simp [N, M_char, Matrix.mul_apply, Fin.sum_univ_four]
  rw [h00, h11, h22, h33]
  ring

/-- **Eq. (17) over `ℝ`**: Exact symbolic `4×4` curved-detonation Frobenius determinant
factorization and spectrum `{-1 - (s - μ_curved) / κ, 0, 0, 0}`. -/
theorem frobenius_4x4_curved_spectrum
    (r s ρ c p T γ q E K D κ u_x r_chem dr_dl : ℝ)
    (hρ : ρ > 0) (hc : c > 0) (hp : p > 0) (hT : T > 0) (hκ : κ ≠ 0)
    (hEOS_p : p = ρ * T)
    (hEOS_c : c ^ 2 = γ * T)
    (hbal : (γ - 1) * q * r_chem = c ^ 2 * K * (D - c))
    (hκ_def : ((γ + 1) / 2) * u_x = κ + (1 / 2) * K * (D - c)) :
    (r • (1 : Matrix (Fin 4) (Fin 4) ℝ) -
      M_4x4_curved s ρ c p γ q E K D κ u_x r_chem dr_dl).det =
      (r - (-1 - (s - mu_curved K D c γ E T) / κ)) * r ^ 3 ∧
    ((r • (1 : Matrix (Fin 4) (Fin 4) ℝ) -
      M_4x4_curved s ρ c p γ q E K D κ u_x r_chem dr_dl).det = 0 ↔
      r = -1 - (s - mu_curved K D c γ E T) / κ ∨ r = 0) := by
  have hdet := frobenius_4x4_curved_spectrum_field r s ρ c p T γ q E K D κ u_x r_chem dr_dl
    (ne_of_gt hρ) (ne_of_gt hc) (ne_of_gt hp) (ne_of_gt hT) hκ hEOS_p hEOS_c hbal hκ_def
  refine ⟨hdet, ?_⟩
  rw [hdet]
  constructor
  · intro h0
    rcases mul_eq_zero.mp h0 with h1 | h2
    · exact Or.inl (sub_eq_zero.mp h1)
    · exact Or.inr (eq_zero_of_pow_eq_zero h2)
  · rintro (rfl | rfl) <;> ring

/-- **Eq. (17) over `ℂ`**: Exact symbolic `4×4` curved-detonation Frobenius spectrum
for complex Laplace frequency `s : ℂ` and exponent `r : ℂ`. -/
theorem frobenius_4x4_curved_spectrum_complex
    (r s ρ c p T γ q E K D κ u_x r_chem dr_dl : ℂ)
    (hρ : ρ ≠ 0) (hc : c ≠ 0) (hp : p ≠ 0) (hT : T ≠ 0) (hκ : κ ≠ 0)
    (hEOS_p : p = ρ * T)
    (hEOS_c : c ^ 2 = γ * T)
    (hbal : (γ - 1) * q * r_chem = c ^ 2 * K * (D - c))
    (hκ_def : ((γ + 1) / 2) * u_x = κ + (1 / 2) * K * (D - c)) :
    (r • (1 : Matrix (Fin 4) (Fin 4) ℂ) -
      M_4x4_curved s ρ c p γ q E K D κ u_x r_chem dr_dl).det =
    (r - (-1 - (s - mu_curved K D c γ E T) / κ)) * r ^ 3 :=
  frobenius_4x4_curved_spectrum_field r s ρ c p T γ q E K D κ u_x r_chem dr_dl
    hρ hc hp hT hκ hEOS_p hEOS_c hbal hκ_def

end LinearizedEuler

/-! #### 5.6: Rigorous `Filter.Tendsto` Limit Proof `lim_{ξ → 0+} ξ A(c - κ ξ)⁻¹ = L` -/

private theorem tendsto_xi_div_sub_linear (a b : ℝ) (ha : a ≠ 0) :
    Tendsto (fun ξ : ℝ => ξ / (a - b * ξ)) (nhdsWithin 0 (Ioi 0)) (nhds 0) := by
  have h1 : Tendsto (fun ξ : ℝ => ξ / (a - b * ξ)) (nhds 0) (nhds (0 / (a - b * 0))) := by
    apply Tendsto.div tendsto_id
    · exact tendsto_const_nhds.sub (tendsto_const_nhds.mul tendsto_id)
    · simpa using ha
  have h0 : (0 : ℝ) / (a - b * 0) = 0 := by simp
  rw [h0] at h1
  exact h1.mono_left nhdsWithin_le_nhds

private theorem tendsto_xi_div_neg_mul (c κ : ℝ) (hκ : κ ≠ 0) :
    Tendsto (fun ξ : ℝ => ξ * (1 / (c - κ * ξ - c))) (nhdsWithin 0 (Ioi 0)) (nhds (-(1 / κ))) := by
  have hev : ∀ᶠ ξ in nhdsWithin (0 : ℝ) (Ioi 0),
      ξ * (1 / (c - κ * ξ - c)) = -(1 / κ) := by
    filter_upwards [self_mem_nhdsWithin] with ξ hξ
    have hξ' : ξ ≠ 0 := ne_of_gt hξ
    field_simp [hξ', hκ]
    ring
  exact tendsto_const_nhds.congr' (hev.mono fun _ h => h.symm)

/-- Rigorous analytical justification of `L_4x4 = lim_{ξ → 0+} ξ A_4x4(c - κ ξ)⁻¹`
entrywise as `ξ → 0+` for all `ρ > 0, c > 0, κ ≠ 0`. -/
theorem tendsto_xi_smul_A_4x4_inv
    (ρ c κ : ℝ) (hρ : ρ ≠ 0) (hc : c ≠ 0) (hκ : κ ≠ 0) (i j : Fin 4) :
    Tendsto (fun ξ : ℝ => (ξ • A_4x4_inv ρ (c - κ * ξ) c) i j)
      (nhdsWithin 0 (Ioi 0)) (nhds (L_4x4 ρ c κ i j)) := by
  have hA : ∀ ξ : ℝ,
      (ξ • A_4x4_inv ρ (c - κ * ξ) c) i j =
        ∑ k : Fin 4, P_4x4 ρ c i k *
          (ξ * (![1 / (c - κ * ξ - c), 1 / (c - κ * ξ + c),
                  1 / (c - κ * ξ), 1 / (c - κ * ξ)] k)) * Q_4x4 ρ c k j := by
    intro ξ
    unfold A_4x4_inv
    rw [Matrix.smul_apply, Matrix.mul_apply, smul_eq_mul, Finset.mul_sum]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [Matrix.mul_diagonal]
    ring
  have hL : L_4x4 ρ c κ i j =
      ∑ k : Fin 4, P_4x4 ρ c i k * (![-(1 / κ), 0, 0, 0] k) * Q_4x4 ρ c k j := by
    unfold L_4x4
    rw [Matrix.mul_apply]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [Matrix.mul_diagonal]
  simp_rw [hA, hL]
  have hterm : ∀ k : Fin 4, Tendsto
      (fun ξ : ℝ => P_4x4 ρ c i k *
        (ξ * (![1 / (c - κ * ξ - c), 1 / (c - κ * ξ + c),
                1 / (c - κ * ξ), 1 / (c - κ * ξ)] k)) * Q_4x4 ρ c k j)
      (nhdsWithin 0 (Ioi 0))
      (nhds (P_4x4 ρ c i k * (![-(1 / κ), 0, 0, 0] k) * Q_4x4 ρ c k j)) := by
    intro k
    have hdiag : Tendsto
        (fun ξ : ℝ => ξ * (![1 / (c - κ * ξ - c), 1 / (c - κ * ξ + c),
                             1 / (c - κ * ξ), 1 / (c - κ * ξ)] k))
        (nhdsWithin 0 (Ioi 0)) (nhds (![-(1 / κ), 0, 0, 0] k)) := by
      fin_cases k
      · simpa using tendsto_xi_div_neg_mul c κ hκ
      · have h2c : 2 * c ≠ 0 := mul_ne_zero (by norm_num) hc
        have h := tendsto_xi_div_sub_linear (2 * c) κ h2c
        refine h.congr fun ξ => ?_
        simp only [div_eq_mul_inv, one_mul]
        congr 2
        ring
      · have h := tendsto_xi_div_sub_linear c κ hc
        refine h.congr fun ξ => ?_
        simp [div_eq_mul_inv]
      · have h := tendsto_xi_div_sub_linear c κ hc
        refine h.congr fun ξ => ?_
        simp [div_eq_mul_inv]
    have _ := hρ
    exact (tendsto_const_nhds.mul hdiag).mul tendsto_const_nhds
  simp only [Fin.sum_univ_four]
  exact (((hterm 0).add (hterm 1)).add (hterm 2)).add (hterm 3)

/-- Rigorous analytical justification of `L_5x5 = lim_{ξ → 0+} ξ A_5x5(c - κ ξ)⁻¹`
entrywise as `ξ → 0+` for all `ρ > 0, c > 0, κ ≠ 0`. -/
theorem tendsto_xi_smul_A_5x5_inv
    (ρ c κ : ℝ) (hρ : ρ ≠ 0) (hc : c ≠ 0) (hκ : κ ≠ 0) (i j : Fin 5) :
    Tendsto (fun ξ : ℝ => (ξ • A_5x5_inv ρ (c - κ * ξ) c) i j)
      (nhdsWithin 0 (Ioi 0)) (nhds (L_5x5 ρ c κ i j)) := by
  have hA : ∀ ξ : ℝ,
      (ξ • A_5x5_inv ρ (c - κ * ξ) c) i j =
        ∑ k : Fin 5, P_5x5 ρ c i k *
          (ξ * (![1 / (c - κ * ξ - c), 1 / (c - κ * ξ + c),
                  1 / (c - κ * ξ), 1 / (c - κ * ξ), 1 / (c - κ * ξ)] k)) * Q_5x5 ρ c k j := by
    intro ξ
    unfold A_5x5_inv
    rw [Matrix.smul_apply, Matrix.mul_apply, smul_eq_mul, Finset.mul_sum]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [Matrix.mul_diagonal]
    ring
  have hL : L_5x5 ρ c κ i j =
      ∑ k : Fin 5, P_5x5 ρ c i k * (![-(1 / κ), 0, 0, 0, 0] k) * Q_5x5 ρ c k j := by
    unfold L_5x5
    rw [Matrix.mul_apply]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [Matrix.mul_diagonal]
  simp_rw [hA, hL]
  have hterm : ∀ k : Fin 5, Tendsto
      (fun ξ : ℝ => P_5x5 ρ c i k *
        (ξ * (![1 / (c - κ * ξ - c), 1 / (c - κ * ξ + c),
                1 / (c - κ * ξ), 1 / (c - κ * ξ), 1 / (c - κ * ξ)] k)) * Q_5x5 ρ c k j)
      (nhdsWithin 0 (Ioi 0))
      (nhds (P_5x5 ρ c i k * (![-(1 / κ), 0, 0, 0, 0] k) * Q_5x5 ρ c k j)) := by
    intro k
    have hdiag : Tendsto
        (fun ξ : ℝ => ξ * (![1 / (c - κ * ξ - c), 1 / (c - κ * ξ + c),
                             1 / (c - κ * ξ), 1 / (c - κ * ξ), 1 / (c - κ * ξ)] k))
        (nhdsWithin 0 (Ioi 0)) (nhds (![-(1 / κ), 0, 0, 0, 0] k)) := by
      fin_cases k
      · simpa using tendsto_xi_div_neg_mul c κ hκ
      · have h2c : 2 * c ≠ 0 := mul_ne_zero (by norm_num) hc
        have h := tendsto_xi_div_sub_linear (2 * c) κ h2c
        refine h.congr fun ξ => ?_
        simp only [div_eq_mul_inv, one_mul]
        congr 2
        ring
      · have h := tendsto_xi_div_sub_linear c κ hc
        refine h.congr fun ξ => ?_
        simp [div_eq_mul_inv]
      · have h := tendsto_xi_div_sub_linear c κ hc
        refine h.congr fun ξ => ?_
        simp [div_eq_mul_inv]
      · have h := tendsto_xi_div_sub_linear c κ hc
        refine h.congr fun ξ => ?_
        simp [div_eq_mul_inv]
    have _ := hρ
    exact (tendsto_const_nhds.mul hdiag).mul tendsto_const_nhds
  simp only [Fin.sum_univ_five]
  exact ((((hterm 0).add (hterm 1)).add (hterm 2)).add (hterm 3)).add (hterm 4)

/-- Rigorous limit `lim_{ξ → 0+} (ξ A_5x5(c - κ ξ)⁻¹) * B = L_5x5 * B` entrywise
for any constant `5×5` operator `B`. -/
theorem tendsto_xi_smul_A_5x5_inv_mul
    (ρ c κ : ℝ) (hρ : ρ ≠ 0) (hc : c ≠ 0) (hκ : κ ≠ 0)
    (B : Matrix (Fin 5) (Fin 5) ℝ) (i j : Fin 5) :
    Tendsto (fun ξ : ℝ => ((ξ • A_5x5_inv ρ (c - κ * ξ) c) * B) i j)
      (nhdsWithin 0 (Ioi 0)) (nhds ((L_5x5 ρ c κ * B) i j)) := by
  simp_rw [Matrix.mul_apply, Fin.sum_univ_five]
  have hterm : ∀ k : Fin 5, Tendsto
      (fun ξ : ℝ => (ξ • A_5x5_inv ρ (c - κ * ξ) c) i k * B k j)
      (nhdsWithin 0 (Ioi 0)) (nhds (L_5x5 ρ c κ i k * B k j)) :=
    fun k => (tendsto_xi_smul_A_5x5_inv ρ c κ hρ hc hκ i k).mul tendsto_const_nhds
  exact ((((hterm 0).add (hterm 1)).add (hterm 2)).add (hterm 3)).add (hterm 4)

/-- Rigorous limit `lim_{ξ → 0+} (ξ A_4x4(c - κ ξ)⁻¹) * B = L_4x4 * B` entrywise
for any constant `4×4` operator `B`. -/
theorem tendsto_xi_smul_A_4x4_inv_mul
    (ρ c κ : ℝ) (hρ : ρ ≠ 0) (hc : c ≠ 0) (hκ : κ ≠ 0)
    (B : Matrix (Fin 4) (Fin 4) ℝ) (i j : Fin 4) :
    Tendsto (fun ξ : ℝ => ((ξ • A_4x4_inv ρ (c - κ * ξ) c) * B) i j)
      (nhdsWithin 0 (Ioi 0)) (nhds ((L_4x4 ρ c κ * B) i j)) := by
  simp_rw [Matrix.mul_apply, Fin.sum_univ_four]
  have hterm : ∀ k : Fin 4, Tendsto
      (fun ξ : ℝ => (ξ • A_4x4_inv ρ (c - κ * ξ) c) i k * B k j)
      (nhdsWithin 0 (Ioi 0)) (nhds (L_4x4 ρ c κ i k * B k j)) :=
    fun k => (tendsto_xi_smul_A_4x4_inv ρ c κ hρ hc hκ i k).mul tendsto_const_nhds
  exact (((hterm 0).add (hterm 1)).add (hterm 2)).add (hterm 3)

end

end ZndDetonation.PathologicalFrobenius
