module

public import Mathlib.Analysis.SpecialFunctions.Pow.Real
public import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Order.Filter.AtTopBot.Field
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Rankine–Hugoniot, Chapman–Jouguet, and ZND Foundation Theorems

Formalization in Lean 4 + Mathlib4 of the core thermodynamic and gas-dynamic
theorems from `docs/theory.md`:

1. Rankine–Hugoniot jump equivalence (enthalpy vs. internal energy) and the
   forbidden Rayleigh-line quadrants.
2. Polytropic Hugoniot rectangular hyperbola, vertical compression asymptote,
   and exact anchor points (`A`, `B`, `C`, `O`).
3. Exact von Neumann spike and Chapman–Jouguet midpoint / overpressure doubling,
   strong-shock pressure ratio `→ 2`, temperature difference factorization and
   strong-shock limit `→ γ / (2(γ - 1))`, and Rayleigh-line global temperature
   maximum `T_max / T_CJ = (γ + 1)^2 / (4γ) > 1`.
4. Polytropic CJ Mach speeds `M_plus`, `M_minus`, reciprocal symmetry,
   laboratory particle-speed symmetry, deflagration pressure lower bound, and
   the strict universal entropy ordering `Δs(J_+) < Δs(A) < Δs(B) < Δs(J_-)`.
5. General-EOS Chapman–Jouguet differential theorems via `HasDerivAt`:
   first-derivative tangency criterion, general entropy–Mach identity and sonic
   condition `M^2 = 1`, exact second-derivative theorem at CJ proving strict
   entropy minimum at upper CJ (`v < v1`) and strict entropy maximum at lower
   CJ (`v > v1`), plus the four-subbranch Mach classification.
-/

namespace ZndDetonation.RankineHugoniotCJ

open Filter Topology

@[expose] public section

/-! ## Section 1: Rankine–Hugoniot Jump Equivalence & Rayleigh Line -/

/-- Equivalence between the enthalpy form and internal-energy form of the
Rankine–Hugoniot jump relation for total enthalpy `h = e + p * v`. -/
theorem rh_enthalpy_iff_internal_energy
    (e1 e2 p1 p2 v1 v2 h1 h2 : ℝ)
    (hh1 : h1 = e1 + p1 * v1) (hh2 : h2 = e2 + p2 * v2) :
    h2 - h1 = (1 / 2 : ℝ) * (p2 - p1) * (v1 + v2) ↔
    e2 - e1 = (1 / 2 : ℝ) * (p1 + p2) * (v1 - v2) := by
  subst hh1 hh2
  constructor <;> intro h <;> linarith

/-- Derivation of both Rankine–Hugoniot jump forms and the laboratory particle
speed identity from the three 1D steady conservation laws (mass, momentum,
total enthalpy). -/
theorem rh_from_conservation
    (m u1 u2 e1 e2 p1 p2 v1 v2 h1 h2 : ℝ)
    (hmass1 : u1 = m * v1) (hmass2 : u2 = m * v2)
    (hmom : p1 + m ^ 2 * v1 = p2 + m ^ 2 * v2)
    (henergy : h1 + (1 / 2 : ℝ) * u1 ^ 2 = h2 + (1 / 2 : ℝ) * u2 ^ 2)
    (hh1 : h1 = e1 + p1 * v1) (hh2 : h2 = e2 + p2 * v2) :
    h2 - h1 = (1 / 2 : ℝ) * (p2 - p1) * (v1 + v2) ∧
    e2 - e1 = (1 / 2 : ℝ) * (p1 + p2) * (v1 - v2) ∧
    (u1 - u2) ^ 2 = (p2 - p1) * (v1 - v2) := by
  have hdp : p2 - p1 = m ^ 2 * (v1 - v2) := by linarith
  have h_enth : h2 - h1 = (1 / 2 : ℝ) * (p2 - p1) * (v1 + v2) := by
    have h1 : h2 - h1 = (1 / 2 : ℝ) * (u1 ^ 2 - u2 ^ 2) := by linarith
    rw [h1, hmass1, hmass2, hdp]
    ring
  have h_int : e2 - e1 = (1 / 2 : ℝ) * (p1 + p2) * (v1 - v2) :=
    (rh_enthalpy_iff_internal_energy e1 e2 p1 p2 v1 v2 h1 h2 hh1 hh2).mp h_enth
  have h_w : (u1 - u2) ^ 2 = (p2 - p1) * (v1 - v2) := by
    rw [hmass1, hmass2, hdp]
    ring
  exact ⟨h_enth, h_int, h_w⟩

/-- Forbidden Rayleigh-line region (Quadrants I and III, including arc A–B):
whenever `(p2 - p1) * (v2 - v1) > 0`, the Rayleigh slope parameter
`(p2 - p1) / (v1 - v2)` is strictly negative, so no real mass flux `m : ℝ`
satisfies `m^2 = (p2 - p1) / (v1 - v2)`. -/
theorem rayleigh_forbidden_region
    (p1 p2 v1 v2 : ℝ) (hquad : (p2 - p1) * (v2 - v1) > 0) :
    (p2 - p1) / (v1 - v2) < 0 ∧ ¬ ∃ m : ℝ, m ^ 2 = (p2 - p1) / (v1 - v2) := by
  have hprod_neg : (p2 - p1) * (v1 - v2) < 0 := by linarith
  have hv_ne : v1 - v2 ≠ 0 := by
    intro h0
    rw [h0, mul_zero] at hprod_neg
    exact lt_irrefl 0 hprod_neg
  have hdiv_neg : (p2 - p1) / (v1 - v2) < 0 := by
    have hsq : 0 < (v1 - v2) ^ 2 := sq_pos_of_ne_zero hv_ne
    have heq : (p2 - p1) / (v1 - v2) = (p2 - p1) * (v1 - v2) / (v1 - v2) ^ 2 := by
      field_simp
    rw [heq]
    exact div_neg_of_neg_of_pos hprod_neg hsq
  refine ⟨hdiv_neg, ?_⟩
  rintro ⟨m, hm⟩
  have hnonneg : 0 ≤ m ^ 2 := sq_nonneg m
  linarith

/-- Specialization of `rayleigh_forbidden_region` to Quadrant I (arc A–B:
`p2 > p1` and `v2 > v1`). -/
theorem rayleigh_forbidden_arc_AB
    (p1 p2 v1 v2 : ℝ) (hp : p2 > p1) (hv : v2 > v1) :
    (p2 - p1) / (v1 - v2) < 0 ∧ ¬ ∃ m : ℝ, m ^ 2 = (p2 - p1) / (v1 - v2) :=
  rayleigh_forbidden_region p1 p2 v1 v2 (mul_pos (sub_pos.mpr hp) (sub_pos.mpr hv))

/-! ## Section 2: Polytropic Hugoniot Hyperbola & Anchor Points -/

/-- Exact equivalence between the dimensionless polytropic Rankine–Hugoniot
internal-energy jump equation and its rectangular-hyperbola form (for `γ > 1`). -/
theorem polytropic_hugoniot_hyperbola
    (γ Pi V q_tilde : ℝ) (hγ : γ > 1) :
    (Pi * V - 1) / (γ - 1) - q_tilde = (1 / 2 : ℝ) * (1 + Pi) * (1 - V) ↔
    (Pi + (γ - 1) / (γ + 1)) * (V - (γ - 1) / (γ + 1)) =
      4 * γ / (γ + 1) ^ 2 + 2 * (γ - 1) / (γ + 1) * q_tilde := by
  have hgm1 : γ - 1 ≠ 0 := by linarith
  have hgp1 : γ + 1 ≠ 0 := by linarith
  have hpoly :
      (Pi * (γ + 1) + (γ - 1)) * (V * (γ + 1) - (γ - 1)) -
        (4 * γ + 2 * (γ - 1) * (γ + 1) * q_tilde) =
      (γ + 1) * (2 * (Pi * V - 1 - (γ - 1) * q_tilde) - (γ - 1) * (1 + Pi) * (1 - V)) := by
    ring
  constructor <;> intro h
  · field_simp at h ⊢
    have h0 : 2 * (Pi * V - 1 - (γ - 1) * q_tilde) - (γ - 1) * (1 + Pi) * (1 - V) = 0 := by
      linarith
    rw [h0, mul_zero] at hpoly
    linarith
  · field_simp at h ⊢
    have h0 : (γ + 1) * (2 * (Pi * V - 1 - (γ - 1) * q_tilde) - (γ - 1) * (1 + Pi) * (1 - V)) = 0 := by
      linarith
    have h1 := (mul_eq_zero.mp h0).resolve_left hgp1
    linarith

/-- Universal polytropic compression asymptote bound: on the Hugoniot hyperbola
with `γ > 1`, `q_tilde ≥ 0`, and `Pi ≥ 0` (in particular `Pi > 0`), the specific
volume ratio strictly exceeds `(γ - 1) / (γ + 1)`. -/
theorem polytropic_hugoniot_compression_bound
    (γ Pi V q_tilde : ℝ) (hγ : γ > 1) (hPi : 0 ≤ Pi) (hq : 0 ≤ q_tilde)
    (hHug : (Pi * V - 1) / (γ - 1) - q_tilde = (1 / 2 : ℝ) * (1 + Pi) * (1 - V)) :
    V > (γ - 1) / (γ + 1) := by
  have hhyp := (polytropic_hugoniot_hyperbola γ Pi V q_tilde hγ).mp hHug
  have hgm1 : 0 < γ - 1 := by linarith
  have hgp1 : 0 < γ + 1 := by linarith
  have hγ_pos : 0 < γ := by linarith
  have hfac_pos : 0 < Pi + (γ - 1) / (γ + 1) := by positivity
  have hrhs_pos : 0 < 4 * γ / (γ + 1) ^ 2 + 2 * (γ - 1) / (γ + 1) * q_tilde := by positivity
  have hprod_pos : 0 < (Pi + (γ - 1) / (γ + 1)) * (V - (γ - 1) / (γ + 1)) := by
    rw [hhyp]
    exact hrhs_pos
  have hdiff_pos : 0 < V - (γ - 1) / (γ + 1) :=
    (mul_pos_iff_of_pos_left hfac_pos).mp hprod_pos
  linarith

/-- Isochoric (constant-volume) explosion pressure ratio at anchor point `A`. -/
def Pi_A (γ q_tilde : ℝ) : ℝ := 1 + (γ - 1) * q_tilde

/-- Isobaric (constant-pressure) burning volume ratio at anchor point `B`. -/
noncomputable def V_B (γ q_tilde : ℝ) : ℝ := 1 + ((γ - 1) / γ) * q_tilde

/-- Zero-pressure expansion limit volume ratio at anchor point `C`. -/
noncomputable def V_C (γ q_tilde : ℝ) : ℝ := (γ + 1) / (γ - 1) + 2 * q_tilde

/-- Exact anchor point `A` (`V = 1`): lies on the polytropic Hugoniot iff
`Pi = 1 + (γ - 1) * q_tilde`. -/
theorem hugoniot_anchor_A (γ Pi q_tilde : ℝ) (hγ : γ > 1) :
    (Pi * 1 - 1) / (γ - 1) - q_tilde = (1 / 2 : ℝ) * (1 + Pi) * (1 - 1) ↔
    Pi = Pi_A γ q_tilde := by
  have hgm1 : γ - 1 ≠ 0 := by linarith
  unfold Pi_A
  constructor <;> intro h
  · field_simp at h
    linarith
  · rw [h]
    field_simp
    ring

/-- Exact anchor point `B` (`Pi = 1`): lies on the polytropic Hugoniot iff
`V = 1 + ((γ - 1) / γ) * q_tilde`. -/
theorem hugoniot_anchor_B (γ V q_tilde : ℝ) (hγ : γ > 1) :
    (1 * V - 1) / (γ - 1) - q_tilde = (1 / 2 : ℝ) * (1 + 1) * (1 - V) ↔
    V = V_B γ q_tilde := by
  have hgm1 : γ - 1 ≠ 0 := by linarith
  have hγ0 : γ ≠ 0 := by linarith
  unfold V_B
  constructor <;> intro h
  · field_simp at h ⊢
    linarith
  · rw [h]
    field_simp
    ring

/-- Exact zero-pressure anchor point `C` (`Pi = 0`): lies on the polytropic
Hugoniot iff `V = (γ + 1) / (γ - 1) + 2 * q_tilde`. -/
theorem hugoniot_anchor_C (γ V q_tilde : ℝ) (hγ : γ > 1) :
    (0 * V - 1) / (γ - 1) - q_tilde = (1 / 2 : ℝ) * (1 + 0) * (1 - V) ↔
    V = V_C γ q_tilde := by
  have hgm1 : γ - 1 ≠ 0 := by linarith
  unfold V_C
  constructor <;> intro h
  · field_simp at h ⊢
    linarith
  · rw [h]
    field_simp
    ring

/-- The unreacted initial state `O = (1, 1)` lies on the polytropic Hugoniot
iff the wave is inert (`q_tilde = 0`). -/
theorem hugoniot_origin_iff_inert (γ q_tilde : ℝ) :
    ((1 : ℝ) * 1 - 1) / (γ - 1) - q_tilde = (1 / 2 : ℝ) * (1 + 1) * (1 - 1) ↔
    q_tilde = 0 := by
  simp

/-! ## Section 3: Exact von Neumann Spike & Midpoint Theorems -/

/-- Dimensionless von Neumann spike pressure `p_vN / p_1`. -/
noncomputable def Pi_vN (γ M : ℝ) : ℝ := (2 * γ * M ^ 2 - (γ - 1)) / (γ + 1)

/-- Dimensionless von Neumann spike specific volume `v_vN / v_1`. -/
noncomputable def V_vN (γ M : ℝ) : ℝ := ((γ - 1) * M ^ 2 + 2) / ((γ + 1) * M ^ 2)

/-- Dimensionless Chapman–Jouguet pressure `p_CJ / p_1`. -/
noncomputable def Pi_CJ (γ M : ℝ) : ℝ := (1 + γ * M ^ 2) / (γ + 1)

/-- Dimensionless Chapman–Jouguet specific volume `v_CJ / v_1`. -/
noncomputable def V_CJ (γ M : ℝ) : ℝ := (1 + γ * M ^ 2) / ((γ + 1) * M ^ 2)

/-- Dimensionless Rayleigh line pressure `Pi(V) = 1 + γ * M^2 * (1 - V)`. -/
def Pi_rayleigh (γ M V : ℝ) : ℝ := 1 + γ * M ^ 2 * (1 - V)

/-- Dimensionless Rayleigh line temperature `T(V) / T_1 = Pi(V) * V`. -/
def T_rayleigh (γ M V : ℝ) : ℝ := Pi_rayleigh γ M V * V

/-- The von Neumann spike state lies on the Rayleigh line and on the inert
shock Hugoniot (`q_tilde = 0`). -/
theorem vN_on_rayleigh_and_inert_hugoniot (γ M : ℝ) (hγ : γ > 1) (hM : M ≠ 0) :
    Pi_vN γ M = Pi_rayleigh γ M (V_vN γ M) ∧
    (Pi_vN γ M * V_vN γ M - 1) / (γ - 1) - 0 =
      (1 / 2 : ℝ) * (1 + Pi_vN γ M) * (1 - V_vN γ M) := by
  have hgm1 : γ - 1 ≠ 0 := by linarith
  have hgp1 : γ + 1 ≠ 0 := by linarith
  unfold Pi_vN V_vN Pi_rayleigh
  constructor
  · field_simp
    ring
  · field_simp
    ring

/-- The Chapman–Jouguet state lies on the Rayleigh line and satisfies the sonic
condition `M_loc^2 = M^2 * V_CJ / Pi_CJ = 1`. -/
theorem CJ_on_rayleigh_and_sonic (γ M : ℝ) (hγ : γ > 1) (hM : M ≠ 0) :
    Pi_CJ γ M = Pi_rayleigh γ M (V_CJ γ M) ∧
    M ^ 2 * V_CJ γ M / Pi_CJ γ M = 1 := by
  have hgp1 : γ + 1 ≠ 0 := by linarith
  have hnum_pos : 0 < 1 + γ * M ^ 2 := by nlinarith [sq_nonneg M]
  have hnum_ne : 1 + γ * M ^ 2 ≠ 0 := hnum_pos.ne'
  unfold Pi_CJ V_CJ Pi_rayleigh
  constructor
  · field_simp
    ring
  · field_simp

/-- Exact von Neumann overpressure doubling theorem:
`Pi_vN - 1 = 2 * (Pi_CJ - 1)` for all `γ > 1` and `M`. -/
theorem vN_overpressure_double_CJ (γ M : ℝ) (hγ : γ > 1) :
    Pi_vN γ M - 1 = 2 * (Pi_CJ γ M - 1) := by
  have hgp1 : γ + 1 ≠ 0 := by linarith
  unfold Pi_vN Pi_CJ
  field_simp
  ring

/-- Exact von Neumann volume compression doubling (Rayleigh-segment midpoint)
theorem: `1 - V_vN = 2 * (1 - V_CJ)` for all `γ > 1` and `M ≠ 0`. -/
theorem vN_volume_compression_double_CJ (γ M : ℝ) (hγ : γ > 1) (hM : M ≠ 0) :
    1 - V_vN γ M = 2 * (1 - V_CJ γ M) := by
  have hgp1 : γ + 1 ≠ 0 := by linarith
  unfold V_vN V_CJ
  field_simp
  ring

/-- Exact von Neumann to CJ pressure ratio: `Pi_vN / Pi_CJ = 2 - 1 / Pi_CJ`. -/
theorem vN_to_CJ_pressure_ratio (γ M : ℝ) (hγ : γ > 1) :
    Pi_vN γ M / Pi_CJ γ M = 2 - 1 / Pi_CJ γ M := by
  have hgp1 : 0 < γ + 1 := by linarith
  have hPi_pos : 0 < Pi_CJ γ M := by
    unfold Pi_CJ
    have : 0 < 1 + γ * M ^ 2 := by nlinarith [sq_nonneg M]
    positivity
  have hPi_ne : Pi_CJ γ M ≠ 0 := hPi_pos.ne'
  have h2 := vN_overpressure_double_CJ γ M hγ
  have hPi_vN : Pi_vN γ M = 2 * Pi_CJ γ M - 1 := by linarith
  rw [hPi_vN]
  field_simp

private lemma tendsto_sq_atTop : Tendsto (fun M : ℝ => M ^ 2) atTop atTop :=
  tendsto_atTop_atTop.mpr fun b =>
    ⟨max 1 b, fun M hM => by nlinarith [le_max_left 1 b, le_max_right 1 b]⟩

/-- Strong-shock limit of the von Neumann to CJ pressure ratio:
`Pi_vN / Pi_CJ → 2` as `M → ∞`, independent of `γ > 1`. -/
theorem vN_to_CJ_pressure_ratio_tendsto (γ : ℝ) (hγ : γ > 1) :
    Tendsto (fun M => Pi_vN γ M / Pi_CJ γ M) atTop (𝓝 2) := by
  have hγ_pos : 0 < γ := by linarith
  have h_eq : (fun M => Pi_vN γ M / Pi_CJ γ M) =
      (fun M => 2 - (γ + 1) * (1 + γ * M ^ 2)⁻¹) := by
    ext M
    rw [vN_to_CJ_pressure_ratio γ M hγ]
    unfold Pi_CJ
    rw [one_div_div, div_eq_mul_inv]
  rw [h_eq]
  have hdenom : Tendsto (fun M : ℝ => 1 + γ * M ^ 2) atTop atTop :=
    tendsto_atTop_add_const_left atTop 1 (tendsto_sq_atTop.const_mul_atTop hγ_pos)
  have hinv : Tendsto (fun M : ℝ => (1 + γ * M ^ 2)⁻¹) atTop (𝓝 0) :=
    tendsto_inv_atTop_zero.comp hdenom
  have hsub : Tendsto (fun M : ℝ => 2 - (γ + 1) * (1 + γ * M ^ 2)⁻¹) atTop
      (𝓝 (2 - (γ + 1) * 0)) :=
    tendsto_const_nhds.sub (tendsto_const_nhds.mul hinv)
  simpa using hsub

/-- Exact algebraic factorization of the temperature difference `T_CJ - T_vN`:
`(γ + 1)^2 * M^2 * (Pi_CJ * V_CJ - Pi_vN * V_vN) = (M^2 - 1) * (γ * (2 - γ) * M^2 - (2 * γ - 1))`. -/
theorem T_CJ_minus_T_vN_factorization (γ M : ℝ) (hγ : γ > 1) (hM : M ≠ 0) :
    (γ + 1) ^ 2 * M ^ 2 * (Pi_CJ γ M * V_CJ γ M - Pi_vN γ M * V_vN γ M) =
      (M ^ 2 - 1) * (γ * (2 - γ) * M ^ 2 - (2 * γ - 1)) := by
  have hgp1 : γ + 1 ≠ 0 := by linarith
  unfold Pi_CJ V_CJ Pi_vN V_vN
  field_simp
  ring

/-- Strong-shock limit of the temperature ratio `T_CJ / T_vN → γ / (2 * (γ - 1))`
as `M → ∞`. -/
theorem T_CJ_to_T_vN_tendsto (γ : ℝ) (hγ : γ > 1) :
    Tendsto (fun M => (Pi_CJ γ M * V_CJ γ M) / (Pi_vN γ M * V_vN γ M))
      atTop (𝓝 (γ / (2 * (γ - 1)))) := by
  have hgp1 : γ + 1 ≠ 0 := by linarith
  have hgm1 : 0 < γ - 1 := by linarith
  have hγ_pos : 0 < γ := by linarith
  have hM2_inv : Tendsto (fun M : ℝ => (M ^ 2)⁻¹) atTop (𝓝 0) :=
    tendsto_inv_atTop_zero.comp tendsto_sq_atTop
  have hnum : Tendsto (fun M : ℝ => ((M ^ 2)⁻¹ + γ) ^ 2) atTop (𝓝 ((0 + γ) ^ 2)) :=
    (hM2_inv.add tendsto_const_nhds).pow 2
  have hden1 : Tendsto (fun M : ℝ => 2 * γ - (γ - 1) * (M ^ 2)⁻¹) atTop
      (𝓝 (2 * γ - (γ - 1) * 0)) :=
    tendsto_const_nhds.sub (tendsto_const_nhds.mul hM2_inv)
  have hden2 : Tendsto (fun M : ℝ => (γ - 1) + 2 * (M ^ 2)⁻¹) atTop
      (𝓝 ((γ - 1) + 2 * 0)) :=
    tendsto_const_nhds.add (tendsto_const_nhds.mul hM2_inv)
  have hden : Tendsto (fun M : ℝ => (2 * γ - (γ - 1) * (M ^ 2)⁻¹) * ((γ - 1) + 2 * (M ^ 2)⁻¹))
      atTop (𝓝 ((2 * γ - (γ - 1) * 0) * ((γ - 1) + 2 * 0))) :=
    hden1.mul hden2
  have hden_lim_ne : (2 * γ - (γ - 1) * 0) * ((γ - 1) + 2 * 0) ≠ 0 := by
    nlinarith
  have hquot : Tendsto
      (fun M : ℝ => ((M ^ 2)⁻¹ + γ) ^ 2 /
        ((2 * γ - (γ - 1) * (M ^ 2)⁻¹) * ((γ - 1) + 2 * (M ^ 2)⁻¹)))
      atTop (𝓝 (((0 + γ) ^ 2) / ((2 * γ - (γ - 1) * 0) * ((γ - 1) + 2 * 0)))) :=
    hnum.div hden hden_lim_ne
  have hlim_eq : ((0 + γ) ^ 2) / ((2 * γ - (γ - 1) * 0) * ((γ - 1) + 2 * 0)) =
      γ / (2 * (γ - 1)) := by
    have hgm1_ne : γ - 1 ≠ 0 := hgm1.ne'
    have hγ_ne : γ ≠ 0 := hγ_pos.ne'
    field_simp
    ring
  rw [hlim_eq] at hquot
  refine hquot.congr' ?_
  filter_upwards [eventually_gt_atTop (1 : ℝ)] with M hM
  have hM0 : M ≠ 0 := by linarith
  have hM2_gt : 1 < M ^ 2 := by nlinarith
  have h1 : 0 < 2 * γ * M ^ 2 - (γ - 1) := by nlinarith
  have h2 : 0 < (γ - 1) * M ^ 2 + 2 := by nlinarith
  have h1' : 2 * γ - (γ - 1) * (M ^ 2)⁻¹ ≠ 0 := by
    have : (2 * γ - (γ - 1) * (M ^ 2)⁻¹) * M ^ 2 = 2 * γ * M ^ 2 - (γ - 1) := by
      field_simp
    intro h0
    rw [h0, zero_mul] at this
    linarith
  have h2' : (γ - 1) + 2 * (M ^ 2)⁻¹ ≠ 0 := by
    have : ((γ - 1) + 2 * (M ^ 2)⁻¹) * M ^ 2 = (γ - 1) * M ^ 2 + 2 := by
      field_simp
    intro h0
    rw [h0, zero_mul] at this
    linarith
  unfold Pi_CJ V_CJ Pi_vN V_vN
  field_simp

/-- The strong-shock limit `γ / (2 * (γ - 1))` exceeds `1` iff `1 < γ < 2`
(unconditionally for all `γ : ℝ`). -/
theorem T_CJ_to_T_vN_limit_gt_one_iff (γ : ℝ) :
    γ / (2 * (γ - 1)) > 1 ↔ 1 < γ ∧ γ < 2 := by
  rcases lt_trichotomy γ 1 with hlt | rfl | hgt
  · have hden : 2 * (γ - 1) < 0 := by linarith
    constructor
    · intro h
      have : γ < 1 * (2 * (γ - 1)) := (lt_div_iff_of_neg hden).mp h
      linarith
    · intro ⟨h1, _⟩; linarith
  · norm_num
  · have hden : 0 < 2 * (γ - 1) := by linarith
    rw [gt_iff_lt, one_lt_div hden]
    constructor
    · intro h; exact ⟨hgt, by linarith⟩
    · intro ⟨_, h2⟩; linarith

/-- Finite-Mach threshold for `T_CJ > T_vN` (when `γ > 1, M > 1`):
`T_CJ > T_vN ↔ γ * (2 - γ) * M^2 > 2 * γ - 1`. -/
theorem T_CJ_gt_T_vN_iff (γ M : ℝ) (hγ : γ > 1) (hM : M > 1) :
    Pi_CJ γ M * V_CJ γ M > Pi_vN γ M * V_vN γ M ↔
      γ * (2 - γ) * M ^ 2 > 2 * γ - 1 := by
  have hM0 : M ≠ 0 := by linarith
  have hfac := T_CJ_minus_T_vN_factorization γ M hγ hM0
  have hgp1 : 0 < γ + 1 := by linarith
  have hM2_pos : 0 < M ^ 2 := by positivity
  have hM2_gt1 : 0 < M ^ 2 - 1 := by nlinarith
  have hL_pos : 0 < (γ + 1) ^ 2 * M ^ 2 := by positivity
  constructor <;> intro h
  · have hpos : 0 < (M ^ 2 - 1) * (γ * (2 - γ) * M ^ 2 - (2 * γ - 1)) := by
      rw [← hfac]; nlinarith
    have := (mul_pos_iff_of_pos_left hM2_gt1).mp hpos
    linarith
  · have hpos : 0 < (γ + 1) ^ 2 * M ^ 2 * (Pi_CJ γ M * V_CJ γ M - Pi_vN γ M * V_vN γ M) := by
      rw [hfac]; nlinarith
    have := (mul_pos_iff_of_pos_left hL_pos).mp hpos
    linarith

/-- Derivative of dimensionless temperature along the Rayleigh line:
`d(T/T_1)/dV = Pi(V) - γ * M^2 * V`. -/
theorem hasDerivAt_T_rayleigh (γ M V : ℝ) :
    HasDerivAt (T_rayleigh γ M) (Pi_rayleigh γ M V - γ * M ^ 2 * V) V := by
  have hPi : HasDerivAt (Pi_rayleigh γ M) (-(γ * M ^ 2)) V := by
    have h := (((hasDerivAt_id V).const_sub 1).const_mul (γ * M ^ 2)).const_add 1
    convert h using 1
    · ext w; simp [Pi_rayleigh]
    · ring
  have hT := hPi.mul (hasDerivAt_id V)
  convert hT using 1
  · ext w; simp [T_rayleigh]
  · simp [id_eq]; ring

/-- Global temperature maximum along the Rayleigh line `Pi(V) = 1 + γ * M^2 * (1 - V)`:
1. For all `V : ℝ`, `T_rayleigh γ M V ≤ (1 + γ * M^2)^2 / (4 * γ * M^2)`.
2. The maximum is uniquely achieved at `V_star = (1 + γ * M^2) / (2 * γ * M^2)`.
3. At `V_star`, the local Mach number squared `M^2 * V_star / Pi_rayleigh γ M V_star`
   equals `1 / γ` (so `M_loc = 1 / √γ`).
4. The ratio `T_max / T_CJ` equals `(γ + 1)^2 / (4 * γ)` and strictly exceeds `1`. -/
theorem rayleigh_temp_max (γ M : ℝ) (hγ : γ > 1) (hM : M > 0) :
    let V_star := (1 + γ * M ^ 2) / (2 * γ * M ^ 2)
    let T_max := (1 + γ * M ^ 2) ^ 2 / (4 * γ * M ^ 2)
    (∀ V : ℝ, T_rayleigh γ M V ≤ T_max) ∧
    T_rayleigh γ M V_star = T_max ∧
    (∀ V : ℝ, T_rayleigh γ M V = T_max ↔ V = V_star) ∧
    M ^ 2 * V_star / Pi_rayleigh γ M V_star = 1 / γ ∧
    Real.sqrt (M ^ 2 * V_star / Pi_rayleigh γ M V_star) = 1 / Real.sqrt γ ∧
    T_max / (Pi_CJ γ M * V_CJ γ M) = (γ + 1) ^ 2 / (4 * γ) ∧
    (γ + 1) ^ 2 / (4 * γ) > 1 := by
  intro V_star T_max
  have hγ_pos : 0 < γ := by linarith
  have hgp1 : 0 < γ + 1 := by linarith
  have hM2_pos : 0 < M ^ 2 := sq_pos_of_pos hM
  have hγM2_pos : 0 < γ * M ^ 2 := mul_pos hγ_pos hM2_pos
  have hnum_pos : 0 < 1 + γ * M ^ 2 := by positivity
  have hsq_id : ∀ V : ℝ,
      T_max - T_rayleigh γ M V = γ * M ^ 2 * (V - V_star) ^ 2 := by
    intro V
    unfold T_rayleigh Pi_rayleigh
    dsimp only [T_max, V_star]
    field_simp
    ring
  have hle : ∀ V : ℝ, T_rayleigh γ M V ≤ T_max := by
    intro V
    have hnonneg : 0 ≤ γ * M ^ 2 * (V - V_star) ^ 2 := by positivity
    linarith [hsq_id V]
  have heq_star : T_rayleigh γ M V_star = T_max := by
    have h0 := hsq_id V_star
    simp at h0
    linarith
  have huniq : ∀ V : ℝ, T_rayleigh γ M V = T_max ↔ V = V_star := by
    intro V
    constructor
    · intro hV
      have h0 : γ * M ^ 2 * (V - V_star) ^ 2 = 0 := by linarith [hsq_id V]
      have hsq0 : (V - V_star) ^ 2 = 0 := (mul_eq_zero.mp h0).resolve_left hγM2_pos.ne'
      linarith [sq_eq_zero_iff.mp hsq0]
    · intro hV
      rw [hV]
      exact heq_star
  have hPi_star : Pi_rayleigh γ M V_star = (1 + γ * M ^ 2) / 2 := by
    unfold Pi_rayleigh
    dsimp only [V_star]
    field_simp
    ring
  have hMloc_sq : M ^ 2 * V_star / Pi_rayleigh γ M V_star = 1 / γ := by
    rw [hPi_star]
    dsimp only [V_star]
    field_simp
  have hMloc : Real.sqrt (M ^ 2 * V_star / Pi_rayleigh γ M V_star) = 1 / Real.sqrt γ := by
    rw [hMloc_sq, Real.sqrt_div zero_le_one, Real.sqrt_one]
  have hratio : T_max / (Pi_CJ γ M * V_CJ γ M) = (γ + 1) ^ 2 / (4 * γ) := by
    unfold Pi_CJ V_CJ
    dsimp only [T_max]
    field_simp
  have hratio_gt : (γ + 1) ^ 2 / (4 * γ) > 1 := by
    have hdiff : (γ + 1) ^ 2 / (4 * γ) - 1 = (γ - 1) ^ 2 / (4 * γ) := by
      field_simp
      ring
    have hpos : 0 < (γ - 1) ^ 2 / (4 * γ) := by
      have : 0 < γ - 1 := by linarith
      positivity
    linarith
  exact ⟨hle, heq_star, huniq, hMloc_sq, hMloc, hratio, hratio_gt⟩

/-! ## Section 4: Polytropic CJ Speeds, Symmetries & Strict Universal Entropy Ordering -/

/-- Dimensionless heat-release parameter `K = (γ^2 - 1) * q_tilde / (2 * γ)`. -/
noncomputable def K_param (γ q_tilde : ℝ) : ℝ := (γ ^ 2 - 1) * q_tilde / (2 * γ)

/-- Upper Chapman–Jouguet (detonation) Mach number `M_+ = √(1 + K) + √K`. -/
noncomputable def M_plus (γ q_tilde : ℝ) : ℝ :=
  Real.sqrt (1 + K_param γ q_tilde) + Real.sqrt (K_param γ q_tilde)

/-- Lower Chapman–Jouguet (deflagration) Mach number `M_- = √(1 + K) - √K`. -/
noncomputable def M_minus (γ q_tilde : ℝ) : ℝ :=
  Real.sqrt (1 + K_param γ q_tilde) - Real.sqrt (K_param γ q_tilde)

/-- Positivity of the dimensionless heat-release parameter `K` for
`γ > 1, q_tilde > 0`. -/
theorem K_param_pos (γ q_tilde : ℝ) (hγ : γ > 1) (hq : q_tilde > 0) :
    0 < K_param γ q_tilde := by
  unfold K_param
  have h1 : 0 < γ ^ 2 - 1 := by nlinarith
  have h2 : 0 < 2 * γ := by linarith
  positivity

/-- Reciprocal symmetry and exact quadratic identities for the upper and lower
Chapman–Jouguet Mach numbers `M_plus` and `M_minus`. -/
theorem M_CJ_reciprocal_symmetry (γ q_tilde : ℝ) (hγ : γ > 1) (hq : q_tilde > 0) :
    M_plus γ q_tilde * M_minus γ q_tilde = 1 ∧
    M_plus γ q_tilde > 1 ∧
    (0 < M_minus γ q_tilde ∧ M_minus γ q_tilde < 1) ∧
    (M_plus γ q_tilde - 1 / M_plus γ q_tilde) ^ 2 = 4 * K_param γ q_tilde ∧
    (M_minus γ q_tilde - 1 / M_minus γ q_tilde) ^ 2 = 4 * K_param γ q_tilde := by
  have hK : 0 < K_param γ q_tilde := K_param_pos γ q_tilde hγ hq
  have h1K : 0 < 1 + K_param γ q_tilde := by linarith
  have hprod : M_plus γ q_tilde * M_minus γ q_tilde = 1 := by
    unfold M_plus M_minus
    have hdiff : (Real.sqrt (1 + K_param γ q_tilde) + Real.sqrt (K_param γ q_tilde)) *
        (Real.sqrt (1 + K_param γ q_tilde) - Real.sqrt (K_param γ q_tilde)) =
        Real.sqrt (1 + K_param γ q_tilde) ^ 2 - Real.sqrt (K_param γ q_tilde) ^ 2 := by ring
    rw [hdiff, Real.sq_sqrt h1K.le, Real.sq_sqrt hK.le]
    ring
  have hMp_gt : M_plus γ q_tilde > 1 := by
    unfold M_plus
    have hsq1 : 1 < Real.sqrt (1 + K_param γ q_tilde) :=
      calc (1 : ℝ) = Real.sqrt 1 := Real.sqrt_one.symm
        _ < Real.sqrt (1 + K_param γ q_tilde) := Real.sqrt_lt_sqrt zero_le_one (by linarith)
    have hsqK : 0 < Real.sqrt (K_param γ q_tilde) := Real.sqrt_pos.mpr hK
    linarith
  have hMp_pos : 0 < M_plus γ q_tilde := by linarith
  have hMm_eq : M_minus γ q_tilde = 1 / M_plus γ q_tilde := by
    field_simp [hMp_pos.ne']
    linarith
  have hMm_pos : 0 < M_minus γ q_tilde := by
    rw [hMm_eq]
    positivity
  have hMm_lt : M_minus γ q_tilde < 1 := by
    rw [hMm_eq, div_lt_one hMp_pos]
    exact hMp_gt
  have hMp_eq : M_plus γ q_tilde = 1 / M_minus γ q_tilde := by
    field_simp [hMm_pos.ne']
    linarith
  have hsq_plus : (M_plus γ q_tilde - 1 / M_plus γ q_tilde) ^ 2 = 4 * K_param γ q_tilde := by
    rw [← hMm_eq]
    unfold M_plus M_minus
    have hsub : Real.sqrt (1 + K_param γ q_tilde) + Real.sqrt (K_param γ q_tilde) -
        (Real.sqrt (1 + K_param γ q_tilde) - Real.sqrt (K_param γ q_tilde)) =
        2 * Real.sqrt (K_param γ q_tilde) := by ring
    rw [hsub]
    calc (2 * Real.sqrt (K_param γ q_tilde)) ^ 2 = 4 * Real.sqrt (K_param γ q_tilde) ^ 2 := by ring
      _ = 4 * K_param γ q_tilde := by rw [Real.sq_sqrt hK.le]
  have hsq_minus : (M_minus γ q_tilde - 1 / M_minus γ q_tilde) ^ 2 = 4 * K_param γ q_tilde := by
    rw [← hMp_eq]
    have hneg : (M_minus γ q_tilde - M_plus γ q_tilde) ^ 2 =
        (M_plus γ q_tilde - M_minus γ q_tilde) ^ 2 := by ring
    rw [hneg, hMm_eq]
    exact hsq_plus
  exact ⟨hprod, hMp_gt, ⟨hMm_pos, hMm_lt⟩, hsq_plus, hsq_minus⟩

/-- Both CJ states `(Pi_CJ(M_±), V_CJ(M_±))` lie on the polytropic exothermic
Hugoniot hyperbola for `(γ, q_tilde)`. -/
theorem CJ_state_on_hugoniot (γ q_tilde M : ℝ) (hγ : γ > 1) (hM : M ≠ 0)
    (hKM : (M - 1 / M) ^ 2 = 4 * K_param γ q_tilde) :
    (Pi_CJ γ M * V_CJ γ M - 1) / (γ - 1) - q_tilde =
      (1 / 2 : ℝ) * (1 + Pi_CJ γ M) * (1 - V_CJ γ M) := by
  rw [polytropic_hugoniot_hyperbola γ (Pi_CJ γ M) (V_CJ γ M) q_tilde hγ]
  have hgp1 : γ + 1 ≠ 0 := by linarith
  have hγ0 : γ ≠ 0 := by linarith
  unfold K_param at hKM
  unfold Pi_CJ V_CJ
  have hM2_id : (M ^ 2 - 1) ^ 2 = 2 * (γ ^ 2 - 1) * q_tilde * M ^ 2 / γ := by
    have : (M - 1 / M) ^ 2 = (M ^ 2 - 1) ^ 2 / M ^ 2 := by field_simp
    rw [this] at hKM
    field_simp at hKM ⊢
    linarith
  field_simp at hM2_id ⊢
  nlinarith

/-- Exact laboratory-frame CJ particle speed symmetry:
`M_+ * (1 - V_CJ(M_+)) = -(M_- * (1 - V_CJ(M_-)))`. -/
theorem w_CJ_particle_speed_symmetry (γ q_tilde : ℝ) (hγ : γ > 1) (hq : q_tilde > 0) :
    M_plus γ q_tilde * (1 - V_CJ γ (M_plus γ q_tilde)) =
      -(M_minus γ q_tilde * (1 - V_CJ γ (M_minus γ q_tilde))) := by
  obtain ⟨hprod, hMp_gt, ⟨hMm_pos, _⟩, _, _⟩ := M_CJ_reciprocal_symmetry γ q_tilde hγ hq
  have hgp1 : γ + 1 ≠ 0 := by linarith
  have hMp_ne : M_plus γ q_tilde ≠ 0 := by linarith
  have hMm_ne : M_minus γ q_tilde ≠ 0 := hMm_pos.ne'
  have hformula : ∀ M : ℝ, M ≠ 0 → M * (1 - V_CJ γ M) = (M - 1 / M) / (γ + 1) := by
    intro M hM
    unfold V_CJ
    field_simp
    ring
  rw [hformula (M_plus γ q_tilde) hMp_ne, hformula (M_minus γ q_tilde) hMm_ne]
  have h1 : 1 / M_plus γ q_tilde = M_minus γ q_tilde := by
    field_simp
    linarith
  have h2 : 1 / M_minus γ q_tilde = M_plus γ q_tilde := by
    field_simp
    linarith
  rw [h1, h2]
  ring

/-- Classical lower bound on the Chapman–Jouguet deflagration pressure ratio:
`Pi_CJ(M_-) > 1 / (γ + 1)` for all `γ > 1, q_tilde > 0`. -/
theorem deflagration_CJ_pressure_lower_bound (γ q_tilde : ℝ) (hγ : γ > 1) (hq : q_tilde > 0) :
    Pi_CJ γ (M_minus γ q_tilde) > 1 / (γ + 1) := by
  obtain ⟨_, _, ⟨hMm_pos, _⟩, _, _⟩ := M_CJ_reciprocal_symmetry γ q_tilde hγ hq
  have hgp1 : 0 < γ + 1 := by linarith
  have hγ_pos : 0 < γ := by linarith
  unfold Pi_CJ
  rw [gt_iff_lt, div_lt_div_iff_of_pos_right hgp1]
  have : 0 < γ * M_minus γ q_tilde ^ 2 := by positivity
  linarith

/-- Ideal-gas dimensionless entropy change `Δs / c_v = log (Pi * V^γ)`. -/
noncomputable def deltaS (γ Pi V : ℝ) : ℝ := Real.log (Pi * V ^ γ)

/-! ### Auxiliary 1D monotonicity lemmas for the universal entropy ordering -/

private noncomputable def g_A (γ x : ℝ) : ℝ :=
  Real.log (γ * x ^ 2 + 2 * x + γ) - Real.log (2 * (γ + 1)) +
  (γ - 1) * Real.log x - (γ + 1) * Real.log (1 + γ * x) +
  (γ + 1) * Real.log (γ + 1)

private noncomputable def g_B (γ x : ℝ) : ℝ :=
  (γ + 1) * Real.log (1 + γ * x) - (γ + 1) * Real.log (γ + 1) -
  γ * Real.log (x ^ 2 + 2 * γ * x + 1) + γ * Real.log (2 * (γ + 1))

private noncomputable def g_AB (γ x : ℝ) : ℝ :=
  γ * Real.log (1 + x) - Real.log (1 + γ * x)

private lemma hasDerivAt_g_A (γ x : ℝ) (hγ : γ > 1) (hx : 0 < x) :
    HasDerivAt (g_A γ)
      (γ * (γ - 1) * (x - 1) ^ 2 / (x * (γ * x ^ 2 + 2 * x + γ) * (1 + γ * x))) x := by
  have hq_pos : 0 < γ * x ^ 2 + 2 * x + γ := by positivity
  have hl_pos : 0 < 1 + γ * x := by positivity
  have h1 : HasDerivAt (fun w : ℝ => γ * w ^ 2 + 2 * w + γ) (2 * γ * x + 2) x := by
    have hp := ((hasDerivAt_pow 2 x).const_mul γ).add ((hasDerivAt_id x).const_mul 2)
    have hc := hp.add_const γ
    convert hc using 1
    · ext w; simp
    · norm_num; ring
  have h2 : HasDerivAt (fun w : ℝ => Real.log (γ * w ^ 2 + 2 * w + γ))
      ((2 * γ * x + 2) / (γ * x ^ 2 + 2 * x + γ)) x :=
    h1.log hq_pos.ne'
  have h3 : HasDerivAt (fun w : ℝ => (γ - 1) * Real.log w) ((γ - 1) * x⁻¹) x :=
    (Real.hasDerivAt_log hx.ne').const_mul (γ - 1)
  have h4 : HasDerivAt (fun w : ℝ => 1 + γ * w) γ x := by
    have h := ((hasDerivAt_id x).const_mul γ).const_add 1
    convert h using 1
    · ext w; simp
    · ring
  have h5 : HasDerivAt (fun w : ℝ => (γ + 1) * Real.log (1 + γ * w))
      ((γ + 1) * (γ / (1 + γ * x))) x :=
    (h4.log hl_pos.ne').const_mul (γ + 1)
  have htot := (((h2.sub_const (Real.log (2 * (γ + 1)))).add h3).sub h5).add_const
    ((γ + 1) * Real.log (γ + 1))
  convert htot using 1
  · ext w; simp [g_A]
  · have hq_ne : γ * x ^ 2 + 2 * x + γ ≠ 0 := hq_pos.ne'
    have hl_ne : 1 + γ * x ≠ 0 := hl_pos.ne'
    have hx_ne : x ≠ 0 := hx.ne'
    field_simp
    ring

private lemma g_A_pos (γ x : ℝ) (hγ : γ > 1) (hx : 1 < x) : 0 < g_A γ x := by
  have hcont : ContinuousOn (g_A γ) (Set.Icc 1 x) := by
    intro t ht
    have ht_pos : 0 < t := lt_of_lt_of_le zero_lt_one ht.1
    exact (hasDerivAt_g_A γ t hγ ht_pos).continuousAt.continuousWithinAt
  have hderiv : ∀ t ∈ Set.Ioo 1 x,
      HasDerivAt (g_A γ)
        (γ * (γ - 1) * (t - 1) ^ 2 / (t * (γ * t ^ 2 + 2 * t + γ) * (1 + γ * t))) t := by
    intro t ht
    exact hasDerivAt_g_A γ t hγ (lt_trans zero_lt_one ht.1)
  obtain ⟨c, hc, hslope⟩ := exists_hasDerivAt_eq_slope (g_A γ) _ hx hcont hderiv
  have hc_pos : 0 < c := lt_trans zero_lt_one hc.1
  have hγ_pos : 0 < γ := by linarith
  have hgm1 : 0 < γ - 1 := by linarith
  have hcm1 : 0 < c - 1 := sub_pos.mpr hc.1
  have hderiv_pos :
      0 < γ * (γ - 1) * (c - 1) ^ 2 / (c * (γ * c ^ 2 + 2 * c + γ) * (1 + γ * c)) := by
    positivity
  have hg1 : g_A γ 1 = 0 := by
    unfold g_A
    have harg1 : γ * (1 : ℝ) ^ 2 + 2 * 1 + γ = 2 * (γ + 1) := by ring
    have harg2 : 1 + γ * (1 : ℝ) = γ + 1 := by ring
    rw [harg1, harg2, Real.log_one]
    ring
  rw [hg1, sub_zero] at hslope
  have hxm1 : 0 < x - 1 := sub_pos.mpr hx
  have hdiv_pos : 0 < g_A γ x / (x - 1) := hslope ▸ hderiv_pos
  exact (div_pos_iff_of_pos_right hxm1).mp hdiv_pos

private lemma hasDerivAt_g_B (γ x : ℝ) (hγ : γ > 1) (hx : 0 < x) :
    HasDerivAt (g_B γ)
      (-(γ * (γ - 1) * (x - 1) ^ 2) / ((1 + γ * x) * (x ^ 2 + 2 * γ * x + 1))) x := by
  have hq_pos : 0 < x ^ 2 + 2 * γ * x + 1 := by positivity
  have hl_pos : 0 < 1 + γ * x := by positivity
  have h1 : HasDerivAt (fun w : ℝ => 1 + γ * w) γ x := by
    have h := ((hasDerivAt_id x).const_mul γ).const_add 1
    convert h using 1
    · ext w; simp
    · ring
  have h2 : HasDerivAt (fun w : ℝ => (γ + 1) * Real.log (1 + γ * w))
      ((γ + 1) * (γ / (1 + γ * x))) x :=
    (h1.log hl_pos.ne').const_mul (γ + 1)
  have h3 : HasDerivAt (fun w : ℝ => w ^ 2 + 2 * γ * w + 1) (2 * x + 2 * γ) x := by
    have hp := (hasDerivAt_pow 2 x).add ((hasDerivAt_id x).const_mul (2 * γ))
    have hc := hp.add_const 1
    convert hc using 1
    · ext w; simp
    · norm_num
  have h4 : HasDerivAt (fun w : ℝ => γ * Real.log (w ^ 2 + 2 * γ * w + 1))
      (γ * ((2 * x + 2 * γ) / (x ^ 2 + 2 * γ * x + 1))) x :=
    (h3.log hq_pos.ne').const_mul γ
  have htot := (((h2.sub_const ((γ + 1) * Real.log (γ + 1))).sub h4).add_const
    (γ * Real.log (2 * (γ + 1))))
  convert htot using 1
  · ext w; simp [g_B]
  · have hq_ne : x ^ 2 + 2 * γ * x + 1 ≠ 0 := hq_pos.ne'
    have hl_ne : 1 + γ * x ≠ 0 := hl_pos.ne'
    field_simp
    ring

private lemma g_B_pos (γ x : ℝ) (hγ : γ > 1) (hx0 : 0 < x) (hx1 : x < 1) : 0 < g_B γ x := by
  have hcont : ContinuousOn (g_B γ) (Set.Icc x 1) := by
    intro t ht
    have ht_pos : 0 < t := lt_of_lt_of_le hx0 ht.1
    exact (hasDerivAt_g_B γ t hγ ht_pos).continuousAt.continuousWithinAt
  have hderiv : ∀ t ∈ Set.Ioo x 1,
      HasDerivAt (g_B γ)
        (-(γ * (γ - 1) * (t - 1) ^ 2) / ((1 + γ * t) * (t ^ 2 + 2 * γ * t + 1))) t := by
    intro t ht
    exact hasDerivAt_g_B γ t hγ (lt_trans hx0 ht.1)
  obtain ⟨c, hc, hslope⟩ := exists_hasDerivAt_eq_slope (g_B γ) _ hx1 hcont hderiv
  have hc_pos : 0 < c := lt_trans hx0 hc.1
  have hγ_pos : 0 < γ := by linarith
  have hgm1 : 0 < γ - 1 := by linarith
  have hcm1_ne : c - 1 ≠ 0 := sub_ne_zero.mpr hc.2.ne
  have hnum_pos : 0 < γ * (γ - 1) * (c - 1) ^ 2 := by positivity
  have hden_pos : 0 < (1 + γ * c) * (c ^ 2 + 2 * γ * c + 1) := by positivity
  have hderiv_neg :
      -(γ * (γ - 1) * (c - 1) ^ 2) / ((1 + γ * c) * (c ^ 2 + 2 * γ * c + 1)) < 0 :=
    div_neg_of_neg_of_pos (neg_lt_zero.mpr hnum_pos) hden_pos
  have hg1 : g_B γ 1 = 0 := by
    unfold g_B
    have harg1 : 1 + γ * (1 : ℝ) = γ + 1 := by ring
    have harg2 : (1 : ℝ) ^ 2 + 2 * γ * 1 + 1 = 2 * (γ + 1) := by ring
    rw [harg1, harg2]
    ring
  rw [hg1, zero_sub] at hslope
  have h1mx : 0 < 1 - x := sub_pos.mpr hx1
  have hdiv_neg : -g_B γ x / (1 - x) < 0 := hslope ▸ hderiv_neg
  have hneg : -g_B γ x < 0 := (div_neg_iff.mp hdiv_neg).resolve_left (by
    rintro ⟨_, hle⟩; linarith) |>.1
  linarith

private lemma hasDerivAt_g_AB (γ x : ℝ) (hγ : γ > 1) (hx : 0 ≤ x) :
    HasDerivAt (g_AB γ) (γ * (γ - 1) * x / ((1 + x) * (1 + γ * x))) x := by
  have h1x : 0 < 1 + x := by linarith
  have h1γx : 0 < 1 + γ * x := by nlinarith
  have h1 : HasDerivAt (fun w : ℝ => γ * Real.log (1 + w)) (γ * (1 / (1 + x))) x :=
    (((hasDerivAt_id x).const_add 1).log h1x.ne').const_mul γ
  have h2 : HasDerivAt (fun w : ℝ => 1 + γ * w) γ x := by
    have h := ((hasDerivAt_id x).const_mul γ).const_add 1
    convert h using 1
    · ext w; simp
    · ring
  have h3 : HasDerivAt (fun w : ℝ => Real.log (1 + γ * w)) (γ / (1 + γ * x)) x :=
    h2.log h1γx.ne'
  have htot := h1.sub h3
  convert htot using 1
  · ext w; simp [g_AB]
  · have h1x_ne : 1 + x ≠ 0 := h1x.ne'
    have h1γx_ne : 1 + γ * x ≠ 0 := h1γx.ne'
    field_simp
    ring

private lemma g_AB_pos (γ x : ℝ) (hγ : γ > 1) (hx : 0 < x) : 0 < g_AB γ x := by
  have hcont : ContinuousOn (g_AB γ) (Set.Icc 0 x) := by
    intro t ht
    exact (hasDerivAt_g_AB γ t hγ ht.1).continuousAt.continuousWithinAt
  have hderiv : ∀ t ∈ Set.Ioo 0 x,
      HasDerivAt (g_AB γ) (γ * (γ - 1) * t / ((1 + t) * (1 + γ * t))) t := by
    intro t ht
    exact hasDerivAt_g_AB γ t hγ ht.1.le
  obtain ⟨c, hc, hslope⟩ := exists_hasDerivAt_eq_slope (g_AB γ) _ hx hcont hderiv
  have hc_pos : 0 < c := hc.1
  have hγ_pos : 0 < γ := by linarith
  have hgm1 : 0 < γ - 1 := by linarith
  have hderiv_pos : 0 < γ * (γ - 1) * c / ((1 + c) * (1 + γ * c)) := by positivity
  have hg0 : g_AB γ 0 = 0 := by
    unfold g_AB
    simp
  rw [hg0, sub_zero, sub_zero] at hslope
  have hdiv_pos : 0 < g_AB γ x / x := hslope ▸ hderiv_pos
  exact (div_pos_iff_of_pos_right hx).mp hdiv_pos

private lemma deltaS_CJ_eq (γ M : ℝ) (hγ : γ > 1) (hM : 0 < M) :
    deltaS γ (Pi_CJ γ M) (V_CJ γ M) =
      (γ + 1) * Real.log (1 + γ * M ^ 2) - (γ + 1) * Real.log (γ + 1) -
      γ * Real.log (M ^ 2) := by
  have hγ_pos : 0 < γ := by linarith
  have hgp1 : 0 < γ + 1 := by linarith
  have hM2 : 0 < M ^ 2 := sq_pos_of_pos hM
  have hnum : 0 < 1 + γ * M ^ 2 := by positivity
  have hPi_pos : 0 < Pi_CJ γ M := by unfold Pi_CJ; positivity
  have hV_pos : 0 < V_CJ γ M := by unfold V_CJ; positivity
  have hVrpow_pos : 0 < (V_CJ γ M) ^ γ := Real.rpow_pos_of_pos hV_pos γ
  unfold deltaS
  rw [Real.log_mul hPi_pos.ne' hVrpow_pos.ne', Real.log_rpow hV_pos]
  unfold Pi_CJ V_CJ
  rw [Real.log_div hnum.ne' hgp1.ne',
      Real.log_div hnum.ne' (mul_pos hgp1 hM2).ne',
      Real.log_mul hgp1.ne' hM2.ne']
  ring

/-- Strict universal entropy ordering across all exothermic polytropic gases
(`γ > 1, q_tilde > 0`):
`Δs(J_+) < Δs(A) < Δs(B) < Δs(J_-)`,
where `J_+` is upper CJ detonation, `A` is isochoric explosion, `B` is isobaric
burning, and `J_-` is lower CJ deflagration. -/
theorem universal_entropy_ordering (γ q_tilde : ℝ) (hγ : γ > 1) (hq : q_tilde > 0) :
    deltaS γ (Pi_CJ γ (M_plus γ q_tilde)) (V_CJ γ (M_plus γ q_tilde)) <
      deltaS γ (Pi_A γ q_tilde) 1 ∧
    deltaS γ (Pi_A γ q_tilde) 1 < deltaS γ 1 (V_B γ q_tilde) ∧
    deltaS γ 1 (V_B γ q_tilde) <
      deltaS γ (Pi_CJ γ (M_minus γ q_tilde)) (V_CJ γ (M_minus γ q_tilde)) := by
  obtain ⟨_, hMp_gt, ⟨hMm_pos, hMm_lt⟩, hsq_p, hsq_m⟩ :=
    M_CJ_reciprocal_symmetry γ q_tilde hγ hq
  have hγ_pos : 0 < γ := by linarith
  have hgm1 : 0 < γ - 1 := by linarith
  have hgp1 : 0 < γ + 1 := by linarith
  have hMp_pos : 0 < M_plus γ q_tilde := by linarith
  -- Step 1: Δs(J_+) < Δs(A)
  have h1 : deltaS γ (Pi_CJ γ (M_plus γ q_tilde)) (V_CJ γ (M_plus γ q_tilde)) <
      deltaS γ (Pi_A γ q_tilde) 1 := by
    set x := M_plus γ q_tilde ^ 2 with hx_def
    have hx_gt : 1 < x := by nlinarith
    have hx_pos : 0 < x := by linarith
    have hPiA_eq : Pi_A γ q_tilde = (γ * x ^ 2 + 2 * x + γ) / (2 * (γ + 1) * x) := by
      unfold Pi_A
      unfold K_param at hsq_p
      have hM_ne : M_plus γ q_tilde ≠ 0 := hMp_pos.ne'
      have hgm1_ne : γ - 1 ≠ 0 := hgm1.ne'
      have hgp1_ne : γ + 1 ≠ 0 := hgp1.ne'
      have hγ_ne : γ ≠ 0 := hγ_pos.ne'
      rw [hx_def]
      field_simp at hsq_p ⊢
      nlinarith
    have hΔA : deltaS γ (Pi_A γ q_tilde) 1 =
        Real.log (γ * x ^ 2 + 2 * x + γ) - Real.log (2 * (γ + 1)) - Real.log x := by
      unfold deltaS
      rw [Real.one_rpow, mul_one, hPiA_eq]
      have hnum_pos : 0 < γ * x ^ 2 + 2 * x + γ := by positivity
      have hden1_pos : 0 < 2 * (γ + 1) := by positivity
      rw [Real.log_div hnum_pos.ne' (mul_pos hden1_pos hx_pos).ne',
          Real.log_mul hden1_pos.ne' hx_pos.ne']
      ring
    have hΔJp := deltaS_CJ_eq γ (M_plus γ q_tilde) hγ hMp_pos
    rw [← hx_def] at hΔJp
    have hdiff : deltaS γ (Pi_A γ q_tilde) 1 -
        deltaS γ (Pi_CJ γ (M_plus γ q_tilde)) (V_CJ γ (M_plus γ q_tilde)) = g_A γ x := by
      rw [hΔA, hΔJp]
      unfold g_A
      ring
    linarith [g_A_pos γ x hγ hx_gt]
  -- Step 2: Δs(A) < Δs(B)
  have h2 : deltaS γ (Pi_A γ q_tilde) 1 < deltaS γ 1 (V_B γ q_tilde) := by
    set t := ((γ - 1) / γ) * q_tilde with ht_def
    have ht_pos : 0 < t := by positivity
    have hVB_eq : V_B γ q_tilde = 1 + t := rfl
    have hPiA_eq : Pi_A γ q_tilde = 1 + γ * t := by
      unfold Pi_A
      rw [ht_def]
      have hγ_ne : γ ≠ 0 := hγ_pos.ne'
      field_simp
    have hVB_pos : 0 < V_B γ q_tilde := by rw [hVB_eq]; linarith
    have hΔB : deltaS γ 1 (V_B γ q_tilde) = γ * Real.log (1 + t) := by
      unfold deltaS
      rw [one_mul, Real.log_rpow hVB_pos, hVB_eq]
    have hΔA : deltaS γ (Pi_A γ q_tilde) 1 = Real.log (1 + γ * t) := by
      unfold deltaS
      rw [Real.one_rpow, mul_one, hPiA_eq]
    have hdiff : deltaS γ 1 (V_B γ q_tilde) - deltaS γ (Pi_A γ q_tilde) 1 = g_AB γ t := by
      rw [hΔB, hΔA]
      rfl
    linarith [g_AB_pos γ t hγ ht_pos]
  -- Step 3: Δs(B) < Δs(J_-)
  have h3 : deltaS γ 1 (V_B γ q_tilde) <
      deltaS γ (Pi_CJ γ (M_minus γ q_tilde)) (V_CJ γ (M_minus γ q_tilde)) := by
    set x := M_minus γ q_tilde ^ 2 with hx_def
    have hx_pos : 0 < x := sq_pos_of_pos hMm_pos
    have hx_lt : x < 1 := by nlinarith
    have hVB_eq : V_B γ q_tilde = (x ^ 2 + 2 * γ * x + 1) / (2 * (γ + 1) * x) := by
      unfold V_B
      unfold K_param at hsq_m
      have hM_ne : M_minus γ q_tilde ≠ 0 := hMm_pos.ne'
      have hgm1_ne : γ - 1 ≠ 0 := hgm1.ne'
      have hgp1_ne : γ + 1 ≠ 0 := hgp1.ne'
      have hγ_ne : γ ≠ 0 := hγ_pos.ne'
      rw [hx_def]
      field_simp at hsq_m ⊢
      nlinarith
    have hVB_pos : 0 < V_B γ q_tilde := by
      unfold V_B
      positivity
    have hΔB : deltaS γ 1 (V_B γ q_tilde) =
        γ * (Real.log (x ^ 2 + 2 * γ * x + 1) - Real.log (2 * (γ + 1)) - Real.log x) := by
      unfold deltaS
      rw [one_mul, Real.log_rpow hVB_pos, hVB_eq]
      have hnum_pos : 0 < x ^ 2 + 2 * γ * x + 1 := by positivity
      have hden1_pos : 0 < 2 * (γ + 1) := by positivity
      rw [Real.log_div hnum_pos.ne' (mul_pos hden1_pos hx_pos).ne',
          Real.log_mul hden1_pos.ne' hx_pos.ne']
      ring
    have hΔJm := deltaS_CJ_eq γ (M_minus γ q_tilde) hγ hMm_pos
    rw [← hx_def] at hΔJm
    have hdiff : deltaS γ (Pi_CJ γ (M_minus γ q_tilde)) (V_CJ γ (M_minus γ q_tilde)) -
        deltaS γ 1 (V_B γ q_tilde) = g_B γ x := by
      rw [hΔJm, hΔB]
      unfold g_B
      ring
    linarith [g_B_pos γ x hγ hx_pos hx_lt]
  exact ⟨h1, h2, h3⟩

/-! ## Section 5: General-EOS Chapman–Jouguet Differential Theorems -/

/-- General-EOS first-derivative Hugoniot identity (Eq. 3.1 of `theory.md`)
derived directly via `HasDerivAt` from the Hugoniot jump relation and the
chemical-equilibrium Gibbs relation `T * s'(v) = e'(v) + p(v)`. -/
theorem general_eos_cj_first_deriv
    (e p s : ℝ → ℝ) (v v1 p1 e1 T e' p' s' : ℝ)
    (hv_ne : v ≠ v1)
    (hHug : ∀ᶠ w in 𝓝 v, e w - e1 = (1 / 2 : ℝ) * (p1 + p w) * (v1 - w))
    (he : HasDerivAt e e' v)
    (hp : HasDerivAt p p' v)
    (_hs : HasDerivAt s s' v)
    (hGibbs : T * s' = e' + p v * 1) :
    T * s' = (1 / 2 : ℝ) * (v1 - v) * (p' - (p v - p1) / (v - v1)) := by
  have hLHS : HasDerivAt (fun w => e w - e1) e' v := he.sub_const e1
  have hRHS : HasDerivAt (fun w => (1 / 2 : ℝ) * (p1 + p w) * (v1 - w))
      (((1 / 2 : ℝ) * p') * (v1 - v) + ((1 / 2 : ℝ) * (p1 + p v)) * (-1)) v := by
    have h1 : HasDerivAt (fun w => (1 / 2 : ℝ) * (p1 + p w)) ((1 / 2 : ℝ) * p') v :=
      (hp.const_add p1).const_mul (1 / 2 : ℝ)
    have h2 : HasDerivAt (fun w => v1 - w) (-1) v := by
      have h := (hasDerivAt_id v).const_sub v1
      convert h using 1
      ext w; simp
    exact h1.mul h2
  have he' : e' = ((1 / 2 : ℝ) * p') * (v1 - v) + ((1 / 2 : ℝ) * (p1 + p v)) * (-1) :=
    hLHS.unique (hRHS.congr_of_eventuallyEq hHug)
  have hv_sub_ne : v - v1 ≠ 0 := sub_ne_zero.mpr hv_ne
  rw [hGibbs, he']
  field_simp
  ring

/-- Tangency equivalence at any non-initial equilibrium Hugoniot point with
`T ≠ 0` and `v ≠ v1`: the Rayleigh line is tangent to the Hugoniot curve
iff the equilibrium entropy is stationary (`s'(v) = 0`). -/
theorem general_eos_cj_tangency_iff
    (e p s : ℝ → ℝ) (v v1 p1 e1 T e' p' s' : ℝ)
    (hv_ne : v ≠ v1) (hT : T ≠ 0)
    (hHug : ∀ᶠ w in 𝓝 v, e w - e1 = (1 / 2 : ℝ) * (p1 + p w) * (v1 - w))
    (he : HasDerivAt e e' v)
    (hp : HasDerivAt p p' v)
    (hs : HasDerivAt s s' v)
    (hGibbs : T * s' = e' + p v * 1) :
    p' = (p v - p1) / (v - v1) ↔ s' = 0 := by
  have hEq := general_eos_cj_first_deriv e p s v v1 p1 e1 T e' p' s'
    hv_ne hHug he hp hs hGibbs
  have hv1_sub_ne : v1 - v ≠ 0 := sub_ne_zero.mpr hv_ne.symm
  constructor
  · intro htan
    rw [htan, sub_self, mul_zero] at hEq
    exact (mul_eq_zero.mp hEq).resolve_left hT
  · intro hs0
    rw [hs0, mul_zero] at hEq
    have hcoeff_ne : (1 / 2 : ℝ) * (v1 - v) ≠ 0 :=
      mul_ne_zero (by norm_num) hv1_sub_ne
    have hdiff0 : p' - (p v - p1) / (v - v1) = 0 :=
      (mul_eq_zero.mp hEq.symm).resolve_left hcoeff_ne
    linarith

/-- Exact general-EOS entropy–Mach identity (Eq. 3.3 of `theory.md`) valid at
every point of the equilibrium Hugoniot curve, together with the sonic
consequence `s' = 0 → M^2 = 1`. -/
theorem general_eos_entropy_mach_identity
    (e p s : ℝ → ℝ) (v v1 p1 e1 T e' p' s' p_v_s Γ c u : ℝ)
    (hv_ne : v ≠ v1) (hv0 : v ≠ 0) (hc0 : c ≠ 0)
    (hHug : ∀ᶠ w in 𝓝 v, e w - e1 = (1 / 2 : ℝ) * (p1 + p w) * (v1 - w))
    (he : HasDerivAt e e' v)
    (hp : HasDerivAt p p' v)
    (hs : HasDerivAt s s' v)
    (hGibbs : T * s' = e' + p v * 1)
    (hThermo : p' = p_v_s + (Γ * T / v) * s')
    (hSound : p_v_s = -(c ^ 2) / v ^ 2)
    (hRayleigh : (p v - p1) / (v - v1) = -(u ^ 2) / v ^ 2) :
    T * (1 - (Γ / 2) * (v1 / v - 1)) * s' =
      (c ^ 2 / (2 * v ^ 2)) * (v1 - v) * ((u / c) ^ 2 - 1) ∧
    (s' = 0 → (u / c) ^ 2 = 1) := by
  have hEq31 := general_eos_cj_first_deriv e p s v v1 p1 e1 T e' p' s'
    hv_ne hHug he hp hs hGibbs
  rw [hThermo, hSound, hRayleigh] at hEq31
  have hId : T * (1 - (Γ / 2) * (v1 / v - 1)) * s' =
      (c ^ 2 / (2 * v ^ 2)) * (v1 - v) * ((u / c) ^ 2 - 1) := by
    field_simp at hEq31 ⊢
    linarith
  refine ⟨hId, ?_⟩
  intro hs0
  rw [hs0, mul_zero] at hId
  have hc2_pos : 0 < c ^ 2 / (2 * v ^ 2) := by positivity
  have hv1_ne : v1 - v ≠ 0 := sub_ne_zero.mpr hv_ne.symm
  have hfac_ne : c ^ 2 / (2 * v ^ 2) * (v1 - v) ≠ 0 :=
    mul_ne_zero hc2_pos.ne' hv1_ne
  have hM0 : (u / c) ^ 2 - 1 = 0 :=
    (mul_eq_zero.mp hId.symm).resolve_left hfac_ne
  linarith

/-- The derivative of the Rayleigh secant slope `(p(w) - p1) / (w - v1)` along
the Hugoniot curve vanishes identically at any tangency point. -/
theorem secant_slope_deriv_zero_at_tangency
    (p : ℝ → ℝ) (v v1 p1 p' : ℝ)
    (hv_ne : v ≠ v1)
    (hp : HasDerivAt p p' v)
    (htan : p' = (p v - p1) / (v - v1)) :
    HasDerivAt (fun w => (p w - p1) / (w - v1)) 0 v := by
  have hv_sub_ne : v - v1 ≠ 0 := sub_ne_zero.mpr hv_ne
  have hq := (hp.sub_const p1).div ((hasDerivAt_id v).sub_const v1) hv_sub_ne
  convert hq using 1
  · ext w; simp
  · dsimp only [id_eq]
    rw [htan]
    field_simp
    ring

/-- Neighborhood version of `general_eos_cj_first_deriv`: if the Hugoniot
relation, differentiability of `e, p, s`, and equilibrium Gibbs hold in a
neighborhood of `v ≠ v1`, then Eq. (3.1) holds in a neighborhood of `v`. -/
theorem general_eos_cj_first_deriv_eventually
    (e p s Tfun e'fun p'fun s'fun : ℝ → ℝ) (v v1 p1 e1 : ℝ)
    (hv_ne : v ≠ v1)
    (hHug : ∀ᶠ w in 𝓝 v, e w - e1 = (1 / 2 : ℝ) * (p1 + p w) * (v1 - w))
    (he : ∀ᶠ w in 𝓝 v, HasDerivAt e (e'fun w) w)
    (hp : ∀ᶠ w in 𝓝 v, HasDerivAt p (p'fun w) w)
    (hs : ∀ᶠ w in 𝓝 v, HasDerivAt s (s'fun w) w)
    (hGibbs : ∀ᶠ w in 𝓝 v, Tfun w * s'fun w = e'fun w + p w * 1) :
    ∀ᶠ w in 𝓝 v,
      Tfun w * s'fun w = (1 / 2 : ℝ) * (v1 - w) * (p'fun w - (p w - p1) / (w - v1)) := by
  have hne : ∀ᶠ w in 𝓝 v, w ≠ v1 := isOpen_ne.mem_nhds hv_ne
  filter_upwards [hne, hHug.eventually_nhds, he, hp, hs, hGibbs] with
    w hw_ne hwHug hwe hwp hws hwGibbs
  exact general_eos_cj_first_deriv e p s w v1 p1 e1 (Tfun w) (e'fun w) (p'fun w) (s'fun w)
    hw_ne hwHug hwe hwp hws hwGibbs

/-- Exact second-derivative theorem at a Chapman–Jouguet point (Eq. 3.4 of
`theory.md`), derived directly via `HasDerivAt` differentiation of Eqs. (3.1)
and (3.2) along the equilibrium Hugoniot curve, without assuming `T` or `Γ`
is constant along the curve. The hypothesis `hpvs` captures the chain rule
`d/dv[(∂p/∂v)_s(v, s(v))] = p_vv_s + p_vs * s'(v)`, whose mixed-partial term
vanishes identically at CJ (`s'(v) = 0`). -/
theorem general_eos_cj_second_deriv
    (Tfun p p'fun s'fun p_v_s_fun g_fun : ℝ → ℝ)
    (v v1 p1 T' p'' s'' p_vv_s p_vs g' Γ : ℝ)
    (hv_ne : v ≠ v1) (hv0 : v ≠ 0)
    (hEq31 : ∀ᶠ w in 𝓝 v,
      Tfun w * s'fun w = (1 / 2 : ℝ) * (v1 - w) * (p'fun w - (p w - p1) / (w - v1)))
    (hEq32 : ∀ᶠ w in 𝓝 v,
      p'fun w = p_v_s_fun w + g_fun w * s'fun w)
    (hT : HasDerivAt Tfun T' v)
    (hp : HasDerivAt p (p'fun v) v)
    (hp' : HasDerivAt p'fun p'' v)
    (hs' : HasDerivAt s'fun s'' v)
    (hpvs : HasDerivAt p_v_s_fun (p_vv_s + p_vs * s'fun v) v)
    (hg : HasDerivAt g_fun g' v)
    (hg_val : g_fun v = Γ * Tfun v / v)
    (hs'_zero : s'fun v = 0) :
    Tfun v * (1 - (Γ / 2) * (v1 / v - 1)) * s'' =
      (1 / 2 : ℝ) * (v1 - v) * p_vv_s := by
  have hv1_ne : v1 - v ≠ 0 := sub_ne_zero.mpr hv_ne.symm
  -- Tangency follows from Eq. (3.1) evaluated at v and s'(v) = 0
  have hEq31_at_v : Tfun v * s'fun v =
      (1 / 2 : ℝ) * (v1 - v) * (p'fun v - (p v - p1) / (v - v1)) :=
    hEq31.self_of_nhds
  have htan : p'fun v = (p v - p1) / (v - v1) := by
    rw [hs'_zero, mul_zero] at hEq31_at_v
    have hcoeff_ne : (1 / 2 : ℝ) * (v1 - v) ≠ 0 :=
      mul_ne_zero (by norm_num) hv1_ne
    have h0 : p'fun v - (p v - p1) / (v - v1) = 0 :=
      (mul_eq_zero.mp hEq31_at_v.symm).resolve_left hcoeff_ne
    linarith
  -- Differentiate LHS of Eq. (3.1) at v
  have hLHS : HasDerivAt (fun w => Tfun w * s'fun w) (Tfun v * s'') v := by
    have h := hT.mul hs'
    convert h using 1
    rw [hs'_zero]
    ring
  -- Differentiate RHS of Eq. (3.1) at v using zero secant-slope derivative
  have hsec := secant_slope_deriv_zero_at_tangency p v v1 p1 (p'fun v) hv_ne hp htan
  have hRHS : HasDerivAt
      (fun w => (1 / 2 : ℝ) * (v1 - w) * (p'fun w - (p w - p1) / (w - v1)))
      ((1 / 2 : ℝ) * (v1 - v) * p'') v := by
    have hf1 : HasDerivAt (fun w => (1 / 2 : ℝ) * (v1 - w)) (-(1 / 2 : ℝ)) v := by
      have h := ((hasDerivAt_id v).const_sub v1).const_mul (1 / 2 : ℝ)
      convert h using 1
      · ext w; simp
      · ring
    have hf2 : HasDerivAt (fun w => p'fun w - (p w - p1) / (w - v1)) p'' v := by
      have h := hp'.sub hsec
      convert h using 1
      ring
    have hmul := hf1.mul hf2
    convert hmul using 1
    rw [htan]
    ring
  have hTs'' : Tfun v * s'' = (1 / 2 : ℝ) * (v1 - v) * p'' :=
    hLHS.unique (hRHS.congr_of_eventuallyEq hEq31)
  -- Differentiate Eq. (3.2) at v (both p_vs * s'(v) and g' * s'(v) vanish at CJ)
  have hp''_deriv : HasDerivAt (fun w => p_v_s_fun w + g_fun w * s'fun w)
      (p_vv_s + (Γ * Tfun v / v) * s'') v := by
    have hprod := hg.mul hs'
    have hsum := hpvs.add hprod
    convert hsum using 1
    rw [hs'_zero, hg_val]
    ring
  have hp''_eq : p'' = p_vv_s + (Γ * Tfun v / v) * s'' :=
    hp'.unique (hp''_deriv.congr_of_eventuallyEq hEq32)
  rw [hp''_eq] at hTs''
  field_simp at hTs'' ⊢
  linarith

/-- Combined general-EOS Chapman–Jouguet sonic and second-derivative theorem
derived end-to-end from the Hugoniot curve, equilibrium Gibbs relation, and
`HasDerivAt` thermodynamic identities:
1. General entropy–Mach identity and sonic condition `s'(v) = 0 → (u/c)^2 = 1`.
2. Exact CJ second-derivative identity
   `T * (1 - (Γ / 2) * (v1 / v - 1)) * s'' = (1 / 2) * (v1 - v) * p_vv_s`.
3. Under normal thermodynamics (`T > 0`, `1 - (Γ/2)*(v1/v - 1) > 0`, convex
   isentrope `p_vv_s > 0`), upper CJ (`v < v1`) is a strict entropy minimum
   (`s'' > 0`) and lower CJ (`v > v1`) is a strict entropy maximum (`s'' < 0`). -/
theorem general_eos_cj_sonic_and_second_deriv
    (e p s Tfun e'fun p'fun s'fun p_v_s_fun g_fun : ℝ → ℝ)
    (v v1 p1 e1 T' p'' s'' p_vv_s p_vs g' Γ c u : ℝ)
    (hv_ne : v ≠ v1) (hv0 : v ≠ 0) (hc0 : c ≠ 0)
    (hTv_pos : 0 < Tfun v)
    (hBr_pos : 0 < 1 - (Γ / 2) * (v1 / v - 1))
    (hConv : 0 < p_vv_s)
    (hHug : ∀ᶠ w in 𝓝 v, e w - e1 = (1 / 2 : ℝ) * (p1 + p w) * (v1 - w))
    (he : ∀ᶠ w in 𝓝 v, HasDerivAt e (e'fun w) w)
    (hp : ∀ᶠ w in 𝓝 v, HasDerivAt p (p'fun w) w)
    (hs : ∀ᶠ w in 𝓝 v, HasDerivAt s (s'fun w) w)
    (hGibbs : ∀ᶠ w in 𝓝 v, Tfun w * s'fun w = e'fun w + p w * 1)
    (hEq32 : ∀ᶠ w in 𝓝 v,
      p'fun w = p_v_s_fun w + g_fun w * s'fun w)
    (hT : HasDerivAt Tfun T' v)
    (hp' : HasDerivAt p'fun p'' v)
    (hs' : HasDerivAt s'fun s'' v)
    (hpvs : HasDerivAt p_v_s_fun (p_vv_s + p_vs * s'fun v) v)
    (hg : HasDerivAt g_fun g' v)
    (hg_val : g_fun v = Γ * Tfun v / v)
    (hSound : p_v_s_fun v = -(c ^ 2) / v ^ 2)
    (hRayleigh : (p v - p1) / (v - v1) = -(u ^ 2) / v ^ 2) :
    (Tfun v * (1 - (Γ / 2) * (v1 / v - 1)) * s'fun v =
      (c ^ 2 / (2 * v ^ 2)) * (v1 - v) * ((u / c) ^ 2 - 1)) ∧
    (s'fun v = 0 →
      (u / c) ^ 2 = 1 ∧
      Tfun v * (1 - (Γ / 2) * (v1 / v - 1)) * s'' = (1 / 2 : ℝ) * (v1 - v) * p_vv_s ∧
      (v < v1 → 0 < s'') ∧
      (v > v1 → s'' < 0)) := by
  have hEq31 := general_eos_cj_first_deriv_eventually e p s Tfun e'fun p'fun s'fun
    v v1 p1 e1 hv_ne hHug he hp hs hGibbs
  have hThermo_v : p'fun v = p_v_s_fun v + (Γ * Tfun v / v) * s'fun v := by
    have h := hEq32.self_of_nhds
    rw [hg_val] at h
    exact h
  obtain ⟨hEM, hSonic⟩ := general_eos_entropy_mach_identity e p s v v1 p1 e1
    (Tfun v) (e'fun v) (p'fun v) (s'fun v) (p_v_s_fun v) Γ c u
    hv_ne hv0 hc0 hHug he.self_of_nhds hp.self_of_nhds hs.self_of_nhds
    hGibbs.self_of_nhds hThermo_v hSound hRayleigh
  refine ⟨hEM, ?_⟩
  intro hs0
  have hM1 : (u / c) ^ 2 = 1 := hSonic hs0
  have h2nd := general_eos_cj_second_deriv Tfun p p'fun s'fun p_v_s_fun g_fun
    v v1 p1 T' p'' s'' p_vv_s p_vs g' Γ hv_ne hv0
    hEq31 hEq32 hT hp.self_of_nhds hp' hs' hpvs hg hg_val hs0
  have hcoeff_pos : 0 < Tfun v * (1 - (Γ / 2) * (v1 / v - 1)) :=
    mul_pos hTv_pos hBr_pos
  have hUpper : v < v1 → 0 < s'' := by
    intro hlt
    have hrhs_pos : 0 < (1 / 2 : ℝ) * (v1 - v) * p_vv_s := by
      have : 0 < v1 - v := sub_pos.mpr hlt
      positivity
    have hprod_pos : 0 < Tfun v * (1 - (Γ / 2) * (v1 / v - 1)) * s'' := by
      rw [h2nd]; exact hrhs_pos
    exact (mul_pos_iff_of_pos_left hcoeff_pos).mp hprod_pos
  have hLower : v > v1 → s'' < 0 := by
    intro hgt
    have hv_neg : v1 - v < 0 := sub_neg.mpr hgt
    have hrhs_neg : (1 / 2 : ℝ) * (v1 - v) * p_vv_s < 0 := by nlinarith
    have hprod_neg : Tfun v * (1 - (Γ / 2) * (v1 / v - 1)) * s'' < 0 := by
      rw [h2nd]; exact hrhs_neg
    exact (mul_neg_iff.mp hprod_neg).resolve_right (by rintro ⟨hlt, _⟩; linarith) |>.2
  exact ⟨hM1, h2nd, hUpper, hLower⟩

/-- Polytropic positivity of the Grüneisen denominator bracket
`1 - ((γ - 1) / 2) * (v1 / v - 1) > 0` across the entire physical Hugoniot
compression range `v / v1 > (γ - 1) / (γ + 1)`. -/
theorem polytropic_gruneisen_bracket_pos
    (γ v v1 : ℝ) (hγ : γ > 1) (hv : 0 < v) (hv1 : 0 < v1)
    (hcomp : v / v1 > (γ - 1) / (γ + 1)) :
    0 < 1 - ((γ - 1) / 2) * (v1 / v - 1) := by
  have hgp1 : 0 < γ + 1 := by linarith
  have hgm1 : 0 < γ - 1 := by linarith
  have hcross : (γ - 1) * v1 < (γ + 1) * v := by
    have h := (div_lt_div_iff₀ hgp1 hv1).mp hcomp
    linarith
  have hrat : v1 / v - 1 < 2 / (γ - 1) := by
    rw [sub_lt_iff_lt_add, div_lt_iff₀ hv]
    have : (2 / (γ - 1) + 1) * v = (γ + 1) * v / (γ - 1) := by
      field_simp
      ring
    rw [this, lt_div_iff₀ hgm1]
    linarith
  have hmul : ((γ - 1) / 2) * (v1 / v - 1) < 1 := by
    have h1 : ((γ - 1) / 2) * (v1 / v - 1) < ((γ - 1) / 2) * (2 / (γ - 1)) :=
      mul_lt_mul_of_pos_left hrat (by positivity)
    have h2 : ((γ - 1) / 2) * (2 / (γ - 1)) = 1 := by field_simp
    linarith
  linarith

/-- Classification of the four Hugoniot sub-branches (strong/weak detonation,
weak/strong deflagration) from the general entropy–Mach identity (Eq. 3.3). -/
theorem general_eos_subbranch_mach_classification
    (T Γ v v1 s' c u : ℝ)
    (hT : 0 < T) (hBr : 0 < 1 - (Γ / 2) * (v1 / v - 1))
    (hv : 0 < v) (hc : 0 < c)
    (hEM : T * (1 - (Γ / 2) * (v1 / v - 1)) * s' =
      (c ^ 2 / (2 * v ^ 2)) * (v1 - v) * ((u / c) ^ 2 - 1)) :
    (v < v1 → s' < 0 → (u / c) ^ 2 < 1) ∧
    (v < v1 → 0 < s' → 1 < (u / c) ^ 2) ∧
    (v1 < v → 0 < s' → (u / c) ^ 2 < 1) ∧
    (v1 < v → s' < 0 → 1 < (u / c) ^ 2) := by
  have hL : 0 < T * (1 - (Γ / 2) * (v1 / v - 1)) := mul_pos hT hBr
  have hR : 0 < c ^ 2 / (2 * v ^ 2) := by positivity
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro hvlt hsneg
    have h1 : (c ^ 2 / (2 * v ^ 2)) * (v1 - v) * ((u / c) ^ 2 - 1) < 0 := by nlinarith
    have h2 : 0 < (c ^ 2 / (2 * v ^ 2)) * (v1 - v) := mul_pos hR (sub_pos.mpr hvlt)
    nlinarith
  · intro hvlt hspos
    have h1 : 0 < (c ^ 2 / (2 * v ^ 2)) * (v1 - v) * ((u / c) ^ 2 - 1) := by nlinarith
    have h2 : 0 < (c ^ 2 / (2 * v ^ 2)) * (v1 - v) := mul_pos hR (sub_pos.mpr hvlt)
    nlinarith
  · intro hvgt hspos
    have h1 : 0 < (c ^ 2 / (2 * v ^ 2)) * (v1 - v) * ((u / c) ^ 2 - 1) := by nlinarith
    have h2 : (c ^ 2 / (2 * v ^ 2)) * (v1 - v) < 0 := mul_neg_of_pos_of_neg hR (sub_neg.mpr hvgt)
    nlinarith
  · intro hvgt hsneg
    have h1 : (c ^ 2 / (2 * v ^ 2)) * (v1 - v) * ((u / c) ^ 2 - 1) < 0 := by nlinarith
    have h2 : (c ^ 2 / (2 * v ^ 2)) * (v1 - v) < 0 := mul_neg_of_pos_of_neg hR (sub_neg.mpr hvgt)
    nlinarith

end

end ZndDetonation.RankineHugoniotCJ
