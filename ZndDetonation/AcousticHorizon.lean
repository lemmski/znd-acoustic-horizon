module

public import Mathlib.Analysis.SpecialFunctions.Pow.Real
public import Mathlib.Analysis.SpecialFunctions.Log.Basic
public import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
public import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.SpecialFunctions.Pow.Continuity
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity

/-!
# Acoustic Horizon Theory of 1D and Quasi-1D ZND Detonations

Formalization of Theorems 1, 2, and 3 from `docs/novel_observation.md` (Sections 2, 3.1, 3.2, 3.4b):

1. **Theorem 1 — General-EOS Square-Root Law near the CJ Horizon (Eqs. 1–3):**
   - Exact ideal-gas sonic parameter `η(λ)` and its square-root limit (`ideal_gas_eta_exact`,
     `ideal_gas_eta_sqrt_asymptotic`).
   - Rayleigh-line isentropic tangency derivative `(∂η/∂v)|_{Rayleigh,CJ} = -2 G_CJ / v_CJ`
     (`rayleigh_eta_deriv_at_cj`, `rayleigh_eta_deriv_tendsto`).
   - General-EOS differential derivation `d(η²)/dλ → -4 G_CJ σ_CJ` (`general_eos_eta_sq_deriv`)
     and universal square-root laws for `η²/(1-λ)`, `η/√(1-λ)`, and `(c - u)/√(1-λ)`
     (`general_eos_sqrt_law`).

2. **Theorem 2 — Acoustic-Horizon Trichotomy & Critical Reaction Order `ν_c = 1/2` (Eqs. 4–5):**
   - Exact chain-rule cancellation of `c_CJ` in surface gravity (`surface_gravity_c_cancellation`)
     and trichotomy of `κ(δ)` around `ν_c = 1/2` (`surface_gravity_trichotomy`).
   - Reaction-zone length integral trichotomy around `ν = 1` (`reaction_length_trichotomy`).
   - Acoustic return-time integral trichotomy around `ν_c = 1/2` (`acoustic_return_time_trichotomy`).
   - Finite-length extremal window `1/2 < ν < 1` and shrinking-sphere `ν = 2/3`
     (`finite_length_extremal_window`, `shrinking_sphere_finite_length_extremal`).
   - Explicit Peano non-uniqueness & finite-time acoustic escape for `ν = 0`
     (`peano_nonuniqueness_nu_zero`).

3. **Theorem 3 — Spontaneous Extremality Breaking by Wavefront Curvature `K > 0` (Eq. 16):**
   - Saddle-balance existence (`curved_saddle_balance_exists`) and exact algebraic derivation of
     `κ_*(K) ∝ K^(1 - 1/(2ν))` (`curved_surface_gravity_exact_formula`).
   - Exponent specializations `β_K(1/2) = 0` (exact planar recovery), `β_K(2/3) = 1/4`,
     `β_K(1) = 1/2`, `β_K(2) = 3/4`, strict sublinearity `0 < β_K(ν) < 1`, and spontaneous
     non-analytic breaking of extremality (`beta_K_specializations`, `kappa_curved_nu_half_planar`,
     `spontaneous_extremality_breaking`).
-/

namespace ZndDetonation.AcousticHorizon

open Filter Topology Set intervalIntegral

@[expose] public section

/-! ### Section 1: Theorem 1 — General-EOS Square-Root Law near the CJ Horizon -/

/-- Dimensionless Chapman–Jouguet pressure ratio `Π_CJ = p_CJ / p_1 = (1 + γ M²)/(γ + 1)`. -/
noncomputable def Pi_CJ (γ M : ℝ) : ℝ :=
  (1 + γ * M ^ 2) / (γ + 1)

/-- Thompson's fundamental gasdynamic derivative for a polytropic ideal gas: `G = (γ + 1)/2`. -/
noncomputable def G_ideal (γ : ℝ) : ℝ :=
  (γ + 1) / 2

/-- Dimensionless CJ thermicity coefficient for a polytropic ideal gas:
    `σ_CJ = (M² - 1)² / (2 (γ + 1) Π_CJ²)`. -/
noncomputable def sigma_ideal (γ M : ℝ) : ℝ :=
  (M ^ 2 - 1) ^ 2 / (2 * (γ + 1) * (Pi_CJ γ M) ^ 2)

/-- Exact global ZND sonic parameter `η(λ) = 1 - M_loc(λ)²` for a polytropic ideal gas. -/
noncomputable def eta_ideal (γ M lam : ℝ) : ℝ :=
  (M ^ 2 - 1) * Real.sqrt (1 - lam) /
    (Pi_CJ γ M + (γ / (γ + 1)) * (M ^ 2 - 1) * Real.sqrt (1 - lam))

lemma Pi_CJ_pos {γ M : ℝ} (hγ : 1 < γ) (hM : 1 < M) : 0 < Pi_CJ γ M := by
  unfold Pi_CJ
  have h1 : 0 < γ + 1 := by linarith
  have h2 : 0 < 1 + γ * M ^ 2 := by positivity
  exact div_pos h2 h1

lemma G_ideal_pos {γ : ℝ} (hγ : 1 < γ) : 0 < G_ideal γ := by
  unfold G_ideal
  linarith

lemma sigma_ideal_pos {γ M : ℝ} (hγ : 1 < γ) (hM : 1 < M) : 0 < sigma_ideal γ M := by
  unfold sigma_ideal
  have hM2 : 0 < M ^ 2 - 1 := by nlinarith
  have hγ1 : 0 < γ + 1 := by linarith
  have hPi : 0 < Pi_CJ γ M := Pi_CJ_pos hγ hM
  positivity

lemma eta_ideal_denom_pos {γ M : ℝ} (hγ : 1 < γ) (hM : 1 < M) (lam : ℝ) :
    0 < Pi_CJ γ M + (γ / (γ + 1)) * (M ^ 2 - 1) * Real.sqrt (1 - lam) := by
  have hPi : 0 < Pi_CJ γ M := Pi_CJ_pos hγ hM
  have hM2 : 0 < M ^ 2 - 1 := by nlinarith
  have hγ0 : 0 < γ := by linarith
  have hγ1 : 0 < γ + 1 := by linarith
  have hsq : 0 ≤ Real.sqrt (1 - lam) := Real.sqrt_nonneg _
  have hterm : 0 ≤ (γ / (γ + 1)) * (M ^ 2 - 1) * Real.sqrt (1 - lam) := by positivity
  linarith

/-- Theorem 1 (ideal-gas exact coefficient): For `γ > 1` and `M > 1`,
    `2 √(G σ_CJ) = (M² - 1) / Π_CJ`. -/
theorem ideal_gas_eta_exact {γ M : ℝ} (hγ : 1 < γ) (hM : 1 < M) :
    2 * Real.sqrt (G_ideal γ * sigma_ideal γ M) = (M ^ 2 - 1) / Pi_CJ γ M := by
  have hγ1 : γ + 1 ≠ 0 := by linarith
  have hPi : 0 < Pi_CJ γ M := Pi_CJ_pos hγ hM
  have hPi_ne : Pi_CJ γ M ≠ 0 := ne_of_gt hPi
  have hM2 : 0 < M ^ 2 - 1 := by nlinarith
  have hprod : G_ideal γ * sigma_ideal γ M = ((M ^ 2 - 1) / (2 * Pi_CJ γ M)) ^ 2 := by
    unfold G_ideal sigma_ideal
    field_simp [hγ1, hPi_ne]
  rw [hprod, Real.sqrt_sq (by positivity)]
  ring

/-- Theorem 1 (ideal-gas square-root asymptotic): As `λ → 1⁻`,
    `η_ideal(λ) / √(1 - λ) → 2 √(G σ_CJ)`. -/
theorem ideal_gas_eta_sqrt_asymptotic {γ M : ℝ} (hγ : 1 < γ) (hM : 1 < M) :
    Tendsto (fun lam => eta_ideal γ M lam / Real.sqrt (1 - lam))
      (nhdsWithin 1 (Iio 1))
      (nhds (2 * Real.sqrt (G_ideal γ * sigma_ideal γ M))) := by
  rw [ideal_gas_eta_exact hγ hM]
  have hPi_ne : Pi_CJ γ M ≠ 0 := ne_of_gt (Pi_CJ_pos hγ hM)
  have hcongr :
      (fun lam => (M ^ 2 - 1) /
        (Pi_CJ γ M + (γ / (γ + 1)) * (M ^ 2 - 1) * Real.sqrt (1 - lam)))
      =ᶠ[nhdsWithin 1 (Iio 1)]
      (fun lam => eta_ideal γ M lam / Real.sqrt (1 - lam)) := by
    filter_upwards [self_mem_nhdsWithin] with lam hlam
    have h1 : 0 < 1 - lam := sub_pos.mpr hlam
    have hsq_ne : Real.sqrt (1 - lam) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr h1)
    unfold eta_ideal
    field_simp [hsq_ne]
  refine Tendsto.congr' hcongr ?_
  have hsub : Tendsto (fun lam : ℝ => 1 - lam) (nhds 1) (nhds 0) := by
    have h := (tendsto_const_nhds (x := (1 : ℝ)) (f := nhds (1 : ℝ))).sub tendsto_id
    rwa [sub_self] at h
  have hsqrt : Tendsto (fun lam : ℝ => Real.sqrt (1 - lam)) (nhds 1) (nhds 0) := by
    have h := (Real.continuous_sqrt.continuousAt (x := (0 : ℝ))).tendsto.comp hsub
    rw [Real.sqrt_zero] at h
    exact h
  have hden :
      Tendsto (fun lam : ℝ => Pi_CJ γ M + (γ / (γ + 1)) * (M ^ 2 - 1) * Real.sqrt (1 - lam))
        (nhds 1) (nhds (Pi_CJ γ M)) := by
    have h := (tendsto_const_nhds (x := Pi_CJ γ M) (f := nhds (1 : ℝ))).add
      ((tendsto_const_nhds (x := (γ / (γ + 1)) * (M ^ 2 - 1)) (f := nhds (1 : ℝ))).mul hsqrt)
    have hval : Pi_CJ γ M + (γ / (γ + 1)) * (M ^ 2 - 1) * 0 = Pi_CJ γ M := by ring
    rwa [hval] at h
  exact ((tendsto_const_nhds (x := M ^ 2 - 1)).div hden hPi_ne).mono_left nhdsWithin_le_nhds

/-- Eq. (1): Along the Rayleigh line `η_R(v) = 1 - m² v² / c_R(v)²`, sonic tangency
    (`m² v_CJ² = c_CJ²`) and Thompson's fundamental derivative
    `c_R'(v_CJ) = (c_CJ / v_CJ)(1 - G_CJ)` yield `(∂η/∂v)|_{Rayleigh, CJ} = -2 G_CJ / v_CJ`. -/
theorem rayleigh_eta_deriv_at_cj {c_R : ℝ → ℝ} {m v_CJ c_CJ G_CJ : ℝ}
    (hv : v_CJ ≠ 0) (hc : c_CJ ≠ 0)
    (hc_val : c_R v_CJ = c_CJ)
    (hsonic : m ^ 2 * v_CJ ^ 2 = c_CJ ^ 2)
    (hc_deriv : HasDerivAt c_R ((c_CJ / v_CJ) * (1 - G_CJ)) v_CJ) :
    HasDerivAt (fun v => 1 - m ^ 2 * v ^ 2 / (c_R v) ^ 2) (-2 * G_CJ / v_CJ) v_CJ := by
  have hnum : HasDerivAt (fun v : ℝ => m ^ 2 * v ^ 2) (m ^ 2 * (2 * v_CJ)) v_CJ := by
    simpa using ((hasDerivAt_pow 2 v_CJ).const_mul (m ^ 2))
  have hden : HasDerivAt (fun v : ℝ => (c_R v) ^ 2)
      (2 * c_R v_CJ * ((c_CJ / v_CJ) * (1 - G_CJ))) v_CJ := by
    have h : HasDerivAt (fun v : ℝ => (c_R v) ^ 2)
        (((2 : ℕ) : ℝ) * c_R v_CJ ^ (2 - 1) * ((c_CJ / v_CJ) * (1 - G_CJ))) v_CJ :=
      (hasDerivAt_pow 2 (c_R v_CJ)).comp v_CJ hc_deriv
    have hval : ((2 : ℕ) : ℝ) * c_R v_CJ ^ (2 - 1) * ((c_CJ / v_CJ) * (1 - G_CJ)) =
        2 * c_R v_CJ * ((c_CJ / v_CJ) * (1 - G_CJ)) := by
      norm_num
    rwa [hval] at h
  have hden_ne : (c_R v_CJ) ^ 2 ≠ 0 := by
    rw [hc_val]
    exact pow_ne_zero 2 hc
  have hsub := (hnum.div hden hden_ne).const_sub (1 : ℝ)
  convert hsub using 1
  rw [hc_val]
  field_simp [hv, hc]
  linear_combination G_CJ * hsonic

/-- Continuity of the Rayleigh-line derivative `deriv η_R` at `v_CJ` when `c_R` is `C¹` near
    `v_CJ`, connecting Eq. (1) directly to the limit hypothesis of Eq. (2). -/
theorem rayleigh_eta_deriv_tendsto {c_R c_R' : ℝ → ℝ} {m v_CJ c_CJ G_CJ : ℝ}
    (hv : v_CJ ≠ 0) (hc : c_CJ ≠ 0)
    (hc_val : c_R v_CJ = c_CJ)
    (hsonic : m ^ 2 * v_CJ ^ 2 = c_CJ ^ 2)
    (hc_deriv : ∀ᶠ v in nhds v_CJ, HasDerivAt c_R (c_R' v) v)
    (hc'_cont : ContinuousAt c_R' v_CJ)
    (hc'_val : c_R' v_CJ = (c_CJ / v_CJ) * (1 - G_CJ)) :
    Tendsto (deriv (fun v => 1 - m ^ 2 * v ^ 2 / (c_R v) ^ 2))
      (nhds v_CJ) (nhds (-2 * G_CJ / v_CJ)) := by
  have hc_cont : ContinuousAt c_R v_CJ := (hc_deriv.self_of_nhds).continuousAt
  have hc_ne_ev : ∀ᶠ v in nhds v_CJ, c_R v ≠ 0 := by
    have hne : c_R v_CJ ≠ 0 := by rw [hc_val]; exact hc
    exact hc_cont.eventually_ne hne
  let g : ℝ → ℝ := fun v =>
    -((m ^ 2 * (2 * v) * (c_R v) ^ 2 - m ^ 2 * v ^ 2 * (2 * c_R v * c_R' v)) / ((c_R v) ^ 2) ^ 2)
  have hcongr : g =ᶠ[nhds v_CJ] deriv (fun v => 1 - m ^ 2 * v ^ 2 / (c_R v) ^ 2) := by
    filter_upwards [hc_deriv, hc_ne_ev] with v hdv hcv
    have hnum : HasDerivAt (fun w : ℝ => m ^ 2 * w ^ 2) (m ^ 2 * (2 * v)) v := by
      simpa using ((hasDerivAt_pow 2 v).const_mul (m ^ 2))
    have hden : HasDerivAt (fun w : ℝ => (c_R w) ^ 2) (2 * c_R v * c_R' v) v := by
      have h : HasDerivAt (fun w : ℝ => (c_R w) ^ 2)
          (((2 : ℕ) : ℝ) * c_R v ^ (2 - 1) * c_R' v) v :=
        (hasDerivAt_pow 2 (c_R v)).comp v hdv
      have hval : ((2 : ℕ) : ℝ) * c_R v ^ (2 - 1) * c_R' v = 2 * c_R v * c_R' v := by
        norm_num
      rwa [hval] at h
    have hsub := (hnum.div hden (pow_ne_zero 2 hcv)).const_sub (1 : ℝ)
    exact hsub.deriv.symm
  refine Tendsto.congr' hcongr ?_
  have hg_cont : ContinuousAt g v_CJ := by
    have hden_ne : ((c_R v_CJ) ^ 2) ^ 2 ≠ 0 := by
      rw [hc_val]
      exact pow_ne_zero 2 (pow_ne_zero 2 hc)
    refine ContinuousAt.neg (ContinuousAt.div ?_ ?_ hden_ne)
    · refine ContinuousAt.sub ?_ ?_
      · exact (continuousAt_const.mul (continuousAt_const.mul continuousAt_id)).mul
          (hc_cont.pow 2)
      · exact (continuousAt_const.mul (continuousAt_id.pow 2)).mul
          ((continuousAt_const.mul hc_cont).mul hc'_cont)
    · exact (hc_cont.pow 2).pow 2
  have hg_val : g v_CJ = -2 * G_CJ / v_CJ := by
    dsimp [g]
    rw [hc_val, hc'_val]
    field_simp [hv, hc]
    linear_combination -G_CJ * hsonic
  have h := hg_cont.tendsto
  rwa [hg_val] at h

/-- Eq. (2): Along a ZND trajectory `v(λ)` satisfying `dv/dλ = v σ / η` and `η(λ) = η_R(v(λ))`
    near `λ → 1⁻`, the derivative `d(η²)/dλ` converges to `-4 G_CJ σ_CJ`. -/
theorem general_eos_eta_sq_deriv {η v σ η_R η_R' : ℝ → ℝ} {v_CJ σ_CJ G_CJ : ℝ}
    (hv_CJ : v_CJ ≠ 0)
    (hη_eq : ∀ᶠ lam in nhdsWithin 1 (Iio 1), η lam = η_R (v lam))
    (hη_ne : ∀ᶠ lam in nhdsWithin 1 (Iio 1), η lam ≠ 0)
    (hv_ode : ∀ᶠ lam in nhdsWithin 1 (Iio 1), HasDerivAt v (v lam * σ lam / η lam) lam)
    (hηR_deriv : ∀ᶠ lam in nhdsWithin 1 (Iio 1), HasDerivAt η_R (η_R' (v lam)) (v lam))
    (hv_lim : Tendsto v (nhdsWithin 1 (Iio 1)) (nhds v_CJ))
    (hσ_lim : Tendsto σ (nhdsWithin 1 (Iio 1)) (nhds σ_CJ))
    (hηR'_lim : Tendsto η_R' (nhds v_CJ) (nhds (-2 * G_CJ / v_CJ))) :
    Tendsto (fun lam => deriv (fun t => (η t) ^ 2) lam)
      (nhdsWithin 1 (Iio 1)) (nhds (-4 * G_CJ * σ_CJ)) := by
  rcases mem_nhdsWithin.mp hη_eq with ⟨U, hU_open, h1U, hU_sub⟩
  have hU_mem : Iio 1 ∩ U ∈ nhdsWithin 1 (Iio 1) :=
    inter_mem_nhdsWithin (Iio 1) (hU_open.mem_nhds h1U)
  have hcongr :
      (fun lam => 2 * η_R' (v lam) * v lam * σ lam)
      =ᶠ[nhdsWithin 1 (Iio 1)]
      (fun lam => deriv (fun t => (η t) ^ 2) lam) := by
    filter_upwards [hU_mem, hη_ne, hv_ode, hηR_deriv] with lam hlamU hη0 hv_d hηR_d
    have hcomp : HasDerivAt (fun t => η_R (v t))
        (η_R' (v lam) * (v lam * σ lam / η lam)) lam :=
      HasDerivAt.comp lam hηR_d hv_d
    have hlocal : η =ᶠ[nhds lam] (fun t => η_R (v t)) := by
      have hopen : IsOpen (Iio 1 ∩ U) := isOpen_Iio.inter hU_open
      exact Filter.eventually_of_mem (hopen.mem_nhds hlamU) (fun t ht => hU_sub ⟨ht.2, ht.1⟩)
    have hη_d : HasDerivAt η (η_R' (v lam) * (v lam * σ lam / η lam)) lam :=
      hcomp.congr_of_eventuallyEq hlocal
    have hsq_d : HasDerivAt (fun t => (η t) ^ 2)
        (2 * η lam * (η_R' (v lam) * (v lam * σ lam / η lam))) lam := by
      have h : HasDerivAt (fun t => (η t) ^ 2)
          (((2 : ℕ) : ℝ) * η lam ^ (2 - 1) * (η_R' (v lam) * (v lam * σ lam / η lam))) lam :=
        (hasDerivAt_pow 2 (η lam)).comp lam hη_d
      have hval : ((2 : ℕ) : ℝ) * η lam ^ (2 - 1) * (η_R' (v lam) * (v lam * σ lam / η lam)) =
          2 * η lam * (η_R' (v lam) * (v lam * σ lam / η lam)) := by
        norm_num
      rwa [hval] at h
    rw [hsq_d.deriv]
    field_simp [hη0]
  refine Tendsto.congr' hcongr ?_
  have hlim :=
    (((tendsto_const_nhds (x := (2 : ℝ))).mul (hηR'_lim.comp hv_lim)).mul hv_lim).mul hσ_lim
  have hval : 2 * (-2 * G_CJ / v_CJ) * v_CJ * σ_CJ = -4 * G_CJ * σ_CJ := by
    field_simp [hv_CJ]
    ring
  rwa [hval] at hlim

/-- Theorem 1 (Eq. 3): General-EOS square-root law near the CJ horizon.
    Using the Mean Value Theorem on `[λ, 1]` from `η(1) = 0`, left-continuity at `1`,
    positivity and differentiability on `(1 - ε, 1)`, and `d(η²)/dλ → -4 G_CJ σ_CJ`:
    (1) `η(λ)² / (1 - λ) → 4 G_CJ σ_CJ`,
    (2) `η(λ) / √(1 - λ) → 2 √(G_CJ σ_CJ)`,
    (3) `c(λ)(1 - √(1 - η(λ))) / √(1 - λ) → c_CJ √(G_CJ σ_CJ)`. -/
theorem general_eos_sqrt_law {η c : ℝ → ℝ} {G_CJ σ_CJ c_CJ : ℝ}
    (hη1 : η 1 = 0)
    (hη_cont : ContinuousWithinAt η (Iic 1) 1)
    (hη_diff : ∀ᶠ lam in nhdsWithin 1 (Iio 1), DifferentiableAt ℝ η lam)
    (hη_pos : ∀ᶠ lam in nhdsWithin 1 (Iio 1), 0 < η lam)
    (hderiv : Tendsto (fun lam => deriv (fun t => (η t) ^ 2) lam)
      (nhdsWithin 1 (Iio 1)) (nhds (-4 * G_CJ * σ_CJ)))
    (hc_lim : Tendsto c (nhdsWithin 1 (Iio 1)) (nhds c_CJ)) :
    Tendsto (fun lam => (η lam) ^ 2 / (1 - lam))
      (nhdsWithin 1 (Iio 1)) (nhds (4 * G_CJ * σ_CJ)) ∧
    Tendsto (fun lam => η lam / Real.sqrt (1 - lam))
      (nhdsWithin 1 (Iio 1)) (nhds (2 * Real.sqrt (G_CJ * σ_CJ))) ∧
    Tendsto (fun lam => c lam * (1 - Real.sqrt (1 - η lam)) / Real.sqrt (1 - lam))
      (nhdsWithin 1 (Iio 1)) (nhds (c_CJ * Real.sqrt (G_CJ * σ_CJ))) := by
  have hpart1 :
      Tendsto (fun lam => (η lam) ^ 2 / (1 - lam))
        (nhdsWithin 1 (Iio 1)) (nhds (4 * G_CJ * σ_CJ)) := by
    rcases Metric.mem_nhdsWithin_iff.mp hη_diff with ⟨δ₀, hδ₀, hdiff₀⟩
    rw [Metric.tendsto_nhdsWithin_nhds]
    intro ε hε
    rcases Metric.tendsto_nhdsWithin_nhds.mp hderiv ε hε with ⟨δ₁, hδ₁, hder₁⟩
    refine ⟨min δ₀ δ₁, lt_min hδ₀ hδ₁, ?_⟩
    intro lam hlam_lt hlam_dist
    have hlam_lt' : lam < 1 := hlam_lt
    have hdist_eq : dist lam 1 = 1 - lam := by
      rw [Real.dist_eq, abs_of_neg (by linarith)]
      ring
    have hlam_δ₀ : 1 - lam < δ₀ := by
      rw [← hdist_eq]
      exact lt_of_lt_of_le hlam_dist (min_le_left _ _)
    have hf_cont : ContinuousOn (fun t => (η t) ^ 2) (Icc lam 1) := by
      intro t ht
      rcases lt_or_eq_of_le ht.2 with ht_lt | rfl
      · have ht_dist : dist t 1 < δ₀ := by
          rw [Real.dist_eq, abs_of_neg (by linarith)]
          linarith [ht.1]
        have htd : DifferentiableAt ℝ η t := hdiff₀ ⟨ht_dist, ht_lt⟩
        exact (htd.continuousAt.pow 2).continuousWithinAt
      · exact (hη_cont.pow 2).mono (fun x hx => hx.2)
    have hf_diff : DifferentiableOn ℝ (fun t => (η t) ^ 2) (Ioo lam 1) := by
      intro t ht
      have ht_dist : dist t 1 < δ₀ := by
        rw [Real.dist_eq, abs_of_neg (by linarith [ht.2])]
        linarith [ht.1]
      have htd : DifferentiableAt ℝ η t := hdiff₀ ⟨ht_dist, ht.2⟩
      exact (htd.pow 2).differentiableWithinAt
    rcases exists_deriv_eq_slope (fun t => (η t) ^ 2) hlam_lt' hf_cont hf_diff with
      ⟨ξ, hξ_mem, hξ_eq⟩
    have hξ_dist : dist ξ 1 < δ₁ := by
      rw [Real.dist_eq, abs_of_neg (by linarith [hξ_mem.2])]
      have hlam_δ₁ : 1 - lam < δ₁ := by
        rw [← hdist_eq]
        exact lt_of_lt_of_le hlam_dist (min_le_right _ _)
      linarith [hξ_mem.1]
    have hslope : (η lam) ^ 2 / (1 - lam) = -deriv (fun t => (η t) ^ 2) ξ := by
      rw [hξ_eq, hη1]
      ring
    rw [hslope, Real.dist_eq]
    have hder_ξ := hder₁ hξ_mem.2 hξ_dist
    rw [Real.dist_eq] at hder_ξ
    have habs : |-deriv (fun t => (η t) ^ 2) ξ - 4 * G_CJ * σ_CJ| =
        |deriv (fun t => (η t) ^ 2) ξ - (-4 * G_CJ * σ_CJ)| := by
      rw [← abs_neg]
      congr 1
      ring
    rwa [habs]
  have hpart2 :
      Tendsto (fun lam => η lam / Real.sqrt (1 - lam))
        (nhdsWithin 1 (Iio 1)) (nhds (2 * Real.sqrt (G_CJ * σ_CJ))) := by
    have hsq_lim := Real.continuous_sqrt.continuousAt.tendsto.comp hpart1
    have hcongr :
        (fun lam => Real.sqrt ((η lam) ^ 2 / (1 - lam)))
        =ᶠ[nhdsWithin 1 (Iio 1)]
        (fun lam => η lam / Real.sqrt (1 - lam)) := by
      filter_upwards [hη_pos, self_mem_nhdsWithin] with lam hpos hlt
      rw [Real.sqrt_div (sq_nonneg _), Real.sqrt_sq (le_of_lt hpos)]
    have hval : Real.sqrt (4 * G_CJ * σ_CJ) = 2 * Real.sqrt (G_CJ * σ_CJ) := by
      have h4 : 4 * G_CJ * σ_CJ = 2 ^ 2 * (G_CJ * σ_CJ) := by ring
      rw [h4, Real.sqrt_mul (by positivity), Real.sqrt_sq (by positivity)]
    rw [← hval]
    exact Tendsto.congr' hcongr hsq_lim
  have hpart3 :
      Tendsto (fun lam => c lam * (1 - Real.sqrt (1 - η lam)) / Real.sqrt (1 - lam))
        (nhdsWithin 1 (Iio 1)) (nhds (c_CJ * Real.sqrt (G_CJ * σ_CJ))) := by
    have hη_lim0 : Tendsto η (nhdsWithin 1 (Iio 1)) (nhds 0) := by
      rw [← hη1]
      exact hη_cont.tendsto.mono_left (nhdsWithin_mono 1 (fun x hx => le_of_lt hx))
    have hη_lt1 : ∀ᶠ lam in nhdsWithin 1 (Iio 1), η lam < 1 :=
      hη_lim0.eventually (Iio_mem_nhds zero_lt_one)
    have hcongr :
        (fun lam => c lam * (η lam / Real.sqrt (1 - lam)) / (1 + Real.sqrt (1 - η lam)))
        =ᶠ[nhdsWithin 1 (Iio 1)]
        (fun lam => c lam * (1 - Real.sqrt (1 - η lam)) / Real.sqrt (1 - lam)) := by
      filter_upwards [hη_lt1] with lam hlt1
      have h1m : 0 ≤ 1 - η lam := by linarith
      have hden_pos : 0 < 1 + Real.sqrt (1 - η lam) := by
        have := Real.sqrt_nonneg (1 - η lam)
        linarith
      have hden_ne : 1 + Real.sqrt (1 - η lam) ≠ 0 := ne_of_gt hden_pos
      have hrat : 1 - Real.sqrt (1 - η lam) = η lam / (1 + Real.sqrt (1 - η lam)) := by
        rw [eq_div_iff hden_ne]
        have hsq : Real.sqrt (1 - η lam) ^ 2 = 1 - η lam := Real.sq_sqrt h1m
        nlinarith
      rw [hrat]
      ring
    refine Tendsto.congr' hcongr ?_
    have hden_lim : Tendsto (fun lam => 1 + Real.sqrt (1 - η lam))
        (nhdsWithin 1 (Iio 1)) (nhds 2) := by
      have h1m_lim : Tendsto (fun lam => 1 - η lam) (nhdsWithin 1 (Iio 1)) (nhds 1) := by
        have h := (tendsto_const_nhds (x := (1 : ℝ))).sub hη_lim0
        rwa [sub_zero] at h
      have hsq_lim : Tendsto (fun lam => Real.sqrt (1 - η lam)) (nhdsWithin 1 (Iio 1)) (nhds 1) := by
        have h := (Real.continuous_sqrt.continuousAt (x := (1 : ℝ))).tendsto.comp h1m_lim
        rw [Real.sqrt_one] at h
        exact h
      have hadd := (tendsto_const_nhds (x := (1 : ℝ))).add hsq_lim
      have h2 : (1 : ℝ) + 1 = 2 := by norm_num
      rwa [h2] at hadd
    have hquot := (hc_lim.mul hpart2).div hden_lim (by norm_num : (2 : ℝ) ≠ 0)
    have hval : c_CJ * (2 * Real.sqrt (G_CJ * σ_CJ)) / 2 = c_CJ * Real.sqrt (G_CJ * σ_CJ) := by
      ring
    rwa [hval] at hquot
  exact ⟨hpart1, hpart2, hpart3⟩

/-- End-to-end Theorem 1 (Eqs. 1 → 2 → 3): Starting directly from the Rayleigh-line sound speed
    `c_R` (with sonic tangency and Thompson fundamental derivative `G_CJ` at `v_CJ`) and the
    1D steady ZND ODE `dv/dλ = v σ / η`, derives the complete square-root law near `λ = 1`. -/
theorem general_eos_sqrt_law_from_znd {c_R c_R' v σ η : ℝ → ℝ} {m v_CJ c_CJ G_CJ σ_CJ : ℝ}
    (hv_CJ : v_CJ ≠ 0) (hc_CJ : c_CJ ≠ 0)
    (hc_val : c_R v_CJ = c_CJ)
    (hsonic : m ^ 2 * v_CJ ^ 2 = c_CJ ^ 2)
    (hc_deriv : ∀ᶠ w in nhds v_CJ, HasDerivAt c_R (c_R' w) w)
    (hc'_cont : ContinuousAt c_R' v_CJ)
    (hc'_val : c_R' v_CJ = (c_CJ / v_CJ) * (1 - G_CJ))
    (hη1 : η 1 = 0)
    (hη_cont : ContinuousWithinAt η (Iic 1) 1)
    (hη_eq : ∀ᶠ lam in nhdsWithin 1 (Iio 1), η lam = 1 - m ^ 2 * (v lam) ^ 2 / (c_R (v lam)) ^ 2)
    (hη_pos : ∀ᶠ lam in nhdsWithin 1 (Iio 1), 0 < η lam)
    (hv_ode : ∀ᶠ lam in nhdsWithin 1 (Iio 1), HasDerivAt v (v lam * σ lam / η lam) lam)
    (hv_lim : Tendsto v (nhdsWithin 1 (Iio 1)) (nhds v_CJ))
    (hσ_lim : Tendsto σ (nhdsWithin 1 (Iio 1)) (nhds σ_CJ)) :
    Tendsto (fun lam => (η lam) ^ 2 / (1 - lam))
      (nhdsWithin 1 (Iio 1)) (nhds (4 * G_CJ * σ_CJ)) ∧
    Tendsto (fun lam => η lam / Real.sqrt (1 - lam))
      (nhdsWithin 1 (Iio 1)) (nhds (2 * Real.sqrt (G_CJ * σ_CJ))) ∧
    Tendsto (fun lam => c_R (v lam) * (1 - Real.sqrt (1 - η lam)) / Real.sqrt (1 - lam))
      (nhdsWithin 1 (Iio 1)) (nhds (c_CJ * Real.sqrt (G_CJ * σ_CJ))) := by
  let η_R : ℝ → ℝ := fun w => 1 - m ^ 2 * w ^ 2 / (c_R w) ^ 2
  have hc_cont : ContinuousAt c_R v_CJ := (hc_deriv.self_of_nhds).continuousAt
  have hc_ne_ev : ∀ᶠ w in nhds v_CJ, c_R w ≠ 0 := by
    have hne : c_R v_CJ ≠ 0 := by rw [hc_val]; exact hc_CJ
    exact hc_cont.eventually_ne hne
  have hηR_hasDeriv_ev : ∀ᶠ w in nhds v_CJ, HasDerivAt η_R (deriv η_R w) w := by
    filter_upwards [hc_deriv, hc_ne_ev] with w hdw hcw
    have hnum : HasDerivAt (fun x : ℝ => m ^ 2 * x ^ 2) (m ^ 2 * (2 * w)) w := by
      simpa using ((hasDerivAt_pow 2 w).const_mul (m ^ 2))
    have hden : HasDerivAt (fun x : ℝ => (c_R x) ^ 2) (2 * c_R w * c_R' w) w := by
      have h : HasDerivAt (fun x : ℝ => (c_R x) ^ 2)
          (((2 : ℕ) : ℝ) * c_R w ^ (2 - 1) * c_R' w) w :=
        (hasDerivAt_pow 2 (c_R w)).comp w hdw
      have hval : ((2 : ℕ) : ℝ) * c_R w ^ (2 - 1) * c_R' w = 2 * c_R w * c_R' w := by
        norm_num
      rwa [hval] at h
    have hsub := (hnum.div hden (pow_ne_zero 2 hcw)).const_sub (1 : ℝ)
    exact hsub.deriv ▸ hsub
  have hηR_deriv_lam : ∀ᶠ lam in nhdsWithin 1 (Iio 1), HasDerivAt η_R (deriv η_R (v lam)) (v lam) :=
    hv_lim.eventually hηR_hasDeriv_ev
  have hη_ne : ∀ᶠ lam in nhdsWithin 1 (Iio 1), η lam ≠ 0 :=
    hη_pos.mono (fun _ h => ne_of_gt h)
  have hηR'_lim : Tendsto (deriv η_R) (nhds v_CJ) (nhds (-2 * G_CJ / v_CJ)) :=
    rayleigh_eta_deriv_tendsto hv_CJ hc_CJ hc_val hsonic hc_deriv hc'_cont hc'_val
  have hderiv_sq :
      Tendsto (fun lam => deriv (fun t => (η t) ^ 2) lam)
        (nhdsWithin 1 (Iio 1)) (nhds (-4 * G_CJ * σ_CJ)) :=
    general_eos_eta_sq_deriv (v := v) (η_R := η_R) (η_R' := deriv η_R)
      hv_CJ hη_eq hη_ne hv_ode hηR_deriv_lam hv_lim hσ_lim hηR'_lim
  have hη_diff : ∀ᶠ lam in nhdsWithin 1 (Iio 1), DifferentiableAt ℝ η lam := by
    rcases mem_nhdsWithin.mp hη_eq with ⟨U, hU_open, h1U, hU_sub⟩
    have hU_mem : Iio 1 ∩ U ∈ nhdsWithin 1 (Iio 1) :=
      inter_mem_nhdsWithin (Iio 1) (hU_open.mem_nhds h1U)
    filter_upwards [hU_mem, hv_ode, hηR_deriv_lam] with lam hlamU hv_d hηR_d
    have hcomp : HasDerivAt (fun t => η_R (v t))
        (deriv η_R (v lam) * (v lam * σ lam / η lam)) lam :=
      HasDerivAt.comp (h₂ := η_R) (h := v) lam hηR_d hv_d
    have hlocal : η =ᶠ[nhds lam] (fun t => η_R (v t)) := by
      have hopen : IsOpen (Iio 1 ∩ U) := isOpen_Iio.inter hU_open
      exact Filter.eventually_of_mem (hopen.mem_nhds hlamU) (fun t ht => hU_sub ⟨ht.2, ht.1⟩)
    exact (hcomp.congr_of_eventuallyEq hlocal).differentiableAt
  have hc_lim : Tendsto (fun lam => c_R (v lam)) (nhdsWithin 1 (Iio 1)) (nhds c_CJ) := by
    have h := hc_cont.tendsto.comp hv_lim
    rwa [hc_val] at h
  exact general_eos_sqrt_law hη1 hη_cont hη_diff hη_pos hderiv_sq hc_lim

/-! ### Section 2: Theorem 2 — Acoustic-Horizon Trichotomy & Critical Order `ν_c = 1/2` -/

/-- Leading-order local acoustic surface gravity near the CJ horizon (`δ = 1 - λ > 0`):
    `κ(δ) = (1/2) √(G σ) k δ^(ν - 1/2)` (Eq. 4). -/
noncomputable def kappa_leading (G σ k ν δ : ℝ) : ℝ :=
  (1 / 2) * Real.sqrt (G * σ) * k * δ ^ (ν - 1 / 2)

/-- Exact chain-rule cancellation lemma for Eq. (4): `c_CJ` cancels identically from
    `-(d/dλ [c_CJ √(G σ (1 - λ))]) * (k (1 - λ)^ν / c_CJ) = (1/2) √(G σ) k (1 - λ)^(ν - 1/2)`. -/
theorem surface_gravity_c_cancellation {G σ k ν c_CJ lam : ℝ}
    (hG : 0 < G) (hσ : 0 < σ) (hc : c_CJ ≠ 0) (hlam : lam < 1) :
    HasDerivAt (fun t => c_CJ * Real.sqrt (G * σ * (1 - t)))
      (-(c_CJ * (1 / 2) * Real.sqrt (G * σ) / Real.sqrt (1 - lam))) lam ∧
    -(deriv (fun t => c_CJ * Real.sqrt (G * σ * (1 - t))) lam) * (k * (1 - lam) ^ ν / c_CJ) =
      kappa_leading G σ k ν (1 - lam) := by
  have h1 : 0 < 1 - lam := sub_pos.mpr hlam
  have hGσ : 0 < G * σ := mul_pos hG hσ
  have hpos : 0 < G * σ * (1 - lam) := mul_pos hGσ h1
  have hlin : HasDerivAt (fun t : ℝ => G * σ * (1 - t)) (-(G * σ)) lam := by
    have hsub : HasDerivAt (fun t : ℝ => 1 - t) (-1) lam := (hasDerivAt_id lam).const_sub (1 : ℝ)
    have hmul := hsub.const_mul (G * σ)
    convert hmul using 1
    ring
  have hsqrt : HasDerivAt (fun t : ℝ => Real.sqrt (G * σ * (1 - t)))
      (-(G * σ) / (2 * Real.sqrt (G * σ * (1 - lam)))) lam := by
    have hcomp : HasDerivAt (fun t : ℝ => Real.sqrt (G * σ * (1 - t)))
        (1 / (2 * Real.sqrt (G * σ * (1 - lam))) * (-(G * σ))) lam :=
      (Real.hasDerivAt_sqrt (ne_of_gt hpos)).comp lam hlin
    have hval : 1 / (2 * Real.sqrt (G * σ * (1 - lam))) * (-(G * σ)) =
        -(G * σ) / (2 * Real.sqrt (G * σ * (1 - lam))) := by
      ring
    rwa [hval] at hcomp
  have hderiv : HasDerivAt (fun t : ℝ => c_CJ * Real.sqrt (G * σ * (1 - t)))
      (-(c_CJ * (1 / 2) * Real.sqrt (G * σ) / Real.sqrt (1 - lam))) lam := by
    convert hsqrt.const_mul c_CJ using 1
    rw [Real.sqrt_mul (le_of_lt hGσ) (1 - lam)]
    have hsqGσ : Real.sqrt (G * σ) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr hGσ)
    have hsq1 : Real.sqrt (1 - lam) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr h1)
    have hmul : Real.sqrt (G * σ) * Real.sqrt (G * σ) = G * σ :=
      Real.mul_self_sqrt (le_of_lt hGσ)
    field_simp [hsqGσ, hsq1]
    nlinarith [hmul]
  refine ⟨hderiv, ?_⟩
  rw [hderiv.deriv]
  unfold kappa_leading
  have hsq1_ne : Real.sqrt (1 - lam) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr h1)
  have hrpow : (1 - lam) ^ ν / Real.sqrt (1 - lam) = (1 - lam) ^ (ν - 1 / 2) := by
    rw [Real.sqrt_eq_rpow, ← Real.rpow_sub h1]
  rw [← hrpow]
  field_simp [hc, hsq1_ne]

lemma tendsto_rpow_pos_nhdsGT_zero {p : ℝ} (hp : 0 < p) :
    Tendsto (fun δ : ℝ => δ ^ p) (nhdsWithin 0 (Ioi 0)) (nhds 0) := by
  have hcont : Continuous (fun δ : ℝ => δ ^ p) :=
    Real.continuous_rpow_const (le_of_lt hp)
  have hlim : Tendsto (fun δ : ℝ => δ ^ p) (nhds 0) (nhds ((0 : ℝ) ^ p)) :=
    hcont.continuousAt.tendsto
  rw [Real.zero_rpow (ne_of_gt hp)] at hlim
  exact hlim.mono_left nhdsWithin_le_nhds

lemma tendsto_rpow_neg_nhdsGT_zero {p : ℝ} (hp : p < 0) :
    Tendsto (fun δ : ℝ => δ ^ p) (nhdsWithin 0 (Ioi 0)) atTop := by
  have hpos : 0 < -p := neg_pos.mpr hp
  have hto0 : Tendsto (fun δ : ℝ => δ ^ (-p)) (nhdsWithin 0 (Ioi 0)) (nhdsWithin 0 (Ioi 0)) := by
    rw [tendsto_nhdsWithin_iff]
    refine ⟨tendsto_rpow_pos_nhdsGT_zero hpos, ?_⟩
    filter_upwards [self_mem_nhdsWithin] with δ hδ
    exact Real.rpow_pos_of_pos hδ (-p)
  have hinv : Tendsto (fun δ : ℝ => (δ ^ (-p))⁻¹) (nhdsWithin 0 (Ioi 0)) atTop :=
    tendsto_inv_nhdsGT_zero.comp hto0
  refine Tendsto.congr' ?_ hinv
  filter_upwards [self_mem_nhdsWithin] with δ hδ
  have hneg := Real.rpow_neg (le_of_lt hδ) (-p)
  simpa using hneg.symm

/-- Theorem 2a (Eq. 4): Acoustic surface-gravity trichotomy around the critical order `ν_c = 1/2`.
    - Subcritical (`ν < 1/2`): `κ(δ) → +∞` as `δ → 0⁺` (singular horizon).
    - Critical (`ν = 1/2`): `κ(δ) = (1/2) √(G σ) k > 0` identically (Schwarzschild-type horizon).
    - Supercritical (`ν > 1/2`): `κ(δ) → 0` as `δ → 0⁺` (extremal horizon). -/
theorem surface_gravity_trichotomy {G σ k : ℝ} (hG : 0 < G) (hσ : 0 < σ) (hk : 0 < k) :
    (∀ ν : ℝ, ν < 1 / 2 →
      Tendsto (fun δ => kappa_leading G σ k ν δ) (nhdsWithin 0 (Ioi 0)) atTop) ∧
    (∀ δ : ℝ, 0 < δ →
      kappa_leading G σ k (1 / 2) δ = (1 / 2) * Real.sqrt (G * σ) * k ∧
      0 < (1 / 2) * Real.sqrt (G * σ) * k) ∧
    (∀ ν : ℝ, 1 / 2 < ν →
      Tendsto (fun δ => kappa_leading G σ k ν δ) (nhdsWithin 0 (Ioi 0)) (nhds 0)) := by
  have hC : 0 < (1 / 2) * Real.sqrt (G * σ) * k := by
    have hsq : 0 < Real.sqrt (G * σ) := Real.sqrt_pos.mpr (mul_pos hG hσ)
    positivity
  refine ⟨?_, ?_, ?_⟩
  · intro ν hν
    unfold kappa_leading
    have hexp : ν - 1 / 2 < 0 := sub_neg.mpr hν
    exact Tendsto.const_mul_atTop hC (tendsto_rpow_neg_nhdsGT_zero hexp)
  · intro δ _hδ
    unfold kappa_leading
    refine ⟨?_, hC⟩
    have hsub : (1 / 2 : ℝ) - 1 / 2 = 0 := sub_self _
    rw [hsub, Real.rpow_zero, mul_one]
  · intro ν hν
    unfold kappa_leading
    have hexp : 0 < ν - 1 / 2 := sub_pos.mpr hν
    simpa using (tendsto_const_nhds (x := (1 / 2) * Real.sqrt (G * σ) * k)).mul
      (tendsto_rpow_pos_nhdsGT_zero hexp)

lemma rpow_neg_integral_eq_of_ne_one {α δ : ℝ} (hα : α ≠ 1) (hδ0 : 0 < δ) (hδ1 : δ ≤ 1) :
    ∫ t in δ..1, t ^ (-α) = (1 - δ ^ (1 - α)) / (1 - α) := by
  have hne : -α ≠ -1 := by
    intro h
    exact hα (by linarith)
  have h0 : (0 : ℝ) ∉ uIcc δ 1 := by
    rw [uIcc_of_le hδ1]
    intro hmem
    linarith [hmem.1]
  rw [integral_rpow (Or.inr ⟨hne, h0⟩)]
  have hexp : -α + 1 = 1 - α := by ring
  rw [hexp, Real.one_rpow]

lemma rpow_neg_one_integral_eq {δ : ℝ} (hδ0 : 0 < δ) :
    ∫ t in δ..1, t ^ (-(1 : ℝ)) = Real.log (1 / δ) := by
  have hfn : (fun t : ℝ => t ^ (-(1 : ℝ))) = (fun t : ℝ => t⁻¹) := by
    funext t
    exact Real.rpow_neg_one t
  rw [hfn, integral_inv_of_pos hδ0 zero_lt_one]

lemma rpow_neg_integral_trichotomy :
    (∀ α : ℝ, α < 1 →
      Tendsto (fun δ => ∫ t in δ..1, t ^ (-α)) (nhdsWithin 0 (Ioi 0)) (nhds (1 / (1 - α)))) ∧
    ((∀ δ : ℝ, 0 < δ → ∫ t in δ..1, t ^ (-(1 : ℝ)) = Real.log (1 / δ)) ∧
      Tendsto (fun δ => ∫ t in δ..1, t ^ (-(1 : ℝ))) (nhdsWithin 0 (Ioi 0)) atTop) ∧
    (∀ α : ℝ, 1 < α →
      Tendsto (fun δ => ∫ t in δ..1, t ^ (-α)) (nhdsWithin 0 (Ioi 0)) atTop ∧
      Tendsto (fun δ => δ ^ (α - 1) * ∫ t in δ..1, t ^ (-α))
        (nhdsWithin 0 (Ioi 0)) (nhds (1 / (α - 1)))) := by
  refine ⟨?_, ⟨?_, ?_⟩, ?_⟩
  · intro α hα
    have hcongr :
        (fun δ : ℝ => (1 - δ ^ (1 - α)) / (1 - α))
        =ᶠ[nhdsWithin 0 (Ioi 0)]
        (fun δ : ℝ => ∫ t in δ..1, t ^ (-α)) := by
      filter_upwards [Ioo_mem_nhdsGT zero_lt_one] with δ hδ
      exact (rpow_neg_integral_eq_of_ne_one (ne_of_lt hα) hδ.1 (le_of_lt hδ.2)).symm
    refine Tendsto.congr' hcongr ?_
    have hpow := tendsto_rpow_pos_nhdsGT_zero (sub_pos.mpr hα)
    have hnum := (tendsto_const_nhds (x := (1 : ℝ))).sub hpow
    simpa using hnum.div_const (1 - α)
  · intro δ hδ
    exact rpow_neg_one_integral_eq hδ
  · have hcongr :
        (fun δ : ℝ => Real.log (1 / δ))
        =ᶠ[nhdsWithin 0 (Ioi 0)]
        (fun δ : ℝ => ∫ t in δ..1, t ^ (-(1 : ℝ))) := by
      filter_upwards [self_mem_nhdsWithin] with δ hδ
      exact (rpow_neg_one_integral_eq hδ).symm
    refine Tendsto.congr' hcongr ?_
    have hinv : Tendsto (fun δ : ℝ => 1 / δ) (nhdsWithin 0 (Ioi 0)) atTop := by
      simpa [one_div] using tendsto_inv_nhdsGT_zero
    exact Real.tendsto_log_atTop.comp hinv
  · intro α hα
    have hα1 : 0 < α - 1 := sub_pos.mpr hα
    have hcongr :
        (fun δ : ℝ => (δ ^ (1 - α) - 1) / (α - 1))
        =ᶠ[nhdsWithin 0 (Ioi 0)]
        (fun δ : ℝ => ∫ t in δ..1, t ^ (-α)) := by
      filter_upwards [Ioo_mem_nhdsGT zero_lt_one] with δ hδ
      rw [rpow_neg_integral_eq_of_ne_one (ne_of_gt hα) hδ.1 (le_of_lt hδ.2)]
      have hne : α - 1 ≠ 0 := ne_of_gt hα1
      have hne' : 1 - α ≠ 0 := by linarith
      field_simp [hne, hne']
      ring
    refine ⟨?_, ?_⟩
    · refine Tendsto.congr' hcongr ?_
      have hpow := tendsto_rpow_neg_nhdsGT_zero (sub_neg.mpr hα)
      have hsub : Tendsto (fun δ : ℝ => δ ^ (1 - α) - 1) (nhdsWithin 0 (Ioi 0)) atTop :=
        hpow.atTop_add tendsto_const_nhds
      have hdiv : Tendsto (fun δ : ℝ => (α - 1)⁻¹ * (δ ^ (1 - α) - 1))
          (nhdsWithin 0 (Ioi 0)) atTop :=
        Tendsto.const_mul_atTop (inv_pos.mpr hα1) hsub
      simpa [div_eq_inv_mul] using hdiv
    · have hcongr2 :
          (fun δ : ℝ => (1 - δ ^ (α - 1)) / (α - 1))
          =ᶠ[nhdsWithin 0 (Ioi 0)]
          (fun δ : ℝ => δ ^ (α - 1) * ∫ t in δ..1, t ^ (-α)) := by
        filter_upwards [Ioo_mem_nhdsGT zero_lt_one] with δ hδ
        rw [rpow_neg_integral_eq_of_ne_one (ne_of_gt hα) hδ.1 (le_of_lt hδ.2)]
        have hmul : δ ^ (α - 1) * δ ^ (1 - α) = 1 := by
          rw [← Real.rpow_add hδ.1]
          have hzero : (α - 1) + (1 - α) = 0 := by ring
          rw [hzero, Real.rpow_zero]
        have hne : α - 1 ≠ 0 := ne_of_gt hα1
        have hne' : 1 - α ≠ 0 := by linarith
        field_simp [hne, hne']
        nlinarith [hmul]
      refine Tendsto.congr' hcongr2 ?_
      have hpow := tendsto_rpow_pos_nhdsGT_zero hα1
      have hnum := (tendsto_const_nhds (x := (1 : ℝ))).sub hpow
      simpa using hnum.div_const (α - 1)

/-- Theorem 2b: Reaction-zone length integral trichotomy around `ν = 1`.
    - `ν < 1`: `∫_δ^1 t^(-ν) dt → 1 / (1 - ν)` (finite reaction-zone length `x_CJ < ∞`).
    - `ν = 1`: `∫_δ^1 t^(-1) dt = log(1/δ) → +∞` (logarithmic divergence).
    - `ν > 1`: `∫_δ^1 t^(-ν) dt → +∞` (algebraic divergence). -/
theorem reaction_length_trichotomy :
    (∀ ν : ℝ, ν < 1 →
      Tendsto (fun δ => ∫ t in δ..1, t ^ (-ν)) (nhdsWithin 0 (Ioi 0)) (nhds (1 / (1 - ν)))) ∧
    ((∀ δ : ℝ, 0 < δ → ∫ t in δ..1, t ^ (-(1 : ℝ)) = Real.log (1 / δ)) ∧
      Tendsto (fun δ => ∫ t in δ..1, t ^ (-(1 : ℝ))) (nhdsWithin 0 (Ioi 0)) atTop) ∧
    (∀ ν : ℝ, 1 < ν →
      Tendsto (fun δ => ∫ t in δ..1, t ^ (-ν)) (nhdsWithin 0 (Ioi 0)) atTop) := by
  rcases rpow_neg_integral_trichotomy with ⟨hlt, heq, hgt⟩
  exact ⟨hlt, heq, fun ν hν => (hgt ν hν).1⟩

/-- Theorem 2c (Eq. 5): Acoustic return-time integral trichotomy around `ν_c = 1/2`.
    - `ν < 1/2`: `∫_δ^1 t^(-(ν + 1/2)) dt → 1 / (1/2 - ν)` (finite return time; causal isolation breaks!).
    - `ν = 1/2`: equals `log(1/δ)`, diverges to `+∞`, and ratio to `log(1/δ)` equals `1`.
    - `ν > 1/2`: diverges algebraically to `+∞`, and `δ^(ν - 1/2) ∫_δ^1 t^(-(ν + 1/2)) dt → 1 / (ν - 1/2)`. -/
theorem acoustic_return_time_trichotomy :
    (∀ ν : ℝ, ν < 1 / 2 →
      Tendsto (fun δ => ∫ t in δ..1, t ^ (-(ν + 1 / 2)))
        (nhdsWithin 0 (Ioi 0)) (nhds (1 / (1 / 2 - ν)))) ∧
    ((∀ δ : ℝ, 0 < δ →
        ∫ t in δ..1, t ^ (-((1 / 2 : ℝ) + 1 / 2)) = Real.log (1 / δ)) ∧
      Tendsto (fun δ => ∫ t in δ..1, t ^ (-((1 / 2 : ℝ) + 1 / 2)))
        (nhdsWithin 0 (Ioi 0)) atTop ∧
      (∀ δ : ℝ, 0 < δ → δ < 1 →
        (∫ t in δ..1, t ^ (-((1 / 2 : ℝ) + 1 / 2))) / Real.log (1 / δ) = 1)) ∧
    (∀ ν : ℝ, 1 / 2 < ν →
      Tendsto (fun δ => ∫ t in δ..1, t ^ (-(ν + 1 / 2)))
        (nhdsWithin 0 (Ioi 0)) atTop ∧
      Tendsto (fun δ => δ ^ (ν - 1 / 2) * ∫ t in δ..1, t ^ (-(ν + 1 / 2)))
        (nhdsWithin 0 (Ioi 0)) (nhds (1 / (ν - 1 / 2)))) := by
  rcases rpow_neg_integral_trichotomy with ⟨hlt, ⟨heq1, heq2⟩, hgt⟩
  have hhalf : (1 / 2 : ℝ) + 1 / 2 = 1 := by norm_num
  refine ⟨?_, ⟨?_, ?_, ?_⟩, ?_⟩
  · intro ν hν
    have hα : ν + 1 / 2 < 1 := by linarith
    have hres := hlt (ν + 1 / 2) hα
    have hsimp : 1 - (ν + 1 / 2) = 1 / 2 - ν := by ring
    rwa [hsimp] at hres
  · intro δ hδ
    rw [hhalf]
    exact heq1 δ hδ
  · rw [hhalf]
    exact heq2
  · intro δ hδ0 hδ1
    rw [hhalf, heq1 δ hδ0]
    have h1 : 1 < 1 / δ := (one_lt_div hδ0).mpr hδ1
    have hlog_ne : Real.log (1 / δ) ≠ 0 := ne_of_gt (Real.log_pos h1)
    exact div_self hlog_ne
  · intro ν hν
    have hα : 1 < ν + 1 / 2 := by linarith
    have hres := hgt (ν + 1 / 2) hα
    have hsimp : ν + 1 / 2 - 1 = ν - 1 / 2 := by ring
    rwa [hsimp] at hres

/-- Finite-length extremal window `1/2 < ν < 1`: reaction-zone length is finite,
    surface gravity vanishes (`κ → 0`, extremal horizon), yet acoustic return time diverges. -/
theorem finite_length_extremal_window {G σ k ν : ℝ}
    (hG : 0 < G) (hσ : 0 < σ) (hk : 0 < k) (hν_lo : 1 / 2 < ν) (hν_hi : ν < 1) :
    Tendsto (fun δ => ∫ t in δ..1, t ^ (-ν)) (nhdsWithin 0 (Ioi 0)) (nhds (1 / (1 - ν))) ∧
    Tendsto (fun δ => kappa_leading G σ k ν δ) (nhdsWithin 0 (Ioi 0)) (nhds 0) ∧
    Tendsto (fun δ => ∫ t in δ..1, t ^ (-(ν + 1 / 2))) (nhdsWithin 0 (Ioi 0)) atTop := by
  exact ⟨reaction_length_trichotomy.1 ν hν_hi,
    (surface_gravity_trichotomy hG hσ hk).2.2 ν hν_lo,
    (acoustic_return_time_trichotomy.2.2 ν hν_lo).1⟩

/-- Theorem 2d (Shrinking-sphere grain burning, `ν = 2/3`): simultaneously exhibits
    finite reaction-zone length (`∫_0^1 t^(-2/3) dt = 3`), vanishing surface gravity (`κ → 0`),
    and infinite acoustic return time (`τ_ac → +∞`). -/
theorem shrinking_sphere_finite_length_extremal {G σ k : ℝ}
    (hG : 0 < G) (hσ : 0 < σ) (hk : 0 < k) :
    Tendsto (fun δ => ∫ t in δ..1, t ^ (-(2 / 3 : ℝ))) (nhdsWithin 0 (Ioi 0)) (nhds 3) ∧
    Tendsto (fun δ => kappa_leading G σ k (2 / 3) δ) (nhdsWithin 0 (Ioi 0)) (nhds 0) ∧
    Tendsto (fun δ => ∫ t in δ..1, t ^ (-((2 / 3 : ℝ) + 1 / 2))) (nhdsWithin 0 (Ioi 0)) atTop := by
  have hwin := finite_length_extremal_window hG hσ hk (by norm_num : (1 / 2 : ℝ) < 2 / 3)
    (by norm_num : (2 / 3 : ℝ) < 1)
  have hval : 1 / (1 - (2 / 3 : ℝ)) = 3 := by norm_num
  simpa [hval] using hwin

/-- Theorem 2e (Peano non-uniqueness for `ν = 0`): For `v_-(ξ) = A √ξ` (`A > 0`), both the
    trivial horizon-trapped ray `ξ₁(t) = 0` and the escaping ray `ξ₂(t) = (A²/4) t²` solve
    `dξ/dt = v_-(ξ)` with `ξ(0) = 0`, and `ξ₂` reaches any shock distance `L > 0` in exact
    finite time `T = 2 √L / A`. -/
theorem peano_nonuniqueness_nu_zero {A : ℝ} (hA : 0 < A) :
    let v_minus : ℝ → ℝ := fun ξ => A * Real.sqrt ξ
    let ξ₁ : ℝ → ℝ := fun _ => 0
    let ξ₂ : ℝ → ℝ := fun t => (A ^ 2 / 4) * t ^ 2
    ξ₁ 0 = 0 ∧ ξ₂ 0 = 0 ∧
    (∀ t : ℝ, 0 ≤ t → HasDerivAt ξ₁ (v_minus (ξ₁ t)) t) ∧
    (∀ t : ℝ, 0 ≤ t → HasDerivAt ξ₂ (v_minus (ξ₂ t)) t) ∧
    (∀ L : ℝ, 0 < L →
      let T : ℝ := 2 * Real.sqrt L / A
      0 < T ∧ ξ₂ T = L ∧ ξ₁ T ≠ ξ₂ T) := by
  intro v_minus ξ₁ ξ₂
  refine ⟨rfl, ?_, ?_, ?_, ?_⟩
  · dsimp [ξ₂]
    ring
  · intro t _ht
    have hval : v_minus (ξ₁ t) = 0 := by
      dsimp [v_minus, ξ₁]
      simp
    rw [hval]
    exact hasDerivAt_const t (0 : ℝ)
  · intro t ht
    have hderiv : HasDerivAt ξ₂ ((A ^ 2 / 4) * (2 * t)) t := by
      simpa using ((hasDerivAt_pow 2 t).const_mul (A ^ 2 / 4))
    have hval : v_minus (ξ₂ t) = (A ^ 2 / 4) * (2 * t) := by
      dsimp [v_minus, ξ₂]
      have hsq : (A ^ 2 / 4) * t ^ 2 = (A * t / 2) ^ 2 := by ring
      rw [hsq, Real.sqrt_sq (by positivity)]
      ring
    rwa [hval]
  · intro L hL T
    have hT : 0 < T := by
      dsimp [T]
      have hsqL : 0 < Real.sqrt L := Real.sqrt_pos.mpr hL
      positivity
    have hreach : ξ₂ T = L := by
      dsimp [ξ₂, T]
      have hA_ne : A ≠ 0 := ne_of_gt hA
      have hsqL : Real.sqrt L ^ 2 = L := Real.sq_sqrt (le_of_lt hL)
      field_simp [hA_ne]
      nlinarith [hsqL]
    refine ⟨hT, hreach, ?_⟩
    rw [hreach]
    dsimp [ξ₁]
    exact ne_of_lt hL

/-! ### Section 3: Theorem 3 — Spontaneous Extremality Breaking by Wavefront Curvature (Eq. 16) -/

/-- Universal curvature scaling exponent `β_K(ν) = 1 - 1 / (2 ν)` (Eq. 16). -/
noncomputable def beta_K (ν : ℝ) : ℝ :=
  1 - 1 / (2 * ν)

/-- Leading-order acoustic surface gravity of a weakly curved ZND detonation (Eq. 16):
    `κ_*(K) = √(ν G / 2) σ^((1 - ν)/(2 ν)) k^(1/(2 ν)) (Δu K)^(1 - 1/(2 ν))`. -/
noncomputable def kappa_curved (G σ k Δu ν K : ℝ) : ℝ :=
  Real.sqrt (ν * G / 2) *
    σ ^ ((1 - ν) / (2 * ν)) *
    k ^ (1 / (2 * ν)) *
    (Δu * K) ^ (beta_K ν)

/-- Existence of the positive curved sonic-saddle depletion `δ > 0` satisfying `σ k δ^ν = Δu K`. -/
theorem curved_saddle_balance_exists {σ k Δu ν K : ℝ}
    (hσ : 0 < σ) (hk : 0 < k) (hΔu : 0 < Δu) (hK : 0 < K) (hν : 0 < ν) :
    ∃ δ : ℝ, 0 < δ ∧ σ * k * δ ^ ν = Δu * K := by
  let δ : ℝ := ((Δu * K) / (σ * k)) ^ (1 / ν)
  have hq : 0 < (Δu * K) / (σ * k) := by positivity
  refine ⟨δ, Real.rpow_pos_of_pos hq (1 / ν), ?_⟩
  dsimp [δ]
  rw [← Real.rpow_mul (le_of_lt hq)]
  have hν_ne : ν ≠ 0 := ne_of_gt hν
  have hexp : (1 / ν) * ν = 1 := by field_simp [hν_ne]
  rw [hexp, Real.rpow_one]
  have hσk : σ * k ≠ 0 := ne_of_gt (mul_pos hσ hk)
  field_simp [hσk]

/-- Theorem 3a (Eq. 16 exact algebraic derivation): From the curved saddle balance
    `σ k δ^ν = Δu K` and thermicity turning rate `α_curved = ν σ k δ^(ν - 1) (k δ^ν)`,
    the acoustic surface gravity `κ_* = √(G α_curved / 2)` equals `kappa_curved G σ k Δu ν K`
    identically for all `G, σ, k, Δu, K, δ > 0` and `ν ≥ 1/2`. -/
theorem curved_surface_gravity_exact_formula {G σ k Δu ν K δ : ℝ}
    (hG : 0 < G) (hσ : 0 < σ) (hk : 0 < k) (hΔu : 0 < Δu) (hK : 0 < K)
    (hν : 1 / 2 ≤ ν) (hδ : 0 < δ)
    (hbal : σ * k * δ ^ ν = Δu * K) :
    let α_curved : ℝ := ν * σ * k * δ ^ (ν - 1) * (k * δ ^ ν)
    Real.sqrt (G * α_curved / 2) = kappa_curved G σ k Δu ν K := by
  intro α_curved
  have hν_pos : 0 < ν := by linarith
  have hν_ne : ν ≠ 0 := ne_of_gt hν_pos
  have hκ_nonneg : 0 ≤ kappa_curved G σ k Δu ν K := by
    unfold kappa_curved
    have h1 : 0 ≤ Real.sqrt (ν * G / 2) := Real.sqrt_nonneg _
    have h2 : 0 ≤ σ ^ ((1 - ν) / (2 * ν)) := Real.rpow_nonneg (le_of_lt hσ) _
    have h3 : 0 ≤ k ^ (1 / (2 * ν)) := Real.rpow_nonneg (le_of_lt hk) _
    have h4 : 0 ≤ (Δu * K) ^ (beta_K ν) := Real.rpow_nonneg (by positivity) _
    positivity
  have hα_nonneg : 0 ≤ G * α_curved / 2 := by
    dsimp [α_curved]
    have hd1 : 0 ≤ δ ^ (ν - 1) := Real.rpow_nonneg (le_of_lt hδ) _
    have hd2 : 0 ≤ δ ^ ν := Real.rpow_nonneg (le_of_lt hδ) _
    positivity
  rw [Real.sqrt_eq_iff_eq_sq hα_nonneg hκ_nonneg]
  unfold kappa_curved beta_K
  have hsq_rpow : ∀ {x y : ℝ}, 0 ≤ x → (x ^ y) ^ 2 = x ^ (2 * y) := by
    intro x y hx
    rw [← Real.rpow_natCast (x ^ y) 2, ← Real.rpow_mul hx]
    congr 1
    push_cast
    ring
  have hsq_lhs :
      (Real.sqrt (ν * G / 2) * σ ^ ((1 - ν) / (2 * ν)) * k ^ (1 / (2 * ν)) *
          (Δu * K) ^ (1 - 1 / (2 * ν))) ^ 2 =
        (ν * G / 2) * σ ^ ((1 - ν) / ν) * k ^ (1 / ν) * (Δu * K) ^ ((2 * ν - 1) / ν) := by
    rw [mul_pow, mul_pow, mul_pow,
      Real.sq_sqrt (by positivity),
      hsq_rpow (le_of_lt hσ),
      hsq_rpow (le_of_lt hk),
      hsq_rpow (by positivity)]
    have e1 : 2 * ((1 - ν) / (2 * ν)) = (1 - ν) / ν := by field_simp [hν_ne]
    have e2 : 2 * (1 / (2 * ν)) = 1 / ν := by field_simp [hν_ne]
    have e3 : 2 * (1 - 1 / (2 * ν)) = (2 * ν - 1) / ν := by field_simp [hν_ne]
    rw [e1, e2, e3]
  rw [hsq_lhs, ← hbal]
  have hmul_pow :
      (σ * k * δ ^ ν) ^ ((2 * ν - 1) / ν) =
        σ ^ ((2 * ν - 1) / ν) * k ^ ((2 * ν - 1) / ν) * δ ^ (2 * ν - 1) := by
    rw [Real.mul_rpow (by positivity) (Real.rpow_nonneg (le_of_lt hδ) _),
      Real.mul_rpow (le_of_lt hσ) (le_of_lt hk),
      ← Real.rpow_mul (le_of_lt hδ)]
    have e4 : ν * ((2 * ν - 1) / ν) = 2 * ν - 1 := by field_simp [hν_ne]
    rw [e4]
  rw [hmul_pow]
  have hσ_comb : σ ^ ((1 - ν) / ν) * σ ^ ((2 * ν - 1) / ν) = σ := by
    rw [← Real.rpow_add hσ]
    have e : (1 - ν) / ν + (2 * ν - 1) / ν = 1 := by field_simp [hν_ne]; ring
    rw [e, Real.rpow_one]
  have hk_comb : k ^ (1 / ν) * k ^ ((2 * ν - 1) / ν) = k ^ 2 := by
    rw [← Real.rpow_add hk]
    have e : 1 / ν + (2 * ν - 1) / ν = (2 : ℕ) := by push_cast; field_simp [hν_ne]; ring
    rw [e, Real.rpow_natCast]
  have hδ_comb : δ ^ (2 * ν - 1) = δ ^ (ν - 1) * δ ^ ν := by
    rw [← Real.rpow_add hδ]
    congr 1
    ring
  calc
    G * α_curved / 2
      = (ν * G / 2) * σ * k ^ 2 * (δ ^ (ν - 1) * δ ^ ν) := by dsimp [α_curved]; ring
    _ = (ν * G / 2) * (σ ^ ((1 - ν) / ν) * σ ^ ((2 * ν - 1) / ν)) *
          (k ^ (1 / ν) * k ^ ((2 * ν - 1) / ν)) * δ ^ (2 * ν - 1) := by
        rw [hσ_comb, hk_comb, hδ_comb]
    _ = (ν * G / 2) * σ ^ ((1 - ν) / ν) * k ^ (1 / ν) *
          (σ ^ ((2 * ν - 1) / ν) * k ^ ((2 * ν - 1) / ν) * δ ^ (2 * ν - 1)) := by ring

/-- Theorem 3b: Exact curvature exponent specializations (`ν = 1/2, 2/3, 1, 2`) and strict
    sublinear range `0 < β_K(ν) < 1` for all extremal reaction orders `ν > 1/2`. -/
theorem beta_K_specializations :
    beta_K (1 / 2) = 0 ∧
    beta_K (2 / 3) = 1 / 4 ∧
    beta_K 1 = 1 / 2 ∧
    beta_K 2 = 3 / 4 ∧
    (∀ ν : ℝ, 1 / 2 < ν → 0 < beta_K ν ∧ beta_K ν < 1) := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · unfold beta_K; norm_num
  · unfold beta_K; norm_num
  · unfold beta_K; norm_num
  · unfold beta_K; norm_num
  · intro ν hν
    unfold beta_K
    have h2ν_gt1 : 1 < 2 * ν := by linarith
    have h2ν_pos : 0 < 2 * ν := by linarith
    have hinv_pos : 0 < 1 / (2 * ν) := div_pos zero_lt_one h2ν_pos
    have hinv_lt1 : 1 / (2 * ν) < 1 := (div_lt_one h2ν_pos).mpr h2ν_gt1
    exact ⟨by linarith, by linarith⟩

/-- At the critical order `ν = 1/2`, the curved formula (Eq. 16) recovers the planar
    surface gravity `(1/2) √(G σ) k` identically (independent of `K` and `Δu`), matching
    `kappa_leading` at `ν = 1/2` and remaining strictly positive. -/
theorem kappa_curved_nu_half_planar {G σ k Δu K : ℝ}
    (hG : 0 < G) (hσ : 0 < σ) (hk : 0 < k) :
    kappa_curved G σ k Δu (1 / 2) K = (1 / 2) * Real.sqrt (G * σ) * k ∧
    0 < kappa_curved G σ k Δu (1 / 2) K ∧
    ∀ δ : ℝ, 0 < δ → kappa_curved G σ k Δu (1 / 2) K = kappa_leading G σ k (1 / 2) δ := by
  have heq : kappa_curved G σ k Δu (1 / 2) K = (1 / 2) * Real.sqrt (G * σ) * k := by
    unfold kappa_curved
    rw [beta_K_specializations.1, Real.rpow_zero, mul_one]
    have e1 : (1 - (1 / 2 : ℝ)) / (2 * (1 / 2)) = 1 / 2 := by norm_num
    have e2 : (1 : ℝ) / (2 * (1 / 2)) = 1 := by norm_num
    have e3 : (1 / 2 : ℝ) * G / 2 = (1 / 2) ^ 2 * G := by ring
    rw [e1, e2, e3, Real.rpow_one, ← Real.sqrt_eq_rpow,
      Real.sqrt_mul (by positivity), Real.sqrt_sq (by positivity),
      Real.sqrt_mul (le_of_lt hG)]
    ring
  refine ⟨heq, ?_, ?_⟩
  · rw [heq]
    have hsq : 0 < Real.sqrt (G * σ) := Real.sqrt_pos.mpr (mul_pos hG hσ)
    positivity
  · intro δ hδ
    rw [heq, ((surface_gravity_trichotomy hG hσ hk).2.1 δ hδ).1]

/-- Theorem 3c (Spontaneous non-analytic extremality breaking): For every extremal reaction
    order `ν > 1/2` (`0 < β_K(ν) < 1`):
    (1) any positive curvature `K > 0` yields strictly positive surface gravity `κ_*(K) > 0`;
    (2) `κ_*(K) → 0` as `K → 0⁺` (recovering planar extremality);
    (3) `κ_*(K) / K → +∞` as `K → 0⁺` (genuinely non-analytic infinite slope at `K = 0`). -/
theorem spontaneous_extremality_breaking {G σ k Δu ν : ℝ}
    (hG : 0 < G) (hσ : 0 < σ) (hk : 0 < k) (hΔu : 0 < Δu) (hν : 1 / 2 < ν) :
    (∀ K : ℝ, 0 < K → 0 < kappa_curved G σ k Δu ν K) ∧
    Tendsto (fun K => kappa_curved G σ k Δu ν K) (nhdsWithin 0 (Ioi 0)) (nhds 0) ∧
    Tendsto (fun K => kappa_curved G σ k Δu ν K / K) (nhdsWithin 0 (Ioi 0)) atTop := by
  have hν_pos : 0 < ν := by linarith
  have ⟨hβ_pos, hβ_lt1⟩ := beta_K_specializations.2.2.2.2 ν hν
  let C : ℝ := Real.sqrt (ν * G / 2) * σ ^ ((1 - ν) / (2 * ν)) * k ^ (1 / (2 * ν)) *
    Δu ^ (beta_K ν)
  have hC : 0 < C := by
    dsimp [C]
    have h1 : 0 < Real.sqrt (ν * G / 2) := Real.sqrt_pos.mpr (by positivity)
    have h2 : 0 < σ ^ ((1 - ν) / (2 * ν)) := Real.rpow_pos_of_pos hσ _
    have h3 : 0 < k ^ (1 / (2 * ν)) := Real.rpow_pos_of_pos hk _
    have h4 : 0 < Δu ^ (beta_K ν) := Real.rpow_pos_of_pos hΔu _
    positivity
  have hfactor : ∀ K : ℝ, 0 < K → kappa_curved G σ k Δu ν K = C * K ^ (beta_K ν) := by
    intro K hK
    unfold kappa_curved
    dsimp [C]
    rw [Real.mul_rpow (le_of_lt hΔu) (le_of_lt hK)]
    ring
  refine ⟨?_, ?_, ?_⟩
  · intro K hK
    rw [hfactor K hK]
    exact mul_pos hC (Real.rpow_pos_of_pos hK _)
  · have hcongr :
        (fun K : ℝ => C * K ^ (beta_K ν))
        =ᶠ[nhdsWithin 0 (Ioi 0)]
        (fun K : ℝ => kappa_curved G σ k Δu ν K) := by
      filter_upwards [self_mem_nhdsWithin] with K hK
      exact (hfactor K hK).symm
    refine Tendsto.congr' hcongr ?_
    simpa using (tendsto_const_nhds (x := C)).mul (tendsto_rpow_pos_nhdsGT_zero hβ_pos)
  · have hcongr :
        (fun K : ℝ => C * K ^ (beta_K ν - 1))
        =ᶠ[nhdsWithin 0 (Ioi 0)]
        (fun K : ℝ => kappa_curved G σ k Δu ν K / K) := by
      filter_upwards [self_mem_nhdsWithin] with K hK
      rw [hfactor K hK, mul_div_assoc, Real.rpow_sub hK, Real.rpow_one]
    refine Tendsto.congr' hcongr ?_
    exact Tendsto.const_mul_atTop hC (tendsto_rpow_neg_nhdsGT_zero (sub_neg.mpr hβ_lt1))

end

end ZndDetonation.AcousticHorizon
