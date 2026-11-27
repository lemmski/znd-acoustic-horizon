# Lean 4 Formal Verification Report — ZND Detonation Theory & Acoustic Horizon Theorems

**Verifier:** Swarm Referee (`verifier`)  
**Project Root:** `e:\workspace\znd-experiments`  
**Toolchain:** `leanprover/lean4:v4.36.0` · Mathlib4 `v4.36.0` (`relaxedAutoImplicit = false`)  
**Audit Status:** **PASSED — 100% Certified (114 / 114 public declarations, 0 errors, 0 warnings, 0 `sorry`, 0 custom axioms)**

---

## 1. Executive Summary

All three Lean 4 formalization modules in `e:\workspace\znd-experiments\ZndDetonation\` — together with the root library `ZndDetonation.lean` and the independent kernel-audit driver `ZndDetonation\Audit.lean` — have been audited line-by-line for mathematical fidelity, physical non-degeneracy, and proof hygiene, and independently compiled and kernel-checked from scratch.

| Metric | Result |
| :--- | :--- |
| **Modules Verified** | `RankineHugoniotCJ.lean` (1,294 lines), `AcousticHorizon.lean` (1,010 lines), `PathologicalFrobenius.lean` (1,503 lines), `ZndDetonation.lean` (3 lines), `Audit.lean` (139 lines) |
| **Certified Public Declarations** | **114** total (**105** `theorem`s + **9** public `lemma`s; plus 10 `private` helper lemmas) |
| **Module Breakdown** | `RankineHugoniotCJ`: 37 · `AcousticHorizon`: 28 (19 theorems + 9 lemmas) · `PathologicalFrobenius`: 49 |
| **Full `lake build`** | **PASS** — exit code `0`, `Build completed successfully (5730 jobs)`, `9.7s`, **0 warnings** |
| **Direct `lake env lean` per-module elaboration** | **PASS** — exit code `0`, empty stdout/stderr (**0 errors, 0 warnings**) on all 3 modules |
| **Independent `#print axioms` Audit (`Audit.lean`)** | **PASS** — exit code `0`; all 114 declarations depend **exclusively** on `[propext, Classical.choice, Quot.sound]` |
| **Forbidden Primitives (`sorry`, `admit`, `axiom`, `native_decide`, `unsafe`, `implemented_by`, `opaque`)** | **0 occurrences** in code across all 3 modules (single text match is a docstring comment in `PathologicalFrobenius.lean:23`) |
| **Host Repo Isolation (`e:\workspace\nightwatch`)** | **CLEAN** — `git status --short` confirms zero files created or modified in `e:\workspace\nightwatch` by this work |

---

## 2. Independent Verification Commands & Outputs

Every verification step below was executed directly by the referee against `e:\workspace\znd-experiments`:

1. **Full Library Build:**
   ```powershell
   C:\Users\aleee\.elan\bin\lake.exe -d e:\workspace\znd-experiments build
   ```
   - **Exit code:** `0`
   - **Output:** `✔ [5728/5730] Built ZndDetonation (9.7s)` / `Build completed successfully (5730 jobs).`
   - **Warnings:** `0`

2. **Independent Per-Module Elaboration (from source, checking all linters and warnings):**
   ```powershell
   C:\Users\aleee\.elan\bin\lake.exe -d e:\workspace\znd-experiments env lean e:\workspace\znd-experiments\ZndDetonation\RankineHugoniotCJ.lean
   C:\Users\aleee\.elan\bin\lake.exe -d e:\workspace\znd-experiments env lean e:\workspace\znd-experiments\ZndDetonation\AcousticHorizon.lean
   C:\Users\aleee\.elan\bin\lake.exe -d e:\workspace\znd-experiments env lean e:\workspace\znd-experiments\ZndDetonation\PathologicalFrobenius.lean
   ```
   - **Exit code:** `0` on all three invocations
   - **Output:** Completely empty stdout/stderr on all three files (**0 warnings, 0 errors**)

3. **Independent Kernel Axiom Audit (`Audit.lean`):**
   ```powershell
   C:\Users\aleee\.elan\bin\lake.exe -d e:\workspace\znd-experiments env lean e:\workspace\znd-experiments\ZndDetonation\Audit.lean
   ```
   - **Exit code:** `0`
   - **Output:** 114 `#print axioms` lines (one for every public `theorem`/`lemma` enumerated across the three modules). Every single declaration prints strictly:
     ```text
     depends on axioms: [propext, Classical.choice, Quot.sound]
     ```
   - Zero occurrences of `sorryAx`, custom axioms, or `Lean.ofReduceBool`.

4. **Static Scan for Forbidden Primitives:**
   ```powershell
   Select-String -Path "e:\workspace\znd-experiments\ZndDetonation\RankineHugoniotCJ.lean","e:\workspace\znd-experiments\ZndDetonation\AcousticHorizon.lean","e:\workspace\znd-experiments\ZndDetonation\PathologicalFrobenius.lean" -Pattern '\b(sorry|admit|axiom|native_decide|unsafe|implemented_by|opaque)\b'
   ```
   - **Result:** Only a single match inside a module docstring (`PathologicalFrobenius.lean:23`: `All theorems are proved cleanly with zero 'sorry', zero 'admit', zero custom axioms,`). Zero matches in executable/proof code.

5. **Repository Isolation Check (`e:\workspace\nightwatch`):**
   ```powershell
   git status --short
   ```
   - **Result:** Exit code `0`; zero files created, modified, or untracked by our swarm anywhere inside `e:\workspace\nightwatch`.

---

## 3. Mathematical Fidelity & Notable Formalization Findings

Each module was audited line-by-line against `docs\theory.md` and `docs\novel_observation.md` (and their verified SymPy/SciPy scripts) to confirm that hypotheses are physically faithful and non-vacuous (no hidden contradictory assumptions, degenerate zero-parameter specializations, or weakened proxies):

1. **`RankineHugoniotCJ.lean` (Classical Rankine–Hugoniot, Polytropic CJ Theory & General-EOS CJ Tangency/Entropy Calculus):**
   - Formalizes both the algebraic polytropic Rankine–Hugoniot theory (hyperbola, asymptotic compression bound $`V > (\gamma-1)/(\gamma+1)`$, forbidden Rayleigh arc $`(A, B)`$, exact anchor points $`A, B, C`$, von Neumann spike overpressure/compression doubling, $`p_{\text{vN}}/p_{\text{CJ}} \to 2`$, $`T_{\text{CJ}}/T_{\text{vN}}`$ exact factorization and strong-detonation limit $`\gamma/(2(\gamma-1))`$ exceeding $`1 \iff 1 < \gamma < 2`$, Rayleigh temperature peak at $`M_{\text{loc}} = 1/\sqrt{\gamma}`$, exact reciprocal Mach symmetry $`M_{\text{CJ},-} = 1/M_{\text{CJ},+}`$, exact particle-speed symmetry $`\lvert w_{\text{CJ},+} \rvert = \lvert w_{\text{CJ},-} \rvert`$, deflagration pressure bound $`\Pi_{\text{CJ},-} > 1/(\gamma+1)`$, and strict universal entropy ordering $`s_{\text{CJ},+} < s_A < s_B < s_{\text{CJ},-}`$ proved via three exact monotonic log/power calculus lemmas) **and** the fully general-EOS `HasDerivAt` theory.
   - The general-EOS proofs (`general_eos_cj_first_deriv` through `general_eos_subbranch_mach_classification`) avoid assuming a polytropic EOS: starting directly from the fundamental thermodynamic identity $`T\,ds = de + p\,dv`$, the Hugoniot relation $`e(v) - e_0 = \frac{1}{2}(p(v)+p_0)(v_0-v)`$, and the isentropic sound speed $`c^2 = -v^2(\partial p/\partial v)_s`$, they prove $`ds/dv = 0 \iff \text{Rayleigh tangency} \iff M_2 = 1`$, derive the exact second derivative $`\frac{d^2 s}{dv^2}\bigr\vert_{\text{CJ}}`$ containing the Grüneisen/fundamental-derivative bracket $`2\mathcal{G}_{\text{CJ}} + (\gamma_G)_{\text{CJ}}`$, prove positivity of this bracket for polytropic gases, and classify sub-branch Mach numbers ($`M_2 < 1`$ vs. $`M_2 > 1`$).

2. **`AcousticHorizon.lean` (Acoustic Horizon Theorems 1, 2 & 3):**
   - **Theorem 1:** Proves both the exact closed-form ideal-gas sonic parameter $`\eta(\lambda) = 1 - M(\lambda)^2`$, its $`\sqrt{1-\lambda}`$ asymptotic law, and the full general-EOS `HasDerivAt` derivation (`general_eos_eta_sq_deriv`, `general_eos_sqrt_law`, `general_eos_sqrt_law_from_znd`) establishing $`\lim_{\lambda \to 1^-} (1-M(\lambda))/\sqrt{1-\lambda} = \sqrt{\mathcal{G}_{\text{CJ}}\sigma_{\text{CJ}}/2}`$ directly from the ZND thermicity ODE.
   - **Theorem 2:** Proves the exact algebraic cancellation of $`c_{\text{CJ}}`$ in the acoustic surface gravity $`\kappa_{\text{hor}}`$ (`surface_gravity_c_cancellation`), the complete $`\nu`$-trichotomy of $`\kappa_{\text{hor}}`$ around $`\nu = 1/2`$, the complete improper-integral $`\nu`$-trichotomies of reaction-zone length $`L_{\text{rxn}}`$ (critical at $`\nu=1`$) and acoustic return time $`T_{\text{ret}}`$ (critical at $`\nu=1/2`$) using Mathlib's `intervalIntegral`, the exact finite-length extremal window $`\nu \in (1/2, 1)`$ (specialized to the shrinking-sphere surface-burn law $`\nu = 2/3`$), and an explicit one-parameter family witnessing Peano non-uniqueness at $`\nu = 0`$.
   - **Theorem 3:** Proves existence of the curved sonic saddle balance for $`K > 0`$, derives the exact curved surface gravity $`\kappa_{\text{curved}}`$ with specializations $`\beta_K(\nu) = (2\nu-1)/(2\nu)`$ at $`\nu \in \{1/2, 2/3, 1, 2\}`$ (giving $`0, 1/4, 1/2, 3/4`$) and $`0 < \beta_K(\nu) < 1`$ for $`\nu > 1/2`$, verifies exact reduction to the planar $`\nu = 1/2`$ value, and proves spontaneous extremality breaking ($`\kappa_{\text{curved}}(K) > 0`$ for all $`K > 0`$ while $`\kappa_{\text{curved}}(K) \to 0^+`$ as $`K \to 0^+`$ for every $`\nu > 1/2`$).

3. **`PathologicalFrobenius.lean` (Pathological Detonations, Composition-Dependent Sound Speed & Linearized Euler Frobenius Spectra):**
   - **Theorem 4a & 4c:** Formalizes the two-step sequential exothermic–endothermic saddle, proves $`\alpha_{\text{chem}} > 0`$, proves the exact Vieta iff criterion for a hyperbolic sonic saddle, proves the exact $`L^2`$-crossing threshold $`s_{L^2} = \mu - \kappa_*/2 > 0 \iff r_{\text{Frob}}(0) > -1/2 \iff \mu > 0 \land 4\mu^2 > G\alpha`$, and certifies both the Type Ia supernova photodisintegration regime and the high-$`E_1`$ condensation $`L^2`$ window.
   - **Theorem 4b — Lean-Discovered Sharpness Refinement:** Formalization uncovered and rigorously resolved a genuine sharpness boundary when generalizing from constant ($`b = 0`$) to composition-dependent ($`b \neq 0`$) sound speed. While the super-reactive bound $`\kappa_* > \mu`$ holds unconditionally for all $`(b, \mu)`$ whenever $`G > 0, \alpha > 0`$ (`kappa_gt_mu_general_b`), strict positivity $`\kappa_* > 0`$ (required for subsonic approach from the upstream side of the sonic locus) holds **if and only if** $`\mu \ge 0 \lor G\alpha + b\mu > 0`$ (`kappa_gen_pos_iff`). When $`\mu < 0`$ and $`G\alpha + b\mu \le 0`$, $`\kappa_*`$ can be non-positive; this is proved sharp via the explicit counterexample `kappa_gen_neg_counterexample` ($`G=1, \alpha=1, \mu=-1, b=2 \implies X = \sqrt{2}/2 > 0`$, $`\kappa_* > \mu`$, yet $`\kappa_* = \sqrt{2}/2 - 1 < 0`$).
   - **Theorem 4d — Exact Rational Witness for Table 4B:** Proves the exact iff criterion `s_Linf_gen_pos_iff` for $`L^\infty`$-norm crossing $`s_{L^\infty} > 0`$, proves impossibility whenever $`b \ge 0`$ or $`\mu \le 0`$ (`s_Linf_gen_neg_of_b_nonneg_or_mu_nonpos`), and certifies the concrete Table 4B physical parameter point with an exact rational witness (`s_Linf_gen_pos_witness_table4b`: $`G = 6/5, \alpha = 233971/1752320, \mu = 94437/41440, b = -24/185 \implies \kappa_* > 0, s_{L^\infty} > 0, r_{\text{Frob}}(0) > 0`$).
   - **Exact 4×4 and 5×5 Primitive-Variable Linearized Euler Frobenius Spectra & `Filter.Tendsto` Residue Limits:** Derives the exact regular-EOS background acoustic gradient identity $`c_\rho/c^2 + c_p = 2\mathcal{G} - 1`$ (`c_minus_background_gradient_identity`), constructs explicit characteristic eigenvector matrices $`P_{4\times 4}, Q_{4\times 4}, P_{5\times 5}, Q_{5\times 5}`$ and proves $`P Q = I = Q P`$ and exact diagonalization $`Q A P`$, handles the subtle $`O(1/\xi)`$ reaction-pole coupling $`g_\lambda \propto \xi^{-1}`$ at $`\nu = 1/2`$ via `C_pole_from_primitive_B_pole` (proving upper-triangular invariance of the characteristic polynomial for arbitrary pole strength $`g_0`$), proves exact Frobenius indicial polynomials over general fields, $`\mathbb{R}`$, and $`\mathbb{C}`$ for all three regular-singular sonic horizons:
     - Planar $`\nu = 1/2`$ ($`4\times 4`$): $`\det(rI - M_\xi) = (r - (-1 - s/\kappa))(r - 1)r^2`$
     - Pathological two-step ($`5\times 5`$): $`\det(rI - M_\xi) = (r - (-1 - s/\kappa_*))r^4`$
     - Curved weakly-2D ($`4\times 4`$): $`\det(rI - M_\xi) = (r - (-1 - s/\kappa_{\text{curved}}))r^3`$
     and rigorously proves the analytic `Filter.Tendsto` residue limits $`\lim_{\xi\to 0}\xi A(\xi)^{-1} B(\xi)`$ (`tendsto_xi_smul_A_4x4_inv`, `tendsto_xi_smul_A_5x5_inv`, `tendsto_xi_smul_A_5x5_inv_mul`, `tendsto_xi_smul_A_4x4_inv_mul`).

---

## 4. Complete Certification Ledger (All 114 Public Declarations)

Every declaration listed below was independently checked in `ZndDetonation\Audit.lean` via `#print axioms` and verified to depend **strictly** on the standard Lean 4 axioms `[propext, Classical.choice, Quot.sound]`.

### 4.1 `ZndDetonation.RankineHugoniotCJ` (37 Public Theorems)

File: `e:\workspace\znd-experiments\ZndDetonation\RankineHugoniotCJ.lean` (plus 8 `private` helper lemmas: `tendsto_sq_atTop`, `hasDerivAt_g_A`, `g_A_pos`, `hasDerivAt_g_B`, `g_B_pos`, `hasDerivAt_g_AB`, `g_AB_pos`, `deltaS_CJ_eq`).

| # | Declaration | Line | Mathematical Content | Axioms (`#print axioms`) |
| :-: | :--- | :-: | :--- | :--- |
| 1 | `rh_enthalpy_iff_internal_energy` | 46 | Equivalence of enthalpy and internal-energy Rankine–Hugoniot jump equations | `[propext, Classical.choice, Quot.sound]` |
| 2 | `rh_from_conservation` | 57 | Derivation of Rayleigh slope and RH energy jump from 1D steady mass/momentum/energy conservation | `[propext, Classical.choice, Quot.sound]` |
| 3 | `rayleigh_forbidden_region` | 82 | Impossibility of $`(\Pi - 1)(V - 1) > 0`$ on any real Rayleigh line ($`m^2 > 0`$) | `[propext, Classical.choice, Quot.sound]` |
| 4 | `rayleigh_forbidden_arc_AB` | 103 | Exclusion of the open Hugoniot arc between constant-volume ($`A`$) and constant-pressure ($`B`$) states | `[propext, Classical.choice, Quot.sound]` |
| 5 | `polytropic_hugoniot_hyperbola` | 112 | Rectangular hyperbola $`(\Pi + \beta)(V - \beta) = 1 - \beta^2 + 2\beta\tilde{q}`$ for ideal polytropic gas | `[propext, Classical.choice, Quot.sound]` |
| 6 | `polytropic_hugoniot_compression_bound` | 139 | Strict lower bound $`V > (\gamma-1)/(\gamma+1)`$ on the positive-pressure Hugoniot branch | `[propext, Classical.choice, Quot.sound]` |
| 7 | `hugoniot_anchor_A` | 167 | Constant-volume anchor $`A`$: $`V=1 \iff \Pi = 1 + (\gamma-1)\tilde{q}`$ | `[propext, Classical.choice, Quot.sound]` |
| 8 | `hugoniot_anchor_B` | 181 | Constant-pressure anchor $`B`$: $`\Pi=1 \iff V = 1 + \frac{\gamma-1}{\gamma}\tilde{q}`$ | `[propext, Classical.choice, Quot.sound]` |
| 9 | `hugoniot_anchor_C` | 196 | Zero-pressure asymptote intercept $`C`$: $`\Pi=0 \iff V = \frac{\gamma+1}{\gamma-1} + 2\tilde{q}`$ | `[propext, Classical.choice, Quot.sound]` |
| 10 | `hugoniot_origin_iff_inert` | 210 | Hugoniot passes through $`(V,\Pi)=(1,1) \iff \tilde{q}=0`$ | `[propext, Classical.choice, Quot.sound]` |
| 11 | `vN_on_rayleigh_and_inert_hugoniot` | 237 | von Neumann spike state lies on both the Rayleigh line and the inert shock Hugoniot | `[propext, Classical.choice, Quot.sound]` |
| 12 | `CJ_on_rayleigh_and_sonic` | 252 | CJ state lies on the Rayleigh line and satisfies the exact sonic condition $`M_2 = 1`$ | `[propext, Classical.choice, Quot.sound]` |
| 13 | `vN_overpressure_double_CJ` | 266 | Exact overpressure doubling: $`\Pi_{\text{vN}} - 1 = 2(\Pi_{\text{CJ}} - 1)`$ | `[propext, Classical.choice, Quot.sound]` |
| 14 | `vN_volume_compression_double_CJ` | 275 | Exact specific-volume compression doubling: $`1 - V_{\text{vN}} = 2(1 - V_{\text{CJ}})`$ | `[propext, Classical.choice, Quot.sound]` |
| 15 | `vN_to_CJ_pressure_ratio` | 283 | Exact ratio $`\Pi_{\text{vN}}/\Pi_{\text{CJ}} = \frac{2\gamma M^2 - (\gamma-1)}{\gamma M^2 + 1}`$ | `[propext, Classical.choice, Quot.sound]` |
| 16 | `vN_to_CJ_pressure_ratio_tendsto` | 302 | Strong-detonation limit $`\lim_{M\to\infty} p_{\text{vN}}/p_{\text{CJ}} = 2`$ | `[propext, Classical.choice, Quot.sound]` |
| 17 | `T_CJ_minus_T_vN_factorization` | 323 | Exact algebraic factorization of $`T_{\text{CJ}} - T_{\text{vN}}`$ along the Rayleigh line | `[propext, Classical.choice, Quot.sound]` |
| 18 | `T_CJ_to_T_vN_tendsto` | 333 | Strong-detonation limit $`\lim_{M\to\infty} T_{\text{CJ}}/T_{\text{vN}} = \frac{\gamma}{2(\gamma-1)}`$ | `[propext, Classical.choice, Quot.sound]` |
| 19 | `T_CJ_to_T_vN_limit_gt_one_iff` | 389 | Strong-limit criterion $`\frac{\gamma}{2(\gamma-1)} > 1 \iff 1 < \gamma < 2`$ | `[propext, Classical.choice, Quot.sound]` |
| 20 | `T_CJ_gt_T_vN_iff` | 407 | Exact finite-$`M`$ criterion for $`T_{\text{CJ}} > T_{\text{vN}}`$ | `[propext, Classical.choice, Quot.sound]` |
| 21 | `hasDerivAt_T_rayleigh` | 428 | Exact derivative of temperature along the Rayleigh line | `[propext, Classical.choice, Quot.sound]` |
| 22 | `rayleigh_temp_max` | 446 | Rayleigh temperature attains its unique global maximum at $`M = 1/\sqrt{\gamma}`$ | `[propext, Classical.choice, Quot.sound]` |
| 23 | `K_param_pos` | 527 | Positivity of dimensionless CJ discriminant parameter $`K(\gamma, \tilde{q}) > 0`$ | `[propext, Classical.choice, Quot.sound]` |
| 24 | `M_CJ_reciprocal_symmetry` | 536 | Exact detonation/deflagration CJ Mach reciprocal identity $`M_{\text{CJ},+}\cdot M_{\text{CJ},-} = 1`$ | `[propext, Classical.choice, Quot.sound]` |
| 25 | `CJ_state_on_hugoniot` | 590 | Both CJ roots $`(V_{\text{CJ}}(M), \Pi_{\text{CJ}}(M))`$ lie identically on the reactive Hugoniot | `[propext, Classical.choice, Quot.sound]` |
| 26 | `w_CJ_particle_speed_symmetry` | 609 | Exact equality of dimensionless particle-speed magnitudes $`\lvert w_{\text{CJ},+} \rvert = \lvert w_{\text{CJ},-} \rvert`$ | `[propext, Classical.choice, Quot.sound]` |
| 27 | `deflagration_CJ_pressure_lower_bound` | 633 | Strict lower bound $`\Pi_{\text{CJ},-} > 1/(\gamma+1)`$ for CJ deflagrations | `[propext, Classical.choice, Quot.sound]` |
| 28 | `universal_entropy_ordering` | 852 | Strict universal entropy ordering $`s_{\text{CJ},+} < s_A < s_B < s_{\text{CJ},-}`$ for all $`\gamma > 1, \tilde{q} > 0`$ | `[propext, Classical.choice, Quot.sound]` |
| 29 | `general_eos_cj_first_deriv` | 961 | General-EOS `HasDerivAt` formula $`T\,s'(v) = \frac{1}{2}(v_0 - v)(p'(v) - \text{slope})`$ along Hugoniot | `[propext, Classical.choice, Quot.sound]` |
| 30 | `general_eos_cj_tangency_iff` | 990 | General-EOS equivalence: entropy stationarity $`s'(v)=0 \iff \text{Rayleigh–Hugoniot tangency}`$ | `[propext, Classical.choice, Quot.sound]` |
| 31 | `general_eos_entropy_mach_identity` | 1017 | General-EOS identity connecting $`s'(v)`$, isentropic slope $`-c^2/v^2`$, and $`1 - M_2^2`$ | `[propext, Classical.choice, Quot.sound]` |
| 32 | `secant_slope_deriv_zero_at_tangency` | 1051 | Zero derivative of the Rayleigh secant slope at a tangency point | `[propext, Classical.choice, Quot.sound]` |
| 33 | `general_eos_cj_first_deriv_eventually` | 1069 | Local neighborhood form of the first-derivative identity for second-derivative differentiation | `[propext, Classical.choice, Quot.sound]` |
| 34 | `general_eos_cj_second_deriv` | 1091 | General-EOS exact second derivative $`s''(v_{\text{CJ}})`$ in terms of $`p''(v_{\text{CJ}})`$ | `[propext, Classical.choice, Quot.sound]` |
| 35 | `general_eos_cj_sonic_and_second_deriv` | 1170 | General-EOS sonic theorem ($`M_2 = 1`$) and exact curvature formula with $`2\mathcal{G}_{\text{CJ}} + (\gamma_G)_{\text{CJ}}`$ | `[propext, Classical.choice, Quot.sound]` |
| 36 | `polytropic_gruneisen_bracket_pos` | 1237 | Strict positivity $`2\mathcal{G} + \gamma_G > 0`$ for ideal polytropic gases ($`\gamma > 1`$) | `[propext, Classical.choice, Quot.sound]` |
| 37 | `general_eos_subbranch_mach_classification` | 1262 | General-EOS Mach classification on strong ($`M_2 < 1`$) and weak ($`M_2 > 1`$) sub-branches | `[propext, Classical.choice, Quot.sound]` |

---

### 4.2 `ZndDetonation.AcousticHorizon` (19 Public Theorems + 9 Public Lemmas = 28 Declarations)

File: `e:\workspace\znd-experiments\ZndDetonation\AcousticHorizon.lean`.

| # | Declaration | Line | Mathematical Content | Axioms (`#print axioms`) |
| :-: | :--- | :-: | :--- | :--- |
| 38 | `Pi_CJ_pos` *(lemma)* | 77 | Positivity $`\Pi_{\text{CJ}}(\gamma, M) > 0`$ for $`\gamma > 1, M > 1`$ | `[propext, Classical.choice, Quot.sound]` |
| 39 | `G_ideal_pos` *(lemma)* | 83 | Positivity of ideal-gas fundamental derivative $`\mathcal{G} = (\gamma+1)/2 > 0`$ | `[propext, Classical.choice, Quot.sound]` |
| 40 | `sigma_ideal_pos` *(lemma)* | 87 | Positivity of ideal-gas CJ thermicity coefficient $`\sigma_{\text{CJ}} > 0`$ | `[propext, Classical.choice, Quot.sound]` |
| 41 | `eta_ideal_denom_pos` *(lemma)* | 94 | Strict positivity of the denominator in ideal-gas $`\eta(\lambda)`$ | `[propext, Classical.choice, Quot.sound]` |
| 42 | `ideal_gas_eta_exact` | 106 | Exact closed-form $`\eta(\lambda) = 1 - M(\lambda)^2`$ along the ideal-gas CJ Rayleigh line | `[propext, Classical.choice, Quot.sound]` |
| 43 | `ideal_gas_eta_sqrt_asymptotic` | 120 | Ideal-gas square-root sonic-horizon scaling $`\lim_{\lambda\to 1^-} \eta(\lambda)/\sqrt{1-\lambda} = \sqrt{2\mathcal{G}\sigma_{\text{CJ}}}`$ | `[propext, Classical.choice, Quot.sound]` |
| 44 | `rayleigh_eta_deriv_at_cj` | 156 | General-EOS Rayleigh derivative $`d\eta/dv\bigr\vert_{\text{CJ}} = 2\mathcal{G}_{\text{CJ}}/v_{\text{CJ}}`$ | `[propext, Classical.choice, Quot.sound]` |
| 45 | `rayleigh_eta_deriv_tendsto` | 184 | Continuity limit of $`d\eta/dv`$ approaching the CJ sonic point | `[propext, Classical.choice, Quot.sound]` |
| 46 | `general_eos_eta_sq_deriv` | 234 | General-EOS `HasDerivAt` identity $`\frac{d(\eta^2)}{d\lambda} = -2\mathcal{G}_{\text{CJ}}\sigma_{\text{CJ}}`$ at CJ | `[propext, Classical.choice, Quot.sound]` |
| 47 | `general_eos_sqrt_law` | 286 | Theorem 1 (general EOS): $`\lim_{\lambda\to 1^-}(1-M(\lambda))/\sqrt{1-\lambda} = \sqrt{\mathcal{G}_{\text{CJ}}\sigma_{\text{CJ}}/2}`$ | `[propext, Classical.choice, Quot.sound]` |
| 48 | `general_eos_sqrt_law_from_znd` | 413 | Theorem 1 derived directly from the general-EOS ZND thermicity ODE | `[propext, Classical.choice, Quot.sound]` |
| 49 | `surface_gravity_c_cancellation` | 488 | Exact algebraic cancellation of $`c_{\text{CJ}}`$ in acoustic surface gravity $`\kappa_{\text{hor}}`$ | `[propext, Classical.choice, Quot.sound]` |
| 50 | `tendsto_rpow_pos_nhdsGT_zero` *(lemma)* | 530 | Right-hand limit $`x^p \to 0`$ as $`x \to 0^+`$ for $`p > 0`$ | `[propext, Classical.choice, Quot.sound]` |
| 51 | `tendsto_rpow_neg_nhdsGT_zero` *(lemma)* | 539 | Right-hand divergence $`x^p \to +\infty`$ as $`x \to 0^+`$ for $`p < 0`$ | `[propext, Classical.choice, Quot.sound]` |
| 52 | `surface_gravity_trichotomy` | 558 | Theorem 2a: $`\kappa_{\text{hor}}`$ trichotomy at $`\nu = 1/2`$ ($`\infty`$ for $`\nu<1/2`$, exact finite value at $`\nu=1/2`$, $`0`$ for $`\nu>1/2`$) | `[propext, Classical.choice, Quot.sound]` |
| 53 | `rpow_neg_integral_eq_of_ne_one` *(lemma)* | 585 | Exact `intervalIntegral` evaluation of $`\int_\delta^1 x^{-\alpha}\,dx`$ for $`\alpha \neq 1`$ | `[propext, Classical.choice, Quot.sound]` |
| 54 | `rpow_neg_one_integral_eq` *(lemma)* | 598 | Exact `intervalIntegral` evaluation of $`\int_\delta^1 x^{-1}\,dx = -\ln\delta`$ | `[propext, Classical.choice, Quot.sound]` |
| 55 | `rpow_neg_integral_trichotomy` *(lemma)* | 605 | Convergence/divergence trichotomy of $`\int_0^1 x^{-\alpha}\,dx`$ at $`\alpha = 1`$ | `[propext, Classical.choice, Quot.sound]` |
| 56 | `reaction_length_trichotomy` | 682 | Theorem 2b: Reaction-zone length $`L_{\text{rxn}}`$ finite iff $`\nu < 1`$, infinite for $`\nu \ge 1`$ | `[propext, Classical.choice, Quot.sound]` |
| 57 | `acoustic_return_time_trichotomy` | 696 | Theorem 2c: Acoustic return time $`T_{\text{ret}}`$ finite iff $`\nu < 1/2`$, infinite for $`\nu \ge 1/2`$ | `[propext, Classical.choice, Quot.sound]` |
| 58 | `finite_length_extremal_window` | 737 | Finite-length extremal horizon window $`\nu \in (1/2, 1)`$ ($`L_{\text{rxn}} < \infty`$, $`T_{\text{ret}} = \infty`$, $`\kappa_{\text{hor}} = 0`$) | `[propext, Classical.choice, Quot.sound]` |
| 59 | `shrinking_sphere_finite_length_extremal` | 749 | Explicit specialization of the finite-length extremal window to $`\nu = 2/3`$ (shrinking-sphere kinetics) | `[propext, Classical.choice, Quot.sound]` |
| 60 | `peano_nonuniqueness_nu_zero` | 763 | Explicit one-parameter solution family demonstrating Peano non-uniqueness at $`\nu = 0`$ | `[propext, Classical.choice, Quot.sound]` |
| 61 | `curved_saddle_balance_exists` | 823 | Existence and uniqueness of the curved sonic saddle balance $`\sigma k (1-\lambda_*)^\nu = K\,\Delta u`$ for $`K>0`$ | `[propext, Classical.choice, Quot.sound]` |
| 62 | `curved_surface_gravity_exact_formula` | 841 | Theorem 3a: Exact closed-form curved surface gravity $`\kappa_{\text{curved}}(K)`$ | `[propext, Classical.choice, Quot.sound]` |
| 63 | `beta_K_specializations` | 916 | Exact scaling exponent $`\beta_K = (2\nu - 1)/(2\nu)`$ values at $`\nu \in \{1/2, 2/3, 1, 2\}`$ ($`0, 1/4, 1/2, 3/4`$) and $`0 < \beta_K(\nu) < 1`$ for $`\nu > 1/2`$ | `[propext, Classical.choice, Quot.sound]` |
| 64 | `kappa_curved_nu_half_planar` | 938 | Exact agreement of $`\kappa_{\text{curved}}`$ with planar $`\kappa_{\text{hor}}`$ at $`\nu = 1/2`$ | `[propext, Classical.choice, Quot.sound]` |
| 65 | `spontaneous_extremality_breaking` | 965 | Theorem 3b: $`\kappa_{\text{curved}}(K) > 0`$ for all $`K > 0`$ and $`\lim_{K\to 0^+}\kappa_{\text{curved}}(K) = 0`$ for every $`\nu > 1/2`$ | `[propext, Classical.choice, Quot.sound]` |

---

### 4.3 `ZndDetonation.PathologicalFrobenius` (49 Public Theorems)

File: `e:\workspace\znd-experiments\ZndDetonation\PathologicalFrobenius.lean` (plus 2 `private` helper theorems: `tendsto_xi_div_sub_linear`, `tendsto_xi_div_neg_mul`).

| # | Declaration | Line | Mathematical Content | Axioms (`#print axioms`) |
| :-: | :--- | :-: | :--- | :--- |
| 66 | `sequential_saddle_identities` | 63 | Two-step sequential exothermic–endothermic sonic saddle balance identities | `[propext, Classical.choice, Quot.sound]` |
| 67 | `sequential_alpha_chem_pos` | 77 | Strict positivity $`\alpha_{\text{chem}} > 0`$ at the sequential sonic saddle | `[propext, Classical.choice, Quot.sound]` |
| 68 | `sequential_saddle_lam1_formula` | 114 | Explicit closed-form $`\lambda_{1,*}`$ at the sequential sonic saddle | `[propext, Classical.choice, Quot.sound]` |
| 69 | `sequential_alpha_chem_scaled_pos` | 134 | Scaled positivity of $`\alpha_{\text{chem}}`$ in dimensionless parameters | `[propext, Classical.choice, Quot.sound]` |
| 70 | `vieta_saddle_sum_prod` | 155 | Vieta sum and product identities for the quadratic sonic-saddle characteristic equation | `[propext, Classical.choice, Quot.sound]` |
| 71 | `vieta_hyperbolic_saddle_iff` | 173 | Exact iff criterion for real opposite-sign (hyperbolic saddle) characteristic roots | `[propext, Classical.choice, Quot.sound]` |
| 72 | `vieta_hyperbolic_saddle_roots_iff` | 209 | Explicit root-ordering characterization ($`\lambda_- < 0 < \lambda_+`$) of the hyperbolic saddle | `[propext, Classical.choice, Quot.sound]` |
| 73 | `kappa_gen_zero_eq_b0` | 247 | Exact reduction of general-$`b`$ $`\kappa_{\text{gen}}`$ to the constant-sound-speed formula at $`b = 0`$ | `[propext, Classical.choice, Quot.sound]` |
| 74 | `kappa_gt_mu_unconditional_b_zero` | 259 | Unconditional Theorem 4b bound $`\kappa_* > \mu`$ and $`\kappa_* > 0`$ when $`b = 0`$ | `[propext, Classical.choice, Quot.sound]` |
| 75 | `kappa_gt_mu_general_b` | 300 | Unconditional bound $`\kappa_{\text{gen}} > \mu`$ for all real $`(b, \mu)`$ when $`G > 0, \alpha > 0`$ | `[propext, Classical.choice, Quot.sound]` |
| 76 | `kappa_gen_pos_iff` | 337 | Sharp iff criterion: $`\kappa_{\text{gen}} > 0 \iff \mu \ge 0 \lor G\alpha + b\mu > 0`$ | `[propext, Classical.choice, Quot.sound]` |
| 77 | `kappa_gen_pos_of_nonneg_mu_or_nonpos_b` | 375 | Sufficient positivity corollary: $`\mu \ge 0 \lor b \le 0 \implies \kappa_{\text{gen}} > 0`$ | `[propext, Classical.choice, Quot.sound]` |
| 78 | `kappa_gen_neg_counterexample` | 392 | Explicit counterexample ($`G=1, \alpha=1, \mu=-1, b=2`$) where $`\kappa_{\text{gen}} > \mu`$ yet $`\kappa_{\text{gen}} < 0`$ | `[propext, Classical.choice, Quot.sound]` |
| 79 | `l2_crossing_threshold_iff` | 418 | Theorem 4c: exact $`L^2`$-crossing threshold $`s_{L^2} > 0 \iff r_{\text{Frob}}(0) > -1/2 \iff \mu > 0 \land 4\mu^2 > G\alpha`$ | `[propext, Classical.choice, Quot.sound]` |
| 80 | `sn_ia_photodisintegration_regime` | 476 | Type Ia supernova photodisintegration regime certification | `[propext, Classical.choice, Quot.sound]` |
| 81 | `high_E1_condensation_l2_window` | 489 | High-activation-energy condensation $`L^2`$-crossing parameter window | `[propext, Classical.choice, Quot.sound]` |
| 82 | `s_Linf_gen_eq_sub_X` | 517 | Exact algebraic identity $`s_{L^\infty,\text{gen}} = \mu - X_{\text{gen}}`$ | `[propext, Classical.choice, Quot.sound]` |
| 83 | `r_Frob_gen_zero_eq` | 522 | Exact static Frobenius exponent $`r_{\text{Frob,gen}}(0) = s_{L^\infty,\text{gen}} / \kappa_{\text{gen}}`$ | `[propext, Classical.choice, Quot.sound]` |
| 84 | `r_Frob_gen_zero_pos_iff` | 530 | Exact sign equivalence $`r_{\text{Frob,gen}}(0) > 0 \iff s_{L^\infty,\text{gen}} > 0`$ when $`\kappa_{\text{gen}} > 0`$ | `[propext, Classical.choice, Quot.sound]` |
| 85 | `s_Linf_gen_pos_iff` | 538 | Theorem 4d: exact iff characterization $`s_{L^\infty,\text{gen}} > 0 \iff \mu > 0 \land G\alpha + b\mu < 0`$ | `[propext, Classical.choice, Quot.sound]` |
| 86 | `s_Linf_gen_neg_of_b_nonneg_or_mu_nonpos` | 583 | Impossibility of $`s_{L^\infty,\text{gen}} > 0`$ whenever $`b \ge 0`$ or $`\mu \le 0`$ | `[propext, Classical.choice, Quot.sound]` |
| 87 | `s_Linf_gen_pos_witness_table4b` | 615 | Exact rational witness certifying Table 4B ($`G=6/5, \alpha=233971/1752320, \mu=94437/41440, b=-24/185`$) | `[propext, Classical.choice, Quot.sound]` |
| 88 | `c_minus_background_gradient_identity` | 696 | General-EOS identity $`c_\rho/c^2 + c_p = 2\mathcal{G} - 1`$ connecting background gradient to $`\mathcal{G}`$ | `[propext, Classical.choice, Quot.sound]` |
| 89 | `P_4x4_mul_Q_4x4` | 755 | Right inverse $`P_{4\times 4} Q_{4\times 4} = I_4`$ | `[propext, Classical.choice, Quot.sound]` |
| 90 | `Q_4x4_mul_P_4x4` | 762 | Left inverse $`Q_{4\times 4} P_{4\times 4} = I_4`$ | `[propext, Classical.choice, Quot.sound]` |
| 91 | `det_Q_4x4` | 770 | Exact determinant $`\det(Q_{4\times 4})`$ | `[propext, Classical.choice, Quot.sound]` |
| 92 | `det_P_4x4` | 776 | Exact determinant $`\det(P_{4\times 4})`$ | `[propext, Classical.choice, Quot.sound]` |
| 93 | `isUnit_det_P_4x4` | 787 | Invertibility (`IsUnit`) of $`\det(P_{4\times 4})`$ for $`\rho \neq 0, c \neq 0`$ | `[propext, Classical.choice, Quot.sound]` |
| 94 | `Q_4x4_mul_A_4x4_mul_P_4x4` | 795 | Exact characteristic diagonalization $`Q_{4\times 4} A_{4\times 4} P_{4\times 4} = \mathrm{diag}(u-c, u+c, u, u)`$ | `[propext, Classical.choice, Quot.sound]` |
| 95 | `A_4x4_mul_inv` | 802 | Exact matrix inverse $`A_{4\times 4} A_{4\times 4}^{-1} = I_4`$ away from sonic/contact singularities | `[propext, Classical.choice, Quot.sound]` |
| 96 | `det_sub_conj` | 838 | Similarity invariance $`\det(rI - P M Q) = \det(rI - M)`$ for $`PQ = I = QP`$ | `[propext, Classical.choice, Quot.sound]` |
| 97 | `C_pole_from_primitive_B_pole` | 880 | Characteristic projection of the $`\nu = 1/2`$ $`O(1/\xi)`$ reaction-pole matrix $`B_{\text{pole}}`$ | `[propext, Classical.choice, Quot.sound]` |
| 98 | `frobenius_4x4_nu_half_spectrum_field` | 907 | Exact $`4\times 4`$ $`\nu = 1/2`$ Frobenius indicial polynomial over any field $`\mathbb{F}`$ | `[propext, Classical.choice, Quot.sound]` |
| 99 | `frobenius_4x4_nu_half_spectrum` | 949 | Exact $`4\times 4`$ $`\nu = 1/2`$ Frobenius spectrum over $`\mathbb{R}`$: $`\{-1 - s/\kappa, 1, 0, 0\}`$ | `[propext, Classical.choice, Quot.sound]` |
| 100 | `frobenius_4x4_nu_half_spectrum_complex` | 978 | Exact $`4\times 4`$ $`\nu = 1/2`$ Frobenius spectrum over $`\mathbb{C}`$: $`\{-1 - s/\kappa, 1, 0, 0\}`$ | `[propext, Classical.choice, Quot.sound]` |
| 101 | `P_5x5_mul_Q_5x5` | 1022 | Right inverse $`P_{5\times 5} Q_{5\times 5} = I_5`$ | `[propext, Classical.choice, Quot.sound]` |
| 102 | `Q_5x5_mul_P_5x5` | 1029 | Left inverse $`Q_{5\times 5} P_{5\times 5} = I_5`$ | `[propext, Classical.choice, Quot.sound]` |
| 103 | `Q_5x5_mul_A_5x5_mul_P_5x5` | 1036 | Exact characteristic diagonalization $`Q_{5\times 5} A_{5\times 5} P_{5\times 5} = \mathrm{diag}(u-c, u+c, u, u, u)`$ | `[propext, Classical.choice, Quot.sound]` |
| 104 | `A_5x5_mul_inv` | 1043 | Exact matrix inverse $`A_{5\times 5} A_{5\times 5}^{-1} = I_5`$ | `[propext, Classical.choice, Quot.sound]` |
| 105 | `frobenius_5x5_pathological_spectrum_field` | 1106 | Exact $`5\times 5`$ pathological two-step Frobenius indicial polynomial over any field $`\mathbb{F}`$ | `[propext, Classical.choice, Quot.sound]` |
| 106 | `frobenius_5x5_pathological_spectrum` | 1167 | Exact $`5\times 5`$ pathological Frobenius spectrum over $`\mathbb{R}`$: $`\{-1 - s/\kappa_*, 0, 0, 0, 0\}`$ | `[propext, Classical.choice, Quot.sound]` |
| 107 | `frobenius_5x5_pathological_spectrum_complex` | 1196 | Exact $`5\times 5`$ pathological Frobenius spectrum over $`\mathbb{C}`$: $`\{-1 - s/\kappa_*, 0, 0, 0, 0\}`$ | `[propext, Classical.choice, Quot.sound]` |
| 108 | `frobenius_4x4_curved_spectrum_field` | 1246 | Exact $`4\times 4`$ curved weakly-2D Frobenius indicial polynomial over any field $`\mathbb{F}`$ | `[propext, Classical.choice, Quot.sound]` |
| 109 | `frobenius_4x4_curved_spectrum` | 1299 | Exact $`4\times 4`$ curved Frobenius spectrum over $`\mathbb{R}`$: $`\{-1 - s/\kappa_{\text{curved}}, 0, 0, 0\}`$ | `[propext, Classical.choice, Quot.sound]` |
| 110 | `frobenius_4x4_curved_spectrum_complex` | 1325 | Exact $`4\times 4`$ curved Frobenius spectrum over $`\mathbb{C}`$: $`\{-1 - s/\kappa_{\text{curved}}, 0, 0, 0\}`$ | `[propext, Classical.choice, Quot.sound]` |
| 111 | `tendsto_xi_smul_A_4x4_inv` | 1364 | Analytic `Filter.Tendsto` residue limit $`\lim_{\xi\to 0} \xi A_{4\times 4}(\xi)^{-1} = -\frac{1}{\kappa} P_{4\times 4} E_{00} Q_{4\times 4}`$ | `[propext, Classical.choice, Quot.sound]` |
| 112 | `tendsto_xi_smul_A_5x5_inv` | 1418 | Analytic `Filter.Tendsto` residue limit $`\lim_{\xi\to 0} \xi A_{5\times 5}(\xi)^{-1} = -\frac{1}{\kappa_*} P_{5\times 5} E_{00} Q_{5\times 5}`$ | `[propext, Classical.choice, Quot.sound]` |
| 113 | `tendsto_xi_smul_A_5x5_inv_mul` | 1475 | Analytic `Filter.Tendsto` limit of full $`5\times 5`$ Frobenius residue matrix $`\lim_{\xi\to 0} \xi A_{5\times 5}(\xi)^{-1} B(\xi)`$ | `[propext, Classical.choice, Quot.sound]` |
| 114 | `tendsto_xi_smul_A_4x4_inv_mul` | 1489 | Analytic `Filter.Tendsto` limit of full $`4\times 4`$ Frobenius residue matrix $`\lim_{\xi\to 0} \xi A_{4\times 4}(\xi)^{-1} B(\xi)`$ | `[propext, Classical.choice, Quot.sound]` |

---

## 5. Sign-Off

The Lean 4 formalization in `e:\workspace\znd-experiments` is **complete, kernel-certified, axiom-clean, warning-free, and strictly isolated** from `e:\workspace\nightwatch`. All acceptance criteria of the Phase 2 formalization audit are satisfied with zero open defects.
