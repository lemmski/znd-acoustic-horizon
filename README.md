# ZND Detonation Theory & Acoustic-Horizon Formal Verification (`znd-acoustic-horizon`)

Machine-checked **Lean 4.36.0 + Mathlib4 (`v4.36.0`)** formal proofs, independent **Python/NumPy** numerical verification scripts, and a complete theoretical and applications monograph on classical **Rankine–Hugoniot / Chapman–Jouguet / Zel'dovich–von Neumann–Döring (ZND)** detonation theory, **acoustic-horizon extremality**, the critical reaction order $`\nu_c = 1/2`$, **spontaneous extremality breaking**, and **linearized reactive-Euler Frobenius spectra**.

> **Documentation language note:** This README, the Lean 4 formalization (`ZndDetonation/*.lean`), the Lean verification report (`docs/lean_verification.md`), and the Python verification scripts (`python/*.py`) are in **English**. The full monograph chapters and peer-review audit (`docs/theory.md`, `docs/novel_observation.md`, `docs/applications.md`, `docs/verification.md`) are written in **Finnish** with standard international English/LaTeX technical terminology.

---

## Formal Verification Status

| Metric | Verified Result |
| :--- | :--- |
| **Toolchain** | `leanprover/lean4:v4.36.0` · Mathlib4 `v4.36.0` (`relaxedAutoImplicit = false`) |
| **Certified Public Declarations** | **114** total (**105** `theorem`s + **9** `lemma`s; plus 10 `private` helpers) |
| **Build & Elaboration** | `0` errors · `0` warnings · `0` `sorry` / `admit` / `native_decide` / custom `axiom` |
| **Kernel Axioms (`Audit.lean`)** | Exclusively standard Lean 4 axioms: `[propext, Classical.choice, Quot.sound]` |
| **Numerical Verification** | 100% assertion-checked via self-contained Python 3 + NumPy suites |

---

## Highlights of the Three Lean 4 Modules

### 1. `ZndDetonation/RankineHugoniotCJ.lean` — 37 Certified Theorems
Classical 1D steady detonation theory, both for ideal polytropic gases and for fully general equations of state (`HasDerivAt`):
- **Rankine–Hugoniot & Rayleigh Geometry:** Equivalence of enthalpy and internal-energy jump conditions, forbidden Quadrant I/III Rayleigh region (open arc $`A\text{–}B`$), polytropic Hugoniot rectangular hyperbola, strict asymptotic compression bound $`V > (\gamma - 1)/(\gamma + 1)`$, and exact anchor points $`A, B, C`$.
- **von Neumann Spike & Midpoint Laws:** Exact overpressure and compression doubling ($`\Pi_{\text{vN}} - 1 = 2(\Pi_{\text{CJ}} - 1)`$, $`1 - V_{\text{vN}} = 2(1 - V_{\text{CJ}})`$), exact ratio $`\Pi_{\text{vN}}/\Pi_{\text{CJ}} = 2 - 1/\Pi_{\text{CJ}} \to 2`$ as $`M \to \infty`$, exact $`T_{\text{CJ}} - T_{\text{vN}}`$ factorization and strong-detonation limit $`T_{\text{CJ}}/T_{\text{vN}} \to \gamma/(2(\gamma - 1)) > 1 \iff 1 < \gamma < 2`$, and the unique Rayleigh temperature peak at $`M_{\text{loc}} = 1/\sqrt{\gamma}`$.
- **CJ Symmetries & Strict Universal Entropy Ordering:** Exact Mach reciprocity $`M_{\text{CJ},+}\cdot M_{\text{CJ},-} = 1`$, particle-speed symmetry $`\lvert w_{\text{CJ},+} \rvert = \lvert w_{\text{CJ},-} \rvert`$, deflagration pressure bound $`\Pi_{\text{CJ},-} > 1/(\gamma + 1)`$, and the strict universal entropy chain $`\Delta s(J_+) < \Delta s(A) < \Delta s(B) < \Delta s(J_-)`$ for all $`\gamma > 1, \tilde{q} > 0`$.
- **General-EOS CJ Calculus:** Derivation of $`T\,s'(v) = 0 \iff \text{Rayleigh tangency} \iff M_2 = 1`$, exact second-derivative curvature theorem proving strict entropy minimum ($`s'' > 0`$) at upper CJ ($`J_+`$) and strict maximum ($`s'' < 0`$) at lower CJ ($`J_-`$), and sub-branch Mach classification.

### 2. `ZndDetonation/AcousticHorizon.lean` — 28 Certified Declarations (19 Theorems + 9 Lemmas)
Formalization of **Theorems 1–3** of the acoustic-horizon theory:
- **Theorem 1 — General-EOS Square-Root Law:** Exact ideal-gas sonic parameter $`\eta(\lambda) = 1 - M(\lambda)^2`$ and general-EOS `HasDerivAt` proof directly from the ZND thermicity ODE showing:

```math
\lim_{\lambda \to 1^-} \frac{c(\lambda) - u(\lambda)}{\sqrt{1 - \lambda}} = c_{\text{CJ}}\sqrt{\mathcal{G}_{\text{CJ}}\sigma_{\text{CJ}}}.
```

- **Theorem 2 — Critical-Order** $`\nu_c = 1/2`$ **Trichotomy & Peano Non-Uniqueness:** Exact $`c_{\text{CJ}}`$ cancellation in acoustic surface gravity $`\kappa_H`$, complete trichotomy around $`\nu_c = 1/2`$ ($`\kappa_{\text{CJ}} = +\infty`$ for $`\nu < 1/2`$, exact finite $`\frac{1}{2}\sqrt{\mathcal{G}_{\text{CJ}}\sigma_{\text{CJ}}}\,k_{\text{CJ}} > 0`$ at $`\nu = 1/2`$, and extremal $`\kappa_{\text{CJ}} = 0`$ for $`\nu > 1/2`$), improper-integral trichotomies (`intervalIntegral`) for reaction-zone length (critical at $`\nu = 1`$) and acoustic return time (critical at $`\nu = 1/2`$), certification of the finite-length extremal window $`\nu \in (1/2, 1)`$ (including shrinking-sphere $`\nu = 2/3`$), and an explicit Peano non-uniqueness family at $`\nu = 0`$ breaking causal isolation in finite time.
- **Theorem 3 — Spontaneous Extremality Breaking by Wavefront Curvature:** Existence/uniqueness of the curved sonic saddle balance for $`K > 0`$, exact curved surface gravity scaling $`\kappa_{\text{curved}}(K) \propto K^{\beta_K(\nu)}`$, exact specializations $`\beta_K \in \{0, 1/4, 1/2, 3/4\}`$ at $`\nu \in \{1/2, 2/3, 1, 2\}`$, reduction to the planar $`\nu = 1/2`$ surface gravity, and spontaneous breaking ($`\kappa_{\text{curved}}(K) > 0`$ for all $`K > 0`$ while $`\kappa_{\text{curved}}(K) \to 0^+`$ as $`K \to 0^+`$ for every $`\nu > 1/2`$), with exact scaling exponent:

```math
\beta_K(\nu) = 1 - \frac{1}{2\nu}.
```

### 3. `ZndDetonation/PathologicalFrobenius.lean` — 49 Certified Theorems
Formalization of **Theorem 4** and exact symbolic $`4\times 4`$ and $`5\times 5`$ linearized reactive-Euler Frobenius spectra:
- **Sequential Pathological Saddle & Universal Bound (Theorems 4a–4b):** Unconditional positivity $`\alpha_{\text{chem}} > 0`$ for two-step exothermic–endothermic ($`A \to B \to C`$) reactions, Vieta iff characterization of hyperbolic sonic saddles, unconditional thermoacoustic horizon bound $`\kappa_* > \mu_{\text{chem}}`$ for all real $`(b, \mu)`$, and unconditional $`L^\infty`$ spectral protection ($`s_{L^\infty} = \mu_{\text{chem}} - \kappa_* < 0`$) when $`b_* = 0`$.
- **Lean-Discovered Sharp Positivity Refinement (`kappa_gen_pos_iff`) & Counterexample:** Formalization revealed that while $`\kappa_* > \mu`$ holds unconditionally for general composition-dependent sound speed $`b \in \mathbb{R}`$, strict positivity $`\kappa_* > 0`$ holds **if and only if** $`\mu \ge 0 \lor G\alpha + b\mu > 0`$, certified sharp by the explicit counterexample `kappa_gen_neg_counterexample` ($`G = 1, \alpha = 1, \mu = -1, b = 2 \implies X > 0`$ and $`\kappa_* > \mu`$, yet $`\kappa_* = \sqrt{2}/2 - 1 < 0`$).
- **Regularity Crossings (Theorems 4c–4d):** Exact $`L^2`$ crossing threshold $`s_{L^2} > 0 \iff r_{\text{Frob}}(0) > -1/2 \iff \mu > 0 \land 4\mu^2 > G\alpha`$ (analogue of the Strong Cosmic Censorship $`\beta = 1/2`$ threshold), certification of Type Ia supernova photodisintegration and high-$`E_1`$ condensation regimes, exact $`b_* \neq 0`$ $`L^\infty`$ crossing iff criterion `s_Linf_gen_pos_iff` ($`s_{L^\infty,\text{gen}} > 0 \iff \mu > 0 \land G\alpha + b\mu < 0`$), and an exact rational witness (`s_Linf_gen_pos_witness_table4b`) certifying Table 4B.
- **Exact Symbolic Linearized Euler Frobenius Spectra (4×4 & 5×5):** Over general fields, $`\mathbb{R}`$, and $`\mathbb{C}`$: explicit primitive-to-characteristic diagonalizations ($`PQ = I = QP`$, $`QAP = \operatorname{diag}`$), general-EOS background acoustic gradient identity, exact $`O(1/\xi)`$ reaction-pole projection at $`\nu = 1/2`$, analytic `Filter.Tendsto` residue limits $`\lim_{\xi \to 0^+} \xi A(\xi)^{-1} B(\xi)`$, and exact determinant factorizations giving:
  - Planar $`\nu = 1/2`$ ($`4\times 4`$): $`\{-1 - s/\kappa,\; 1,\; 0,\; 0\}`$
  - Pathological two-step ($`5\times 5`$, general $`G, \mu, b`$): $`\{-1 - (s - \mu + b/2)/\kappa,\; 0,\; 0,\; 0,\; 0\}`$
  - Curved weakly-2D ($`4\times 4`$): $`\{-1 - (s - \mu_{\text{curved}})/\kappa,\; 0,\; 0,\; 0\}`$

---

## Repository Structure

```text
znd-acoustic-horizon/
├── lakefile.toml                            # Lake project config (Mathlib4 v4.36.0, strict auto-implicits)
├── lean-toolchain                           # leanprover/lean4:v4.36.0
├── lake-manifest.json                       # Pinned Mathlib4 and dependency revisions
├── ZndDetonation.lean                       # Root Lean library importing all 3 proof modules
├── ZndDetonation/
│   ├── RankineHugoniotCJ.lean               # 37 theorems: RH, polytropic & general-EOS CJ theory
│   ├── AcousticHorizon.lean                 # 28 declarations: Theorems 1–3, ν_c = 1/2, Peano, curvature law
│   ├── PathologicalFrobenius.lean           # 49 theorems: Theorem 4, sharp κ > 0 iff, 4×4 & 5×5 spectra
│   └── Audit.lean                           # Independent #print axioms audit across all 114 declarations
├── docs/
│   ├── lean_verification.md                 # Complete Lean 4 certification ledger (English)
│   ├── theory.md                            # Rankine–Hugoniot, CJ & ZND theory monograph (Finnish)
│   ├── novel_observation.md                 # Acoustic-horizon extremality & Frobenius synthesis (Finnish)
│   ├── applications.md                      # Applications: SNe Ia, shock physics, nanodiamonds, RDE (Finnish)
│   └── verification.md                      # Independent mathematical & literature audit report (Finnish)
└── python/
    ├── verify_theory.py                     # Numerical & RK4/saddle ODE verification of theory.md
    └── verify_novel_observation.py          # Multi-EOS, 4×4/5×5 spectrum & C_- peeling verification
```

---

## Reproduction Instructions

### 1. Lean 4 Formal Verification

Requires [elan](https://github.com/leanprover/elan) (automatically selects `leanprover/lean4:v4.36.0` from `lean-toolchain`). Always fetch the prebuilt Mathlib4 `.olean` cache before building so Mathlib is not compiled from source:

```bash
git clone https://github.com/lemmski/znd-acoustic-horizon.git
cd znd-acoustic-horizon

# Download prebuilt Mathlib4 v4.36.0 oleans
lake exe cache get

# Build the entire ZndDetonation library (0 errors, 0 warnings)
lake build

# Run the independent kernel axiom audit on all 114 public declarations
lake env lean ZndDetonation/Audit.lean
```

Every line of output from `ZndDetonation/Audit.lean` prints exclusively standard axioms (`[propext, Classical.choice, Quot.sound]`), with zero `sorryAx`, zero custom axioms, and zero `Lean.ofReduceBool`.

### 2. Python Numerical Verification

Requires Python 3 and NumPy (`pip install numpy`):

```bash
python python/verify_theory.py
python python/verify_novel_observation.py
```

Both scripts execute self-contained algebraic, multi-EOS (ideal gas, Noble–Abel, radiation-gas plasma), direct ZND/pathological ODE integration, and linearized Euler Frobenius spectrum assertions, exiting with code `0` on full pass.
