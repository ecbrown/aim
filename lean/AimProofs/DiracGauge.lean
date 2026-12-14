/- Copyright (C) 2026 Eric Brown -/
/-
Gauge covariance of the Dirac equation, and gauge invariance of the density, the current and the symmetrised
first-order Lagrangian density.

Two conventions, each as already used in this library.

Covariant, natural units (`AimProofs/Dirac.lean`): `ψ' = exp(-i q χ) ψ`, `A'_μ = A_μ + ∂_μ χ`.

Atomic units, electron charge -1 (`AimProofs/OpenRegion.lean`): `ψ' = exp(i χ / c) ψ`, `A' = A - ∇χ`,
`φ' = φ + ∂_t χ / c`; the electric field `-∇φ - ∂_t A / c` and the magnetic field are unchanged.
-/
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.Complex.RealDeriv
import Mathlib.Analysis.Calculus.FDeriv.Symmetric
import AimProofs.Dirac
import AimProofs.DiracCurrent
import AimProofs.OpenRegion

open Matrix Complex ComplexConjugate

namespace AimProofs.Gauge

section Covariant

variable {d s : Type*} [Fintype d] [Fintype s]

/-- At one point: the Dirac operator transforms covariantly. `L μ` stands for `∂_μ χ`, `u` for the phase. -/
theorem diracOp_gauge_pointwise (γ : d → Matrix s s ℂ) (A L : d → ℝ) (q m : ℝ) (u : ℂ) (ψ : s → ℂ) (dψ : d → s → ℂ) :
    diracOp γ (fun μ => A μ + L μ) q m (u • ψ) (fun μ => u • (dψ μ - (I * (q * L μ : ℝ)) • ψ))
      = u • diracOp γ A q m ψ dψ := by
  unfold diracOp
  rw [smul_sub, Finset.smul_sum, smul_comm u (m : ℂ)]
  congr 1
  refine Finset.sum_congr rfl fun μ _ => ?_
  rw [← mulVec_smul]
  congr 1
  funext a
  simp only [Pi.sub_apply, Pi.smul_apply, smul_eq_mul]
  push_cast
  linear_combination (-(u * (q : ℂ) * (L μ : ℂ) * ψ a)) * I_mul_I

/-- At one point: the symmetrised first-order Lagrangian is multiplied by `v u`, where the row spinor is
multiplied by `v`. -/
theorem diracLagrangian_gauge_pointwise (γ : d → Matrix s s ℂ) (A L : d → ℝ) (q m : ℝ) (u v : ℂ)
    (ψ : s → ℂ) (dψ : d → s → ℂ) (φ : s → ℂ) (dφ : d → s → ℂ) :
    diracLagrangian γ (fun μ => A μ + L μ) q m (u • ψ) (fun μ => u • (dψ μ - (I * (q * L μ : ℝ)) • ψ))
        (v • φ) (fun μ => v • (dφ μ + (I * (q * L μ : ℝ)) • φ))
      = (v * u) * diracLagrangian γ A q m ψ dψ φ dφ := by
  have key : ∀ μ, (v • φ) ⬝ᵥ (γ μ *ᵥ (u • (dψ μ - (I * (q * L μ : ℝ)) • ψ)))
        - (v • (dφ μ + (I * (q * L μ : ℝ)) • φ)) ⬝ᵥ (γ μ *ᵥ (u • ψ))
      = (v * u) * (φ ⬝ᵥ (γ μ *ᵥ dψ μ) - dφ μ ⬝ᵥ (γ μ *ᵥ ψ))
        - (v * u) * (2 * I * (q * L μ : ℝ)) * (φ ⬝ᵥ (γ μ *ᵥ ψ)) := by
    intro μ
    simp only [mulVec_smul, mulVec_sub, smul_dotProduct, dotProduct_smul, dotProduct_sub, add_dotProduct,
      smul_eq_mul]
    ring
  have pot : ∀ μ, ((q * (A μ + L μ) : ℝ) : ℂ) * ((v • φ) ⬝ᵥ (γ μ *ᵥ (u • ψ)))
      = (v * u) * (((q * A μ : ℝ) : ℂ) * (φ ⬝ᵥ (γ μ *ᵥ ψ)))
        + (v * u) * (((q * L μ : ℝ) : ℂ) * (φ ⬝ᵥ (γ μ *ᵥ ψ))) := by
    intro μ
    simp only [mulVec_smul, smul_dotProduct, dotProduct_smul, smul_eq_mul]
    push_cast
    ring
  have mass : (v • φ) ⬝ᵥ (u • ψ) = (v * u) * (φ ⬝ᵥ ψ) := by
    simp only [smul_dotProduct, dotProduct_smul, smul_eq_mul]
    ring
  unfold diracLagrangian
  simp only [key, pot, mass, Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum]
  have h : ∑ μ, (v * u) * (2 * I * (q * L μ : ℝ)) * (φ ⬝ᵥ (γ μ *ᵥ ψ))
      = (v * u) * (2 * I) * ∑ μ, ((q * L μ : ℝ) : ℂ) * (φ ⬝ᵥ (γ μ *ᵥ ψ)) := by
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun μ _ => by ring
  rw [h]
  linear_combination (-((v * u) * ∑ μ, ((q * L μ : ℝ) : ℂ) * (φ ⬝ᵥ (γ μ *ᵥ ψ)))) * I_mul_I

/-- The gauge phase `exp(-i q χ)`. -/
noncomputable def phase (q : ℝ) (χ : (d → ℝ) → ℝ) (x : d → ℝ) : ℂ := exp (-(I * (q * χ x : ℝ)))

/-- The gauge-transformed spinor field. -/
noncomputable def gaugeSpinor (q : ℝ) (χ : (d → ℝ) → ℝ) (ψ : (d → ℝ) → s → ℂ) : (d → ℝ) → s → ℂ :=
  fun x => phase q χ x • ψ x

theorem conj_phase_mul (q : ℝ) (χ : (d → ℝ) → ℝ) (x : d → ℝ) : conj (phase q χ x) * phase q χ x = 1 := by
  unfold phase
  rw [← exp_conj, ← exp_add]
  simp

theorem diracBar_smul (γ0 : Matrix s s ℂ) (u : ℂ) (ψ : s → ℂ) : diracBar γ0 (u • ψ) = conj u • diracBar γ0 ψ := by
  unfold diracBar
  rw [star_smul, smul_vecMul]
  rfl

variable [DecidableEq d]

/-- The partial derivative of a real function. -/
noncomputable def gradPartial (χ : (d → ℝ) → ℝ) (x : d → ℝ) (μ : d) : ℝ := fderiv ℝ χ x (Pi.single μ 1)

/-- The gauge-transformed potential `A_μ + ∂_μ χ`. -/
noncomputable def gaugePotential (A : d → (d → ℝ) → ℝ) (χ : (d → ℝ) → ℝ) : d → (d → ℝ) → ℝ :=
  fun μ x => A μ x + gradPartial χ x μ

theorem spinorPartial_gauge (q : ℝ) (χ : (d → ℝ) → ℝ) (ψ : (d → ℝ) → s → ℂ) (x : d → ℝ)
    (hχ : DifferentiableAt ℝ χ x) (hψ : DifferentiableAt ℝ ψ x) (μ : d) :
    spinorPartial (gaugeSpinor q χ ψ) x μ
      = phase q χ x • (spinorPartial ψ x μ - (I * (q * gradPartial χ x μ : ℝ)) • ψ x) := by
  have h1 : HasFDerivAt (fun y => ((q * χ y : ℝ) : ℂ)) (ofRealCLM.comp (q • fderiv ℝ χ x)) x :=
    ofRealCLM.hasFDerivAt.comp x (hχ.hasFDerivAt.const_mul q)
  have h2 : HasFDerivAt (phase q χ) (phase q χ x • -(I • ofRealCLM.comp (q • fderiv ℝ χ x))) x :=
    ((h1.const_mul I).neg).cexp
  have h3 := h2.smul hψ.hasFDerivAt
  unfold spinorPartial gaugeSpinor
  rw [show (fun x => phase q χ x • ψ x) = phase q χ • ψ from rfl, h3.fderiv]
  funext a
  simp only [_root_.add_apply, _root_.smul_apply, ContinuousLinearMap.smulRight_apply, _root_.neg_apply,
    ContinuousLinearMap.comp_apply, ofRealCLM_apply, Pi.add_apply, Pi.smul_apply, Pi.sub_apply, smul_eq_mul,
    gradPartial]
  push_cast
  ring

/-- **Gauge covariance of the Dirac operator on fields.** -/
theorem diracOp_gauge (γ : d → Matrix s s ℂ) (A : d → (d → ℝ) → ℝ) (q m : ℝ) (χ : (d → ℝ) → ℝ)
    (ψ : (d → ℝ) → s → ℂ) (x : d → ℝ) (F1_chi : DifferentiableAt ℝ χ x) (F1_psi : DifferentiableAt ℝ ψ x) :
    diracOp γ (fun μ => gaugePotential A χ μ x) q m (gaugeSpinor q χ ψ x) (spinorPartial (gaugeSpinor q χ ψ) x)
      = phase q χ x • diracOp γ (fun μ => A μ x) q m (ψ x) (spinorPartial ψ x) := by
  rw [show spinorPartial (gaugeSpinor q χ ψ) x
      = fun μ => phase q χ x • (spinorPartial ψ x μ - (I * (q * gradPartial χ x μ : ℝ)) • ψ x) from
    funext (spinorPartial_gauge q χ ψ x F1_chi F1_psi)]
  exact diracOp_gauge_pointwise γ (fun μ => A μ x) (gradPartial χ x) q m (phase q χ x) (ψ x) (spinorPartial ψ x)

/-- The transformed field solves the transformed equation exactly where the old one solves the old one. -/
theorem dirac_equation_gauge_iff (γ : d → Matrix s s ℂ) (A : d → (d → ℝ) → ℝ) (q m : ℝ) (χ : (d → ℝ) → ℝ)
    (ψ : (d → ℝ) → s → ℂ) (x : d → ℝ) (F1_chi : DifferentiableAt ℝ χ x) (F1_psi : DifferentiableAt ℝ ψ x) :
    diracOp γ (fun μ => gaugePotential A χ μ x) q m (gaugeSpinor q χ ψ x) (spinorPartial (gaugeSpinor q χ ψ) x) = 0
      ↔ diracOp γ (fun μ => A μ x) q m (ψ x) (spinorPartial ψ x) = 0 := by
  rw [diracOp_gauge γ A q m χ ψ x F1_chi F1_psi, smul_eq_zero]
  exact or_iff_right (exp_ne_zero _)

/-- Every bilinear `ψ† M ψ` is unchanged; no differentiability is needed. -/
theorem bilinear_gauge (M : Matrix s s ℂ) (q : ℝ) (χ : (d → ℝ) → ℝ) (ψ : (d → ℝ) → s → ℂ) (x : d → ℝ) :
    star (gaugeSpinor q χ ψ x) ⬝ᵥ (M *ᵥ gaugeSpinor q χ ψ x) = star (ψ x) ⬝ᵥ (M *ᵥ ψ x) := by
  unfold gaugeSpinor
  rw [star_smul, mulVec_smul, smul_dotProduct, dotProduct_smul, smul_smul]
  change (conj (phase q χ x) * phase q χ x) • _ = _
  rw [conj_phase_mul, one_smul]

/-- The Dirac current is gauge invariant. -/
theorem diracCurrent_gauge (γ0 : Matrix s s ℂ) (γ : d → Matrix s s ℂ) (q : ℝ) (χ : (d → ℝ) → ℝ)
    (ψ : (d → ℝ) → s → ℂ) (μ : d) : diracCurrent γ0 γ (gaugeSpinor q χ ψ) μ = diracCurrent γ0 γ ψ μ := by
  funext x
  unfold diracCurrent gaugeSpinor
  rw [diracBar_smul, mulVec_smul, smul_dotProduct, dotProduct_smul, smul_smul, conj_phase_mul, one_smul]

/-- **Gauge invariance of the symmetrised first-order Lagrangian density**, on and off shell. -/
theorem diracLagrangian_gauge (γ0 : Matrix s s ℂ) (γ : d → Matrix s s ℂ) (A : d → (d → ℝ) → ℝ) (q m : ℝ)
    (χ : (d → ℝ) → ℝ) (ψ : (d → ℝ) → s → ℂ) (x : d → ℝ)
    (F1_chi : DifferentiableAt ℝ χ x) (F1_psi : DifferentiableAt ℝ ψ x) :
    diracLagrangian γ (fun μ => gaugePotential A χ μ x) q m (gaugeSpinor q χ ψ x) (spinorPartial (gaugeSpinor q χ ψ) x)
        (diracBar γ0 (gaugeSpinor q χ ψ x)) (fun μ => diracBar γ0 (spinorPartial (gaugeSpinor q χ ψ) x μ))
      = diracLagrangian γ (fun μ => A μ x) q m (ψ x) (spinorPartial ψ x) (diracBar γ0 (ψ x))
          (fun μ => diracBar γ0 (spinorPartial ψ x μ)) := by
  have d1 : spinorPartial (gaugeSpinor q χ ψ) x
      = fun μ => phase q χ x • (spinorPartial ψ x μ - (I * (q * gradPartial χ x μ : ℝ)) • ψ x) :=
    funext (spinorPartial_gauge q χ ψ x F1_chi F1_psi)
  have d2 : diracBar γ0 (gaugeSpinor q χ ψ x) = conj (phase q χ x) • diracBar γ0 (ψ x) := diracBar_smul _ _ _
  have d3 : (fun μ => diracBar γ0 (spinorPartial (gaugeSpinor q χ ψ) x μ))
      = fun μ => conj (phase q χ x) • (diracBar γ0 (spinorPartial ψ x μ)
          + (I * (q * gradPartial χ x μ : ℝ)) • diracBar γ0 (ψ x)) := by
    funext μ
    rw [d1]
    dsimp only
    rw [diracBar_smul]
    congr 1
    unfold diracBar
    rw [star_sub, star_smul, sub_vecMul, smul_vecMul,
      show star (I * ((q * gradPartial χ x μ : ℝ) : ℂ)) = -(I * ((q * gradPartial χ x μ : ℝ) : ℂ)) by simp,
      neg_smul, sub_neg_eq_add]
  rw [d3, d2, d1]
  rw [show gaugeSpinor q χ ψ x = phase q χ x • ψ x from rfl]
  rw [show (fun μ => gaugePotential A χ μ x) = fun μ => A μ x + gradPartial χ x μ from rfl,
    diracLagrangian_gauge_pointwise, conj_phase_mul, one_mul]

end Covariant

section AtomicUnits

open AimProofs.Open

variable {n : ℕ} {s : Type*} [Fintype s]

/-- Left side minus right side of the atomic-unit Dirac equation `Open.DiracAt`. -/
noncomputable def residual (c : ℝ) (α : Fin (n + 1) → Matrix s s ℂ) (β : Matrix s s ℂ)
    (A : Fin (n + 1) → ℝ × (Fin (n + 1) → ℝ) → ℝ) (φ : ℝ × (Fin (n + 1) → ℝ) → ℝ)
    (ψ : ℝ × (Fin (n + 1) → ℝ) → s → ℂ) (p : ℝ × (Fin (n + 1) → ℝ)) : s → ℂ :=
  I • dt ψ p - ((∑ k, α k *ᵥ ((-(I * c)) • dx k ψ p + (A k p : ℂ) • ψ p))
    + ((c : ℂ) ^ 2) • (β *ᵥ ψ p) - (φ p : ℂ) • ψ p)

theorem diracAt_iff_residual (c : ℝ) (α : Fin (n + 1) → Matrix s s ℂ) (β : Matrix s s ℂ)
    (A : Fin (n + 1) → ℝ × (Fin (n + 1) → ℝ) → ℝ) (φ : ℝ × (Fin (n + 1) → ℝ) → ℝ)
    (ψ : ℝ × (Fin (n + 1) → ℝ) → s → ℂ) (p : ℝ × (Fin (n + 1) → ℝ)) :
    DiracAt c α β A φ ψ p ↔ residual c α β A φ ψ p = 0 :=
  sub_eq_zero.symm

/-- The electron phase `exp(i χ / c)`. -/
noncomputable def ephase (c : ℝ) (χ : ℝ × (Fin (n + 1) → ℝ) → ℝ) (p : ℝ × (Fin (n + 1) → ℝ)) : ℂ :=
  exp (I * (χ p / c : ℝ))

noncomputable def eSpinor (c : ℝ) (χ : ℝ × (Fin (n + 1) → ℝ) → ℝ) (ψ : ℝ × (Fin (n + 1) → ℝ) → s → ℂ) :
    ℝ × (Fin (n + 1) → ℝ) → s → ℂ :=
  fun p => ephase c χ p • ψ p

/-- `A_k - ∂_k χ`. -/
noncomputable def eVector (A : Fin (n + 1) → ℝ × (Fin (n + 1) → ℝ) → ℝ) (χ : ℝ × (Fin (n + 1) → ℝ) → ℝ) :
    Fin (n + 1) → ℝ × (Fin (n + 1) → ℝ) → ℝ :=
  fun k p => A k p - dx k χ p

/-- `φ + ∂_t χ / c`. -/
noncomputable def eScalar (c : ℝ) (φ χ : ℝ × (Fin (n + 1) → ℝ) → ℝ) : ℝ × (Fin (n + 1) → ℝ) → ℝ :=
  fun p => φ p + dt χ p / c

theorem conj_ephase_mul (c : ℝ) (χ : ℝ × (Fin (n + 1) → ℝ) → ℝ) (p : ℝ × (Fin (n + 1) → ℝ)) :
    conj (ephase c χ p) * ephase c χ p = 1 := by
  unfold ephase
  rw [← exp_conj, ← exp_add]
  simp only [map_mul, conj_I, conj_ofReal, neg_mul, neg_add_cancel, exp_zero]

theorem fderiv_eSpinor (c : ℝ) (χ : ℝ × (Fin (n + 1) → ℝ) → ℝ) (ψ : ℝ × (Fin (n + 1) → ℝ) → s → ℂ)
    (p w : ℝ × (Fin (n + 1) → ℝ)) (hχ : DifferentiableAt ℝ χ p) (hψ : DifferentiableAt ℝ ψ p) :
    fderiv ℝ (eSpinor c χ ψ) p w
      = ephase c χ p • (fderiv ℝ ψ p w + (I * (fderiv ℝ χ p w / c : ℝ)) • ψ p) := by
  have h1 : HasFDerivAt (fun q => ((χ q / c : ℝ) : ℂ)) (ofRealCLM.comp (c⁻¹ • fderiv ℝ χ p)) p := by
    have h := ofRealCLM.hasFDerivAt.comp p (hχ.hasFDerivAt.const_mul c⁻¹)
    have e : (fun q => ((χ q / c : ℝ) : ℂ)) = ofRealCLM ∘ fun q => c⁻¹ * χ q := by
      funext q
      change ((χ q / c : ℝ) : ℂ) = ((c⁻¹ * χ q : ℝ) : ℂ)
      rw [div_eq_inv_mul]
    rw [e]
    exact h
  have h2 : HasFDerivAt (ephase c χ) (ephase c χ p • (I • ofRealCLM.comp (c⁻¹ • fderiv ℝ χ p))) p :=
    (h1.const_mul I).cexp
  have h3 := h2.smul hψ.hasFDerivAt
  rw [show eSpinor c χ ψ = ephase c χ • ψ from rfl, h3.fderiv]
  funext a
  simp only [_root_.add_apply, _root_.smul_apply, ContinuousLinearMap.smulRight_apply,
    ContinuousLinearMap.comp_apply, ofRealCLM_apply, Pi.add_apply, Pi.smul_apply, smul_eq_mul]
  push_cast
  ring

/-- **Gauge covariance in atomic units**: the residual of the Dirac equation is multiplied by the phase. -/
theorem residual_gauge (c : ℝ) (A3_c : c ≠ 0) (α : Fin (n + 1) → Matrix s s ℂ) (β : Matrix s s ℂ)
    (A : Fin (n + 1) → ℝ × (Fin (n + 1) → ℝ) → ℝ) (φ χ : ℝ × (Fin (n + 1) → ℝ) → ℝ)
    (ψ : ℝ × (Fin (n + 1) → ℝ) → s → ℂ) (p : ℝ × (Fin (n + 1) → ℝ))
    (F1_chi : DifferentiableAt ℝ χ p) (F1_psi : DifferentiableAt ℝ ψ p) :
    residual c α β (eVector A χ) (eScalar c φ χ) (eSpinor c χ ψ) p
      = ephase c χ p • residual c α β A φ ψ p := by
  have hc : (c : ℂ) ≠ 0 := ofReal_ne_zero.2 A3_c
  have t : dt (eSpinor c χ ψ) p = ephase c χ p • (dt ψ p + (I * (dt χ p / c : ℝ)) • ψ p) :=
    fderiv_eSpinor c χ ψ p _ F1_chi F1_psi
  have x : ∀ k, (-(I * c)) • dx k (eSpinor c χ ψ) p + (eVector A χ k p : ℂ) • eSpinor c χ ψ p
      = ephase c χ p • ((-(I * c)) • dx k ψ p + (A k p : ℂ) • ψ p) := by
    intro k
    have h : dx k (eSpinor c χ ψ) p = ephase c χ p • (dx k ψ p + (I * (dx k χ p / c : ℝ)) • ψ p) :=
      fderiv_eSpinor c χ ψ p _ F1_chi F1_psi
    rw [h]
    funext a
    simp only [eVector, eSpinor, Pi.add_apply, Pi.smul_apply, smul_eq_mul]
    push_cast
    field_simp
    linear_combination (-(ephase c χ p) * ((dx k χ p : ℝ) : ℂ) * ψ p a) * I_mul_I
  have y : I • dt (eSpinor c χ ψ) p
      = ephase c χ p • (I • dt ψ p) - ephase c χ p • (((dt χ p / c : ℝ) : ℂ) • ψ p) := by
    rw [t]
    funext a
    simp only [Pi.add_apply, Pi.sub_apply, Pi.smul_apply, smul_eq_mul]
    linear_combination (ephase c χ p * ((dt χ p / c : ℝ) : ℂ) * ψ p a) * I_mul_I
  have z : (eScalar c φ χ p : ℂ) • eSpinor c χ ψ p
      = ephase c χ p • ((φ p : ℂ) • ψ p) + ephase c χ p • (((dt χ p / c : ℝ) : ℂ) • ψ p) := by
    funext a
    simp only [eScalar, eSpinor, Pi.add_apply, Pi.smul_apply, smul_eq_mul]
    push_cast
    ring
  have m : ((c : ℂ) ^ 2) • (β *ᵥ eSpinor c χ ψ p) = ephase c χ p • (((c : ℂ) ^ 2) • (β *ᵥ ψ p)) := by
    unfold eSpinor
    rw [mulVec_smul, smul_comm]
  unfold residual
  simp only [x, mulVec_smul, ← Finset.smul_sum]
  rw [y, z, m]
  simp only [smul_sub, smul_add]
  abel

/-- The atomic-unit Dirac equation holds for the transformed field and potentials exactly where it held before. -/
theorem diracAt_gauge_iff (c : ℝ) (A3_c : c ≠ 0) (α : Fin (n + 1) → Matrix s s ℂ) (β : Matrix s s ℂ)
    (A : Fin (n + 1) → ℝ × (Fin (n + 1) → ℝ) → ℝ) (φ χ : ℝ × (Fin (n + 1) → ℝ) → ℝ)
    (ψ : ℝ × (Fin (n + 1) → ℝ) → s → ℂ) (p : ℝ × (Fin (n + 1) → ℝ))
    (F1_chi : DifferentiableAt ℝ χ p) (F1_psi : DifferentiableAt ℝ ψ p) :
    DiracAt c α β (eVector A χ) (eScalar c φ χ) (eSpinor c χ ψ) p ↔ DiracAt c α β A φ ψ p := by
  rw [diracAt_iff_residual, diracAt_iff_residual, residual_gauge c A3_c α β A φ χ ψ p F1_chi F1_psi, smul_eq_zero]
  exact or_iff_right (exp_ne_zero _)

theorem bilinear_egauge (M : Matrix s s ℂ) (c : ℝ) (χ : ℝ × (Fin (n + 1) → ℝ) → ℝ)
    (ψ : ℝ × (Fin (n + 1) → ℝ) → s → ℂ) (p : ℝ × (Fin (n + 1) → ℝ)) :
    star (eSpinor c χ ψ p) ⬝ᵥ (M *ᵥ eSpinor c χ ψ p) = star (ψ p) ⬝ᵥ (M *ᵥ ψ p) := by
  unfold eSpinor
  rw [star_smul, mulVec_smul, smul_dotProduct, dotProduct_smul, smul_smul]
  change (conj (ephase c χ p) * ephase c χ p) • _ = _
  rw [conj_ephase_mul, one_smul]

/-- The density `ψ†ψ` and the current `c ψ†α_k ψ` are gauge invariant. -/
theorem density_current_gauge (c : ℝ) (α : Fin (n + 1) → Matrix s s ℂ) (χ : ℝ × (Fin (n + 1) → ℝ) → ℝ)
    (ψ : ℝ × (Fin (n + 1) → ℝ) → s → ℂ) :
    density (eSpinor c χ ψ) = density ψ ∧ ∀ k, current c α (eSpinor c χ ψ) k = current c α ψ k := by
  classical
  constructor
  · funext p
    rw [density_eq, density_eq]
    exact congrArg re (bilinear_egauge 1 c χ ψ p)
  · intro k
    funext p
    unfold current
    rw [← smul_eq_mul, ← smul_eq_mul, bilinear_egauge]

/-- The atomic-unit Lagrangian density `Re ψ† (i ∂_t - H) ψ`. -/
noncomputable def lagrangianAU (c : ℝ) (α : Fin (n + 1) → Matrix s s ℂ) (β : Matrix s s ℂ)
    (A : Fin (n + 1) → ℝ × (Fin (n + 1) → ℝ) → ℝ) (φ : ℝ × (Fin (n + 1) → ℝ) → ℝ)
    (ψ : ℝ × (Fin (n + 1) → ℝ) → s → ℂ) (p : ℝ × (Fin (n + 1) → ℝ)) : ℝ :=
  (star (ψ p) ⬝ᵥ residual c α β A φ ψ p).re

/-- **Gauge invariance of the atomic-unit Lagrangian density**, on and off shell. -/
theorem lagrangianAU_gauge (c : ℝ) (A3_c : c ≠ 0) (α : Fin (n + 1) → Matrix s s ℂ) (β : Matrix s s ℂ)
    (A : Fin (n + 1) → ℝ × (Fin (n + 1) → ℝ) → ℝ) (φ χ : ℝ × (Fin (n + 1) → ℝ) → ℝ)
    (ψ : ℝ × (Fin (n + 1) → ℝ) → s → ℂ) (p : ℝ × (Fin (n + 1) → ℝ))
    (F1_chi : DifferentiableAt ℝ χ p) (F1_psi : DifferentiableAt ℝ ψ p) :
    lagrangianAU c α β (eVector A χ) (eScalar c φ χ) (eSpinor c χ ψ) p = lagrangianAU c α β A φ ψ p := by
  unfold lagrangianAU
  rw [residual_gauge c A3_c α β A φ χ ψ p F1_chi F1_psi]
  unfold eSpinor
  rw [star_smul, smul_dotProduct, dotProduct_smul, smul_smul,
    show star (ephase c χ p) * ephase c χ p = 1 from conj_ephase_mul c χ p, one_smul]

/-- The electric field `E_k = -∂_k φ - ∂_t A_k / c`. -/
noncomputable def electricT (c : ℝ) (A : Fin (n + 1) → ℝ × (Fin (n + 1) → ℝ) → ℝ)
    (φ : ℝ × (Fin (n + 1) → ℝ) → ℝ) (k : Fin (n + 1)) (p : ℝ × (Fin (n + 1) → ℝ)) : ℝ :=
  -dx k φ p - dt (A k) p / c

/-- The magnetic field as the antisymmetric tensor `∂_j A_k - ∂_k A_j`. -/
noncomputable def magneticT (A : Fin (n + 1) → ℝ × (Fin (n + 1) → ℝ) → ℝ) (j k : Fin (n + 1))
    (p : ℝ × (Fin (n + 1) → ℝ)) : ℝ :=
  dx j (A k) p - dx k (A j) p

theorem differentiable_fderiv_apply {χ : ℝ × (Fin (n + 1) → ℝ) → ℝ} (hχ : ContDiff ℝ 2 χ)
    (w : ℝ × (Fin (n + 1) → ℝ)) : Differentiable ℝ (fun q => fderiv ℝ χ q w) :=
  ((hχ.fderiv_right (m := 1) (by norm_num)).clm_apply contDiff_const).differentiable one_ne_zero

theorem fderiv_fderiv_comm {χ : ℝ × (Fin (n + 1) → ℝ) → ℝ} (hχ : ContDiff ℝ 2 χ)
    (p v w : ℝ × (Fin (n + 1) → ℝ)) :
    fderiv ℝ (fun q => fderiv ℝ χ q w) p v = fderiv ℝ (fun q => fderiv ℝ χ q v) p w := by
  have hd : DifferentiableAt ℝ (fderiv ℝ χ) p :=
    (hχ.fderiv_right (m := 1) (by norm_num)).differentiable one_ne_zero p
  have e : ∀ a b : ℝ × (Fin (n + 1) → ℝ),
      fderiv ℝ (fun q => fderiv ℝ χ q b) p a = fderiv ℝ (fderiv ℝ χ) p a b := by
    intro a b
    rw [fderiv_clm_apply hd (differentiableAt_const _)]
    simp
  rw [e, e]
  exact (hχ.contDiffAt.isSymmSndFDerivAt (by simp)).eq _ _

/-- **The electric and magnetic fields are gauge invariant.** -/
theorem fields_gauge (c : ℝ) (A : Fin (n + 1) → ℝ × (Fin (n + 1) → ℝ) → ℝ) (φ χ : ℝ × (Fin (n + 1) → ℝ) → ℝ)
    (p : ℝ × (Fin (n + 1) → ℝ)) (F1_chi : ContDiff ℝ 2 χ) (F1_A : ∀ k, DifferentiableAt ℝ (A k) p)
    (F1_phi : DifferentiableAt ℝ φ p) :
    (∀ k, electricT c (eVector A χ) (eScalar c φ χ) k p = electricT c A φ k p)
      ∧ ∀ j k, magneticT (eVector A χ) j k p = magneticT A j k p := by
  have dχ : ∀ w, DifferentiableAt ℝ (fun q => fderiv ℝ χ q w) p := fun w =>
    differentiable_fderiv_apply F1_chi w p
  have vec : ∀ k w, fderiv ℝ (eVector A χ k) p w
      = fderiv ℝ (A k) p w - fderiv ℝ (fun q => fderiv ℝ χ q (0, Pi.single k 1)) p w := by
    intro k w
    change fderiv ℝ (fun q => A k q - fderiv ℝ χ q (0, Pi.single k 1)) p w = _
    rw [fderiv_fun_sub (F1_A k) (dχ _)]
    rfl
  constructor
  · intro k
    have sca : fderiv ℝ (eScalar c φ χ) p (0, Pi.single k 1)
        = fderiv ℝ φ p (0, Pi.single k 1) + fderiv ℝ (fun q => fderiv ℝ χ q (1, 0)) p (0, Pi.single k 1) / c := by
      have e : eScalar c φ χ = fun q => φ q + c⁻¹ * fderiv ℝ χ q (1, 0) := by
        funext q
        unfold eScalar dt
        ring
      rw [e, fderiv_fun_add F1_phi ((dχ _).const_mul _), fderiv_const_mul (dχ _)]
      simp only [_root_.add_apply, _root_.smul_apply, smul_eq_mul]
      ring
    unfold electricT dx dt
    rw [sca, vec, fderiv_fderiv_comm F1_chi p (0, Pi.single k 1) (1, 0)]
    ring
  · intro j k
    unfold magneticT dx
    rw [vec, vec, fderiv_fderiv_comm F1_chi p (0, Pi.single j 1) (0, Pi.single k 1)]
    ring

/-- The Lagrangian written symmetrically in the derivatives, for Hermitian `α_k`, `β`. -/
theorem lagrangianAU_symmetric (c : ℝ) (α : Fin (n + 1) → Matrix s s ℂ) (β : Matrix s s ℂ)
    (C1_alpha : ∀ k, (α k)ᴴ = α k)
    (A : Fin (n + 1) → ℝ × (Fin (n + 1) → ℝ) → ℝ) (φ : ℝ × (Fin (n + 1) → ℝ) → ℝ)
    (ψ : ℝ × (Fin (n + 1) → ℝ) → s → ℂ) (p : ℝ × (Fin (n + 1) → ℝ)) :
    lagrangianAU c α β A φ ψ p
      = ((I / 2) * (star (ψ p) ⬝ᵥ dt ψ p - star (dt ψ p) ⬝ᵥ ψ p)
          + (I * c / 2) * ∑ k, (star (ψ p) ⬝ᵥ (α k *ᵥ dx k ψ p) - star (dx k ψ p) ⬝ᵥ (α k *ᵥ ψ p))
          - (∑ k, (A k p : ℂ) * (star (ψ p) ⬝ᵥ (α k *ᵥ ψ p)))
          - (c : ℂ) ^ 2 * (star (ψ p) ⬝ᵥ (β *ᵥ ψ p)) + (φ p : ℂ) * (star (ψ p) ⬝ᵥ ψ p)).re := by
  have conj1 : ∀ u v : s → ℂ, conj (star u ⬝ᵥ v) = star v ⬝ᵥ u := by
    intro u v
    rw [← Complex.star_def, star_dotProduct]
    simp
  have conj2 : ∀ (M : Matrix s s ℂ), Mᴴ = M → ∀ u v : s → ℂ, conj (star u ⬝ᵥ (M *ᵥ v)) = star v ⬝ᵥ (M *ᵥ u) := by
    intro M hM u v
    rw [conj1, star_mulVec, hM, ← dotProduct_mulVec]
  have half : ∀ z : ℂ, (I * z).re = ((I / 2) * (z - conj z)).re := by
    intro z
    simp only [mul_re, I_re, I_im, div_ofNat_re, div_ofNat_im, sub_re, sub_im, conj_re, conj_im]
    ring
  have time : (I * (star (ψ p) ⬝ᵥ dt ψ p)).re
      = ((I / 2) * (star (ψ p) ⬝ᵥ dt ψ p - star (dt ψ p) ⬝ᵥ ψ p)).re := by
    rw [half, conj1]
  have space : ∀ k, (I * c * (star (ψ p) ⬝ᵥ (α k *ᵥ dx k ψ p))).re
      = ((I * c / 2) * (star (ψ p) ⬝ᵥ (α k *ᵥ dx k ψ p) - star (dx k ψ p) ⬝ᵥ (α k *ᵥ ψ p))).re := by
    intro k
    rw [← conj2 (α k) (C1_alpha k) (ψ p) (dx k ψ p), mul_assoc, mul_left_comm, re_ofReal_mul, half,
      show (I * (c : ℂ) / 2) = (c : ℂ) * (I / 2) by ring, mul_assoc, re_ofReal_mul]
  have expand : star (ψ p) ⬝ᵥ residual c α β A φ ψ p
      = I * (star (ψ p) ⬝ᵥ dt ψ p) + (∑ k, I * c * (star (ψ p) ⬝ᵥ (α k *ᵥ dx k ψ p)))
        - (∑ k, (A k p : ℂ) * (star (ψ p) ⬝ᵥ (α k *ᵥ ψ p)))
        - (c : ℂ) ^ 2 * (star (ψ p) ⬝ᵥ (β *ᵥ ψ p)) + (φ p : ℂ) * (star (ψ p) ⬝ᵥ ψ p) := by
    unfold residual
    simp only [dotProduct_sub, dotProduct_add, dotProduct_smul, dotProduct_sum, mulVec_add, mulVec_smul,
      smul_eq_mul, Finset.sum_add_distrib, neg_mul, Finset.sum_neg_distrib]
    ring
  unfold lagrangianAU
  rw [expand, Finset.mul_sum]
  simp only [add_re, sub_re, re_sum, time, space]

end AtomicUnits

end AimProofs.Gauge
