/- Copyright (C) 2026 Eric Brown -/
/-
Gordon decomposition of the Dirac current, and its companion identity.

Natural units, covariant form of `AimProofs/Dirac.lean`. `η μ ν` is the inverse metric `η^{μν}` as complex
numbers; the matrices obey `γ^μ γ^ν + γ^ν γ^μ = 2 η^{μν}`, and `σ^{μν} = (i/2)[γ^μ, γ^ν]`.
-/
import Mathlib.Analysis.Calculus.FDeriv.Symmetric
import Mathlib.Analysis.Calculus.ContDiff.Operations
import Mathlib.Analysis.Calculus.ContDiff.RCLike
import AimProofs.Dirac
import AimProofs.DiracCurrent

open Matrix Complex

namespace AimProofs.Gordon

variable {d s : Type*} [Fintype d] [Fintype s] [DecidableEq s]

/-- The Clifford relation `{γ^μ, γ^ν} = 2 η^{μν}`. -/
def Clifford (η : d → d → ℂ) (γ : d → Matrix s s ℂ) : Prop :=
  ∀ μ ν, γ μ * γ ν + γ ν * γ μ = (2 * η μ ν) • (1 : Matrix s s ℂ)

/-- `σ^{μν} = (i/2) [γ^μ, γ^ν]`. -/
noncomputable def sig (γ : d → Matrix s s ℂ) (μ ν : d) : Matrix s s ℂ :=
  (I / 2) • (γ μ * γ ν - γ ν * γ μ)

omit [Fintype d] in
theorem gamma_mul (η : d → d → ℂ) (γ : d → Matrix s s ℂ) (h : Clifford η γ) (μ ν : d) :
    γ μ * γ ν = η μ ν • (1 : Matrix s s ℂ) - I • sig γ μ ν
      ∧ γ ν * γ μ = η μ ν • (1 : Matrix s s ℂ) + I • sig γ μ ν := by
  have e : γ ν * γ μ = (2 * η μ ν) • (1 : Matrix s s ℂ) - γ μ * γ ν := by
    rw [← h μ ν]
    abel
  have f : I • sig γ μ ν = η μ ν • (1 : Matrix s s ℂ) - γ μ * γ ν := by
    unfold sig
    rw [e, smul_smul, show I * (I / 2) = -(1 / 2) by rw [mul_div_assoc', I_mul_I]; ring]
    module
  constructor
  · rw [f]
    abel
  · rw [f, e]
    module

omit [Fintype d] [DecidableEq s] in
theorem sig_antisymm (γ : d → Matrix s s ℂ) (μ ν : d) : sig γ μ ν = -sig γ ν μ := by
  unfold sig
  rw [← smul_neg, neg_sub]

/-- The two products of a Dirac solution pair with one more matrix, expanded. -/
theorem products (η : d → d → ℂ) (γ : d → Matrix s s ℂ) (h : Clifford η γ) (A : d → ℝ) (q m : ℝ)
    (ψ : s → ℂ) (dψ : d → s → ℂ) (φ : s → ℂ) (dφ : d → s → ℂ) (μ : d) :
    φ ⬝ᵥ (γ μ *ᵥ diracOp γ A q m ψ dψ)
        = (∑ ν, (I * η μ ν * (φ ⬝ᵥ dψ ν) - (q * A ν : ℝ) * η μ ν * (φ ⬝ᵥ ψ)
            + φ ⬝ᵥ (sig γ μ ν *ᵥ dψ ν) + I * (q * A ν : ℝ) * (φ ⬝ᵥ (sig γ μ ν *ᵥ ψ))))
          - m * (φ ⬝ᵥ (γ μ *ᵥ ψ))
      ∧ adjointOp γ A q m φ dφ ⬝ᵥ (γ μ *ᵥ ψ)
        = (∑ ν, (-I * η μ ν * (dφ ν ⬝ᵥ ψ) - (q * A ν : ℝ) * η μ ν * (φ ⬝ᵥ ψ)
            + dφ ν ⬝ᵥ (sig γ μ ν *ᵥ ψ) - I * (q * A ν : ℝ) * (φ ⬝ᵥ (sig γ μ ν *ᵥ ψ))))
          - m * (φ ⬝ᵥ (γ μ *ᵥ ψ)) := by
  constructor
  · unfold diracOp
    rw [mulVec_sub, dotProduct_sub, mulVec_sum, dotProduct_sum]
    congr 1
    · refine Finset.sum_congr rfl fun ν _ => ?_
      rw [mulVec_mulVec, (gamma_mul η γ h μ ν).1]
      simp only [sub_mulVec, smul_mulVec, one_mulVec, mulVec_sub, mulVec_smul, dotProduct_sub, dotProduct_smul,
        smul_eq_mul, smul_sub]
      linear_combination (-(φ ⬝ᵥ (sig γ μ ν *ᵥ dψ ν))) * I_mul_I
    · rw [mulVec_smul, dotProduct_smul, smul_eq_mul]
  · unfold adjointOp
    rw [sub_dotProduct, sum_dotProduct]
    congr 1
    · refine Finset.sum_congr rfl fun ν _ => ?_
      rw [← dotProduct_mulVec, mulVec_mulVec, (gamma_mul η γ h μ ν).2]
      simp only [add_mulVec, smul_mulVec, one_mulVec, sub_dotProduct, smul_dotProduct, dotProduct_add,
        dotProduct_smul, smul_eq_mul]
      linear_combination (-(dφ ν ⬝ᵥ (sig γ μ ν *ᵥ ψ))) * I_mul_I
    · rw [smul_dotProduct, smul_eq_mul]

/-- **Gordon decomposition at one point**: if the equation and the adjoint equation hold, then
`2 m φγ^μψ = Σ_ν [ i η^{μν} (φ ∂_νψ - ∂_νφ ψ) - 2 q A_ν η^{μν} φψ + (∂_νφ σ^{μν} ψ + φ σ^{μν} ∂_νψ) ]`. -/
theorem gordon_pointwise (η : d → d → ℂ) (γ : d → Matrix s s ℂ) (h : Clifford η γ) (A : d → ℝ) (q m : ℝ)
    (ψ : s → ℂ) (dψ : d → s → ℂ) (φ : s → ℂ) (dφ : d → s → ℂ) (μ : d)
    (hψ : diracOp γ A q m ψ dψ = 0) (hφ : adjointOp γ A q m φ dφ = 0) :
    2 * m * (φ ⬝ᵥ (γ μ *ᵥ ψ))
      = ∑ ν, (I * η μ ν * (φ ⬝ᵥ dψ ν - dφ ν ⬝ᵥ ψ) - 2 * (q * A ν : ℝ) * η μ ν * (φ ⬝ᵥ ψ)
          + (dφ ν ⬝ᵥ (sig γ μ ν *ᵥ ψ) + φ ⬝ᵥ (sig γ μ ν *ᵥ dψ ν))) := by
  obtain ⟨p1, p2⟩ := products η γ h A q m ψ dψ φ dφ μ
  rw [hψ, mulVec_zero, dotProduct_zero] at p1
  rw [hφ, zero_dotProduct] at p2
  have hs : (∑ ν, (I * η μ ν * (φ ⬝ᵥ dψ ν - dφ ν ⬝ᵥ ψ) - 2 * (q * A ν : ℝ) * η μ ν * (φ ⬝ᵥ ψ)
          + (dφ ν ⬝ᵥ (sig γ μ ν *ᵥ ψ) + φ ⬝ᵥ (sig γ μ ν *ᵥ dψ ν))))
      = (∑ ν, (I * η μ ν * (φ ⬝ᵥ dψ ν) - (q * A ν : ℝ) * η μ ν * (φ ⬝ᵥ ψ)
            + φ ⬝ᵥ (sig γ μ ν *ᵥ dψ ν) + I * (q * A ν : ℝ) * (φ ⬝ᵥ (sig γ μ ν *ᵥ ψ))))
        + ∑ ν, (-I * η μ ν * (dφ ν ⬝ᵥ ψ) - (q * A ν : ℝ) * η μ ν * (φ ⬝ᵥ ψ)
            + dφ ν ⬝ᵥ (sig γ μ ν *ᵥ ψ) - I * (q * A ν : ℝ) * (φ ⬝ᵥ (sig γ μ ν *ᵥ ψ))) := by
    rw [← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun ν _ => by ring
  rw [hs]
  linear_combination p1 + p2

/-- **The companion identity at one point**:
`Σ_ν [ i η^{μν} (φ ∂_νψ + ∂_νφ ψ) + φσ^{μν}∂_νψ - ∂_νφ σ^{μν}ψ + 2 i q A_ν φσ^{μν}ψ ] = 0`. -/
theorem gordon_companion_pointwise (η : d → d → ℂ) (γ : d → Matrix s s ℂ) (h : Clifford η γ) (A : d → ℝ) (q m : ℝ)
    (ψ : s → ℂ) (dψ : d → s → ℂ) (φ : s → ℂ) (dφ : d → s → ℂ) (μ : d)
    (hψ : diracOp γ A q m ψ dψ = 0) (hφ : adjointOp γ A q m φ dφ = 0) :
    ∑ ν, (I * η μ ν * (φ ⬝ᵥ dψ ν + dφ ν ⬝ᵥ ψ)
        + (φ ⬝ᵥ (sig γ μ ν *ᵥ dψ ν) - dφ ν ⬝ᵥ (sig γ μ ν *ᵥ ψ))
        + 2 * I * (q * A ν : ℝ) * (φ ⬝ᵥ (sig γ μ ν *ᵥ ψ))) = 0 := by
  obtain ⟨p1, p2⟩ := products η γ h A q m ψ dψ φ dφ μ
  rw [hψ, mulVec_zero, dotProduct_zero] at p1
  rw [hφ, zero_dotProduct] at p2
  have hs : (∑ ν, (I * η μ ν * (φ ⬝ᵥ dψ ν + dφ ν ⬝ᵥ ψ)
        + (φ ⬝ᵥ (sig γ μ ν *ᵥ dψ ν) - dφ ν ⬝ᵥ (sig γ μ ν *ᵥ ψ))
        + 2 * I * (q * A ν : ℝ) * (φ ⬝ᵥ (sig γ μ ν *ᵥ ψ))))
      = (∑ ν, (I * η μ ν * (φ ⬝ᵥ dψ ν) - (q * A ν : ℝ) * η μ ν * (φ ⬝ᵥ ψ)
            + φ ⬝ᵥ (sig γ μ ν *ᵥ dψ ν) + I * (q * A ν : ℝ) * (φ ⬝ᵥ (sig γ μ ν *ᵥ ψ))))
        - ∑ ν, (-I * η μ ν * (dφ ν ⬝ᵥ ψ) - (q * A ν : ℝ) * η μ ν * (φ ⬝ᵥ ψ)
            + dφ ν ⬝ᵥ (sig γ μ ν *ᵥ ψ) - I * (q * A ν : ℝ) * (φ ⬝ᵥ (sig γ μ ν *ᵥ ψ))) := by
    rw [← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl fun ν _ => by ring
  rw [hs]
  linear_combination p2 - p1

/-! Fields. -/

variable [DecidableEq d]

/-- The bilinear field `ψ† γ⁰ M ψ`. -/
def bil (γ0 M : Matrix s s ℂ) (ψ : (d → ℝ) → s → ℂ) : (d → ℝ) → ℂ :=
  fun x => diracBar γ0 (ψ x) ⬝ᵥ (M *ᵥ ψ x)

/-- The partial derivative of a complex function of spacetime. -/
noncomputable def cpartial (f : (d → ℝ) → ℂ) (x : d → ℝ) (ν : d) : ℂ := fderiv ℝ f x (Pi.single ν 1)

omit [DecidableEq s] in
theorem cpartial_bil (γ0 M : Matrix s s ℂ) (ψ : (d → ℝ) → s → ℂ) (x : d → ℝ) (hψ : DifferentiableAt ℝ ψ x) (ν : d) :
    cpartial (bil γ0 M ψ) x ν
      = diracBar γ0 (spinorPartial ψ x ν) ⬝ᵥ (M *ᵥ ψ x) + diracBar γ0 (ψ x) ⬝ᵥ (M *ᵥ spinorPartial ψ x ν) :=
  fderiv_diracCurrent γ0 (fun _ : d => M) ψ x hψ ν ν

omit [DecidableEq d] in
theorem adjoint_of_dirac (γ0 : Matrix s s ℂ) (γ : d → Matrix s s ℂ) (C1_adj : ∀ μ, (γ μ)ᴴ * γ0 = γ0 * γ μ)
    (A : d → ℝ) (q m : ℝ) (ψ : s → ℂ) (dψ : d → s → ℂ) (h : diracOp γ A q m ψ dψ = 0) :
    adjointOp γ A q m (diracBar γ0 ψ) (fun ν => diracBar γ0 (dψ ν)) = 0 := by
  classical
  rw [adjointOp_diracBar γ0 γ C1_adj, h]
  simp [diracBar]

/-- **Gordon decomposition for fields**: at a point where a spinor field is differentiable and satisfies the Dirac
equation,
`2 m ψ̄γ^μψ = Σ_ν [ i η^{μν} (ψ̄ ∂_νψ - ∂_νψ̄ ψ) - 2 q A_ν η^{μν} ψ̄ψ ] + Σ_ν ∂_ν (ψ̄σ^{μν}ψ)`. -/
theorem gordon_decomposition (η : d → d → ℂ) (γ0 : Matrix s s ℂ) (γ : d → Matrix s s ℂ)
    (A1_clifford : Clifford η γ) (C1_adj : ∀ μ, (γ μ)ᴴ * γ0 = γ0 * γ μ) (A : d → (d → ℝ) → ℝ) (q m : ℝ)
    (ψ : (d → ℝ) → s → ℂ) (x : d → ℝ) (F1_psi : DifferentiableAt ℝ ψ x)
    (C1_dirac : diracOp γ (fun ν => A ν x) q m (ψ x) (spinorPartial ψ x) = 0) (μ : d) :
    2 * m * diracCurrent γ0 γ ψ μ x
      = (∑ ν, (I * η μ ν * (diracBar γ0 (ψ x) ⬝ᵥ spinorPartial ψ x ν - diracBar γ0 (spinorPartial ψ x ν) ⬝ᵥ ψ x)
            - 2 * (q * A ν x : ℝ) * η μ ν * (diracBar γ0 (ψ x) ⬝ᵥ ψ x)))
        + ∑ ν, cpartial (bil γ0 (sig γ μ ν) ψ) x ν := by
  have g := gordon_pointwise η γ A1_clifford (fun ν => A ν x) q m (ψ x) (spinorPartial ψ x) _ _ μ C1_dirac
    (adjoint_of_dirac γ0 γ C1_adj _ q m _ _ C1_dirac)
  unfold diracCurrent
  rw [g, ← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl fun ν _ => by rw [cpartial_bil _ _ _ _ F1_psi]

/-- **The companion identity for fields**:
`i Σ_ν η^{μν} ∂_ν(ψ̄ψ) + Σ_ν [ψ̄σ^{μν}D_νψ - (D_νψ)‾σ^{μν}ψ] = 0`, the second sum written out. -/
theorem gordon_companion (η : d → d → ℂ) (γ0 : Matrix s s ℂ) (γ : d → Matrix s s ℂ)
    (A1_clifford : Clifford η γ) (C1_adj : ∀ μ, (γ μ)ᴴ * γ0 = γ0 * γ μ) (A : d → (d → ℝ) → ℝ) (q m : ℝ)
    (ψ : (d → ℝ) → s → ℂ) (x : d → ℝ) (F1_psi : DifferentiableAt ℝ ψ x)
    (C1_dirac : diracOp γ (fun ν => A ν x) q m (ψ x) (spinorPartial ψ x) = 0) (μ : d) :
    I * (∑ ν, η μ ν * cpartial (bil γ0 1 ψ) x ν)
      + ∑ ν, (diracBar γ0 (ψ x) ⬝ᵥ (sig γ μ ν *ᵥ spinorPartial ψ x ν)
          - diracBar γ0 (spinorPartial ψ x ν) ⬝ᵥ (sig γ μ ν *ᵥ ψ x)
          + 2 * I * (q * A ν x : ℝ) * (diracBar γ0 (ψ x) ⬝ᵥ (sig γ μ ν *ᵥ ψ x))) = 0 := by
  have g := gordon_companion_pointwise η γ A1_clifford (fun ν => A ν x) q m (ψ x) (spinorPartial ψ x) _ _ μ C1_dirac
    (adjoint_of_dirac γ0 γ C1_adj _ q m _ _ C1_dirac)
  rw [Finset.mul_sum, ← Finset.sum_add_distrib, ← g]
  refine Finset.sum_congr rfl fun ν _ => ?_
  rw [cpartial_bil _ _ _ _ F1_psi, one_mulVec, one_mulVec]
  ring

omit [DecidableEq s] in
theorem contDiff_bil (γ0 M : Matrix s s ℂ) (ψ : (d → ℝ) → s → ℂ) {k : WithTop ℕ∞} {x : d → ℝ}
    (hψ : ContDiffAt ℝ k ψ x) : ContDiffAt ℝ k (bil γ0 M ψ) x := by
  have comp : ∀ a, ContDiffAt ℝ k (fun y => ψ y a) x := fun a => contDiffAt_pi.1 hψ a
  have e : bil γ0 M ψ = fun y => ∑ b, (∑ a, (starRingEnd ℂ) (ψ y a) * γ0 a b) * ∑ e, M b e * ψ y e := by
    funext y
    rfl
  rw [e]
  refine ContDiffAt.sum fun b _ => ContDiffAt.mul ?_ ?_
  · refine ContDiffAt.sum fun a _ => ContDiffAt.mul ?_ contDiffAt_const
    exact conjCLE.toContinuousLinearMap.contDiff.contDiffAt.comp x (comp a)
  · exact ContDiffAt.sum fun e _ => contDiffAt_const.mul (comp e)

theorem differentiableAt_cpartial {f : (d → ℝ) → ℂ} {x : d → ℝ} (hf : ContDiffAt ℝ 2 f x) (ν : d) :
    DifferentiableAt ℝ (fun y => cpartial f y ν) x :=
  ((hf.fderiv_right (m := 1) (by norm_num)).clm_apply contDiffAt_const).differentiableAt one_ne_zero

theorem cpartial_comm {f : (d → ℝ) → ℂ} {x : d → ℝ} (hf : ContDiffAt ℝ 2 f x) (μ ν : d) :
    cpartial (fun y => cpartial f y ν) x μ = cpartial (fun y => cpartial f y μ) x ν := by
  have hd : DifferentiableAt ℝ (fderiv ℝ f) x :=
    (hf.fderiv_right (m := 1) (by norm_num)).differentiableAt one_ne_zero
  have e : ∀ a b : d, cpartial (fun y => cpartial f y b) x a
      = fderiv ℝ (fderiv ℝ f) x (Pi.single a 1) (Pi.single b 1) := by
    intro a b
    unfold cpartial
    rw [fderiv_clm_apply hd (differentiableAt_const _)]
    simp
  rw [e, e]
  exact (hf.isSymmSndFDerivAt (by simp)).eq _ _

/-- **The spin term is identically conserved**: for any twice continuously differentiable spinor field, solution or
not, `Σ_μ ∂_μ Σ_ν ∂_ν (ψ̄σ^{μν}ψ) = 0`. -/
theorem spin_term_conserved (γ0 : Matrix s s ℂ) (γ : d → Matrix s s ℂ) (ψ : (d → ℝ) → s → ℂ) (x : d → ℝ)
    (F1_psi : ContDiffAt ℝ 2 ψ x) :
    ∑ μ, cpartial (fun y => ∑ ν, cpartial (bil γ0 (sig γ μ ν) ψ) y ν) x μ = 0 := by
  have hb : ∀ μ ν, ContDiffAt ℝ 2 (bil γ0 (sig γ μ ν) ψ) x := fun μ ν => contDiff_bil _ _ _ F1_psi
  have swap : ∀ μ, cpartial (fun y => ∑ ν, cpartial (bil γ0 (sig γ μ ν) ψ) y ν) x μ
      = ∑ ν, cpartial (fun y => cpartial (bil γ0 (sig γ μ ν) ψ) y ν) x μ := by
    intro μ
    have dd : ∀ ν, DifferentiableAt ℝ (fun y => fderiv ℝ (bil γ0 (sig γ μ ν) ψ) y (Pi.single ν 1)) x :=
      fun ν => differentiableAt_cpartial (hb μ ν) ν
    unfold cpartial
    rw [fderiv_fun_sum fun ν _ => dd ν, _root_.sum_apply]
  have anti : ∀ μ ν, cpartial (fun y => cpartial (bil γ0 (sig γ μ ν) ψ) y ν) x μ
      = -cpartial (fun y => cpartial (bil γ0 (sig γ ν μ) ψ) y μ) x ν := by
    intro μ ν
    have e : bil γ0 (sig γ μ ν) ψ = fun y => -bil γ0 (sig γ ν μ) ψ y := by
      funext y
      unfold bil
      rw [sig_antisymm γ μ ν, neg_mulVec, dotProduct_neg]
    have e2 : (fun y => cpartial (bil γ0 (sig γ μ ν) ψ) y ν) = fun y => -cpartial (bil γ0 (sig γ ν μ) ψ) y ν := by
      funext y
      unfold cpartial
      rw [e, fderiv_fun_neg]
      rfl
    rw [e2]
    have c := cpartial_comm (hb ν μ) μ ν
    unfold cpartial at c ⊢
    rw [fderiv_fun_neg, _root_.neg_apply, c]
  simp only [swap]
  have h : ∑ μ, ∑ ν, cpartial (fun y => cpartial (bil γ0 (sig γ μ ν) ψ) y ν) x μ
      = -∑ μ, ∑ ν, cpartial (fun y => cpartial (bil γ0 (sig γ μ ν) ψ) y ν) x μ := by
    conv_lhs => rw [Finset.sum_comm]
    rw [← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun μ _ => ?_
    rw [← Finset.sum_neg_distrib]
    exact Finset.sum_congr rfl fun ν _ => anti ν μ
  exact CharZero.eq_neg_self_iff.1 h

end AimProofs.Gordon
