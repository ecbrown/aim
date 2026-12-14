/- Copyright (C) 2026 Eric Brown -/
/-
Local conservation of the Dirac current, for actual differentiable spinor fields.

Natural units (ħ = c = 1), the covariant form used in `AimProofs/Dirac.lean`. `d` indexes the spacetime
coordinates, `s` the spinor components. The result holds at each point where the field is differentiable and
satisfies the equation.
-/
import Mathlib.Analysis.Calculus.FDeriv.Mul
import Mathlib.Analysis.Calculus.FDeriv.Add
import Mathlib.Analysis.Calculus.FDeriv.Pi
import Mathlib.Analysis.Complex.RealDeriv
import AimProofs.Dirac

open Matrix Complex ComplexConjugate

namespace AimProofs

variable {d s : Type*} [Fintype d] [Fintype s] [DecidableEq d]

/-- The Dirac current `J^μ = ψ† γ⁰ γ^μ ψ` of a spinor field. -/
def diracCurrent (γ0 : Matrix s s ℂ) (γ : d → Matrix s s ℂ) (ψ : (d → ℝ) → s → ℂ) (μ : d) : (d → ℝ) → ℂ :=
  fun x => diracBar γ0 (ψ x) ⬝ᵥ (γ μ *ᵥ ψ x)

/-- The partial derivative of a spinor field. -/
noncomputable def spinorPartial (ψ : (d → ℝ) → s → ℂ) (x : d → ℝ) (μ : d) : s → ℂ :=
  fderiv ℝ ψ x (Pi.single μ 1)

/-- Product rule for the current. -/
theorem fderiv_diracCurrent (γ0 : Matrix s s ℂ) (γ : d → Matrix s s ℂ) (ψ : (d → ℝ) → s → ℂ) (x : d → ℝ)
    (hψ : DifferentiableAt ℝ ψ x) (μ ν : d) :
    fderiv ℝ (diracCurrent γ0 γ ψ μ) x (Pi.single ν 1)
      = diracBar γ0 (spinorPartial ψ x ν) ⬝ᵥ (γ μ *ᵥ ψ x)
        + diracBar γ0 (ψ x) ⬝ᵥ (γ μ *ᵥ spinorPartial ψ x ν) := by
  have comp : ∀ a, HasFDerivAt (fun y => ψ y a) ((ContinuousLinearMap.proj a).comp (fderiv ℝ ψ x)) x :=
    fun a => hasFDerivAt_pi'.1 hψ.hasFDerivAt a
  have hconj : ∀ a, HasFDerivAt (fun y => conj (ψ y a))
      (conjCLE.toContinuousLinearMap.comp ((ContinuousLinearMap.proj a).comp (fderiv ℝ ψ x))) x :=
    fun a => conjCLE.toContinuousLinearMap.hasFDerivAt.comp x (comp a)
  have expand : diracCurrent γ0 γ ψ μ = fun y => ∑ b, (∑ a, conj (ψ y a) * γ0 a b) * ∑ e, γ μ b e * ψ y e := by
    funext y
    rfl
  have h : HasFDerivAt (fun y => ∑ b, (∑ a, conj (ψ y a) * γ0 a b) * ∑ e, γ μ b e * ψ y e)
      (∑ b, ((∑ a, conj (ψ x a) * γ0 a b) •
            (∑ e, γ μ b e • (ContinuousLinearMap.proj e).comp (fderiv ℝ ψ x))
          + (∑ e, γ μ b e * ψ x e) •
            (∑ a, γ0 a b • conjCLE.toContinuousLinearMap.comp ((ContinuousLinearMap.proj a).comp (fderiv ℝ ψ x))))) x := by
    refine HasFDerivAt.fun_sum fun b _ => ?_
    refine HasFDerivAt.mul ?_ ?_
    · exact HasFDerivAt.fun_sum fun a _ => (hconj a).mul_const (γ0 a b)
    · exact HasFDerivAt.fun_sum fun e _ => (comp e).const_mul (γ μ b e)
  rw [expand, h.fderiv]
  have form : ∀ v u : s → ℂ, diracBar γ0 v ⬝ᵥ (γ μ *ᵥ u)
      = ∑ b, (∑ a, conj (v a) * γ0 a b) * ∑ e, γ μ b e * u e := fun v u => rfl
  rw [form, form, ← Finset.sum_add_distrib]
  simp only [_root_.sum_apply, ContinuousLinearMap.add_apply, ContinuousLinearMap.smul_apply,
    smul_eq_mul, ContinuousLinearMap.comp_apply, ContinuousLinearMap.proj_apply, ContinuousLinearEquiv.coe_coe,
    conjCLE_apply]
  refine Finset.sum_congr rfl fun b _ => ?_
  rw [add_comm, mul_comm (∑ e, γ μ b e * ψ x e)]
  congr 2
  exact Finset.sum_congr rfl fun a _ => mul_comm _ _

/-- **Local conservation.** If the matrices satisfy `(γ^μ)† γ0 = γ0 γ^μ`, `A`, `q`, `m` are real, and the spinor
field is differentiable at `x` and satisfies the Dirac equation there, then `Σ_μ ∂_μ J^μ (x) = 0`. -/
theorem dirac_current_conserved (γ0 : Matrix s s ℂ) (γ : d → Matrix s s ℂ)
    (hγ : ∀ μ, (γ μ)ᴴ * γ0 = γ0 * γ μ) (A : d → (d → ℝ) → ℝ) (q m : ℝ) (ψ : (d → ℝ) → s → ℂ) (x : d → ℝ)
    (hψ : DifferentiableAt ℝ ψ x)
    (heq : diracOp γ (fun μ => A μ x) q m (ψ x) (spinorPartial ψ x) = 0) :
    ∑ μ, fderiv ℝ (diracCurrent γ0 γ ψ μ) x (Pi.single μ 1) = 0 := by
  have hadj : adjointOp γ (fun μ => A μ x) q m (diracBar γ0 (ψ x))
      (fun μ => diracBar γ0 (spinorPartial ψ x μ)) = 0 := by
    rw [adjointOp_diracBar γ0 γ hγ, heq]
    simp [diracBar]
  set φ := diracBar γ0 (ψ x)
  set dφ := fun μ => diracBar γ0 (spinorPartial ψ x μ)
  have h1 : φ ⬝ᵥ diracOp γ (fun μ => A μ x) q m (ψ x) (spinorPartial ψ x)
      = (∑ μ, (I * (φ ⬝ᵥ (γ μ *ᵥ spinorPartial ψ x μ)) - ((q * A μ x : ℝ) : ℂ) * (φ ⬝ᵥ (γ μ *ᵥ ψ x))))
        - (m : ℂ) * (φ ⬝ᵥ ψ x) := by
    simp only [diracOp, dotProduct_sub, dotProduct_sum, Matrix.mulVec_sub, Matrix.mulVec_smul,
      dotProduct_smul, smul_eq_mul]
  have h2 : adjointOp γ (fun μ => A μ x) q m φ dφ ⬝ᵥ ψ x
      = (∑ μ, (-I * (dφ μ ⬝ᵥ (γ μ *ᵥ ψ x)) - ((q * A μ x : ℝ) : ℂ) * (φ ⬝ᵥ (γ μ *ᵥ ψ x))))
        - (m : ℂ) * (φ ⬝ᵥ ψ x) := by
    simp only [adjointOp, sub_dotProduct, sum_dotProduct, Matrix.sub_vecMul, Matrix.smul_vecMul,
      smul_dotProduct, smul_eq_mul, ← Matrix.dotProduct_mulVec]
  rw [heq, dotProduct_zero] at h1
  rw [hadj, zero_dotProduct] at h2
  have h3 : I * ∑ μ, (dφ μ ⬝ᵥ (γ μ *ᵥ ψ x) + φ ⬝ᵥ (γ μ *ᵥ spinorPartial ψ x μ)) = 0 := by
    have := h1.symm.trans h2
    rw [sub_left_inj, ← sub_eq_zero, ← Finset.sum_sub_distrib] at this
    rw [Finset.mul_sum, ← this]
    exact Finset.sum_congr rfl fun μ _ => by ring
  have h4 := (mul_eq_zero.1 h3).resolve_left I_ne_zero
  rw [← h4]
  exact Finset.sum_congr rfl fun μ _ => fderiv_diracCurrent γ0 γ ψ x hψ μ μ

end AimProofs
