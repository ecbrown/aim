/- Copyright (C) 2026 Eric Brown -/
/-
The first-order Dirac Lagrangian density vanishes pointwise on solutions.

This is algebra at one point of spacetime. The values of the spinor, of its partial derivatives, and of the potential
are the data; no field, no differentiability and no equation of motion in a neighbourhood is used.
Natural units (ħ = c = 1), charge `q`, mass `m`, covariant derivative ∂_μ + i q A_μ.
`d` indexes the spacetime directions and `s` the spinor components. `γ μ` is the matrix with the upper index.
-/
import Mathlib.Analysis.Complex.Basic
import Mathlib.LinearAlgebra.Matrix.ConjTranspose
import Mathlib.LinearAlgebra.Matrix.Notation

open Matrix Complex

namespace AimProofs

variable {d s : Type*} [Fintype d] [Fintype s]

/-- Left side of the Dirac equation, (i γ^μ (∂_μ + i q A_μ) - m) ψ. -/
def diracOp (γ : d → Matrix s s ℂ) (A : d → ℝ) (q m : ℝ) (ψ : s → ℂ) (dψ : d → s → ℂ) : s → ℂ :=
  (∑ μ, γ μ *ᵥ (I • dψ μ - ((q * A μ : ℝ) : ℂ) • ψ)) - (m : ℂ) • ψ

/-- Left side of the adjoint equation for the row spinor `φ`, -i ∂_μ φ γ^μ - q A_μ φ γ^μ - m φ. -/
def adjointOp (γ : d → Matrix s s ℂ) (A : d → ℝ) (q m : ℝ) (φ : s → ℂ) (dφ : d → s → ℂ) : s → ℂ :=
  (∑ μ, (-I • dφ μ - ((q * A μ : ℝ) : ℂ) • φ) ᵥ* γ μ) - (m : ℂ) • φ

/-- The symmetrised first-order Dirac Lagrangian density at a point. -/
noncomputable def diracLagrangian (γ : d → Matrix s s ℂ) (A : d → ℝ) (q m : ℝ)
    (ψ : s → ℂ) (dψ : d → s → ℂ) (φ : s → ℂ) (dφ : d → s → ℂ) : ℂ :=
  (I / 2) * ∑ μ, (φ ⬝ᵥ (γ μ *ᵥ dψ μ) - dφ μ ⬝ᵥ (γ μ *ᵥ ψ))
    - ∑ μ, ((q * A μ : ℝ) : ℂ) * (φ ⬝ᵥ (γ μ *ᵥ ψ))
    - (m : ℂ) * (φ ⬝ᵥ ψ)

/-- Off shell, the Lagrangian is half the sum of the two equations contracted with the opposite spinor. -/
theorem diracLagrangian_eq_half (γ : d → Matrix s s ℂ) (A : d → ℝ) (q m : ℝ)
    (ψ : s → ℂ) (dψ : d → s → ℂ) (φ : s → ℂ) (dφ : d → s → ℂ) :
    diracLagrangian γ A q m ψ dψ φ dφ
      = (1 / 2) * (φ ⬝ᵥ diracOp γ A q m ψ dψ + adjointOp γ A q m φ dφ ⬝ᵥ ψ) := by
  have h1 : φ ⬝ᵥ diracOp γ A q m ψ dψ
      = (∑ μ, (I * (φ ⬝ᵥ (γ μ *ᵥ dψ μ)) - ((q * A μ : ℝ) : ℂ) * (φ ⬝ᵥ (γ μ *ᵥ ψ))))
        - (m : ℂ) * (φ ⬝ᵥ ψ) := by
    simp only [diracOp, dotProduct_sub, dotProduct_sum, Matrix.mulVec_sub, Matrix.mulVec_smul,
      dotProduct_smul, smul_eq_mul]
  have h2 : adjointOp γ A q m φ dφ ⬝ᵥ ψ
      = (∑ μ, (-I * (dφ μ ⬝ᵥ (γ μ *ᵥ ψ)) - ((q * A μ : ℝ) : ℂ) * (φ ⬝ᵥ (γ μ *ᵥ ψ))))
        - (m : ℂ) * (φ ⬝ᵥ ψ) := by
    simp only [adjointOp, sub_dotProduct, sum_dotProduct, Matrix.sub_vecMul, Matrix.smul_vecMul,
      smul_dotProduct, smul_eq_mul, ← Matrix.dotProduct_mulVec]
  rw [h1, h2]
  unfold diracLagrangian
  simp only [Finset.sum_sub_distrib, ← Finset.mul_sum]
  ring

/-- If the Dirac equation and the adjoint equation hold at a point, the Lagrangian density vanishes there. -/
theorem diracLagrangian_eq_zero (γ : d → Matrix s s ℂ) (A : d → ℝ) (q m : ℝ)
    (ψ : s → ℂ) (dψ : d → s → ℂ) (φ : s → ℂ) (dφ : d → s → ℂ)
    (hψ : diracOp γ A q m ψ dψ = 0) (hφ : adjointOp γ A q m φ dφ = 0) :
    diracLagrangian γ A q m ψ dψ φ dφ = 0 := by
  rw [diracLagrangian_eq_half, hψ, hφ, dotProduct_zero, zero_dotProduct, add_zero, mul_zero]

/-- The Dirac adjoint of a spinor, ψ† γ⁰, as a row. -/
def diracBar (γ0 : Matrix s s ℂ) (ψ : s → ℂ) : s → ℂ :=
  star ψ ᵥ* γ0

/-- If the matrices satisfy (γ^μ)† γ0 = γ0 γ^μ, and `A`, `q`, `m` are real, then the adjoint operator applied to
ψ† γ0 is the Dirac adjoint of the Dirac operator applied to ψ. -/
theorem adjointOp_diracBar (γ0 : Matrix s s ℂ) (γ : d → Matrix s s ℂ)
    (hγ : ∀ μ, (γ μ)ᴴ * γ0 = γ0 * γ μ) (A : d → ℝ) (q m : ℝ) (ψ : s → ℂ) (dψ : d → s → ℂ) :
    adjointOp γ A q m (diracBar γ0 ψ) (fun μ => diracBar γ0 (dψ μ))
      = diracBar γ0 (diracOp γ A q m ψ dψ) := by
  have key : ∀ (μ : d) (v : s → ℂ), diracBar γ0 (γ μ *ᵥ v) = diracBar γ0 v ᵥ* γ μ := by
    intro μ v
    unfold diracBar
    rw [Matrix.star_mulVec, Matrix.vecMul_vecMul, hγ, ← Matrix.vecMul_vecMul]
  have hsub : ∀ u v : s → ℂ, diracBar γ0 (u - v) = diracBar γ0 u - diracBar γ0 v := by
    intro u v
    simp [diracBar, Matrix.sub_vecMul]
  have hsum : ∀ (t : Finset d) (f : d → s → ℂ),
      diracBar γ0 (∑ μ ∈ t, f μ) = ∑ μ ∈ t, diracBar γ0 (f μ) := by
    intro t f
    simp [diracBar, star_sum, Matrix.sum_vecMul]
  have hsmul : ∀ (c : ℂ) (v : s → ℂ), diracBar γ0 (c • v) = star c • diracBar γ0 v := by
    intro c v
    simp [diracBar, star_smul, Matrix.smul_vecMul]
  have hreal : ∀ r : ℝ, star ((r : ℂ)) = (r : ℂ) := fun r => Complex.conj_ofReal r
  have hI : star I = -I := Complex.conj_I
  unfold adjointOp diracOp
  rw [hsub, hsum, hsmul, hreal]
  congr 1
  refine Finset.sum_congr rfl fun μ _ => ?_
  rw [key, hsub, hsmul, hsmul, hreal, hI]

/-- For ψ̄ = ψ† γ⁰ the Dirac equation alone makes the first-order Lagrangian density vanish at that point. -/
theorem diracLagrangian_eq_zero_of_dirac (γ0 : Matrix s s ℂ) (γ : d → Matrix s s ℂ)
    (hγ : ∀ μ, (γ μ)ᴴ * γ0 = γ0 * γ μ) (A : d → ℝ) (q m : ℝ) (ψ : s → ℂ) (dψ : d → s → ℂ)
    (hψ : diracOp γ A q m ψ dψ = 0) :
    diracLagrangian γ A q m ψ dψ (diracBar γ0 ψ) (fun μ => diracBar γ0 (dψ μ)) = 0 := by
  refine diracLagrangian_eq_zero γ A q m ψ dψ _ _ hψ ?_
  rw [adjointOp_diracBar γ0 γ hγ, hψ]
  simp [diracBar]

/-- The hypotheses on the matrices are met in one time and one space dimension by γ⁰ = σ_z, γ¹ = i σ_y. -/
example : let γ0 : Matrix (Fin 2) (Fin 2) ℂ := !![1, 0; 0, -1]
    let γ : Fin 2 → Matrix (Fin 2) (Fin 2) ℂ := ![!![1, 0; 0, -1], !![0, 1; -1, 0]]
    ∀ μ, (γ μ)ᴴ * γ0 = γ0 * γ μ := by
  intro γ0 γ μ
  ext i j
  fin_cases μ <;> fin_cases i <;> fin_cases j <;>
    simp [γ0, γ, Matrix.mul_apply, Fin.sum_univ_two]

end AimProofs
