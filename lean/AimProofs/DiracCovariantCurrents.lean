/- Copyright (C) 2026 Eric Brown -/
/-
Covariant bilinear currents with at most one derivative, for a Dirac field in 3+1 dimensions.

The class: `Q^μ = ψ̄M^μψ + Σ_ν [ψ̄N^{μν}D_νψ + (D_νψ)‾ N̂^{μν} ψ]` with constant matrices, `M` a Lorentz vector and
`N` a two-index Lorentz tensor in the sense of `LorentzTensors.lean`, both parity even, `N̂ = γ⁰N†γ⁰` and `M = M̂`
(so that `Q` is real), `D_ν = ∂_ν + i q A_ν`.

`covariant_divergence_on_shell`: on Dirac solutions the divergence of every such current is `λ □(ψ̄ψ)` with one real
`λ` that depends on the matrices only.

`same_divergence_different_normal_component`: the divergence does not determine the current. Two currents of the class
with the same divergence along an explicit solution have different components along a direction at a point of it. So a pointwise condition `Q·n = 0` is not fixed by what the current adds to the Lagrangian.
-/
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.Complex.RealDeriv
import AimProofs.DiracLorentzTensors

open Matrix Complex ComplexConjugate
open AimProofs.Gordon

namespace AimProofs.Lorentz

/-- The general two-index tensor `g^{μν}(c₁ + c₂γ⁵) + (c₃ + c₄γ⁵)σ^{μν}`. -/
noncomputable def form (c1 c2 c3 c4 : ℂ) (μ ν : Fin 4) : Matrix (Fin 4) (Fin 4) ℂ :=
  metric μ ν • (c1 • (1 : Matrix (Fin 4) (Fin 4) ℂ) + c2 • gam5)
    + (c3 • (1 : Matrix (Fin 4) (Fin 4) ℂ) + c4 • gam5) * sig gam μ ν

theorem tensor_form00 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 0 0 = form (N 0 0 0 0) (N 0 0 0 2) (-I * N 0 1 0 3) (-I * N 0 1 0 1) 0 0 := by
  rw [tensor00 N h]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [form, sig, gam, gam5, metric, Matrix.mul_apply, Matrix.vecMul, Matrix.mulVec, dotProduct,
      Fin.sum_univ_four, Matrix.one_apply] <;> ring_nf <;> simp [I_sq] <;> ring

theorem tensor_form01 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 0 1 = form (N 0 0 0 0) (N 0 0 0 2) (-I * N 0 1 0 3) (-I * N 0 1 0 1) 0 1 := by
  rw [tensor01 N h]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [form, sig, gam, gam5, metric, Matrix.mul_apply, Matrix.vecMul, Matrix.mulVec, dotProduct,
      Fin.sum_univ_four, Matrix.one_apply] <;> ring_nf <;> simp [I_sq] <;> ring

theorem tensor_form02 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 0 2 = form (N 0 0 0 0) (N 0 0 0 2) (-I * N 0 1 0 3) (-I * N 0 1 0 1) 0 2 := by
  rw [tensor02 N h]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [form, sig, gam, gam5, metric, Matrix.mul_apply, Matrix.vecMul, Matrix.mulVec, dotProduct,
      Fin.sum_univ_four, Matrix.one_apply] <;> ring_nf <;> simp [I_sq] <;> ring

theorem tensor_form03 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 0 3 = form (N 0 0 0 0) (N 0 0 0 2) (-I * N 0 1 0 3) (-I * N 0 1 0 1) 0 3 := by
  rw [tensor03 N h]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [form, sig, gam, gam5, metric, Matrix.mul_apply, Matrix.vecMul, Matrix.mulVec, dotProduct,
      Fin.sum_univ_four, Matrix.one_apply] <;> ring_nf <;> simp [I_sq] <;> ring

theorem tensor_form10 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 1 0 = form (N 0 0 0 0) (N 0 0 0 2) (-I * N 0 1 0 3) (-I * N 0 1 0 1) 1 0 := by
  rw [tensor10 N h]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [form, sig, gam, gam5, metric, Matrix.mul_apply, Matrix.vecMul, Matrix.mulVec, dotProduct,
      Fin.sum_univ_four, Matrix.one_apply] <;> ring_nf <;> simp [I_sq] <;> ring

theorem tensor_form11 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 1 1 = form (N 0 0 0 0) (N 0 0 0 2) (-I * N 0 1 0 3) (-I * N 0 1 0 1) 1 1 := by
  rw [tensor11 N h]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [form, sig, gam, gam5, metric, Matrix.mul_apply, Matrix.vecMul, Matrix.mulVec, dotProduct,
      Fin.sum_univ_four, Matrix.one_apply] <;> ring_nf <;> simp [I_sq] <;> ring

theorem tensor_form12 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 1 2 = form (N 0 0 0 0) (N 0 0 0 2) (-I * N 0 1 0 3) (-I * N 0 1 0 1) 1 2 := by
  rw [tensor12 N h]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [form, sig, gam, gam5, metric, Matrix.mul_apply, Matrix.vecMul, Matrix.mulVec, dotProduct,
      Fin.sum_univ_four, Matrix.one_apply] <;> ring_nf <;> simp [I_sq] <;> ring

theorem tensor_form13 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 1 3 = form (N 0 0 0 0) (N 0 0 0 2) (-I * N 0 1 0 3) (-I * N 0 1 0 1) 1 3 := by
  rw [tensor13 N h]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [form, sig, gam, gam5, metric, Matrix.mul_apply, Matrix.vecMul, Matrix.mulVec, dotProduct,
      Fin.sum_univ_four, Matrix.one_apply] <;> ring_nf <;> simp [I_sq] <;> ring

theorem tensor_form20 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 2 0 = form (N 0 0 0 0) (N 0 0 0 2) (-I * N 0 1 0 3) (-I * N 0 1 0 1) 2 0 := by
  rw [tensor20 N h]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [form, sig, gam, gam5, metric, Matrix.mul_apply, Matrix.vecMul, Matrix.mulVec, dotProduct,
      Fin.sum_univ_four, Matrix.one_apply] <;> ring_nf <;> simp [I_sq] <;> ring

theorem tensor_form21 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 2 1 = form (N 0 0 0 0) (N 0 0 0 2) (-I * N 0 1 0 3) (-I * N 0 1 0 1) 2 1 := by
  rw [tensor21 N h]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [form, sig, gam, gam5, metric, Matrix.mul_apply, Matrix.vecMul, Matrix.mulVec, dotProduct,
      Fin.sum_univ_four, Matrix.one_apply] <;> ring_nf <;> simp [I_sq] <;> ring

theorem tensor_form22 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 2 2 = form (N 0 0 0 0) (N 0 0 0 2) (-I * N 0 1 0 3) (-I * N 0 1 0 1) 2 2 := by
  rw [tensor22 N h]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [form, sig, gam, gam5, metric, Matrix.mul_apply, Matrix.vecMul, Matrix.mulVec, dotProduct,
      Fin.sum_univ_four, Matrix.one_apply] <;> ring_nf <;> simp [I_sq] <;> ring

theorem tensor_form23 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 2 3 = form (N 0 0 0 0) (N 0 0 0 2) (-I * N 0 1 0 3) (-I * N 0 1 0 1) 2 3 := by
  rw [tensor23 N h]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [form, sig, gam, gam5, metric, Matrix.mul_apply, Matrix.vecMul, Matrix.mulVec, dotProduct,
      Fin.sum_univ_four, Matrix.one_apply] <;> ring_nf <;> simp [I_sq] <;> ring

theorem tensor_form30 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 3 0 = form (N 0 0 0 0) (N 0 0 0 2) (-I * N 0 1 0 3) (-I * N 0 1 0 1) 3 0 := by
  rw [tensor30 N h]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [form, sig, gam, gam5, metric, Matrix.mul_apply, Matrix.vecMul, Matrix.mulVec, dotProduct,
      Fin.sum_univ_four, Matrix.one_apply] <;> ring_nf <;> simp [I_sq] <;> ring

theorem tensor_form31 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 3 1 = form (N 0 0 0 0) (N 0 0 0 2) (-I * N 0 1 0 3) (-I * N 0 1 0 1) 3 1 := by
  rw [tensor31 N h]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [form, sig, gam, gam5, metric, Matrix.mul_apply, Matrix.vecMul, Matrix.mulVec, dotProduct,
      Fin.sum_univ_four, Matrix.one_apply] <;> ring_nf <;> simp [I_sq] <;> ring

theorem tensor_form32 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 3 2 = form (N 0 0 0 0) (N 0 0 0 2) (-I * N 0 1 0 3) (-I * N 0 1 0 1) 3 2 := by
  rw [tensor32 N h]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [form, sig, gam, gam5, metric, Matrix.mul_apply, Matrix.vecMul, Matrix.mulVec, dotProduct,
      Fin.sum_univ_four, Matrix.one_apply] <;> ring_nf <;> simp [I_sq] <;> ring

theorem tensor_form33 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 3 3 = form (N 0 0 0 0) (N 0 0 0 2) (-I * N 0 1 0 3) (-I * N 0 1 0 1) 3 3 := by
  rw [tensor33 N h]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [form, sig, gam, gam5, metric, Matrix.mul_apply, Matrix.vecMul, Matrix.mulVec, dotProduct,
      Fin.sum_univ_four, Matrix.one_apply] <;> ring_nf <;> simp [I_sq] <;> ring

/-- **Classification of two-index tensors**: every one is `g^{μν}(c₁ + c₂γ⁵) + (c₃ + c₄γ⁵)σ^{μν}`. -/
theorem tensor_classification (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    ∃ c1 c2 c3 c4 : ℂ, ∀ μ ν, N μ ν = form c1 c2 c3 c4 μ ν := by
  refine ⟨N 0 0 0 0, N 0 0 0 2, -I * N 0 1 0 3, -I * N 0 1 0 1, fun μ ν => ?_⟩
  fin_cases μ <;> fin_cases ν

  · exact tensor_form00 N h
  · exact tensor_form01 N h
  · exact tensor_form02 N h
  · exact tensor_form03 N h
  · exact tensor_form10 N h
  · exact tensor_form11 N h
  · exact tensor_form12 N h
  · exact tensor_form13 N h
  · exact tensor_form20 N h
  · exact tensor_form21 N h
  · exact tensor_form22 N h
  · exact tensor_form23 N h
  · exact tensor_form30 N h
  · exact tensor_form31 N h
  · exact tensor_form32 N h
  · exact tensor_form33 N h

theorem vector_form0 (M : Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsVector M) :
    M 0 = M 0 0 0 • gam 0 + M 0 0 2 • (gam 0 * gam5) := by
  rw [vector0 M h]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [gam, gam5, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four] <;> ring

theorem vector_form1 (M : Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsVector M) :
    M 1 = M 0 0 0 • gam 1 + M 0 0 2 • (gam 1 * gam5) := by
  rw [vector1 M h]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [gam, gam5, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four] <;> ring

theorem vector_form2 (M : Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsVector M) :
    M 2 = M 0 0 0 • gam 2 + M 0 0 2 • (gam 2 * gam5) := by
  rw [vector2 M h]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [gam, gam5, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four] <;> ring

theorem vector_form3 (M : Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsVector M) :
    M 3 = M 0 0 0 • gam 3 + M 0 0 2 • (gam 3 * gam5) := by
  rw [vector3 M h]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [gam, gam5, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four] <;> ring

/-- **Classification of vectors**: every one is `a γ^μ + b γ^μγ⁵`. -/
theorem vector_classification (M : Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsVector M) :
    ∃ a b : ℂ, ∀ μ, M μ = a • gam μ + b • (gam μ * gam5) := by
  refine ⟨M 0 0 0, M 0 0 2, fun μ => ?_⟩
  fin_cases μ
  · exact vector_form0 M h
  · exact vector_form1 M h
  · exact vector_form2 M h
  · exact vector_form3 M h

/-! The converse: the listed families do transform as stated. -/

theorem gam_clifford00 : gam 0 * gam 0 + gam 0 * gam 0 = (2 * metric 0 0) • (1 : Matrix (Fin 4) (Fin 4) ℂ) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [gam, metric, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four] <;> norm_num

theorem gam_clifford01 : gam 0 * gam 1 + gam 1 * gam 0 = (2 * metric 0 1) • (1 : Matrix (Fin 4) (Fin 4) ℂ) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [gam, metric, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four] <;> norm_num

theorem gam_clifford02 : gam 0 * gam 2 + gam 2 * gam 0 = (2 * metric 0 2) • (1 : Matrix (Fin 4) (Fin 4) ℂ) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [gam, metric, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four] <;> norm_num

theorem gam_clifford03 : gam 0 * gam 3 + gam 3 * gam 0 = (2 * metric 0 3) • (1 : Matrix (Fin 4) (Fin 4) ℂ) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [gam, metric, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four] <;> norm_num

theorem gam_clifford10 : gam 1 * gam 0 + gam 0 * gam 1 = (2 * metric 1 0) • (1 : Matrix (Fin 4) (Fin 4) ℂ) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [gam, metric, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four] <;> norm_num

theorem gam_clifford11 : gam 1 * gam 1 + gam 1 * gam 1 = (2 * metric 1 1) • (1 : Matrix (Fin 4) (Fin 4) ℂ) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [gam, metric, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four] <;> norm_num

theorem gam_clifford12 : gam 1 * gam 2 + gam 2 * gam 1 = (2 * metric 1 2) • (1 : Matrix (Fin 4) (Fin 4) ℂ) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [gam, metric, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four] <;> norm_num

theorem gam_clifford13 : gam 1 * gam 3 + gam 3 * gam 1 = (2 * metric 1 3) • (1 : Matrix (Fin 4) (Fin 4) ℂ) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [gam, metric, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four] <;> norm_num

theorem gam_clifford20 : gam 2 * gam 0 + gam 0 * gam 2 = (2 * metric 2 0) • (1 : Matrix (Fin 4) (Fin 4) ℂ) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [gam, metric, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four] <;> norm_num

theorem gam_clifford21 : gam 2 * gam 1 + gam 1 * gam 2 = (2 * metric 2 1) • (1 : Matrix (Fin 4) (Fin 4) ℂ) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [gam, metric, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four] <;> norm_num

theorem gam_clifford22 : gam 2 * gam 2 + gam 2 * gam 2 = (2 * metric 2 2) • (1 : Matrix (Fin 4) (Fin 4) ℂ) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [gam, metric, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four] <;> norm_num

theorem gam_clifford23 : gam 2 * gam 3 + gam 3 * gam 2 = (2 * metric 2 3) • (1 : Matrix (Fin 4) (Fin 4) ℂ) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [gam, metric, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four] <;> norm_num

theorem gam_clifford30 : gam 3 * gam 0 + gam 0 * gam 3 = (2 * metric 3 0) • (1 : Matrix (Fin 4) (Fin 4) ℂ) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [gam, metric, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four] <;> norm_num

theorem gam_clifford31 : gam 3 * gam 1 + gam 1 * gam 3 = (2 * metric 3 1) • (1 : Matrix (Fin 4) (Fin 4) ℂ) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [gam, metric, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four] <;> norm_num

theorem gam_clifford32 : gam 3 * gam 2 + gam 2 * gam 3 = (2 * metric 3 2) • (1 : Matrix (Fin 4) (Fin 4) ℂ) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [gam, metric, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four] <;> norm_num

theorem gam_clifford33 : gam 3 * gam 3 + gam 3 * gam 3 = (2 * metric 3 3) • (1 : Matrix (Fin 4) (Fin 4) ℂ) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [gam, metric, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four] <;> norm_num

theorem gam_clifford : Clifford metric gam := by
  intro μ ν
  fin_cases μ <;> fin_cases ν
  · exact gam_clifford00
  · exact gam_clifford01
  · exact gam_clifford02
  · exact gam_clifford03
  · exact gam_clifford10
  · exact gam_clifford11
  · exact gam_clifford12
  · exact gam_clifford13
  · exact gam_clifford20
  · exact gam_clifford21
  · exact gam_clifford22
  · exact gam_clifford23
  · exact gam_clifford30
  · exact gam_clifford31
  · exact gam_clifford32
  · exact gam_clifford33

theorem metric_symm (μ ν : Fin 4) : metric μ ν = metric ν μ := by
  unfold metric
  by_cases h : μ = ν
  · rw [h]
  · rw [if_neg h, if_neg (Ne.symm h)]

theorem gam_isVector : IsVector gam := by
  intro a b _ μ
  have h1 : gam μ * gam a = (2 * metric μ a) • (1 : Matrix (Fin 4) (Fin 4) ℂ) - gam a * gam μ :=
    eq_sub_of_add_eq (gam_clifford μ a)
  have h2 : gam μ * gam b = (2 * metric μ b) • (1 : Matrix (Fin 4) (Fin 4) ℂ) - gam b * gam μ :=
    eq_sub_of_add_eq (gam_clifford μ b)
  have k : gam μ * (gam a * gam b) - gam a * gam b * gam μ
      = (2 * metric μ a) • gam b - (2 * metric μ b) • gam a := by
    rw [← Matrix.mul_assoc, h1, Matrix.sub_mul, smul_mul_assoc, Matrix.one_mul, Matrix.mul_assoc (gam a), h2,
      Matrix.mul_sub, mul_smul_comm, Matrix.mul_one, ← Matrix.mul_assoc (gam a)]
    abel
  unfold spin
  rw [mul_smul_comm, smul_mul_assoc, ← smul_sub, k, smul_sub, smul_smul, smul_smul]
  congr 2 <;> ring

theorem gam5_commute (a b : Fin 4) : gam5 * spin a b = spin a b * gam5 := by
  have anti : ∀ μ : Fin 4, gam5 * gam μ = -(gam μ * gam5) := by
    intro μ
    fin_cases μ <;> ext i j <;> fin_cases i <;> fin_cases j <;>
      simp [gam, gam5, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four]
  unfold spin
  rw [mul_smul_comm, smul_mul_assoc, ← Matrix.mul_assoc, anti, Matrix.neg_mul, Matrix.mul_assoc, anti,
    Matrix.mul_neg, neg_neg, Matrix.mul_assoc]

theorem isTensor_add {N N' : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ} (h : IsTensor N) (h' : IsTensor N') :
    IsTensor fun μ ν => N μ ν + N' μ ν := by
  intro a b hab μ ν
  rw [Matrix.add_mul, Matrix.mul_add, add_sub_add_comm, h a b hab, h' a b hab]
  simp only [smul_add]
  abel

theorem isTensor_left {N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ} (h : IsTensor N) (X : Matrix (Fin 4) (Fin 4) ℂ)
    (hX : ∀ a b, X * spin a b = spin a b * X) : IsTensor fun μ ν => X * N μ ν := by
  intro a b hab μ ν
  have e : X * N μ ν * spin a b - spin a b * (X * N μ ν) = X * (N μ ν * spin a b - spin a b * N μ ν) := by
    rw [Matrix.mul_sub, ← Matrix.mul_assoc (spin a b), ← hX, Matrix.mul_assoc, Matrix.mul_assoc]
  rw [e, h a b hab]
  simp only [Matrix.mul_add, Matrix.mul_sub, mul_smul_comm]

theorem isTensor_product : IsTensor fun μ ν => gam μ * gam ν := by
  intro a b hab μ ν
  have e : gam μ * gam ν * spin a b - spin a b * (gam μ * gam ν)
      = gam μ * (gam ν * spin a b - spin a b * gam ν) + (gam μ * spin a b - spin a b * gam μ) * gam ν := by
    rw [Matrix.mul_sub, Matrix.sub_mul]
    simp only [Matrix.mul_assoc]
    abel
  rw [e, gam_isVector a b hab, gam_isVector a b hab]
  simp only [Matrix.mul_sub, Matrix.sub_mul, mul_smul_comm, smul_mul_assoc]
  abel

theorem isTensor_swap {N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ} (h : IsTensor N) : IsTensor fun μ ν => N ν μ := by
  intro a b hab μ ν
  rw [h a b hab ν μ]
  abel

theorem isTensor_smul {N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ} (h : IsTensor N) (c : ℂ) :
    IsTensor fun μ ν => c • N μ ν := by
  have := isTensor_left h (c • 1) (fun a b => by rw [smul_mul_assoc, mul_smul_comm, Matrix.one_mul, Matrix.mul_one])
  simpa only [smul_mul_assoc, Matrix.one_mul] using this

theorem isTensor_metric : IsTensor fun μ ν => metric μ ν • (1 : Matrix (Fin 4) (Fin 4) ℂ) := by
  intro a b _ μ ν
  rw [smul_mul_assoc, mul_smul_comm, Matrix.one_mul, Matrix.mul_one, sub_self]
  simp only [smul_smul]
  rw [metric_symm b ν, metric_symm a ν, mul_comm (metric ν a), mul_comm (metric ν b)]
  abel

/-- Every member of the four-parameter family is a tensor: the classification is sharp. -/
theorem form_isTensor (c1 c2 c3 c4 : ℂ) : IsTensor (form c1 c2 c3 c4) := by
  have s : IsTensor (sig gam) := by
    have h := isTensor_smul (isTensor_add isTensor_product (isTensor_smul (isTensor_swap isTensor_product) (-1))) (I / 2)
    have e : sig gam = fun μ ν => (I / 2) • (gam μ * gam ν + (-1 : ℂ) • (gam ν * gam μ)) := by
      funext μ ν
      unfold sig
      rw [neg_one_smul, ← sub_eq_add_neg]
    rw [e]
    exact h
  have five : ∀ c d : ℂ, ∀ a b, (c • (1 : Matrix (Fin 4) (Fin 4) ℂ) + d • gam5) * spin a b
      = spin a b * (c • (1 : Matrix (Fin 4) (Fin 4) ℂ) + d • gam5) := by
    intro c d a b
    rw [Matrix.add_mul, Matrix.mul_add, smul_mul_assoc, smul_mul_assoc, mul_smul_comm, mul_smul_comm,
      Matrix.one_mul, Matrix.mul_one, gam5_commute]
  have g := isTensor_left isTensor_metric _ (five c1 c2)
  have h := isTensor_add g (isTensor_left s _ (five c3 c4))
  have e : form c1 c2 c3 c4 = fun μ ν => (c1 • (1 : Matrix (Fin 4) (Fin 4) ℂ) + c2 • gam5)
      * (metric μ ν • (1 : Matrix (Fin 4) (Fin 4) ℂ)) + (c3 • 1 + c4 • gam5) * sig gam μ ν := by
    funext μ ν
    unfold form
    rw [mul_smul_comm, Matrix.mul_one]
  rw [e]
  exact h

/-! Parity. -/

/-- `γ⁰ M^μ γ⁰ = g^{μμ} M^μ`. -/
def ParityEvenVector (M : Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) : Prop :=
  ∀ μ, gam 0 * M μ * gam 0 = metric μ μ • M μ

/-- `γ⁰ N^{μν} γ⁰ = g^{μμ} g^{νν} N^{μν}`. -/
def ParityEvenTensor (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) : Prop :=
  ∀ μ ν, gam 0 * N μ ν * gam 0 = (metric μ μ * metric ν ν) • N μ ν

theorem parity_gam (μ : Fin 4) : gam 0 * gam μ * gam 0 = metric μ μ • gam μ := by
  fin_cases μ <;> ext i j <;> fin_cases i <;> fin_cases j <;>
    simp [gam, metric, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four]

theorem gam0_conj_mul (X Y : Matrix (Fin 4) (Fin 4) ℂ) :
    gam 0 * (X * Y) * gam 0 = (gam 0 * X * gam 0) * (gam 0 * Y * gam 0) := by
  have h : gam 0 * gam 0 = 1 := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [gam, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four, Matrix.one_apply]
  simp only [Matrix.mul_assoc]
  rw [← Matrix.mul_assoc (gam 0) (gam 0), h, Matrix.one_mul]

/-- The members without `γ⁵` are parity even. -/
theorem form_parity (c1 c3 : ℂ) : ParityEvenTensor (form c1 0 c3 0) := by
  intro μ ν
  have one : gam 0 * (1 : Matrix (Fin 4) (Fin 4) ℂ) * gam 0 = 1 := by
    rw [Matrix.mul_one]
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [gam, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four, Matrix.one_apply]
  have s : gam 0 * sig gam μ ν * gam 0 = (metric μ μ * metric ν ν) • sig gam μ ν := by
    unfold sig
    rw [mul_smul_comm, smul_mul_assoc, Matrix.mul_sub, Matrix.sub_mul, gam0_conj_mul, gam0_conj_mul, parity_gam,
      parity_gam, smul_mul_assoc, mul_smul_comm, smul_mul_assoc, mul_smul_comm, smul_smul, smul_smul,
      mul_comm (metric ν ν), ← smul_sub, smul_comm]
  have g : metric μ ν = metric μ μ * metric ν ν * metric μ ν := by
    by_cases h : μ = ν
    · subst h
      have sq : metric μ μ * metric μ μ = 1 := by
        unfold metric
        split_ifs <;> simp_all
      rw [sq, one_mul]
    · have z : metric μ ν = 0 := if_neg h
      rw [z, mul_zero]
  have e : form c1 0 c3 0 μ ν = (metric μ ν * c1) • (1 : Matrix (Fin 4) (Fin 4) ℂ) + c3 • sig gam μ ν := by
    unfold form
    rw [zero_smul, add_zero, add_zero, smul_smul, smul_mul_assoc, Matrix.one_mul]
  rw [e, Matrix.mul_add, Matrix.add_mul, mul_smul_comm, mul_smul_comm, smul_mul_assoc, smul_mul_assoc, one, s,
    smul_add, smul_smul, smul_smul, smul_smul]
  congr 2
  · linear_combination c1 * g
  · rw [mul_comm]

theorem parity_entry (X : Matrix (Fin 4) (Fin 4) ℂ) (i j : Fin 4) :
    (gam 0 * X * gam 0) i j = (![1, 1, -1, -1] i : ℂ) * X i j * ![1, 1, -1, -1] j := by
  fin_cases i <;> fin_cases j <;> simp [gam, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four]

theorem even_tensor (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) (p : ParityEvenTensor N) :
    ∃ c1 c3 : ℂ, ∀ μ ν, N μ ν = form c1 0 c3 0 μ ν := by
  have z2 : N 0 0 0 2 = 0 := by
    have := congrFun (congrFun (p 0 0) 0) 2
    rw [parity_entry] at this
    simp [metric00] at this
    exact CharZero.neg_eq_self_iff.1 this
  have z4 : N 0 1 0 1 = 0 := by
    have := congrFun (congrFun (p 0 1) 0) 1
    rw [parity_entry] at this
    simp [metric00, metric11] at this
    exact CharZero.eq_neg_self_iff.1 this
  refine ⟨N 0 0 0 0, -I * N 0 1 0 3, fun μ ν => ?_⟩
  have t : ∀ μ ν, N μ ν = form (N 0 0 0 0) (N 0 0 0 2) (-I * N 0 1 0 3) (-I * N 0 1 0 1) μ ν := by
    intro μ ν
    fin_cases μ <;> fin_cases ν

    · exact tensor_form00 N h
    · exact tensor_form01 N h
    · exact tensor_form02 N h
    · exact tensor_form03 N h
    · exact tensor_form10 N h
    · exact tensor_form11 N h
    · exact tensor_form12 N h
    · exact tensor_form13 N h
    · exact tensor_form20 N h
    · exact tensor_form21 N h
    · exact tensor_form22 N h
    · exact tensor_form23 N h
    · exact tensor_form30 N h
    · exact tensor_form31 N h
    · exact tensor_form32 N h
    · exact tensor_form33 N h
  rw [t μ ν, z2, z4, mul_zero]

theorem even_vector (M : Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsVector M) (p : ParityEvenVector M) :
    ∀ μ, M μ = M 0 0 0 • gam μ := by
  have z : M 0 0 2 = 0 := by
    have := congrFun (congrFun (p 0) 0) 2
    rw [parity_entry] at this
    simp [metric00] at this
    exact CharZero.neg_eq_self_iff.1 this
  intro μ
  have t : M μ = M 0 0 0 • gam μ + M 0 0 2 • (gam μ * gam5) := by
    fin_cases μ
    · exact vector_form0 M h
    · exact vector_form1 M h
    · exact vector_form2 M h
    · exact vector_form3 M h
  rw [t, z, zero_smul, add_zero]

/-! On-shell reduction of the surviving structures: any representation of the Clifford relation. -/

section Reduction

variable {d s : Type*} [Fintype d] [Fintype s] [DecidableEq s] [DecidableEq d]

/-- `D_ν ψ = ∂_ν ψ + i q A_ν ψ`. -/
noncomputable def covD (A : d → (d → ℝ) → ℝ) (q : ℝ) (ψ : (d → ℝ) → s → ℂ) (y : d → ℝ) (ν : d) : s → ℂ :=
  spinorPartial ψ y ν + (I * (q * A ν y : ℝ)) • ψ y

/-- The current `Q^μ = ψ̄M^μψ + Σ_ν [ψ̄N^{μν}D_νψ + (D_νψ)‾ γ⁰N^{μν†}γ⁰ ψ]`. -/
noncomputable def current (γ0 : Matrix s s ℂ) (M : d → Matrix s s ℂ) (N : d → d → Matrix s s ℂ)
    (A : d → (d → ℝ) → ℝ) (q : ℝ) (ψ : (d → ℝ) → s → ℂ) (μ : d) : (d → ℝ) → ℂ :=
  fun y => diracBar γ0 (ψ y) ⬝ᵥ (M μ *ᵥ ψ y)
    + ∑ ν, (diracBar γ0 (ψ y) ⬝ᵥ (N μ ν *ᵥ covD A q ψ y ν)
        + diracBar γ0 (covD A q ψ y ν) ⬝ᵥ ((γ0 * (N μ ν)ᴴ * γ0) *ᵥ ψ y))

theorem conj_bar {s : Type*} [Fintype s] [DecidableEq s] (γ0 : Matrix s s ℂ) (herm : γ0ᴴ = γ0) (sq : γ0 * γ0 = 1)
    (X : Matrix s s ℂ) (u v : s → ℂ) :
    conj (diracBar γ0 u ⬝ᵥ (X *ᵥ v)) = diracBar γ0 v ⬝ᵥ ((γ0 * Xᴴ * γ0) *ᵥ u) := by
  have e : γ0 * (γ0 * Xᴴ * γ0) = Xᴴ * γ0 := by
    rw [← Matrix.mul_assoc, ← Matrix.mul_assoc, sq, Matrix.one_mul]
  unfold diracBar
  rw [← Complex.star_def, ← dotProduct_mulVec (star v) γ0, mulVec_mulVec, e, ← dotProduct_mulVec (star u) γ0,
    mulVec_mulVec, star_dotProduct, star_star, star_mulVec, conjTranspose_mul, herm, ← dotProduct_mulVec]

theorem adj_adj {s : Type*} [Fintype s] [DecidableEq s] (γ0 : Matrix s s ℂ) (herm : γ0ᴴ = γ0) (sq : γ0 * γ0 = 1)
    (X : Matrix s s ℂ) : γ0 * (γ0 * Xᴴ * γ0)ᴴ * γ0 = X := by
  rw [conjTranspose_mul, conjTranspose_mul, conjTranspose_conjTranspose, herm]
  simp only [Matrix.mul_assoc]
  rw [sq, Matrix.mul_one, ← Matrix.mul_assoc, sq, Matrix.one_mul]

/-- The current of the class is real, in any representation with `γ⁰` Hermitian and `γ⁰γ⁰ = 1`. -/
theorem current_real {d s : Type*} [Fintype d] [Fintype s] [DecidableEq s] [DecidableEq d] (γ0 : Matrix s s ℂ)
    (herm : γ0ᴴ = γ0) (sq : γ0 * γ0 = 1) (M : d → Matrix s s ℂ) (N : d → d → Matrix s s ℂ)
    (real : ∀ μ, γ0 * (M μ)ᴴ * γ0 = M μ) (A : d → (d → ℝ) → ℝ) (q : ℝ) (ψ : (d → ℝ) → s → ℂ) (μ : d) (y : d → ℝ) :
    conj (current γ0 M N A q ψ μ y) = current γ0 M N A q ψ μ y := by
  unfold current
  rw [map_add, map_sum, conj_bar γ0 herm sq, real]
  congr 1
  refine Finset.sum_congr rfl fun ν _ => ?_
  rw [map_add, conj_bar γ0 herm sq, conj_bar γ0 herm sq, adj_adj γ0 herm sq, add_comm]

omit [DecidableEq s] [DecidableEq d] in
theorem diracBar_covD (γ0 : Matrix s s ℂ) (A : d → (d → ℝ) → ℝ) (q : ℝ) (ψ : (d → ℝ) → s → ℂ) [DecidableEq d]
    (y : d → ℝ) (ν : d) :
    diracBar γ0 (covD A q ψ y ν)
      = diracBar γ0 (spinorPartial ψ y ν) - (I * (q * A ν y : ℝ)) • diracBar γ0 (ψ y) := by
  unfold covD diracBar
  rw [star_add, star_smul, add_vecMul, smul_vecMul,
    show star (I * ((q * A ν y : ℝ) : ℂ)) = -(I * ((q * A ν y : ℝ) : ℂ)) by simp, neg_smul, ← sub_eq_add_neg]

/-- The general current of the reduced class, rewritten at a point of a solution. -/
theorem reduced_current (η : d → d → ℂ) (γ0 : Matrix s s ℂ) (γ : d → Matrix s s ℂ) (hc : Clifford η γ)
    (hadj : ∀ μ, (γ μ)ᴴ * γ0 = γ0 * γ μ) (A : d → (d → ℝ) → ℝ) (q m : ℝ) (ψ : (d → ℝ) → s → ℂ) (y : d → ℝ)
    (hψ : DifferentiableAt ℝ ψ y) (heq : diracOp γ (fun ν => A ν y) q m (ψ y) (spinorPartial ψ y) = 0)
    (a σ : ℂ) (b : ℝ) (μ : d) :
    (b : ℂ) * diracCurrent γ0 γ ψ μ y
      + ∑ ν, (η μ ν * (a * (diracBar γ0 (ψ y) ⬝ᵥ covD A q ψ y ν) + conj a * (diracBar γ0 (covD A q ψ y ν) ⬝ᵥ ψ y))
          + σ * (diracBar γ0 (ψ y) ⬝ᵥ (sig γ μ ν *ᵥ covD A q ψ y ν))
          + conj σ * (diracBar γ0 (covD A q ψ y ν) ⬝ᵥ (sig γ μ ν *ᵥ ψ y)))
      = ((a.re + σ.im : ℝ) : ℂ) * (∑ ν, η μ ν * cpartial (bil γ0 1 ψ) y ν)
        + (((b + 2 * m * a.im : ℝ)) : ℂ) * diracCurrent γ0 γ ψ μ y
        + ((σ.re - a.im : ℝ) : ℂ) * ∑ ν, cpartial (bil γ0 (sig γ μ ν) ψ) y ν := by
  have g := gordon_decomposition η γ0 γ hc hadj A q m ψ y hψ heq μ
  have k := gordon_companion η γ0 γ hc hadj A q m ψ y hψ heq μ
  set J := diracCurrent γ0 γ ψ μ y with hJ
  set φ := diracBar γ0 (ψ y) with hφ
  set u : d → ℂ := fun ν => φ ⬝ᵥ spinorPartial ψ y ν with hu
  set v : d → ℂ := fun ν => diracBar γ0 (spinorPartial ψ y ν) ⬝ᵥ ψ y with hv
  set n : ℂ := φ ⬝ᵥ ψ y with hn
  set t : d → ℂ := fun ν => φ ⬝ᵥ (sig γ μ ν *ᵥ spinorPartial ψ y ν) with ht
  set w : d → ℂ := fun ν => diracBar γ0 (spinorPartial ψ y ν) ⬝ᵥ (sig γ μ ν *ᵥ ψ y) with hw
  set z : d → ℂ := fun ν => φ ⬝ᵥ (sig γ μ ν *ᵥ ψ y) with hz
  set qa : d → ℂ := fun ν => ((q * A ν y : ℝ) : ℂ) with hqa
  have cs : ∀ ν, cpartial (bil γ0 1 ψ) y ν = u ν + v ν := by
    intro ν
    rw [cpartial_bil _ _ _ _ hψ, one_mulVec, one_mulVec, add_comm]
  have ct : ∀ ν, cpartial (bil γ0 (sig γ μ ν) ψ) y ν = w ν + t ν := fun ν => cpartial_bil _ _ _ _ hψ ν
  have d1 : ∀ ν, φ ⬝ᵥ covD A q ψ y ν = u ν + I * qa ν * n := by
    intro ν
    unfold covD
    rw [dotProduct_add, dotProduct_smul, smul_eq_mul]
  have d2 : ∀ ν, diracBar γ0 (covD A q ψ y ν) ⬝ᵥ ψ y = v ν - I * qa ν * n := by
    intro ν
    rw [diracBar_covD, sub_dotProduct, smul_dotProduct, smul_eq_mul]
  have d3 : ∀ ν, φ ⬝ᵥ (sig γ μ ν *ᵥ covD A q ψ y ν) = t ν + I * qa ν * z ν := by
    intro ν
    unfold covD
    rw [mulVec_add, mulVec_smul, dotProduct_add, dotProduct_smul, smul_eq_mul]
  have d4 : ∀ ν, diracBar γ0 (covD A q ψ y ν) ⬝ᵥ (sig γ μ ν *ᵥ ψ y) = w ν - I * qa ν * z ν := by
    intro ν
    rw [diracBar_covD, sub_dotProduct, smul_dotProduct, smul_eq_mul]
  have g' : 2 * (m : ℂ) * J = (∑ ν, (I * η μ ν * (u ν - v ν) - 2 * qa ν * η μ ν * n)) + ∑ ν, (w ν + t ν) := by
    rw [g]
    exact congrArg _ (Finset.sum_congr rfl fun ν _ => ct ν)
  have k' : I * (∑ ν, η μ ν * (u ν + v ν)) + ∑ ν, (t ν - w ν + 2 * I * qa ν * z ν) = 0 := by
    rw [← k]
    congr 2
    exact Finset.sum_congr rfl fun ν _ => by rw [cs]
  have term : ∀ ν, η μ ν * (a * (φ ⬝ᵥ covD A q ψ y ν) + conj a * (diracBar γ0 (covD A q ψ y ν) ⬝ᵥ ψ y))
        + σ * (φ ⬝ᵥ (sig γ μ ν *ᵥ covD A q ψ y ν))
        + conj σ * (diracBar γ0 (covD A q ψ y ν) ⬝ᵥ (sig γ μ ν *ᵥ ψ y))
      = (a.re : ℂ) * (η μ ν * (u ν + v ν))
        + (a.im : ℂ) * (I * η μ ν * (u ν - v ν) - 2 * qa ν * η μ ν * n)
        + (σ.re : ℂ) * (w ν + t ν)
        + (σ.im : ℂ) * I * (t ν - w ν + 2 * I * qa ν * z ν) := by
    intro ν
    have ea : conj a = (a.re : ℂ) - (a.im : ℂ) * I := by
      apply Complex.ext <;> simp
    have es : conj σ = (σ.re : ℂ) - (σ.im : ℂ) * I := by
      apply Complex.ext <;> simp
    rw [d1, d2, d3, d4, ea, es]
    conv_lhs => rw [← re_add_im a, ← re_add_im σ]
    simp only [add_re, ofReal_re, mul_re, I_re, mul_zero, ofReal_im, I_im, mul_one, sub_self, add_zero, add_im,
      mul_im, zero_add]
    linear_combination (2 * (a.im : ℂ) * qa ν * η μ ν * n) * I_mul_I
  rw [Finset.sum_congr rfl fun ν _ => term ν, Finset.sum_congr rfl fun ν (_ : ν ∈ Finset.univ) =>
    congrArg (η μ ν * ·) (cs ν), Finset.sum_congr rfl fun ν (_ : ν ∈ Finset.univ) => ct ν]
  simp only [Finset.sum_add_distrib (f := fun ν => (a.re : ℂ) * (η μ ν * (u ν + v ν))
      + (a.im : ℂ) * (I * η μ ν * (u ν - v ν) - 2 * qa ν * η μ ν * n) + (σ.re : ℂ) * (w ν + t ν)),
    Finset.sum_add_distrib (f := fun ν => (a.re : ℂ) * (η μ ν * (u ν + v ν))
      + (a.im : ℂ) * (I * η μ ν * (u ν - v ν) - 2 * qa ν * η μ ν * n)),
    Finset.sum_add_distrib (f := fun ν => (a.re : ℂ) * (η μ ν * (u ν + v ν))), ← Finset.mul_sum]
  push_cast
  linear_combination (norm := (ring_nf; simp only [I_sq]; ring)) (-(a.im : ℂ)) * g' + ((σ.im : ℂ) * I) * k'

/-- **On-shell divergence.** On an open set where a twice continuously differentiable spinor solves the Dirac equation,
the divergence of
`b ψ̄γ^μψ + Σ_ν [η^{μν}(a ψ̄D_νψ + a* (D_νψ)‾ψ) + σ ψ̄σ^{μν}D_νψ + σ* (D_νψ)‾σ^{μν}ψ]`
is `(Re a + Im σ) Σ η^{μν} ∂_μ∂_ν (ψ̄ψ)`. -/
theorem reduced_divergence (η : d → d → ℂ) (γ0 : Matrix s s ℂ) (γ : d → Matrix s s ℂ) (A1_clifford : Clifford η γ)
    (C1_adj : ∀ μ, (γ μ)ᴴ * γ0 = γ0 * γ μ) (A : d → (d → ℝ) → ℝ) (q m : ℝ) (ψ : (d → ℝ) → s → ℂ)
    (U : Set (d → ℝ)) (hU : IsOpen U) (F1_psi : ContDiffOn ℝ 2 ψ U)
    (C1_dirac : ∀ y ∈ U, diracOp γ (fun ν => A ν y) q m (ψ y) (spinorPartial ψ y) = 0)
    (a σ : ℂ) (b : ℝ) (x : d → ℝ) (hx : x ∈ U) :
    ∑ μ, cpartial (fun y => (b : ℂ) * diracCurrent γ0 γ ψ μ y
        + ∑ ν, (η μ ν * (a * (diracBar γ0 (ψ y) ⬝ᵥ covD A q ψ y ν)
              + conj a * (diracBar γ0 (covD A q ψ y ν) ⬝ᵥ ψ y))
            + σ * (diracBar γ0 (ψ y) ⬝ᵥ (sig γ μ ν *ᵥ covD A q ψ y ν))
            + conj σ * (diracBar γ0 (covD A q ψ y ν) ⬝ᵥ (sig γ μ ν *ᵥ ψ y)))) x μ
      = ((a.re + σ.im : ℝ) : ℂ) * ∑ μ, ∑ ν, η μ ν * cpartial (fun y => cpartial (bil γ0 1 ψ) y ν) x μ := by
  have at2 : ∀ y ∈ U, ContDiffAt ℝ 2 ψ y := fun y hy => F1_psi.contDiffAt (hU.mem_nhds hy)
  have dψ : DifferentiableAt ℝ ψ x := (at2 x hx).differentiableAt two_ne_zero
  have dS : ∀ ν, DifferentiableAt ℝ (fun y => cpartial (bil γ0 1 ψ) y ν) x := fun ν =>
    differentiableAt_cpartial (contDiff_bil _ _ _ (at2 x hx)) ν
  have dJ : ∀ μ, DifferentiableAt ℝ (diracCurrent γ0 γ ψ μ) x := fun μ =>
    (contDiff_bil γ0 (γ μ) ψ (at2 x hx)).differentiableAt two_ne_zero
  have dT : ∀ μ ν, DifferentiableAt ℝ (fun y => cpartial (bil γ0 (sig γ μ ν) ψ) y ν) x := fun μ ν =>
    differentiableAt_cpartial (contDiff_bil _ _ _ (at2 x hx)) ν
  have piece : ∀ μ, cpartial (fun y => (b : ℂ) * diracCurrent γ0 γ ψ μ y
        + ∑ ν, (η μ ν * (a * (diracBar γ0 (ψ y) ⬝ᵥ covD A q ψ y ν)
              + conj a * (diracBar γ0 (covD A q ψ y ν) ⬝ᵥ ψ y))
            + σ * (diracBar γ0 (ψ y) ⬝ᵥ (sig γ μ ν *ᵥ covD A q ψ y ν))
            + conj σ * (diracBar γ0 (covD A q ψ y ν) ⬝ᵥ (sig γ μ ν *ᵥ ψ y)))) x μ
      = ((a.re + σ.im : ℝ) : ℂ) * (∑ ν, η μ ν * cpartial (fun y => cpartial (bil γ0 1 ψ) y ν) x μ)
        + (((b + 2 * m * a.im : ℝ)) : ℂ) * cpartial (diracCurrent γ0 γ ψ μ) x μ
        + ((σ.re - a.im : ℝ) : ℂ) * cpartial (fun y => ∑ ν, cpartial (bil γ0 (sig γ μ ν) ψ) y ν) x μ := by
    intro μ
    have ev : (fun y => (b : ℂ) * diracCurrent γ0 γ ψ μ y
        + ∑ ν, (η μ ν * (a * (diracBar γ0 (ψ y) ⬝ᵥ covD A q ψ y ν)
              + conj a * (diracBar γ0 (covD A q ψ y ν) ⬝ᵥ ψ y))
            + σ * (diracBar γ0 (ψ y) ⬝ᵥ (sig γ μ ν *ᵥ covD A q ψ y ν))
            + conj σ * (diracBar γ0 (covD A q ψ y ν) ⬝ᵥ (sig γ μ ν *ᵥ ψ y))))
        =ᶠ[nhds x] fun y => ((a.re + σ.im : ℝ) : ℂ) * (∑ ν, η μ ν * cpartial (bil γ0 1 ψ) y ν)
          + (((b + 2 * m * a.im : ℝ)) : ℂ) * diracCurrent γ0 γ ψ μ y
          + ((σ.re - a.im : ℝ) : ℂ) * ∑ ν, cpartial (bil γ0 (sig γ μ ν) ψ) y ν := by
      refine Filter.eventuallyEq_of_mem (hU.mem_nhds hx) fun y hy => ?_
      exact reduced_current η γ0 γ A1_clifford C1_adj A q m ψ y ((at2 y hy).differentiableAt two_ne_zero)
        (C1_dirac y hy) a σ b μ
    have s1 : DifferentiableAt ℝ (fun y => ∑ ν, η μ ν * cpartial (bil γ0 1 ψ) y ν) x :=
      DifferentiableAt.fun_sum fun ν _ => (dS ν).const_mul _
    have s3 : DifferentiableAt ℝ (fun y => ∑ ν, cpartial (bil γ0 (sig γ μ ν) ψ) y ν) x :=
      DifferentiableAt.fun_sum fun ν _ => dT μ ν
    have inner : fderiv ℝ (fun y => ∑ ν, η μ ν * cpartial (bil γ0 1 ψ) y ν) x (Pi.single μ 1)
        = ∑ ν, η μ ν * cpartial (fun y => cpartial (bil γ0 1 ψ) y ν) x μ := by
      rw [fderiv_fun_sum fun ν _ => (dS ν).const_mul (η μ ν), _root_.sum_apply]
      refine Finset.sum_congr rfl fun ν _ => ?_
      rw [fderiv_const_mul (dS ν)]
      rfl
    unfold cpartial at ev inner ⊢
    unfold cpartial at s1 s3
    rw [ev.fderiv_eq, fderiv_fun_add ((s1.const_mul _).fun_add ((dJ μ).const_mul _)) (s3.const_mul _),
      fderiv_fun_add (s1.const_mul _) ((dJ μ).const_mul _), fderiv_const_mul s1, fderiv_const_mul (dJ μ),
      fderiv_const_mul s3]
    simp only [_root_.add_apply, _root_.smul_apply, smul_eq_mul, inner]
  have cons : ∑ μ, cpartial (diracCurrent γ0 γ ψ μ) x μ = 0 :=
    dirac_current_conserved γ0 γ C1_adj A q m ψ x dψ (C1_dirac x hx)
  have spin0 := spin_term_conserved γ0 γ ψ x (at2 x hx)
  rw [Finset.sum_congr rfl fun μ _ => piece μ, Finset.sum_add_distrib, Finset.sum_add_distrib, ← Finset.mul_sum,
    ← Finset.mul_sum, ← Finset.mul_sum, cons, spin0, mul_zero, mul_zero, add_zero, add_zero]

end Reduction

/-! The theorem for the standard representation. -/

theorem gam_adj (μ : Fin 4) : (gam μ)ᴴ * gam 0 = gam 0 * gam μ := by
  fin_cases μ <;> ext i j <;> fin_cases i <;> fin_cases j <;>
    simp [gam, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four, Matrix.conjTranspose_apply]

theorem gam0_herm : (gam 0)ᴴ = gam 0 := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [gam, Matrix.conjTranspose_apply]

theorem gam0_sq : gam 0 * gam 0 = 1 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [gam, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four, Matrix.one_apply]

theorem adj_gam (μ : Fin 4) : gam 0 * (gam μ)ᴴ * gam 0 = gam μ := by
  rw [Matrix.mul_assoc, gam_adj, ← Matrix.mul_assoc, gam0_sq, Matrix.one_mul]

theorem adj_product (μ ν : Fin 4) : gam 0 * (gam μ * gam ν)ᴴ * gam 0 = gam ν * gam μ := by
  have e : gam 0 * (gam μ * gam ν)ᴴ * gam 0 = (gam 0 * (gam ν)ᴴ * gam 0) * (gam 0 * (gam μ)ᴴ * gam 0) := by
    rw [conjTranspose_mul]
    simp only [Matrix.mul_assoc]
    rw [← Matrix.mul_assoc (gam 0) (gam 0), gam0_sq, Matrix.one_mul]
  rw [e, adj_gam, adj_gam]

theorem adj_sig (μ ν : Fin 4) : gam 0 * (sig gam μ ν)ᴴ * gam 0 = sig gam μ ν := by
  unfold sig
  rw [conjTranspose_smul, conjTranspose_sub, mul_smul_comm, smul_mul_assoc, Matrix.mul_sub, Matrix.sub_mul,
    adj_product, adj_product, show star (I / 2) = -(I / 2) by
      rw [Complex.star_def, map_div₀, conj_I, map_ofNat, neg_div], neg_smul, ← smul_neg, neg_sub]

theorem adj_form (c1 c3 : ℂ) (μ ν : Fin 4) :
    gam 0 * (form c1 0 c3 0 μ ν)ᴴ * gam 0 = form (conj c1) 0 (conj c3) 0 μ ν := by
  have e : ∀ a b : ℂ, form a 0 b 0 μ ν = (metric μ ν * a) • (1 : Matrix (Fin 4) (Fin 4) ℂ) + b • sig gam μ ν := by
    intro a b
    unfold form
    rw [zero_smul, add_zero, add_zero, smul_smul, smul_mul_assoc, Matrix.one_mul]
  have real : star (metric μ ν) = metric μ ν := by
    unfold metric
    split_ifs <;> simp
  rw [e, e, conjTranspose_add, conjTranspose_smul, conjTranspose_smul, conjTranspose_one, Matrix.mul_add,
    Matrix.add_mul, mul_smul_comm, mul_smul_comm, smul_mul_assoc, smul_mul_assoc, Matrix.mul_one, gam0_sq,
    adj_sig, star_mul', real]
  rfl

/-- The reduced current equals the current of the class with `N = g c₁ + c₃ σ` and `M = b γ`. -/
theorem current_form (b : ℝ) (c1 c3 : ℂ) (A : Fin 4 → (Fin 4 → ℝ) → ℝ) (q : ℝ) (ψ : (Fin 4 → ℝ) → Fin 4 → ℂ)
    (μ : Fin 4) :
    current (gam 0) (fun μ => (b : ℂ) • gam μ) (form c1 0 c3 0) A q ψ μ
      = fun y => (b : ℂ) * diracCurrent (gam 0) gam ψ μ y
        + ∑ ν, (metric μ ν * (c1 * (diracBar (gam 0) (ψ y) ⬝ᵥ covD A q ψ y ν)
              + conj c1 * (diracBar (gam 0) (covD A q ψ y ν) ⬝ᵥ ψ y))
            + c3 * (diracBar (gam 0) (ψ y) ⬝ᵥ (sig gam μ ν *ᵥ covD A q ψ y ν))
            + conj c3 * (diracBar (gam 0) (covD A q ψ y ν) ⬝ᵥ (sig gam μ ν *ᵥ ψ y))) := by
  funext y
  have e : ∀ (a b : ℂ) (ν : Fin 4) (u v : Fin 4 → ℂ), u ⬝ᵥ (form a 0 b 0 μ ν *ᵥ v)
      = metric μ ν * a * (u ⬝ᵥ v) + b * (u ⬝ᵥ (sig gam μ ν *ᵥ v)) := by
    intro a b ν u v
    unfold form
    rw [zero_smul, add_zero, add_zero, smul_mul_assoc, Matrix.one_mul, add_mulVec, smul_mulVec, smul_mulVec,
      smul_mulVec, one_mulVec, dotProduct_add, dotProduct_smul, dotProduct_smul, dotProduct_smul, smul_eq_mul,
      smul_eq_mul, smul_eq_mul, mul_assoc]
  have first : diracBar (gam 0) (ψ y) ⬝ᵥ (((b : ℂ) • gam μ) *ᵥ ψ y) = (b : ℂ) * diracCurrent (gam 0) gam ψ μ y := by
    rw [smul_mulVec, dotProduct_smul, smul_eq_mul]
    simp only [diracCurrent]
  unfold current
  dsimp only
  refine congrArg₂ (· + ·) first (Finset.sum_congr rfl fun ν _ => ?_)
  rw [adj_form c1 c3 μ ν, e c1 c3 ν (diracBar (gam 0) (ψ y)) (covD A q ψ y ν),
    e (conj c1) (conj c3) ν (diracBar (gam 0) (covD A q ψ y ν)) (ψ y)]
  ring

/-- **Covariant one-derivative currents.** Let `M` be a parity-even Lorentz vector with `γ⁰M†γ⁰ = M` and `N` a
parity-even two-index Lorentz tensor. There is a real number `λ`, depending on `N` only, such that for every
potential, charge and mass, and every twice continuously differentiable solution of the Dirac equation on an open set,
`Σ_μ ∂_μ Q^μ = λ Σ g^{μν} ∂_μ∂_ν (ψ̄ψ)` there. -/
theorem covariant_divergence_on_shell (M : Fin 4 → Matrix (Fin 4) (Fin 4) ℂ)
    (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (M_vector : IsVector M) (M_parity : ParityEvenVector M)
    (M_real : ∀ μ, gam 0 * (M μ)ᴴ * gam 0 = M μ) (N_tensor : IsTensor N) (N_parity : ParityEvenTensor N) :
    ∃ lam : ℝ, ∀ (A : Fin 4 → (Fin 4 → ℝ) → ℝ) (q m : ℝ) (ψ : (Fin 4 → ℝ) → Fin 4 → ℂ) (U : Set (Fin 4 → ℝ)),
      IsOpen U → ∀ (F1_psi : ContDiffOn ℝ 2 ψ U)
      (C1_dirac : ∀ y ∈ U, diracOp gam (fun ν => A ν y) q m (ψ y) (spinorPartial ψ y) = 0),
      ∀ x ∈ U, ∑ μ, cpartial (current (gam 0) M N A q ψ μ) x μ
        = (lam : ℂ) * ∑ μ, ∑ ν, metric μ ν * cpartial (fun y => cpartial (bil (gam 0) 1 ψ) y ν) x μ := by
  obtain ⟨c1, c3, hN⟩ := even_tensor N N_tensor N_parity
  have hM := even_vector M M_vector M_parity
  have breal : (((M 0 0 0).re : ℝ) : ℂ) = M 0 0 0 := by
    have h := M_real 0
    rw [hM 0, conjTranspose_smul, mul_smul_comm, smul_mul_assoc, adj_gam] at h
    have e := congrFun (congrFun h 0) 0
    simp [gam] at e
    exact Complex.conj_eq_iff_re.1 e
  refine ⟨c1.re + c3.im, fun A q m ψ U hU hψ hD x hx => ?_⟩
  have eM : M = fun μ => (((M 0 0 0).re : ℝ) : ℂ) • gam μ := by
    funext μ
    rw [breal]
    exact hM μ
  have eN : N = form c1 0 c3 0 := by
    funext μ ν
    exact hN μ ν
  rw [eM, eN]
  simp only [current_form]
  exact reduced_divergence metric (gam 0) gam gam_clifford gam_adj A q m ψ U hU hψ hD c1 c3 _ x hx

/-! The divergence does not fix the current. -/

/-- A stationary solution of the free Dirac equation with mass `m`: `e^{-imt} (-2z, x + iy, 0, 0)`. -/
noncomputable def witness (m : ℝ) : (Fin 4 → ℝ) → Fin 4 → ℂ :=
  fun x => exp (-(I * (m * x 0 : ℝ))) • ![-2 * (x 3 : ℂ), (x 1 : ℂ) + I * (x 2 : ℂ), 0, 0]

/-- The derivative values of the witness. -/
noncomputable def witnessD (m : ℝ) (x : Fin 4 → ℝ) : Fin 4 → Fin 4 → ℂ :=
  fun μ => (![-(I * m), 0, 0, 0] μ) • witness m x
    + exp (-(I * (m * x 0 : ℝ))) • ![![0, 0, 0, 0], ![0, 1, 0, 0], ![0, I, 0, 0], ![-2, 0, 0, 0]] μ

theorem contDiff_witness (m : ℝ) : ContDiff ℝ 2 (witness m) := by
  have c : ∀ i : Fin 4, ContDiff ℝ 2 (fun x : Fin 4 → ℝ => (x i : ℂ)) := fun i =>
    ofRealCLM.contDiff.comp (contDiff_pi.1 contDiff_id i)
  have p : ContDiff ℝ 2 (fun x : Fin 4 → ℝ => exp (-(I * (m * x 0 : ℝ)))) := by
    have e : ContDiff ℝ 2 (fun x : Fin 4 → ℝ => ((m * x 0 : ℝ) : ℂ)) :=
      ofRealCLM.contDiff.comp (contDiff_const.mul (contDiff_pi.1 contDiff_id 0))
    exact ((contDiff_const.mul e).neg).cexp
  refine p.smul (contDiff_pi.2 fun a => ?_)
  fin_cases a
  · exact contDiff_const.mul (c 3)
  · exact (c 1).add (contDiff_const.mul (c 2))
  · exact contDiff_const
  · exact contDiff_const

theorem spinorPartial_witness (m : ℝ) (x : Fin 4 → ℝ) : spinorPartial (witness m) x = witnessD m x := by
  have c : ∀ i : Fin 4, HasFDerivAt (fun x : Fin 4 → ℝ => (x i : ℂ))
      (ofRealCLM.comp (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) i)) x := fun i =>
    ofRealCLM.hasFDerivAt.comp x (hasFDerivAt_apply i x)
  have p : HasFDerivAt (fun x : Fin 4 → ℝ => exp (-(I * (m * x 0 : ℝ))))
      (exp (-(I * (m * x 0 : ℝ))) • -(I • ofRealCLM.comp (m • ContinuousLinearMap.proj (R := ℝ)
        (φ := fun _ : Fin 4 => ℝ) 0))) x := by
    have e : HasFDerivAt (fun x : Fin 4 → ℝ => ((m * x 0 : ℝ) : ℂ))
        (ofRealCLM.comp (m • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 0)) x :=
      ofRealCLM.hasFDerivAt.comp x ((hasFDerivAt_apply (𝕜 := ℝ) 0 x).const_mul m)
    exact ((e.const_mul I).neg).cexp
  have v : HasFDerivAt (fun x : Fin 4 → ℝ => ![-2 * (x 3 : ℂ), (x 1 : ℂ) + I * (x 2 : ℂ), 0, 0])
      (ContinuousLinearMap.pi ![(-2 : ℂ) • ofRealCLM.comp (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 3),
        ofRealCLM.comp (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 1)
          + I • ofRealCLM.comp (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 2), 0, 0]) x := by
    refine hasFDerivAt_pi.2 fun a => ?_
    fin_cases a
    · exact (c 3).const_mul (-2)
    · exact (c 1).add ((c 2).const_mul I)
    · exact hasFDerivAt_const 0 x
    · exact hasFDerivAt_const 0 x
  have h := p.smul v
  funext μ a
  unfold spinorPartial witness
  rw [show (fun x : Fin 4 → ℝ => exp (-(I * (m * x 0 : ℝ))) • ![-2 * (x 3 : ℂ), (x 1 : ℂ) + I * (x 2 : ℂ), 0, 0])
      = (fun x : Fin 4 → ℝ => exp (-(I * (m * x 0 : ℝ))))
        • fun x : Fin 4 → ℝ => ![-2 * (x 3 : ℂ), (x 1 : ℂ) + I * (x 2 : ℂ), 0, 0] from rfl, h.fderiv]
  unfold witnessD witness
  fin_cases μ <;> fin_cases a <;> simp [Pi.single_apply] <;> ring

theorem witness_solves (m : ℝ) (x : Fin 4 → ℝ) :
    diracOp gam (fun _ => 0) 0 m (witness m x) (spinorPartial (witness m) x) = 0 := by
  rw [spinorPartial_witness]
  unfold diracOp witnessD witness
  funext a
  fin_cases a <;>
    simp [gam, Fin.sum_univ_four, Matrix.mulVec, dotProduct] <;> ring_nf <;> simp [I_sq] <;> ring

/-- **The same divergence, a different component.** The currents with `N = g` and with `N = g + σ` (both Lorentz
covariant and parity even) have the same divergence everywhere on the free solution `e^{-imt}(-2z, x + iy, 0, 0)`,
yet at `(t, x, y, z) = (0, 1, 0, 0)` the `y` component of the first vanishes and that of the second does not.
(That their divergences agree on every solution is `reduced_divergence`, not part of this statement.) -/
theorem same_divergence_different_normal_component (m : ℝ) :
    (IsTensor (form 1 0 0 0) ∧ ParityEvenTensor (form 1 0 0 0))
    ∧ (IsTensor (form 1 0 1 0) ∧ ParityEvenTensor (form 1 0 1 0))
    ∧ (∀ x, ∑ μ, cpartial (current (gam 0) 0 (form 1 0 0 0) (fun _ _ => 0) 0 (witness m) μ) x μ
          = ∑ μ, cpartial (current (gam 0) 0 (form 1 0 1 0) (fun _ _ => 0) 0 (witness m) μ) x μ)
    ∧ current (gam 0) 0 (form 1 0 0 0) (fun _ _ => 0) 0 (witness m) 2 ![0, 1, 0, 0] = 0
    ∧ current (gam 0) 0 (form 1 0 1 0) (fun _ _ => 0) 0 (witness m) 2 ![0, 1, 0, 0] ≠ 0 := by
  have z : (0 : Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) = fun μ => ((0 : ℝ) : ℂ) • gam μ := by
    funext μ
    simp
  have div : ∀ c3 : ℂ, c3.im = 0 → ∀ x,
      ∑ μ, cpartial (current (gam 0) 0 (form 1 0 c3 0) (fun _ _ => 0) 0 (witness m) μ) x μ
        = ∑ μ, ∑ ν, metric μ ν * cpartial (fun y => cpartial (bil (gam 0) 1 (witness m)) y ν) x μ := by
    intro c3 h x
    rw [z]
    simp only [current_form]
    rw [reduced_divergence metric (gam 0) gam gam_clifford gam_adj (fun _ _ => 0) 0 m (witness m) Set.univ
      isOpen_univ (contDiff_witness m).contDiffOn (fun y _ => witness_solves m y) 1 c3 0 x (Set.mem_univ x)]
    simp [h]
  have value : ∀ c3 : ℂ, current (gam 0) 0 (form 1 0 c3 0) (fun _ _ => 0) 0 (witness m) 2 ![0, 1, 0, 0]
      = ∑ ν, (metric 2 ν * (diracBar (gam 0) ![0, 1, 0, 0] ⬝ᵥ witnessD m ![0, 1, 0, 0] ν
              + diracBar (gam 0) (witnessD m ![0, 1, 0, 0] ν) ⬝ᵥ ![0, 1, 0, 0])
            + c3 * (diracBar (gam 0) ![0, 1, 0, 0] ⬝ᵥ (sig gam 2 ν *ᵥ witnessD m ![0, 1, 0, 0] ν))
            + conj c3 * (diracBar (gam 0) (witnessD m ![0, 1, 0, 0] ν) ⬝ᵥ (sig gam 2 ν *ᵥ ![0, 1, 0, 0]))) := by
    intro c3
    have w : witness m ![0, 1, 0, 0] = ![0, 1, 0, 0] := by
      unfold witness
      funext a
      fin_cases a <;> simp
    have D : ∀ ν, covD (fun _ _ => 0) 0 (witness m) ![0, 1, 0, 0] ν = witnessD m ![0, 1, 0, 0] ν := by
      intro ν
      unfold covD
      rw [spinorPartial_witness]
      simp
    rw [z, current_form]
    simp only [D, w, map_one, one_mul, ofReal_zero, zero_mul, zero_add]
  have w : witness m ![0, 1, 0, 0] = ![0, 1, 0, 0] := by
    unfold witness
    funext a
    fin_cases a <;> simp
  refine ⟨⟨form_isTensor _ _ _ _, form_parity _ _⟩, ⟨form_isTensor _ _ _ _, form_parity _ _⟩, fun x => ?_, ?_, ?_⟩
  · rw [div 0 (by simp), div 1 (by simp)]
  · rw [value]
    unfold witnessD
    rw [w]
    simp [Fin.sum_univ_four, metric20, metric21, metric22, metric23, diracBar, gam, Matrix.mulVec, Matrix.vecMul,
      dotProduct]
  · rw [value]
    unfold witnessD
    rw [w]
    simp [Fin.sum_univ_four, metric20, metric21, metric22, metric23, diracBar, gam, sig, Matrix.mulVec,
      Matrix.vecMul, dotProduct, Matrix.mul_apply]
    ring_nf
    simp [I_sq]

end AimProofs.Lorentz
