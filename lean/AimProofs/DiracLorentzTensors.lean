/- Copyright (C) 2026 Eric Brown -/
/-
Which one-index and two-index families of 4 x 4 matrices transform as Lorentz tensors.

Standard (Dirac) representation, metric (+,-,-,-). Lorentz covariance is stated infinitesimally, for the six
generators `S_ab = γ_a γ_b / 2`, a < b. A family `M^μ` is a vector if `[M^μ, S_ab] = g^{μa} M^b - g^{μb} M^a`; a family
`N^{μν}` is a two-index tensor if the same rule applies to both indices. These are the conditions that make
`ψ† γ⁰ M^μ ψ` and `ψ† γ⁰ N^{μν} χ_ν` transform covariantly.

Result: vectors are the span of `γ^μ`, `γ^μ γ⁵` (2 dimensions); two-index tensors are the span of `g^{μν}`,
`g^{μν} γ⁵`, `σ^{μν}`, `γ⁵ σ^{μν}` (4 dimensions). That finite invariance under the proper orthochronous group implies
the infinitesimal conditions, and that the choice of representation does not matter, are not proved here.

The proofs by entries are linear combinations of the defining equations, found by exact elimination outside Lean and
checked here.
-/
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import AimProofs.SquaredDiracFields
import AimProofs.DiracGordon

open Matrix Complex

namespace AimProofs.Lorentz

/-- The Dirac matrices `γ^μ` in the standard representation. -/
def gam : Fin 4 → Matrix (Fin 4) (Fin 4) ℂ :=
  ![!![1, 0, 0, 0; 0, 1, 0, 0; 0, 0, -1, 0; 0, 0, 0, -1],
    !![0, 0, 0, 1; 0, 0, 1, 0; 0, -1, 0, 0; -1, 0, 0, 0],
    !![0, 0, 0, -I; 0, 0, I, 0; 0, I, 0, 0; -I, 0, 0, 0],
    !![0, 0, 1, 0; 0, 0, 0, -1; -1, 0, 0, 0; 0, 1, 0, 0]]

/-- `γ⁵ = i γ⁰γ¹γ²γ³`. -/
def gam5 : Matrix (Fin 4) (Fin 4) ℂ := !![0, 0, 1, 0; 0, 0, 0, 1; 1, 0, 0, 0; 0, 1, 0, 0]

/-- The metric `g^{μν} = diag(1,-1,-1,-1)`. -/
def metric (μ ν : Fin 4) : ℂ := if μ = ν then (if μ = 0 then 1 else -1) else 0

/-- The generator `S_ab = γ_aγ_b / 2` (used for a < b, where upper and lower indices differ by signs that cancel on
both sides of the covariance rule). -/
noncomputable def spin (a b : Fin 4) : Matrix (Fin 4) (Fin 4) ℂ := (1 / 2 : ℂ) • (gam a * gam b)

/-- `M^μ` transforms as a vector. -/
def IsVector (M : Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) : Prop :=
  ∀ a b : Fin 4, a < b → ∀ μ, M μ * spin a b - spin a b * M μ = metric μ a • M b - metric μ b • M a

/-- `N^{μν}` transforms as a tensor with two indices. -/
def IsTensor (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) : Prop :=
  ∀ a b : Fin 4, a < b → ∀ μ ν, N μ ν * spin a b - spin a b * N μ ν
    = metric μ a • N b ν - metric μ b • N a ν + metric ν a • N μ b - metric ν b • N μ a

theorem gam_eq_alpha_beta : gam 0 = Squared.stdBeta ∧ ∀ k : Fin 3, gam k.succ = Squared.stdBeta * Squared.stdAlpha k := by
  constructor
  · rfl
  · intro k
    ext i j
    fin_cases k <;> fin_cases i <;> fin_cases j <;>
      simp [gam, Squared.stdBeta, Squared.stdAlpha, Matrix.mul_apply, Fin.sum_univ_four]

theorem gam5_eq : gam5 = I • (gam 0 * gam 1 * gam 2 * gam 3) := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [gam, gam5, Matrix.mul_apply, Fin.sum_univ_four]

theorem comm01 (X : Matrix (Fin 4) (Fin 4) ℂ) (i j : Fin 4) :
    (X * spin 0 1 - spin 0 1 * X) i j
      = X i ((![3, 2, 1, 0] : Fin 4 → Fin 4) j) * ![(1/2 : ℂ), (1/2 : ℂ), (1/2 : ℂ), (1/2 : ℂ)] j - ![(1/2 : ℂ), (1/2 : ℂ), (1/2 : ℂ), (1/2 : ℂ)] i * X ((![3, 2, 1, 0] : Fin 4 → Fin 4) i) j := by
  fin_cases i <;> fin_cases j <;> simp [spin, gam, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four] <;> ring

theorem comm02 (X : Matrix (Fin 4) (Fin 4) ℂ) (i j : Fin 4) :
    (X * spin 0 2 - spin 0 2 * X) i j
      = X i ((![3, 2, 1, 0] : Fin 4 → Fin 4) j) * ![((1/2 : ℂ) * I), ((-1/2 : ℂ) * I), ((1/2 : ℂ) * I), ((-1/2 : ℂ) * I)] j - ![((-1/2 : ℂ) * I), ((1/2 : ℂ) * I), ((-1/2 : ℂ) * I), ((1/2 : ℂ) * I)] i * X ((![3, 2, 1, 0] : Fin 4 → Fin 4) i) j := by
  fin_cases i <;> fin_cases j <;> simp [spin, gam, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four] <;> ring

theorem comm03 (X : Matrix (Fin 4) (Fin 4) ℂ) (i j : Fin 4) :
    (X * spin 0 3 - spin 0 3 * X) i j
      = X i ((![2, 3, 0, 1] : Fin 4 → Fin 4) j) * ![(1/2 : ℂ), (-1/2 : ℂ), (1/2 : ℂ), (-1/2 : ℂ)] j - ![(1/2 : ℂ), (-1/2 : ℂ), (1/2 : ℂ), (-1/2 : ℂ)] i * X ((![2, 3, 0, 1] : Fin 4 → Fin 4) i) j := by
  fin_cases i <;> fin_cases j <;> simp [spin, gam, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four] <;> ring

theorem comm12 (X : Matrix (Fin 4) (Fin 4) ℂ) (i j : Fin 4) :
    (X * spin 1 2 - spin 1 2 * X) i j
      = X i ((![0, 1, 2, 3] : Fin 4 → Fin 4) j) * ![((-1/2 : ℂ) * I), ((1/2 : ℂ) * I), ((-1/2 : ℂ) * I), ((1/2 : ℂ) * I)] j - ![((-1/2 : ℂ) * I), ((1/2 : ℂ) * I), ((-1/2 : ℂ) * I), ((1/2 : ℂ) * I)] i * X ((![0, 1, 2, 3] : Fin 4 → Fin 4) i) j := by
  fin_cases i <;> fin_cases j <;> simp [spin, gam, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four] <;> ring

theorem comm13 (X : Matrix (Fin 4) (Fin 4) ℂ) (i j : Fin 4) :
    (X * spin 1 3 - spin 1 3 * X) i j
      = X i ((![1, 0, 3, 2] : Fin 4 → Fin 4) j) * ![(-1/2 : ℂ), (1/2 : ℂ), (-1/2 : ℂ), (1/2 : ℂ)] j - ![(1/2 : ℂ), (-1/2 : ℂ), (1/2 : ℂ), (-1/2 : ℂ)] i * X ((![1, 0, 3, 2] : Fin 4 → Fin 4) i) j := by
  fin_cases i <;> fin_cases j <;> simp [spin, gam, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four] <;> ring

theorem comm23 (X : Matrix (Fin 4) (Fin 4) ℂ) (i j : Fin 4) :
    (X * spin 2 3 - spin 2 3 * X) i j
      = X i ((![1, 0, 3, 2] : Fin 4 → Fin 4) j) * ![((-1/2 : ℂ) * I), ((-1/2 : ℂ) * I), ((-1/2 : ℂ) * I), ((-1/2 : ℂ) * I)] j - ![((-1/2 : ℂ) * I), ((-1/2 : ℂ) * I), ((-1/2 : ℂ) * I), ((-1/2 : ℂ) * I)] i * X ((![1, 0, 3, 2] : Fin 4 → Fin 4) i) j := by
  fin_cases i <;> fin_cases j <;> simp [spin, gam, Matrix.mul_apply, Matrix.vecMul, dotProduct, Fin.sum_univ_four] <;> ring

theorem metric00 : metric 0 0 = 1 := by simp [metric]
theorem metric01 : metric 0 1 = 0 := by simp [metric]
theorem metric02 : metric 0 2 = 0 := by simp [metric]
theorem metric03 : metric 0 3 = 0 := by simp [metric]
theorem metric10 : metric 1 0 = 0 := by simp [metric]
theorem metric11 : metric 1 1 = -1 := by simp [metric]
theorem metric12 : metric 1 2 = 0 := by simp [metric]
theorem metric13 : metric 1 3 = 0 := by simp [metric]
theorem metric20 : metric 2 0 = 0 := by simp [metric]
theorem metric21 : metric 2 1 = 0 := by simp [metric]
theorem metric22 : metric 2 2 = -1 := by simp [metric]
theorem metric23 : metric 2 3 = 0 := by simp [metric]
theorem metric30 : metric 3 0 = 0 := by simp [metric]
theorem metric31 : metric 3 1 = 0 := by simp [metric]
theorem metric32 : metric 3 2 = 0 := by simp [metric]
theorem metric33 : metric 3 3 = -1 := by simp [metric]

theorem vector0 (M : Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsVector M) :
    M 0
      = !![(1 : ℂ) * M 0 0 0, 0, (1 : ℂ) * M 0 0 2, 0;
        0, (1 : ℂ) * M 0 0 0, 0, (1 : ℂ) * M 0 0 2;
        (-1 : ℂ) * M 0 0 2, 0, (-1 : ℂ) * M 0 0 0, 0;
        0, (-1 : ℂ) * M 0 0 2, 0, (-1 : ℂ) * M 0 0 0] := by
  have e0 := congrFun (congrFun (h 1 2 (by decide) 0) 0) 1
  rw [comm12] at e0
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e0
  have e1 := congrFun (congrFun (h 1 2 (by decide) 0) 0) 3
  rw [comm12] at e1
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e1
  have e2 := congrFun (congrFun (h 1 2 (by decide) 0) 1) 0
  rw [comm12] at e2
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e2
  have e3 := congrFun (congrFun (h 1 3 (by decide) 0) 0) 1
  rw [comm13] at e3
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e3
  have e4 := congrFun (congrFun (h 1 2 (by decide) 0) 1) 2
  rw [comm12] at e4
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e4
  have e5 := congrFun (congrFun (h 1 3 (by decide) 0) 0) 3
  rw [comm13] at e5
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e5
  have e6 := congrFun (congrFun (h 1 3 (by decide) 0) 2) 1
  rw [comm13] at e6
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e6
  have e7 := congrFun (congrFun (h 0 1 (by decide) 0) 0) 1
  rw [comm01] at e7
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e7
  have e8 := congrFun (congrFun (h 0 1 (by decide) 1) 0) 2
  rw [comm01] at e8
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e8
  have e9 := congrFun (congrFun (h 0 2 (by decide) 1) 0) 2
  rw [comm02] at e9
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e9
  have e10 := congrFun (congrFun (h 1 2 (by decide) 0) 2) 1
  rw [comm12] at e10
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e10
  have e11 := congrFun (congrFun (h 1 3 (by decide) 0) 2) 3
  rw [comm13] at e11
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e11
  have e12 := congrFun (congrFun (h 0 1 (by decide) 0) 0) 3
  rw [comm01] at e12
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e12
  have e13 := congrFun (congrFun (h 0 1 (by decide) 1) 0) 0
  rw [comm01] at e13
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e13
  have e14 := congrFun (congrFun (h 0 2 (by decide) 1) 0) 0
  rw [comm02] at e14
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e14
  have e15 := congrFun (congrFun (h 1 2 (by decide) 0) 2) 3
  rw [comm12] at e15
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e15
  have e16 := congrFun (congrFun (h 1 2 (by decide) 0) 3) 0
  rw [comm12] at e16
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e16
  have e17 := congrFun (congrFun (h 1 2 (by decide) 0) 3) 2
  rw [comm12] at e17
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e17
  ext i j
  fin_cases i <;> fin_cases j
  · change M 0 0 0 = (1 : ℂ) * M 0 0 0 
    ring
  · change M 0 0 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e0
  · change M 0 0 2 = (1 : ℂ) * M 0 0 2 
    ring
  · change M 0 0 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e1
  · change M 0 1 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e2
  · change M 0 1 1 = (1 : ℂ) * M 0 0 0 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e3
  · change M 0 1 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e4
  · change M 0 1 3 = (1 : ℂ) * M 0 0 2 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e5
  · change M 0 2 0 = (-1 : ℂ) * M 0 0 2 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (2 : ℂ) * e6 + (-2 : ℂ) * e7 + (-2 : ℂ) * e8 + ((2 : ℂ) * I) * e9
  · change M 0 2 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e10
  · change M 0 2 2 = (-1 : ℂ) * M 0 0 0 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (2 : ℂ) * e11 + (-2 : ℂ) * e12 + (-2 : ℂ) * e13 + ((2 : ℂ) * I) * e14
  · change M 0 2 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e15
  · change M 0 3 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e16
  · change M 0 3 1 = (-1 : ℂ) * M 0 0 2 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e7 + (-2 : ℂ) * e8 + ((2 : ℂ) * I) * e9
  · change M 0 3 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e17
  · change M 0 3 3 = (-1 : ℂ) * M 0 0 0 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e12 + (-2 : ℂ) * e13 + ((2 : ℂ) * I) * e14

theorem vector1 (M : Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsVector M) :
    M 1
      = !![0, (1 : ℂ) * M 0 0 2, 0, (1 : ℂ) * M 0 0 0;
        (1 : ℂ) * M 0 0 2, 0, (1 : ℂ) * M 0 0 0, 0;
        0, (-1 : ℂ) * M 0 0 0, 0, (-1 : ℂ) * M 0 0 2;
        (-1 : ℂ) * M 0 0 0, 0, (-1 : ℂ) * M 0 0 2, 0] := by
  have e0 := congrFun (congrFun (h 1 2 (by decide) 2) 0) 0
  rw [comm12] at e0
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e0
  have e1 := congrFun (congrFun (h 0 1 (by decide) 1) 0) 2
  rw [comm01] at e1
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e1
  have e2 := congrFun (congrFun (h 0 2 (by decide) 1) 0) 2
  rw [comm02] at e2
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e2
  have e3 := congrFun (congrFun (h 1 2 (by decide) 2) 0) 2
  rw [comm12] at e3
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e3
  have e4 := congrFun (congrFun (h 0 1 (by decide) 1) 0) 0
  rw [comm01] at e4
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e4
  have e5 := congrFun (congrFun (h 0 2 (by decide) 1) 0) 0
  rw [comm02] at e5
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e5
  have e6 := congrFun (congrFun (h 0 2 (by decide) 1) 1) 3
  rw [comm02] at e6
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e6
  have e7 := congrFun (congrFun (h 0 3 (by decide) 1) 0) 3
  rw [comm03] at e7
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e7
  have e8 := congrFun (congrFun (h 1 2 (by decide) 2) 1) 1
  rw [comm12] at e8
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e8
  have e9 := congrFun (congrFun (h 0 3 (by decide) 1) 0) 1
  rw [comm03] at e9
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e9
  have e10 := congrFun (congrFun (h 0 2 (by decide) 1) 1) 1
  rw [comm02] at e10
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e10
  have e11 := congrFun (congrFun (h 1 2 (by decide) 2) 1) 3
  rw [comm12] at e11
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e11
  have e12 := congrFun (congrFun (h 1 2 (by decide) 2) 2) 0
  rw [comm12] at e12
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e12
  have e13 := congrFun (congrFun (h 1 2 (by decide) 2) 2) 2
  rw [comm12] at e13
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e13
  have e14 := congrFun (congrFun (h 1 2 (by decide) 2) 3) 1
  rw [comm12] at e14
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e14
  have e15 := congrFun (congrFun (h 1 2 (by decide) 2) 3) 3
  rw [comm12] at e15
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e15
  ext i j
  fin_cases i <;> fin_cases j
  · change M 1 0 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e0
  · change M 1 0 1 = (1 : ℂ) * M 0 0 2 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e1 + ((-1 : ℂ) * I) * e2
  · change M 1 0 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e3
  · change M 1 0 3 = (1 : ℂ) * M 0 0 0 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e4 + ((-1 : ℂ) * I) * e5
  · change M 1 1 0 = (1 : ℂ) * M 0 0 2 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((2 : ℂ) * I) * e6 + (2 : ℂ) * e7 + (1 : ℂ) * e1 + ((-1 : ℂ) * I) * e2
  · change M 1 1 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e8
  · change M 1 1 2 = (1 : ℂ) * M 0 0 0 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (2 : ℂ) * e9 + ((2 : ℂ) * I) * e10 + (1 : ℂ) * e4 + ((-1 : ℂ) * I) * e5
  · change M 1 1 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e11
  · change M 1 2 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e12
  · change M 1 2 1 = (-1 : ℂ) * M 0 0 0 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e9 + (-1 : ℂ) * e4 + ((1 : ℂ) * I) * e5
  · change M 1 2 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e13
  · change M 1 2 3 = (-1 : ℂ) * M 0 0 2 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e7 + (-1 : ℂ) * e1 + ((1 : ℂ) * I) * e2
  · change M 1 3 0 = (-1 : ℂ) * M 0 0 0 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e5 + (-1 : ℂ) * e4
  · change M 1 3 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e14
  · change M 1 3 2 = (-1 : ℂ) * M 0 0 2 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e2 + (-1 : ℂ) * e1
  · change M 1 3 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e15

theorem vector2 (M : Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsVector M) :
    M 2
      = !![0, ((-1 : ℂ) * I) * M 0 0 2, 0, ((-1 : ℂ) * I) * M 0 0 0;
        ((1 : ℂ) * I) * M 0 0 2, 0, ((1 : ℂ) * I) * M 0 0 0, 0;
        0, ((1 : ℂ) * I) * M 0 0 0, 0, ((1 : ℂ) * I) * M 0 0 2;
        ((-1 : ℂ) * I) * M 0 0 0, 0, ((-1 : ℂ) * I) * M 0 0 2, 0] := by
  have e0 := congrFun (congrFun (h 1 2 (by decide) 1) 0) 0
  rw [comm12] at e0
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e0
  have e1 := congrFun (congrFun (h 1 2 (by decide) 1) 0) 1
  rw [comm12] at e1
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e1
  have e2 := congrFun (congrFun (h 0 1 (by decide) 1) 0) 2
  rw [comm01] at e2
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e2
  have e3 := congrFun (congrFun (h 0 2 (by decide) 1) 0) 2
  rw [comm02] at e3
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e3
  have e4 := congrFun (congrFun (h 1 2 (by decide) 1) 0) 2
  rw [comm12] at e4
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e4
  have e5 := congrFun (congrFun (h 0 1 (by decide) 1) 0) 0
  rw [comm01] at e5
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e5
  have e6 := congrFun (congrFun (h 1 2 (by decide) 1) 0) 3
  rw [comm12] at e6
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e6
  have e7 := congrFun (congrFun (h 0 2 (by decide) 1) 0) 0
  rw [comm02] at e7
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e7
  have e8 := congrFun (congrFun (h 0 1 (by decide) 2) 1) 3
  rw [comm01] at e8
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e8
  have e9 := congrFun (congrFun (h 0 3 (by decide) 2) 0) 3
  rw [comm03] at e9
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e9
  have e10 := congrFun (congrFun (h 1 2 (by decide) 1) 1) 1
  rw [comm12] at e10
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e10
  have e11 := congrFun (congrFun (h 0 3 (by decide) 2) 0) 1
  rw [comm03] at e11
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e11
  have e12 := congrFun (congrFun (h 0 1 (by decide) 2) 1) 1
  rw [comm01] at e12
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e12
  have e13 := congrFun (congrFun (h 1 2 (by decide) 1) 1) 3
  rw [comm12] at e13
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e13
  have e14 := congrFun (congrFun (h 1 2 (by decide) 1) 2) 0
  rw [comm12] at e14
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e14
  have e15 := congrFun (congrFun (h 1 2 (by decide) 1) 2) 2
  rw [comm12] at e15
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e15
  have e16 := congrFun (congrFun (h 0 1 (by decide) 2) 0) 0
  rw [comm01] at e16
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e16
  have e17 := congrFun (congrFun (h 1 2 (by decide) 1) 3) 1
  rw [comm12] at e17
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e17
  have e18 := congrFun (congrFun (h 0 1 (by decide) 2) 0) 2
  rw [comm01] at e18
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e18
  have e19 := congrFun (congrFun (h 1 2 (by decide) 1) 3) 3
  rw [comm12] at e19
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e19
  ext i j
  fin_cases i <;> fin_cases j
  · change M 2 0 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e0
  · change M 2 0 1 = ((-1 : ℂ) * I) * M 0 0 2 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e1 + ((-1 : ℂ) * I) * e2 + (-1 : ℂ) * e3
  · change M 2 0 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e4
  · change M 2 0 3 = ((-1 : ℂ) * I) * M 0 0 0 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e5 + (1 : ℂ) * e6 + (-1 : ℂ) * e7
  · change M 2 1 0 = ((1 : ℂ) * I) * M 0 0 2 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (2 : ℂ) * e8 + (-1 : ℂ) * e1 + (-2 : ℂ) * e9 + ((1 : ℂ) * I) * e2 + (1 : ℂ) * e3
  · change M 2 1 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e10
  · change M 2 1 2 = ((1 : ℂ) * I) * M 0 0 0 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e11 + (2 : ℂ) * e12 + ((1 : ℂ) * I) * e5 + (-1 : ℂ) * e6 + (1 : ℂ) * e7
  · change M 2 1 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e13
  · change M 2 2 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e14
  · change M 2 2 1 = ((1 : ℂ) * I) * M 0 0 0 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e11 + ((1 : ℂ) * I) * e5 + (-1 : ℂ) * e6 + (1 : ℂ) * e7
  · change M 2 2 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e15
  · change M 2 2 3 = ((1 : ℂ) * I) * M 0 0 2 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e1 + (-2 : ℂ) * e9 + ((1 : ℂ) * I) * e2 + (1 : ℂ) * e3
  · change M 2 3 0 = ((-1 : ℂ) * I) * M 0 0 0 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e16 + ((-1 : ℂ) * I) * e5 + (1 : ℂ) * e6 + (-1 : ℂ) * e7
  · change M 2 3 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e17
  · change M 2 3 2 = ((-1 : ℂ) * I) * M 0 0 2 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e18 + (1 : ℂ) * e1 + ((-1 : ℂ) * I) * e2 + (-1 : ℂ) * e3
  · change M 2 3 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e19

theorem vector3 (M : Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsVector M) :
    M 3
      = !![(1 : ℂ) * M 0 0 2, 0, (1 : ℂ) * M 0 0 0, 0;
        0, (-1 : ℂ) * M 0 0 2, 0, (-1 : ℂ) * M 0 0 0;
        (-1 : ℂ) * M 0 0 0, 0, (-1 : ℂ) * M 0 0 2, 0;
        0, (1 : ℂ) * M 0 0 0, 0, (1 : ℂ) * M 0 0 2] := by
  have e0 := congrFun (congrFun (h 0 1 (by decide) 1) 0) 2
  rw [comm01] at e0
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e0
  have e1 := congrFun (congrFun (h 0 2 (by decide) 1) 0) 2
  rw [comm02] at e1
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e1
  have e2 := congrFun (congrFun (h 0 3 (by decide) 0) 0) 0
  rw [comm03] at e2
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e2
  have e3 := congrFun (congrFun (h 1 3 (by decide) 0) 2) 1
  rw [comm13] at e3
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e3
  have e4 := congrFun (congrFun (h 0 1 (by decide) 0) 0) 1
  rw [comm01] at e4
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e4
  have e5 := congrFun (congrFun (h 1 2 (by decide) 3) 0) 1
  rw [comm12] at e5
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e5
  have e6 := congrFun (congrFun (h 0 3 (by decide) 0) 0) 2
  rw [comm03] at e6
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e6
  have e7 := congrFun (congrFun (h 0 1 (by decide) 0) 0) 3
  rw [comm01] at e7
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e7
  have e8 := congrFun (congrFun (h 0 1 (by decide) 1) 0) 0
  rw [comm01] at e8
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e8
  have e9 := congrFun (congrFun (h 0 2 (by decide) 1) 0) 0
  rw [comm02] at e9
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e9
  have e10 := congrFun (congrFun (h 1 3 (by decide) 0) 2) 3
  rw [comm13] at e10
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e10
  have e11 := congrFun (congrFun (h 1 2 (by decide) 3) 0) 3
  rw [comm12] at e11
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e11
  have e12 := congrFun (congrFun (h 1 2 (by decide) 3) 1) 0
  rw [comm12] at e12
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e12
  have e13 := congrFun (congrFun (h 0 3 (by decide) 0) 1) 1
  rw [comm03] at e13
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e13
  have e14 := congrFun (congrFun (h 1 3 (by decide) 0) 0) 3
  rw [comm13] at e14
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e14
  have e15 := congrFun (congrFun (h 1 2 (by decide) 3) 1) 2
  rw [comm12] at e15
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e15
  have e16 := congrFun (congrFun (h 0 3 (by decide) 0) 1) 3
  rw [comm03] at e16
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e16
  have e17 := congrFun (congrFun (h 1 3 (by decide) 0) 0) 1
  rw [comm13] at e17
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e17
  have e18 := congrFun (congrFun (h 0 1 (by decide) 3) 1) 0
  rw [comm01] at e18
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e18
  have e19 := congrFun (congrFun (h 1 2 (by decide) 3) 2) 1
  rw [comm12] at e19
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e19
  have e20 := congrFun (congrFun (h 0 1 (by decide) 3) 1) 2
  rw [comm01] at e20
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e20
  have e21 := congrFun (congrFun (h 1 2 (by decide) 3) 2) 3
  rw [comm12] at e21
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e21
  have e22 := congrFun (congrFun (h 1 2 (by decide) 3) 3) 0
  rw [comm12] at e22
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e22
  have e23 := congrFun (congrFun (h 0 1 (by decide) 3) 0) 1
  rw [comm01] at e23
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e23
  have e24 := congrFun (congrFun (h 1 2 (by decide) 3) 3) 2
  rw [comm12] at e24
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e24
  have e25 := congrFun (congrFun (h 0 1 (by decide) 3) 0) 3
  rw [comm01] at e25
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e25
  ext i j
  fin_cases i <;> fin_cases j
  · change M 3 0 0 = (1 : ℂ) * M 0 0 2 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e0 + ((-1 : ℂ) * I) * e1 + (-1 : ℂ) * e2 + (-1 : ℂ) * e3 + (1 : ℂ) * e4
  · change M 3 0 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e5
  · change M 3 0 2 = (1 : ℂ) * M 0 0 0 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e6 + (1 : ℂ) * e7 + (1 : ℂ) * e8 + ((-1 : ℂ) * I) * e9 + (-1 : ℂ) * e10
  · change M 3 0 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e11
  · change M 3 1 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e12
  · change M 3 1 1 = (-1 : ℂ) * M 0 0 2 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e13 + (1 : ℂ) * e14 + (-1 : ℂ) * e0 + ((1 : ℂ) * I) * e1 + (-1 : ℂ) * e4
  · change M 3 1 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e15
  · change M 3 1 3 = (-1 : ℂ) * M 0 0 0 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e16 + (-1 : ℂ) * e7 + (1 : ℂ) * e17 + (-1 : ℂ) * e8 + ((1 : ℂ) * I) * e9
  · change M 3 2 0 = (-1 : ℂ) * M 0 0 0 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e18 + (-1 : ℂ) * e16 + (-1 : ℂ) * e7 + (1 : ℂ) * e17 + (-1 : ℂ) * e8 + ((1 : ℂ) * I) * e9
  · change M 3 2 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e19
  · change M 3 2 2 = (-1 : ℂ) * M 0 0 2 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e13 + (1 : ℂ) * e14 + (-2 : ℂ) * e20 + (-1 : ℂ) * e0 + ((1 : ℂ) * I) * e1 + (-1 : ℂ) * e4
  · change M 3 2 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e21
  · change M 3 3 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e22
  · change M 3 3 1 = (1 : ℂ) * M 0 0 0 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e23 + (-1 : ℂ) * e6 + (1 : ℂ) * e7 + (1 : ℂ) * e8 + ((-1 : ℂ) * I) * e9 + (-1 : ℂ) * e10
  · change M 3 3 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e24
  · change M 3 3 3 = (1 : ℂ) * M 0 0 2 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e0 + ((-1 : ℂ) * I) * e1 + (-1 : ℂ) * e2 + (-1 : ℂ) * e3 + (1 : ℂ) * e4 + (-2 : ℂ) * e25

theorem tensor00 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 0 0
      = !![(1 : ℂ) * N 0 0 0 0, 0, (1 : ℂ) * N 0 0 0 2, 0;
        0, (1 : ℂ) * N 0 0 0 0, 0, (1 : ℂ) * N 0 0 0 2;
        (1 : ℂ) * N 0 0 0 2, 0, (1 : ℂ) * N 0 0 0 0, 0;
        0, (1 : ℂ) * N 0 0 0 2, 0, (1 : ℂ) * N 0 0 0 0] := by
  have e0 := congrFun (congrFun (h 1 2 (by decide) 0 0) 0) 1
  rw [comm12] at e0
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e0
  have e1 := congrFun (congrFun (h 1 2 (by decide) 0 0) 0) 3
  rw [comm12] at e1
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e1
  have e2 := congrFun (congrFun (h 1 2 (by decide) 0 0) 1) 0
  rw [comm12] at e2
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e2
  have e3 := congrFun (congrFun (h 1 3 (by decide) 0 0) 0) 1
  rw [comm13] at e3
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e3
  have e4 := congrFun (congrFun (h 1 2 (by decide) 0 0) 1) 2
  rw [comm12] at e4
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e4
  have e5 := congrFun (congrFun (h 1 3 (by decide) 0 0) 0) 3
  rw [comm13] at e5
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e5
  have e6 := congrFun (congrFun (h 1 3 (by decide) 0 0) 2) 1
  rw [comm13] at e6
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e6
  have e7 := congrFun (congrFun (h 0 1 (by decide) 0 0) 0) 1
  rw [comm01] at e7
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e7
  have e8 := congrFun (congrFun (h 1 2 (by decide) 1 0) 0) 1
  rw [comm12] at e8
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e8
  have e9 := congrFun (congrFun (h 1 2 (by decide) 1 1) 0) 2
  rw [comm12] at e9
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e9
  have e10 := congrFun (congrFun (h 0 1 (by decide) 2 1) 0) 1
  rw [comm01] at e10
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e10
  have e11 := congrFun (congrFun (h 0 3 (by decide) 2 1) 1) 1
  rw [comm03] at e11
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e11
  have e12 := congrFun (congrFun (h 1 2 (by decide) 1 1) 1) 3
  rw [comm12] at e12
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e12
  have e13 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 1
  rw [comm12] at e13
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e13
  have e14 := congrFun (congrFun (h 0 1 (by decide) 1 2) 0) 1
  rw [comm01] at e14
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e14
  have e15 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 1
  rw [comm03] at e15
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e15
  have e16 := congrFun (congrFun (h 1 2 (by decide) 0 0) 2) 1
  rw [comm12] at e16
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e16
  have e17 := congrFun (congrFun (h 1 3 (by decide) 0 0) 2) 3
  rw [comm13] at e17
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e17
  have e18 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 3
  rw [comm12] at e18
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e18
  have e19 := congrFun (congrFun (h 0 1 (by decide) 1 2) 0) 3
  rw [comm01] at e19
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e19
  have e20 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 3
  rw [comm03] at e20
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e20
  have e21 := congrFun (congrFun (h 0 1 (by decide) 0 0) 0) 3
  rw [comm01] at e21
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e21
  have e22 := congrFun (congrFun (h 1 2 (by decide) 1 0) 0) 3
  rw [comm12] at e22
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e22
  have e23 := congrFun (congrFun (h 0 1 (by decide) 2 1) 0) 3
  rw [comm01] at e23
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e23
  have e24 := congrFun (congrFun (h 1 2 (by decide) 1 1) 0) 0
  rw [comm12] at e24
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e24
  have e25 := congrFun (congrFun (h 1 2 (by decide) 1 1) 1) 1
  rw [comm12] at e25
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e25
  have e26 := congrFun (congrFun (h 0 3 (by decide) 2 1) 1) 3
  rw [comm03] at e26
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e26
  have e27 := congrFun (congrFun (h 1 2 (by decide) 0 0) 2) 3
  rw [comm12] at e27
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e27
  have e28 := congrFun (congrFun (h 1 2 (by decide) 0 0) 3) 0
  rw [comm12] at e28
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e28
  have e29 := congrFun (congrFun (h 1 2 (by decide) 0 0) 3) 2
  rw [comm12] at e29
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e29
  ext i j
  fin_cases i <;> fin_cases j
  · change N 0 0 0 0 = (1 : ℂ) * N 0 0 0 0 
    ring
  · change N 0 0 0 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e0
  · change N 0 0 0 2 = (1 : ℂ) * N 0 0 0 2 
    ring
  · change N 0 0 0 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e1
  · change N 0 0 1 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e2
  · change N 0 0 1 1 = (1 : ℂ) * N 0 0 0 0 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e3
  · change N 0 0 1 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e4
  · change N 0 0 1 3 = (1 : ℂ) * N 0 0 0 2 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e5
  · change N 0 0 2 0 = (1 : ℂ) * N 0 0 0 2 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (2 : ℂ) * e6 + (-2 : ℂ) * e7 + ((2 : ℂ) * I) * e8 + ((-1 : ℂ) * I) * e9 + ((2 : ℂ) * I) * e10 + ((2 : ℂ) * I) * e11 + ((1 : ℂ) * I) * e12 + ((2 : ℂ) * I) * e13 + ((2 : ℂ) * I) * e14 + ((2 : ℂ) * I) * e15
  · change N 0 0 2 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e16
  · change N 0 0 2 2 = (1 : ℂ) * N 0 0 0 0 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (2 : ℂ) * e17 + ((2 : ℂ) * I) * e18 + ((2 : ℂ) * I) * e19 + ((2 : ℂ) * I) * e20 + (-2 : ℂ) * e21 + ((2 : ℂ) * I) * e22 + ((2 : ℂ) * I) * e23 + ((-1 : ℂ) * I) * e24 + ((1 : ℂ) * I) * e25 + ((2 : ℂ) * I) * e26
  · change N 0 0 2 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e27
  · change N 0 0 3 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e28
  · change N 0 0 3 1 = (1 : ℂ) * N 0 0 0 2 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e7 + ((2 : ℂ) * I) * e8 + ((-1 : ℂ) * I) * e9 + ((2 : ℂ) * I) * e10 + ((2 : ℂ) * I) * e11 + ((1 : ℂ) * I) * e12 + ((2 : ℂ) * I) * e13 + ((2 : ℂ) * I) * e14 + ((2 : ℂ) * I) * e15
  · change N 0 0 3 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e29
  · change N 0 0 3 3 = (1 : ℂ) * N 0 0 0 0 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((2 : ℂ) * I) * e18 + ((2 : ℂ) * I) * e19 + ((2 : ℂ) * I) * e20 + (-2 : ℂ) * e21 + ((2 : ℂ) * I) * e22 + ((2 : ℂ) * I) * e23 + ((-1 : ℂ) * I) * e24 + ((1 : ℂ) * I) * e25 + ((2 : ℂ) * I) * e26

theorem tensor01 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 0 1
      = !![0, (1 : ℂ) * N 0 1 0 1, 0, (1 : ℂ) * N 0 1 0 3;
        (1 : ℂ) * N 0 1 0 1, 0, (1 : ℂ) * N 0 1 0 3, 0;
        0, (1 : ℂ) * N 0 1 0 3, 0, (1 : ℂ) * N 0 1 0 1;
        (1 : ℂ) * N 0 1 0 3, 0, (1 : ℂ) * N 0 1 0 1, 0] := by
  have e0 := congrFun (congrFun (h 1 2 (by decide) 0 2) 0) 0
  rw [comm12] at e0
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e0
  have e1 := congrFun (congrFun (h 1 2 (by decide) 0 2) 0) 2
  rw [comm12] at e1
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e1
  have e2 := congrFun (congrFun (h 1 2 (by decide) 0 1) 1) 0
  rw [comm12] at e2
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e2
  have e3 := congrFun (congrFun (h 1 3 (by decide) 0 2) 0) 0
  rw [comm13] at e3
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e3
  have e4 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 1
  rw [comm12] at e4
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e4
  have e5 := congrFun (congrFun (h 1 2 (by decide) 0 2) 1) 1
  rw [comm12] at e5
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e5
  have e6 := congrFun (congrFun (h 1 2 (by decide) 0 1) 1) 2
  rw [comm12] at e6
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e6
  have e7 := congrFun (congrFun (h 1 3 (by decide) 0 2) 0) 2
  rw [comm13] at e7
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e7
  have e8 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 3
  rw [comm12] at e8
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e8
  have e9 := congrFun (congrFun (h 1 2 (by decide) 0 2) 1) 3
  rw [comm12] at e9
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e9
  have e10 := congrFun (congrFun (h 1 2 (by decide) 0 2) 2) 0
  rw [comm12] at e10
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e10
  have e11 := congrFun (congrFun (h 1 2 (by decide) 0 1) 2) 1
  rw [comm12] at e11
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e11
  have e12 := congrFun (congrFun (h 0 1 (by decide) 0 2) 1) 1
  rw [comm01] at e12
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e12
  have e13 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 3
  rw [comm03] at e13
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e13
  have e14 := congrFun (congrFun (h 0 1 (by decide) 1 2) 0) 3
  rw [comm01] at e14
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e14
  have e15 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 0
  rw [comm01] at e15
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e15
  have e16 := congrFun (congrFun (h 1 3 (by decide) 0 2) 2) 0
  rw [comm13] at e16
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e16
  have e17 := congrFun (congrFun (h 1 2 (by decide) 0 2) 2) 2
  rw [comm12] at e17
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e17
  have e18 := congrFun (congrFun (h 1 2 (by decide) 0 1) 2) 3
  rw [comm12] at e18
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e18
  have e19 := congrFun (congrFun (h 0 1 (by decide) 0 2) 1) 3
  rw [comm01] at e19
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e19
  have e20 := congrFun (congrFun (h 0 1 (by decide) 1 2) 0) 1
  rw [comm01] at e20
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e20
  have e21 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 2
  rw [comm01] at e21
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e21
  have e22 := congrFun (congrFun (h 1 3 (by decide) 0 2) 2) 2
  rw [comm13] at e22
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e22
  have e23 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 1
  rw [comm03] at e23
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e23
  have e24 := congrFun (congrFun (h 1 2 (by decide) 0 1) 3) 0
  rw [comm12] at e24
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e24
  have e25 := congrFun (congrFun (h 1 2 (by decide) 0 2) 3) 1
  rw [comm12] at e25
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e25
  have e26 := congrFun (congrFun (h 1 2 (by decide) 0 1) 3) 2
  rw [comm12] at e26
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e26
  have e27 := congrFun (congrFun (h 1 2 (by decide) 0 2) 3) 3
  rw [comm12] at e27
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e27
  ext i j
  fin_cases i <;> fin_cases j
  · change N 0 1 0 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e0
  · change N 0 1 0 1 = (1 : ℂ) * N 0 1 0 1 
    ring
  · change N 0 1 0 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e1
  · change N 0 1 0 3 = (1 : ℂ) * N 0 1 0 3 
    ring
  · change N 0 1 1 0 = (1 : ℂ) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e2 + ((2 : ℂ) * I) * e3 + ((1 : ℂ) * I) * e4
  · change N 0 1 1 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e5
  · change N 0 1 1 2 = (1 : ℂ) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e6 + ((2 : ℂ) * I) * e7 + ((1 : ℂ) * I) * e8
  · change N 0 1 1 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e9
  · change N 0 1 2 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e10
  · change N 0 1 2 1 = (1 : ℂ) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e11 + ((-1 : ℂ) * I) * e12 + ((-1 : ℂ) * I) * e7 + ((2 : ℂ) * I) * e13 + ((2 : ℂ) * I) * e14 + ((1 : ℂ) * I) * e15 + ((-1 : ℂ) * I) * e16 + ((1 : ℂ) * I) * e8
  · change N 0 1 2 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e17
  · change N 0 1 2 3 = (1 : ℂ) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e18 + ((-1 : ℂ) * I) * e19 + ((-1 : ℂ) * I) * e3 + ((2 : ℂ) * I) * e20 + ((1 : ℂ) * I) * e21 + ((-1 : ℂ) * I) * e22 + ((2 : ℂ) * I) * e23 + ((1 : ℂ) * I) * e4
  · change N 0 1 3 0 = (1 : ℂ) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e24 + ((-1 : ℂ) * I) * e12 + ((-1 : ℂ) * I) * e7 + ((1 : ℂ) * I) * e16 + ((2 : ℂ) * I) * e13 + ((2 : ℂ) * I) * e14 + ((1 : ℂ) * I) * e15 + ((1 : ℂ) * I) * e8
  · change N 0 1 3 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e25
  · change N 0 1 3 2 = (1 : ℂ) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e26 + ((1 : ℂ) * I) * e22 + ((-1 : ℂ) * I) * e19 + ((-1 : ℂ) * I) * e3 + ((2 : ℂ) * I) * e20 + ((1 : ℂ) * I) * e21 + ((2 : ℂ) * I) * e23 + ((1 : ℂ) * I) * e4
  · change N 0 1 3 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e27

theorem tensor02 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 0 2
      = !![0, ((-1 : ℂ) * I) * N 0 1 0 1, 0, ((-1 : ℂ) * I) * N 0 1 0 3;
        ((1 : ℂ) * I) * N 0 1 0 1, 0, ((1 : ℂ) * I) * N 0 1 0 3, 0;
        0, ((-1 : ℂ) * I) * N 0 1 0 3, 0, ((-1 : ℂ) * I) * N 0 1 0 1;
        ((1 : ℂ) * I) * N 0 1 0 3, 0, ((1 : ℂ) * I) * N 0 1 0 1, 0] := by
  have e0 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 0
  rw [comm12] at e0
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e0
  have e1 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 1
  rw [comm12] at e1
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e1
  have e2 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 2
  rw [comm12] at e2
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e2
  have e3 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 3
  rw [comm12] at e3
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e3
  have e4 := congrFun (congrFun (h 1 3 (by decide) 0 2) 0) 0
  rw [comm13] at e4
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e4
  have e5 := congrFun (congrFun (h 1 2 (by decide) 0 1) 1) 1
  rw [comm12] at e5
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e5
  have e6 := congrFun (congrFun (h 1 3 (by decide) 0 2) 0) 2
  rw [comm13] at e6
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e6
  have e7 := congrFun (congrFun (h 1 2 (by decide) 0 1) 1) 3
  rw [comm12] at e7
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e7
  have e8 := congrFun (congrFun (h 1 2 (by decide) 0 1) 2) 0
  rw [comm12] at e8
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e8
  have e9 := congrFun (congrFun (h 0 1 (by decide) 0 2) 1) 1
  rw [comm01] at e9
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e9
  have e10 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 3
  rw [comm03] at e10
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e10
  have e11 := congrFun (congrFun (h 0 1 (by decide) 1 2) 0) 3
  rw [comm01] at e11
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e11
  have e12 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 0
  rw [comm01] at e12
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e12
  have e13 := congrFun (congrFun (h 1 3 (by decide) 0 2) 2) 0
  rw [comm13] at e13
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e13
  have e14 := congrFun (congrFun (h 1 2 (by decide) 0 1) 2) 2
  rw [comm12] at e14
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e14
  have e15 := congrFun (congrFun (h 0 1 (by decide) 0 2) 1) 3
  rw [comm01] at e15
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e15
  have e16 := congrFun (congrFun (h 0 1 (by decide) 1 2) 0) 1
  rw [comm01] at e16
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e16
  have e17 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 2
  rw [comm01] at e17
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e17
  have e18 := congrFun (congrFun (h 1 3 (by decide) 0 2) 2) 2
  rw [comm13] at e18
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e18
  have e19 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 1
  rw [comm03] at e19
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e19
  have e20 := congrFun (congrFun (h 1 2 (by decide) 0 1) 3) 1
  rw [comm12] at e20
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e20
  have e21 := congrFun (congrFun (h 1 2 (by decide) 0 1) 3) 3
  rw [comm12] at e21
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e21
  ext i j
  fin_cases i <;> fin_cases j
  · change N 0 2 0 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e0
  · change N 0 2 0 1 = ((-1 : ℂ) * I) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e1
  · change N 0 2 0 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e2
  · change N 0 2 0 3 = ((-1 : ℂ) * I) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e3
  · change N 0 2 1 0 = ((1 : ℂ) * I) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e4 + (-1 : ℂ) * e1
  · change N 0 2 1 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e5
  · change N 0 2 1 2 = ((1 : ℂ) * I) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e6 + (-1 : ℂ) * e3
  · change N 0 2 1 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e7
  · change N 0 2 2 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e8
  · change N 0 2 2 1 = ((-1 : ℂ) * I) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e9 + (-1 : ℂ) * e6 + (2 : ℂ) * e10 + (2 : ℂ) * e11 + (1 : ℂ) * e12 + (-1 : ℂ) * e13 + (1 : ℂ) * e3
  · change N 0 2 2 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e14
  · change N 0 2 2 3 = ((-1 : ℂ) * I) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e15 + (-1 : ℂ) * e4 + (2 : ℂ) * e16 + (1 : ℂ) * e17 + (-1 : ℂ) * e18 + (2 : ℂ) * e19 + (1 : ℂ) * e1
  · change N 0 2 3 0 = ((1 : ℂ) * I) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e9 + (1 : ℂ) * e6 + (-1 : ℂ) * e13 + (-2 : ℂ) * e10 + (-2 : ℂ) * e11 + (-1 : ℂ) * e12 + (-1 : ℂ) * e3
  · change N 0 2 3 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e20
  · change N 0 2 3 2 = ((1 : ℂ) * I) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e18 + (1 : ℂ) * e15 + (1 : ℂ) * e4 + (-2 : ℂ) * e16 + (-1 : ℂ) * e17 + (-2 : ℂ) * e19 + (-1 : ℂ) * e1
  · change N 0 2 3 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e21

theorem tensor03 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 0 3
      = !![(1 : ℂ) * N 0 1 0 1, 0, (1 : ℂ) * N 0 1 0 3, 0;
        0, (-1 : ℂ) * N 0 1 0 1, 0, (-1 : ℂ) * N 0 1 0 3;
        (1 : ℂ) * N 0 1 0 3, 0, (1 : ℂ) * N 0 1 0 1, 0;
        0, (-1 : ℂ) * N 0 1 0 3, 0, (-1 : ℂ) * N 0 1 0 1] := by
  have e0 := congrFun (congrFun (h 0 1 (by decide) 1 3) 0) 0
  rw [comm01] at e0
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e0
  have e1 := congrFun (congrFun (h 0 2 (by decide) 1 3) 0) 0
  rw [comm02] at e1
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e1
  have e2 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 1
  rw [comm12] at e2
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e2
  have e3 := congrFun (congrFun (h 0 1 (by decide) 0 2) 1) 3
  rw [comm01] at e3
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e3
  have e4 := congrFun (congrFun (h 1 3 (by decide) 0 2) 0) 0
  rw [comm13] at e4
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e4
  have e5 := congrFun (congrFun (h 0 1 (by decide) 1 2) 0) 1
  rw [comm01] at e5
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e5
  have e6 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 2
  rw [comm01] at e6
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e6
  have e7 := congrFun (congrFun (h 1 3 (by decide) 0 2) 2) 2
  rw [comm13] at e7
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e7
  have e8 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 1
  rw [comm03] at e8
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e8
  have e9 := congrFun (congrFun (h 0 3 (by decide) 1 0) 0) 3
  rw [comm03] at e9
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e9
  have e10 := congrFun (congrFun (h 1 2 (by decide) 1 0) 0) 1
  rw [comm12] at e10
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e10
  have e11 := congrFun (congrFun (h 1 2 (by decide) 1 1) 0) 2
  rw [comm12] at e11
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e11
  have e12 := congrFun (congrFun (h 1 2 (by decide) 1 0) 2) 3
  rw [comm12] at e12
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e12
  have e13 := congrFun (congrFun (h 0 1 (by decide) 2 0) 0) 2
  rw [comm01] at e13
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e13
  have e14 := congrFun (congrFun (h 1 3 (by decide) 2 0) 2) 2
  rw [comm13] at e14
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e14
  have e15 := congrFun (congrFun (h 1 2 (by decide) 0 3) 0) 1
  rw [comm12] at e15
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e15
  have e16 := congrFun (congrFun (h 0 1 (by decide) 1 3) 0) 2
  rw [comm01] at e16
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e16
  have e17 := congrFun (congrFun (h 0 2 (by decide) 1 3) 0) 2
  rw [comm02] at e17
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e17
  have e18 := congrFun (congrFun (h 0 3 (by decide) 1 0) 0) 1
  rw [comm03] at e18
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e18
  have e19 := congrFun (congrFun (h 1 2 (by decide) 1 0) 0) 3
  rw [comm12] at e19
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e19
  have e20 := congrFun (congrFun (h 1 2 (by decide) 1 1) 0) 0
  rw [comm12] at e20
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e20
  have e21 := congrFun (congrFun (h 0 1 (by decide) 0 2) 1) 1
  rw [comm01] at e21
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e21
  have e22 := congrFun (congrFun (h 1 3 (by decide) 0 2) 0) 2
  rw [comm13] at e22
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e22
  have e23 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 0
  rw [comm01] at e23
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e23
  have e24 := congrFun (congrFun (h 1 3 (by decide) 0 2) 2) 0
  rw [comm13] at e24
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e24
  have e25 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 3
  rw [comm03] at e25
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e25
  have e26 := congrFun (congrFun (h 1 2 (by decide) 1 0) 2) 1
  rw [comm12] at e26
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e26
  have e27 := congrFun (congrFun (h 0 1 (by decide) 2 0) 0) 0
  rw [comm01] at e27
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e27
  have e28 := congrFun (congrFun (h 1 3 (by decide) 2 0) 2) 0
  rw [comm13] at e28
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e28
  have e29 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 3
  rw [comm12] at e29
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e29
  have e30 := congrFun (congrFun (h 0 1 (by decide) 1 2) 0) 3
  rw [comm01] at e30
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e30
  have e31 := congrFun (congrFun (h 1 2 (by decide) 0 3) 0) 3
  rw [comm12] at e31
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e31
  have e32 := congrFun (congrFun (h 1 2 (by decide) 0 3) 1) 0
  rw [comm12] at e32
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e32
  have e33 := congrFun (congrFun (h 0 1 (by decide) 1 3) 1) 1
  rw [comm01] at e33
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e33
  have e34 := congrFun (congrFun (h 0 2 (by decide) 1 3) 1) 1
  rw [comm02] at e34
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e34
  have e35 := congrFun (congrFun (h 0 3 (by decide) 1 0) 1) 2
  rw [comm03] at e35
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e35
  have e36 := congrFun (congrFun (h 1 2 (by decide) 1 0) 1) 0
  rw [comm12] at e36
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e36
  have e37 := congrFun (congrFun (h 1 3 (by decide) 2 0) 0) 0
  rw [comm13] at e37
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e37
  have e38 := congrFun (congrFun (h 1 2 (by decide) 1 0) 3) 2
  rw [comm12] at e38
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e38
  have e39 := congrFun (congrFun (h 1 2 (by decide) 0 3) 1) 2
  rw [comm12] at e39
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e39
  have e40 := congrFun (congrFun (h 0 1 (by decide) 1 3) 1) 3
  rw [comm01] at e40
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e40
  have e41 := congrFun (congrFun (h 0 2 (by decide) 1 3) 1) 3
  rw [comm02] at e41
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e41
  have e42 := congrFun (congrFun (h 0 3 (by decide) 1 0) 1) 0
  rw [comm03] at e42
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e42
  have e43 := congrFun (congrFun (h 1 2 (by decide) 1 0) 1) 2
  rw [comm12] at e43
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e43
  have e44 := congrFun (congrFun (h 1 3 (by decide) 2 0) 0) 2
  rw [comm13] at e44
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e44
  have e45 := congrFun (congrFun (h 1 2 (by decide) 1 0) 3) 0
  rw [comm12] at e45
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e45
  have e46 := congrFun (congrFun (h 0 1 (by decide) 0 3) 1) 0
  rw [comm01] at e46
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e46
  have e47 := congrFun (congrFun (h 1 2 (by decide) 0 3) 2) 1
  rw [comm12] at e47
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e47
  have e48 := congrFun (congrFun (h 0 1 (by decide) 0 3) 1) 2
  rw [comm01] at e48
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e48
  have e49 := congrFun (congrFun (h 1 2 (by decide) 0 3) 2) 3
  rw [comm12] at e49
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e49
  have e50 := congrFun (congrFun (h 1 2 (by decide) 0 3) 3) 0
  rw [comm12] at e50
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e50
  have e51 := congrFun (congrFun (h 0 1 (by decide) 0 3) 0) 1
  rw [comm01] at e51
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e51
  have e52 := congrFun (congrFun (h 1 2 (by decide) 0 3) 3) 2
  rw [comm12] at e52
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e52
  have e53 := congrFun (congrFun (h 0 1 (by decide) 0 3) 0) 3
  rw [comm01] at e53
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e53
  ext i j
  fin_cases i <;> fin_cases j
  · change N 0 3 0 0 = (1 : ℂ) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e0 + ((1 : ℂ) * I) * e1 + ((1 : ℂ) * I) * e2 + ((-1/2 : ℂ) * I) * e3 + ((-1/2 : ℂ) * I) * e4 + ((1 : ℂ) * I) * e5 + ((-1/2 : ℂ) * I) * e6 + ((1/2 : ℂ) * I) * e7 + ((1 : ℂ) * I) * e8 + (-1 : ℂ) * e9 + ((1/2 : ℂ) * I) * e10 + ((-1 : ℂ) * I) * e11 + ((1/2 : ℂ) * I) * e12 + ((-1 : ℂ) * I) * e13 + ((1 : ℂ) * I) * e14
  · change N 0 3 0 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e15
  · change N 0 3 0 2 = (1 : ℂ) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e16 + ((1 : ℂ) * I) * e17 + (-1 : ℂ) * e18 + ((1/2 : ℂ) * I) * e19 + ((-1 : ℂ) * I) * e20 + ((-1/2 : ℂ) * I) * e21 + ((-1/2 : ℂ) * I) * e22 + ((-1/2 : ℂ) * I) * e23 + ((1/2 : ℂ) * I) * e24 + ((1 : ℂ) * I) * e25 + ((1/2 : ℂ) * I) * e26 + ((-1 : ℂ) * I) * e27 + ((1 : ℂ) * I) * e28 + ((1 : ℂ) * I) * e29 + ((1 : ℂ) * I) * e30
  · change N 0 3 0 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e31
  · change N 0 3 1 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e32
  · change N 0 3 1 1 = (-1 : ℂ) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e33 + ((-1 : ℂ) * I) * e34 + (-1 : ℂ) * e35 + ((1/2 : ℂ) * I) * e36 + ((1 : ℂ) * I) * e37 + ((1/2 : ℂ) * I) * e38 + ((-1 : ℂ) * I) * e2 + ((1/2 : ℂ) * I) * e3 + ((1/2 : ℂ) * I) * e4 + ((-1 : ℂ) * I) * e5 + ((1/2 : ℂ) * I) * e6 + ((-1/2 : ℂ) * I) * e7 + ((-1 : ℂ) * I) * e8 + ((1 : ℂ) * I) * e11 + ((1 : ℂ) * I) * e13
  · change N 0 3 1 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e39
  · change N 0 3 1 3 = (-1 : ℂ) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e40 + ((-1 : ℂ) * I) * e41 + (-1 : ℂ) * e42 + ((1/2 : ℂ) * I) * e43 + ((1 : ℂ) * I) * e44 + ((1 : ℂ) * I) * e20 + ((1/2 : ℂ) * I) * e21 + ((1/2 : ℂ) * I) * e22 + ((1/2 : ℂ) * I) * e23 + ((-1/2 : ℂ) * I) * e24 + ((-1 : ℂ) * I) * e25 + ((1/2 : ℂ) * I) * e45 + ((1 : ℂ) * I) * e27 + ((-1 : ℂ) * I) * e29 + ((-1 : ℂ) * I) * e30
  · change N 0 3 2 0 = (1 : ℂ) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e46 + (-1 : ℂ) * e40 + ((-1 : ℂ) * I) * e41 + (1 : ℂ) * e42 + ((-1/2 : ℂ) * I) * e43 + ((-1 : ℂ) * I) * e44 + ((-1 : ℂ) * I) * e20 + ((-1/2 : ℂ) * I) * e21 + ((-1/2 : ℂ) * I) * e22 + ((-1/2 : ℂ) * I) * e23 + ((1/2 : ℂ) * I) * e24 + ((1 : ℂ) * I) * e25 + ((-1/2 : ℂ) * I) * e45 + ((-1 : ℂ) * I) * e27 + ((1 : ℂ) * I) * e29 + ((1 : ℂ) * I) * e30
  · change N 0 3 2 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e47
  · change N 0 3 2 2 = (1 : ℂ) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e35 + ((-1/2 : ℂ) * I) * e36 + ((-1 : ℂ) * I) * e37 + ((-1/2 : ℂ) * I) * e38 + (-1 : ℂ) * e33 + ((-1 : ℂ) * I) * e34 + (-2 : ℂ) * e48 + ((1 : ℂ) * I) * e2 + ((-1/2 : ℂ) * I) * e3 + ((-1/2 : ℂ) * I) * e4 + ((1 : ℂ) * I) * e5 + ((-1/2 : ℂ) * I) * e6 + ((1/2 : ℂ) * I) * e7 + ((1 : ℂ) * I) * e8 + ((-1 : ℂ) * I) * e11 + ((-1 : ℂ) * I) * e13
  · change N 0 3 2 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e49
  · change N 0 3 3 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e50
  · change N 0 3 3 1 = (-1 : ℂ) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e51 + (-1 : ℂ) * e16 + ((1 : ℂ) * I) * e17 + (1 : ℂ) * e18 + ((-1/2 : ℂ) * I) * e19 + ((1 : ℂ) * I) * e20 + ((1/2 : ℂ) * I) * e21 + ((1/2 : ℂ) * I) * e22 + ((1/2 : ℂ) * I) * e23 + ((-1/2 : ℂ) * I) * e24 + ((-1 : ℂ) * I) * e25 + ((-1/2 : ℂ) * I) * e26 + ((1 : ℂ) * I) * e27 + ((-1 : ℂ) * I) * e28 + ((-1 : ℂ) * I) * e29 + ((-1 : ℂ) * I) * e30
  · change N 0 3 3 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e52
  · change N 0 3 3 3 = (-1 : ℂ) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e2 + ((1/2 : ℂ) * I) * e3 + ((1/2 : ℂ) * I) * e4 + ((-1 : ℂ) * I) * e5 + ((1/2 : ℂ) * I) * e6 + ((-1/2 : ℂ) * I) * e7 + ((-1 : ℂ) * I) * e8 + (1 : ℂ) * e9 + ((-1/2 : ℂ) * I) * e10 + ((1 : ℂ) * I) * e11 + ((-1/2 : ℂ) * I) * e12 + ((1 : ℂ) * I) * e13 + ((-1 : ℂ) * I) * e14 + (-1 : ℂ) * e0 + ((1 : ℂ) * I) * e1 + (-2 : ℂ) * e53

theorem tensor10 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 1 0
      = !![0, (-1 : ℂ) * N 0 1 0 1, 0, (-1 : ℂ) * N 0 1 0 3;
        (-1 : ℂ) * N 0 1 0 1, 0, (-1 : ℂ) * N 0 1 0 3, 0;
        0, (-1 : ℂ) * N 0 1 0 3, 0, (-1 : ℂ) * N 0 1 0 1;
        (-1 : ℂ) * N 0 1 0 3, 0, (-1 : ℂ) * N 0 1 0 1, 0] := by
  have e0 := congrFun (congrFun (h 1 2 (by decide) 2 0) 0) 0
  rw [comm12] at e0
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e0
  have e1 := congrFun (congrFun (h 1 2 (by decide) 1 0) 0) 1
  rw [comm12] at e1
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e1
  have e2 := congrFun (congrFun (h 1 2 (by decide) 1 1) 0) 2
  rw [comm12] at e2
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e2
  have e3 := congrFun (congrFun (h 0 1 (by decide) 2 1) 0) 1
  rw [comm01] at e3
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e3
  have e4 := congrFun (congrFun (h 0 3 (by decide) 2 1) 1) 1
  rw [comm03] at e4
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e4
  have e5 := congrFun (congrFun (h 1 2 (by decide) 1 1) 1) 3
  rw [comm12] at e5
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e5
  have e6 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 1
  rw [comm12] at e6
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e6
  have e7 := congrFun (congrFun (h 0 1 (by decide) 1 2) 0) 1
  rw [comm01] at e7
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e7
  have e8 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 1
  rw [comm03] at e8
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e8
  have e9 := congrFun (congrFun (h 1 2 (by decide) 2 0) 0) 2
  rw [comm12] at e9
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e9
  have e10 := congrFun (congrFun (h 1 2 (by decide) 1 0) 0) 3
  rw [comm12] at e10
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e10
  have e11 := congrFun (congrFun (h 0 1 (by decide) 2 1) 0) 3
  rw [comm01] at e11
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e11
  have e12 := congrFun (congrFun (h 1 2 (by decide) 1 1) 0) 0
  rw [comm12] at e12
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e12
  have e13 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 3
  rw [comm03] at e13
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e13
  have e14 := congrFun (congrFun (h 1 2 (by decide) 1 1) 1) 1
  rw [comm12] at e14
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e14
  have e15 := congrFun (congrFun (h 0 3 (by decide) 2 1) 1) 3
  rw [comm03] at e15
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e15
  have e16 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 3
  rw [comm12] at e16
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e16
  have e17 := congrFun (congrFun (h 0 1 (by decide) 1 2) 0) 3
  rw [comm01] at e17
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e17
  have e18 := congrFun (congrFun (h 1 2 (by decide) 1 0) 1) 0
  rw [comm12] at e18
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e18
  have e19 := congrFun (congrFun (h 1 3 (by decide) 2 0) 0) 0
  rw [comm13] at e19
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e19
  have e20 := congrFun (congrFun (h 1 2 (by decide) 2 0) 1) 1
  rw [comm12] at e20
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e20
  have e21 := congrFun (congrFun (h 1 2 (by decide) 1 0) 1) 2
  rw [comm12] at e21
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e21
  have e22 := congrFun (congrFun (h 1 3 (by decide) 2 0) 0) 2
  rw [comm13] at e22
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e22
  have e23 := congrFun (congrFun (h 1 2 (by decide) 2 0) 1) 3
  rw [comm12] at e23
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e23
  have e24 := congrFun (congrFun (h 1 2 (by decide) 2 0) 2) 0
  rw [comm12] at e24
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e24
  have e25 := congrFun (congrFun (h 1 2 (by decide) 1 0) 2) 1
  rw [comm12] at e25
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e25
  have e26 := congrFun (congrFun (h 0 1 (by decide) 2 0) 0) 0
  rw [comm01] at e26
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e26
  have e27 := congrFun (congrFun (h 1 3 (by decide) 2 0) 2) 0
  rw [comm13] at e27
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e27
  have e28 := congrFun (congrFun (h 0 1 (by decide) 0 2) 1) 1
  rw [comm01] at e28
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e28
  have e29 := congrFun (congrFun (h 1 3 (by decide) 0 2) 0) 2
  rw [comm13] at e29
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e29
  have e30 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 0
  rw [comm01] at e30
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e30
  have e31 := congrFun (congrFun (h 1 3 (by decide) 0 2) 2) 0
  rw [comm13] at e31
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e31
  have e32 := congrFun (congrFun (h 1 2 (by decide) 2 0) 2) 2
  rw [comm12] at e32
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e32
  have e33 := congrFun (congrFun (h 1 2 (by decide) 1 0) 2) 3
  rw [comm12] at e33
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e33
  have e34 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 2
  rw [comm01] at e34
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e34
  have e35 := congrFun (congrFun (h 1 3 (by decide) 0 2) 2) 2
  rw [comm13] at e35
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e35
  have e36 := congrFun (congrFun (h 0 1 (by decide) 2 0) 0) 2
  rw [comm01] at e36
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e36
  have e37 := congrFun (congrFun (h 1 3 (by decide) 2 0) 2) 2
  rw [comm13] at e37
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e37
  have e38 := congrFun (congrFun (h 0 1 (by decide) 0 2) 1) 3
  rw [comm01] at e38
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e38
  have e39 := congrFun (congrFun (h 1 3 (by decide) 0 2) 0) 0
  rw [comm13] at e39
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e39
  have e40 := congrFun (congrFun (h 1 2 (by decide) 1 0) 3) 0
  rw [comm12] at e40
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e40
  have e41 := congrFun (congrFun (h 1 2 (by decide) 2 0) 3) 1
  rw [comm12] at e41
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e41
  have e42 := congrFun (congrFun (h 1 2 (by decide) 1 0) 3) 2
  rw [comm12] at e42
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e42
  have e43 := congrFun (congrFun (h 1 2 (by decide) 2 0) 3) 3
  rw [comm12] at e43
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e43
  ext i j
  fin_cases i <;> fin_cases j
  · change N 1 0 0 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e0
  · change N 1 0 0 1 = (-1 : ℂ) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e1 + ((1/2 : ℂ) * I) * e2 + ((-1 : ℂ) * I) * e3 + ((-1 : ℂ) * I) * e4 + ((-1/2 : ℂ) * I) * e5 + ((-1 : ℂ) * I) * e6 + ((-1 : ℂ) * I) * e7 + ((-1 : ℂ) * I) * e8
  · change N 1 0 0 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e9
  · change N 1 0 0 3 = (-1 : ℂ) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e10 + ((-1 : ℂ) * I) * e11 + ((1/2 : ℂ) * I) * e12 + ((-1 : ℂ) * I) * e13 + ((-1/2 : ℂ) * I) * e14 + ((-1 : ℂ) * I) * e15 + ((-1 : ℂ) * I) * e16 + ((-1 : ℂ) * I) * e17
  · change N 1 0 1 0 = (-1 : ℂ) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e18 + ((2 : ℂ) * I) * e19 + ((1/2 : ℂ) * I) * e2 + ((-1 : ℂ) * I) * e3 + ((-1 : ℂ) * I) * e4 + ((-1/2 : ℂ) * I) * e5 + ((-1 : ℂ) * I) * e6 + ((-1 : ℂ) * I) * e7 + ((-1 : ℂ) * I) * e8
  · change N 1 0 1 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e20
  · change N 1 0 1 2 = (-1 : ℂ) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e21 + ((2 : ℂ) * I) * e22 + ((-1 : ℂ) * I) * e11 + ((1/2 : ℂ) * I) * e12 + ((-1 : ℂ) * I) * e13 + ((-1/2 : ℂ) * I) * e14 + ((-1 : ℂ) * I) * e15 + ((-1 : ℂ) * I) * e16 + ((-1 : ℂ) * I) * e17
  · change N 1 0 1 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e23
  · change N 1 0 2 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e24
  · change N 1 0 2 1 = (-1 : ℂ) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e25 + ((2 : ℂ) * I) * e26 + ((-2 : ℂ) * I) * e27 + ((3/2 : ℂ) * I) * e12 + ((1 : ℂ) * I) * e28 + ((1 : ℂ) * I) * e29 + ((1 : ℂ) * I) * e30 + ((-1 : ℂ) * I) * e31 + ((-1 : ℂ) * I) * e13 + ((1 : ℂ) * I) * e11 + ((1/2 : ℂ) * I) * e14 + ((1 : ℂ) * I) * e15 + ((-1 : ℂ) * I) * e16 + ((-1 : ℂ) * I) * e17
  · change N 1 0 2 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e32
  · change N 1 0 2 3 = (-1 : ℂ) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e33 + ((1 : ℂ) * I) * e3 + ((3/2 : ℂ) * I) * e2 + ((1 : ℂ) * I) * e34 + ((-1 : ℂ) * I) * e35 + ((1 : ℂ) * I) * e4 + ((1/2 : ℂ) * I) * e5 + ((2 : ℂ) * I) * e36 + ((-2 : ℂ) * I) * e37 + ((1 : ℂ) * I) * e38 + ((1 : ℂ) * I) * e39 + ((-1 : ℂ) * I) * e6 + ((-1 : ℂ) * I) * e7 + ((-1 : ℂ) * I) * e8
  · change N 1 0 3 0 = (-1 : ℂ) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e40 + ((2 : ℂ) * I) * e26 + ((3/2 : ℂ) * I) * e12 + ((1 : ℂ) * I) * e28 + ((1 : ℂ) * I) * e29 + ((1 : ℂ) * I) * e30 + ((-1 : ℂ) * I) * e31 + ((-1 : ℂ) * I) * e13 + ((1 : ℂ) * I) * e11 + ((1/2 : ℂ) * I) * e14 + ((1 : ℂ) * I) * e15 + ((-1 : ℂ) * I) * e16 + ((-1 : ℂ) * I) * e17
  · change N 1 0 3 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e41
  · change N 1 0 3 2 = (-1 : ℂ) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e42 + ((1 : ℂ) * I) * e3 + ((3/2 : ℂ) * I) * e2 + ((1 : ℂ) * I) * e34 + ((-1 : ℂ) * I) * e35 + ((1 : ℂ) * I) * e4 + ((1/2 : ℂ) * I) * e5 + ((2 : ℂ) * I) * e36 + ((1 : ℂ) * I) * e38 + ((1 : ℂ) * I) * e39 + ((-1 : ℂ) * I) * e6 + ((-1 : ℂ) * I) * e7 + ((-1 : ℂ) * I) * e8
  · change N 1 0 3 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e43

theorem tensor11 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 1 1
      = !![(-1 : ℂ) * N 0 0 0 0, 0, (-1 : ℂ) * N 0 0 0 2, 0;
        0, (-1 : ℂ) * N 0 0 0 0, 0, (-1 : ℂ) * N 0 0 0 2;
        (-1 : ℂ) * N 0 0 0 2, 0, (-1 : ℂ) * N 0 0 0 0, 0;
        0, (-1 : ℂ) * N 0 0 0 2, 0, (-1 : ℂ) * N 0 0 0 0] := by
  have e0 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 3
  rw [comm03] at e0
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e0
  have e1 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 3
  rw [comm12] at e1
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e1
  have e2 := congrFun (congrFun (h 0 1 (by decide) 1 2) 0) 3
  rw [comm01] at e2
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e2
  have e3 := congrFun (congrFun (h 0 1 (by decide) 0 1) 0) 0
  rw [comm01] at e3
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e3
  have e4 := congrFun (congrFun (h 0 1 (by decide) 0 2) 1) 1
  rw [comm01] at e4
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e4
  have e5 := congrFun (congrFun (h 1 3 (by decide) 0 2) 0) 2
  rw [comm13] at e5
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e5
  have e6 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 0
  rw [comm01] at e6
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e6
  have e7 := congrFun (congrFun (h 1 3 (by decide) 0 2) 2) 0
  rw [comm13] at e7
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e7
  have e8 := congrFun (congrFun (h 1 2 (by decide) 0 1) 3) 0
  rw [comm12] at e8
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e8
  have e9 := congrFun (congrFun (h 1 2 (by decide) 1 1) 0) 1
  rw [comm12] at e9
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e9
  have e10 := congrFun (congrFun (h 0 1 (by decide) 2 0) 0) 1
  rw [comm01] at e10
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e10
  have e11 := congrFun (congrFun (h 1 2 (by decide) 1 0) 0) 2
  rw [comm12] at e11
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e11
  have e12 := congrFun (congrFun (h 1 2 (by decide) 1 0) 3) 1
  rw [comm12] at e12
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e12
  have e13 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 1
  rw [comm01] at e13
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e13
  have e14 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 2
  rw [comm12] at e14
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e14
  have e15 := congrFun (congrFun (h 1 2 (by decide) 0 1) 3) 1
  rw [comm12] at e15
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e15
  have e16 := congrFun (congrFun (h 0 1 (by decide) 0 1) 0) 2
  rw [comm01] at e16
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e16
  have e17 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 1
  rw [comm12] at e17
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e17
  have e18 := congrFun (congrFun (h 0 1 (by decide) 0 2) 1) 3
  rw [comm01] at e18
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e18
  have e19 := congrFun (congrFun (h 1 3 (by decide) 0 2) 0) 0
  rw [comm13] at e19
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e19
  have e20 := congrFun (congrFun (h 0 1 (by decide) 1 2) 0) 1
  rw [comm01] at e20
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e20
  have e21 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 2
  rw [comm01] at e21
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e21
  have e22 := congrFun (congrFun (h 1 3 (by decide) 0 2) 2) 2
  rw [comm13] at e22
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e22
  have e23 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 1
  rw [comm03] at e23
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e23
  have e24 := congrFun (congrFun (h 1 2 (by decide) 0 1) 3) 2
  rw [comm12] at e24
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e24
  have e25 := congrFun (congrFun (h 1 2 (by decide) 1 1) 0) 3
  rw [comm12] at e25
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e25
  have e26 := congrFun (congrFun (h 0 1 (by decide) 2 0) 0) 3
  rw [comm01] at e26
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e26
  have e27 := congrFun (congrFun (h 1 2 (by decide) 1 0) 0) 0
  rw [comm12] at e27
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e27
  have e28 := congrFun (congrFun (h 1 2 (by decide) 1 0) 3) 3
  rw [comm12] at e28
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e28
  have e29 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 3
  rw [comm01] at e29
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e29
  have e30 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 0
  rw [comm12] at e30
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e30
  have e31 := congrFun (congrFun (h 1 2 (by decide) 0 1) 3) 3
  rw [comm12] at e31
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e31
  have e32 := congrFun (congrFun (h 0 2 (by decide) 1 1) 1) 3
  rw [comm02] at e32
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e32
  have e33 := congrFun (congrFun (h 0 3 (by decide) 1 1) 0) 3
  rw [comm03] at e33
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e33
  have e34 := congrFun (congrFun (h 0 2 (by decide) 1 1) 1) 2
  rw [comm02] at e34
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e34
  have e35 := congrFun (congrFun (h 0 3 (by decide) 1 1) 0) 2
  rw [comm03] at e35
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e35
  have e36 := congrFun (congrFun (h 0 3 (by decide) 1 1) 0) 1
  rw [comm03] at e36
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e36
  have e37 := congrFun (congrFun (h 0 2 (by decide) 1 1) 1) 1
  rw [comm02] at e37
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e37
  have e38 := congrFun (congrFun (h 0 3 (by decide) 1 1) 0) 0
  rw [comm03] at e38
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e38
  have e39 := congrFun (congrFun (h 0 2 (by decide) 1 1) 1) 0
  rw [comm02] at e39
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e39
  have e40 := congrFun (congrFun (h 0 2 (by decide) 1 1) 0) 0
  rw [comm02] at e40
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e40
  have e41 := congrFun (congrFun (h 0 2 (by decide) 1 1) 0) 1
  rw [comm02] at e41
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e41
  have e42 := congrFun (congrFun (h 0 2 (by decide) 1 1) 0) 2
  rw [comm02] at e42
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e42
  have e43 := congrFun (congrFun (h 0 2 (by decide) 1 1) 0) 3
  rw [comm02] at e43
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e43
  ext i j
  fin_cases i <;> fin_cases j
  · change N 1 1 0 0 = (-1 : ℂ) * N 0 0 0 0 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e0 + ((-1/2 : ℂ) * I) * e1 + ((-1 : ℂ) * I) * e2 + (-1 : ℂ) * e3 + ((1/2 : ℂ) * I) * e4 + ((1/2 : ℂ) * I) * e5 + ((-1/2 : ℂ) * I) * e6 + ((-1/2 : ℂ) * I) * e7 + ((-1/2 : ℂ) * I) * e8
  · change N 1 1 0 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e9 + ((-1 : ℂ) * I) * e10 + ((1/2 : ℂ) * I) * e11 + ((-1/2 : ℂ) * I) * e12 + ((-1 : ℂ) * I) * e13 + ((1/2 : ℂ) * I) * e14 + ((-1/2 : ℂ) * I) * e15
  · change N 1 1 0 2 = (-1 : ℂ) * N 0 0 0 2 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e16 + ((-1/2 : ℂ) * I) * e17 + ((1/2 : ℂ) * I) * e18 + ((1/2 : ℂ) * I) * e19 + ((-1 : ℂ) * I) * e20 + ((-1/2 : ℂ) * I) * e21 + ((-1/2 : ℂ) * I) * e22 + ((-1 : ℂ) * I) * e23 + ((-1/2 : ℂ) * I) * e24
  · change N 1 1 0 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e25 + ((-1 : ℂ) * I) * e26 + ((1/2 : ℂ) * I) * e27 + ((-1/2 : ℂ) * I) * e28 + ((-1 : ℂ) * I) * e29 + ((1/2 : ℂ) * I) * e30 + ((-1/2 : ℂ) * I) * e31
  · change N 1 1 1 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((2 : ℂ) * I) * e32 + ((-1 : ℂ) * I) * e9 + (2 : ℂ) * e33 + ((-1 : ℂ) * I) * e10 + ((1/2 : ℂ) * I) * e11 + ((-1/2 : ℂ) * I) * e12 + ((-1 : ℂ) * I) * e13 + ((1/2 : ℂ) * I) * e14 + ((-1/2 : ℂ) * I) * e15
  · change N 1 1 1 1 = (-1 : ℂ) * N 0 0 0 0 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-2 : ℂ) * I) * e34 + (-2 : ℂ) * e35 + ((-1 : ℂ) * I) * e0 + ((-1/2 : ℂ) * I) * e1 + ((-1 : ℂ) * I) * e2 + (-1 : ℂ) * e3 + ((1/2 : ℂ) * I) * e4 + ((1/2 : ℂ) * I) * e5 + ((-1/2 : ℂ) * I) * e6 + ((-1/2 : ℂ) * I) * e7 + ((-1/2 : ℂ) * I) * e8
  · change N 1 1 1 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (2 : ℂ) * e36 + ((2 : ℂ) * I) * e37 + ((-1 : ℂ) * I) * e25 + ((-1 : ℂ) * I) * e26 + ((1/2 : ℂ) * I) * e27 + ((-1/2 : ℂ) * I) * e28 + ((-1 : ℂ) * I) * e29 + ((1/2 : ℂ) * I) * e30 + ((-1/2 : ℂ) * I) * e31
  · change N 1 1 1 3 = (-1 : ℂ) * N 0 0 0 2 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e38 + ((-2 : ℂ) * I) * e39 + (-1 : ℂ) * e16 + ((-1/2 : ℂ) * I) * e17 + ((1/2 : ℂ) * I) * e18 + ((1/2 : ℂ) * I) * e19 + ((-1 : ℂ) * I) * e20 + ((-1/2 : ℂ) * I) * e21 + ((-1/2 : ℂ) * I) * e22 + ((-1 : ℂ) * I) * e23 + ((-1/2 : ℂ) * I) * e24
  · change N 1 1 2 0 = (-1 : ℂ) * N 0 0 0 2 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e38 + (-1 : ℂ) * e16 + ((-1/2 : ℂ) * I) * e17 + ((1/2 : ℂ) * I) * e18 + ((1/2 : ℂ) * I) * e19 + ((-1 : ℂ) * I) * e20 + ((-1/2 : ℂ) * I) * e21 + ((-1/2 : ℂ) * I) * e22 + ((-1 : ℂ) * I) * e23 + ((-1/2 : ℂ) * I) * e24
  · change N 1 1 2 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e36 + ((1 : ℂ) * I) * e25 + ((1 : ℂ) * I) * e26 + ((-1/2 : ℂ) * I) * e27 + ((1/2 : ℂ) * I) * e28 + ((1 : ℂ) * I) * e29 + ((-1/2 : ℂ) * I) * e30 + ((1/2 : ℂ) * I) * e31
  · change N 1 1 2 2 = (-1 : ℂ) * N 0 0 0 0 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e35 + ((-1 : ℂ) * I) * e0 + ((-1/2 : ℂ) * I) * e1 + ((-1 : ℂ) * I) * e2 + (-1 : ℂ) * e3 + ((1/2 : ℂ) * I) * e4 + ((1/2 : ℂ) * I) * e5 + ((-1/2 : ℂ) * I) * e6 + ((-1/2 : ℂ) * I) * e7 + ((-1/2 : ℂ) * I) * e8
  · change N 1 1 2 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e9 + (-2 : ℂ) * e33 + ((1 : ℂ) * I) * e10 + ((-1/2 : ℂ) * I) * e11 + ((1/2 : ℂ) * I) * e12 + ((1 : ℂ) * I) * e13 + ((-1/2 : ℂ) * I) * e14 + ((1/2 : ℂ) * I) * e15
  · change N 1 1 3 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-2 : ℂ) * I) * e40 + ((1 : ℂ) * I) * e25 + ((1 : ℂ) * I) * e26 + ((-1/2 : ℂ) * I) * e27 + ((1/2 : ℂ) * I) * e28 + ((1 : ℂ) * I) * e29 + ((-1/2 : ℂ) * I) * e30 + ((1/2 : ℂ) * I) * e31
  · change N 1 1 3 1 = (-1 : ℂ) * N 0 0 0 2 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-2 : ℂ) * I) * e41 + (-1 : ℂ) * e16 + ((-1/2 : ℂ) * I) * e17 + ((1/2 : ℂ) * I) * e18 + ((1/2 : ℂ) * I) * e19 + ((-1 : ℂ) * I) * e20 + ((-1/2 : ℂ) * I) * e21 + ((-1/2 : ℂ) * I) * e22 + ((-1 : ℂ) * I) * e23 + ((-1/2 : ℂ) * I) * e24
  · change N 1 1 3 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-2 : ℂ) * I) * e42 + ((1 : ℂ) * I) * e9 + ((1 : ℂ) * I) * e10 + ((-1/2 : ℂ) * I) * e11 + ((1/2 : ℂ) * I) * e12 + ((1 : ℂ) * I) * e13 + ((-1/2 : ℂ) * I) * e14 + ((1/2 : ℂ) * I) * e15
  · change N 1 1 3 3 = (-1 : ℂ) * N 0 0 0 0 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-2 : ℂ) * I) * e43 + ((-1 : ℂ) * I) * e0 + ((-1/2 : ℂ) * I) * e1 + ((-1 : ℂ) * I) * e2 + (-1 : ℂ) * e3 + ((1/2 : ℂ) * I) * e4 + ((1/2 : ℂ) * I) * e5 + ((-1/2 : ℂ) * I) * e6 + ((-1/2 : ℂ) * I) * e7 + ((-1/2 : ℂ) * I) * e8

theorem tensor12 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 1 2
      = !![((-1 : ℂ) * I) * N 0 1 0 3, 0, ((-1 : ℂ) * I) * N 0 1 0 1, 0;
        0, ((1 : ℂ) * I) * N 0 1 0 3, 0, ((1 : ℂ) * I) * N 0 1 0 1;
        ((-1 : ℂ) * I) * N 0 1 0 1, 0, ((-1 : ℂ) * I) * N 0 1 0 3, 0;
        0, ((1 : ℂ) * I) * N 0 1 0 1, 0, ((1 : ℂ) * I) * N 0 1 0 3] := by
  have e0 := congrFun (congrFun (h 0 1 (by decide) 0 2) 1) 1
  rw [comm01] at e0
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e0
  have e1 := congrFun (congrFun (h 1 3 (by decide) 0 2) 0) 2
  rw [comm13] at e1
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e1
  have e2 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 0
  rw [comm01] at e2
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e2
  have e3 := congrFun (congrFun (h 1 3 (by decide) 0 2) 2) 0
  rw [comm13] at e3
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e3
  have e4 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 3
  rw [comm03] at e4
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e4
  have e5 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 3
  rw [comm12] at e5
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e5
  have e6 := congrFun (congrFun (h 0 1 (by decide) 1 2) 0) 3
  rw [comm01] at e6
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e6
  have e7 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 1
  rw [comm01] at e7
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e7
  have e8 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 2
  rw [comm12] at e8
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e8
  have e9 := congrFun (congrFun (h 1 2 (by decide) 0 1) 3) 1
  rw [comm12] at e9
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e9
  have e10 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 1
  rw [comm12] at e10
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e10
  have e11 := congrFun (congrFun (h 0 1 (by decide) 0 2) 1) 3
  rw [comm01] at e11
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e11
  have e12 := congrFun (congrFun (h 1 3 (by decide) 0 2) 0) 0
  rw [comm13] at e12
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e12
  have e13 := congrFun (congrFun (h 0 1 (by decide) 1 2) 0) 1
  rw [comm01] at e13
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e13
  have e14 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 2
  rw [comm01] at e14
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e14
  have e15 := congrFun (congrFun (h 1 3 (by decide) 0 2) 2) 2
  rw [comm13] at e15
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e15
  have e16 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 1
  rw [comm03] at e16
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e16
  have e17 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 3
  rw [comm01] at e17
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e17
  have e18 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 0
  rw [comm12] at e18
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e18
  have e19 := congrFun (congrFun (h 1 2 (by decide) 0 1) 3) 3
  rw [comm12] at e19
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e19
  have e20 := congrFun (congrFun (h 0 1 (by decide) 0 2) 1) 0
  rw [comm01] at e20
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e20
  have e21 := congrFun (congrFun (h 1 2 (by decide) 0 1) 1) 3
  rw [comm12] at e21
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e21
  have e22 := congrFun (congrFun (h 1 2 (by decide) 0 1) 2) 0
  rw [comm12] at e22
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e22
  have e23 := congrFun (congrFun (h 0 1 (by decide) 0 2) 1) 2
  rw [comm01] at e23
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e23
  have e24 := congrFun (congrFun (h 1 2 (by decide) 0 1) 1) 1
  rw [comm12] at e24
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e24
  have e25 := congrFun (congrFun (h 1 2 (by decide) 0 1) 2) 2
  rw [comm12] at e25
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e25
  have e26 := congrFun (congrFun (h 0 3 (by decide) 1 2) 0) 0
  rw [comm03] at e26
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e26
  have e27 := congrFun (congrFun (h 0 3 (by decide) 1 2) 0) 1
  rw [comm03] at e27
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e27
  have e28 := congrFun (congrFun (h 0 3 (by decide) 1 2) 0) 2
  rw [comm03] at e28
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e28
  have e29 := congrFun (congrFun (h 0 3 (by decide) 1 2) 0) 3
  rw [comm03] at e29
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e29
  have e30 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 0
  rw [comm03] at e30
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e30
  have e31 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 2
  rw [comm03] at e31
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e31
  ext i j
  fin_cases i <;> fin_cases j
  · change N 1 2 0 0 = ((-1 : ℂ) * I) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1/2 : ℂ) * e0 + (-1/2 : ℂ) * e1 + (-1/2 : ℂ) * e2 + (1/2 : ℂ) * e3 + (1 : ℂ) * e4 + (1 : ℂ) * e5 + (1 : ℂ) * e6
  · change N 1 2 0 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e7 + (1/2 : ℂ) * e8 + (-1/2 : ℂ) * e9
  · change N 1 2 0 2 = ((-1 : ℂ) * I) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e10 + (-1/2 : ℂ) * e11 + (-1/2 : ℂ) * e12 + (1 : ℂ) * e13 + (-1/2 : ℂ) * e14 + (1/2 : ℂ) * e15 + (1 : ℂ) * e16
  · change N 1 2 0 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e17 + (1/2 : ℂ) * e18 + (-1/2 : ℂ) * e19
  · change N 1 2 1 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e20 + (1/2 : ℂ) * e21 + (-1/2 : ℂ) * e22
  · change N 1 2 1 1 = ((1 : ℂ) * I) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e4 + (-1 : ℂ) * e5 + (-1 : ℂ) * e6 + (-1/2 : ℂ) * e0 + (-1/2 : ℂ) * e1 + (-1/2 : ℂ) * e2 + (1/2 : ℂ) * e3
  · change N 1 2 1 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e23 + (1/2 : ℂ) * e24 + (-1/2 : ℂ) * e25
  · change N 1 2 1 3 = ((1 : ℂ) * I) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1/2 : ℂ) * e11 + (-1/2 : ℂ) * e12 + (-1/2 : ℂ) * e14 + (1/2 : ℂ) * e15 + (-1 : ℂ) * e10 + (-1 : ℂ) * e13 + (-1 : ℂ) * e16
  · change N 1 2 2 0 = ((-1 : ℂ) * I) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e26 + (1 : ℂ) * e10 + (-1/2 : ℂ) * e11 + (-1/2 : ℂ) * e12 + (1 : ℂ) * e13 + (-1/2 : ℂ) * e14 + (1/2 : ℂ) * e15 + (1 : ℂ) * e16
  · change N 1 2 2 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e27 + (1 : ℂ) * e17 + (-1/2 : ℂ) * e18 + (1/2 : ℂ) * e19
  · change N 1 2 2 2 = ((-1 : ℂ) * I) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1/2 : ℂ) * e0 + (-1/2 : ℂ) * e1 + (-1/2 : ℂ) * e2 + (1/2 : ℂ) * e3 + (-2 : ℂ) * e28 + (1 : ℂ) * e4 + (1 : ℂ) * e5 + (1 : ℂ) * e6
  · change N 1 2 2 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e7 + (-1/2 : ℂ) * e8 + (1/2 : ℂ) * e9 + (-2 : ℂ) * e29
  · change N 1 2 3 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (2 : ℂ) * e30 + (1 : ℂ) * e23 + (-1/2 : ℂ) * e24 + (1/2 : ℂ) * e25
  · change N 1 2 3 1 = ((1 : ℂ) * I) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e16 + (-1/2 : ℂ) * e11 + (-1/2 : ℂ) * e12 + (-1/2 : ℂ) * e14 + (1/2 : ℂ) * e15 + (-1 : ℂ) * e10 + (-1 : ℂ) * e13
  · change N 1 2 3 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e20 + (-1/2 : ℂ) * e21 + (1/2 : ℂ) * e22 + (2 : ℂ) * e31
  · change N 1 2 3 3 = ((1 : ℂ) * I) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e5 + (-1 : ℂ) * e6 + (-1/2 : ℂ) * e0 + (-1/2 : ℂ) * e1 + (-1/2 : ℂ) * e2 + (1/2 : ℂ) * e3 + (1 : ℂ) * e4

theorem tensor13 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 1 3
      = !![0, (1 : ℂ) * N 0 1 0 3, 0, (1 : ℂ) * N 0 1 0 1;
        (-1 : ℂ) * N 0 1 0 3, 0, (-1 : ℂ) * N 0 1 0 1, 0;
        0, (1 : ℂ) * N 0 1 0 1, 0, (1 : ℂ) * N 0 1 0 3;
        (-1 : ℂ) * N 0 1 0 1, 0, (-1 : ℂ) * N 0 1 0 3, 0] := by
  have e0 := congrFun (congrFun (h 1 2 (by decide) 2 3) 0) 0
  rw [comm12] at e0
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e0
  have e1 := congrFun (congrFun (h 0 3 (by decide) 1 0) 0) 1
  rw [comm03] at e1
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e1
  have e2 := congrFun (congrFun (h 1 2 (by decide) 1 0) 0) 3
  rw [comm12] at e2
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e2
  have e3 := congrFun (congrFun (h 1 2 (by decide) 1 1) 0) 0
  rw [comm12] at e3
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e3
  have e4 := congrFun (congrFun (h 0 1 (by decide) 0 2) 1) 1
  rw [comm01] at e4
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e4
  have e5 := congrFun (congrFun (h 1 3 (by decide) 0 2) 0) 2
  rw [comm13] at e5
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e5
  have e6 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 0
  rw [comm01] at e6
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e6
  have e7 := congrFun (congrFun (h 1 3 (by decide) 0 2) 2) 0
  rw [comm13] at e7
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e7
  have e8 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 3
  rw [comm03] at e8
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e8
  have e9 := congrFun (congrFun (h 1 2 (by decide) 1 0) 2) 1
  rw [comm12] at e9
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e9
  have e10 := congrFun (congrFun (h 0 1 (by decide) 2 0) 0) 0
  rw [comm01] at e10
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e10
  have e11 := congrFun (congrFun (h 1 3 (by decide) 2 0) 2) 0
  rw [comm13] at e11
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e11
  have e12 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 3
  rw [comm12] at e12
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e12
  have e13 := congrFun (congrFun (h 0 1 (by decide) 1 2) 0) 3
  rw [comm01] at e13
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e13
  have e14 := congrFun (congrFun (h 1 2 (by decide) 2 3) 0) 2
  rw [comm12] at e14
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e14
  have e15 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 1
  rw [comm12] at e15
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e15
  have e16 := congrFun (congrFun (h 0 1 (by decide) 0 2) 1) 3
  rw [comm01] at e16
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e16
  have e17 := congrFun (congrFun (h 1 3 (by decide) 0 2) 0) 0
  rw [comm13] at e17
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e17
  have e18 := congrFun (congrFun (h 0 1 (by decide) 1 2) 0) 1
  rw [comm01] at e18
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e18
  have e19 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 2
  rw [comm01] at e19
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e19
  have e20 := congrFun (congrFun (h 1 3 (by decide) 0 2) 2) 2
  rw [comm13] at e20
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e20
  have e21 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 1
  rw [comm03] at e21
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e21
  have e22 := congrFun (congrFun (h 0 3 (by decide) 1 0) 0) 3
  rw [comm03] at e22
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e22
  have e23 := congrFun (congrFun (h 1 2 (by decide) 1 0) 0) 1
  rw [comm12] at e23
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e23
  have e24 := congrFun (congrFun (h 1 2 (by decide) 1 1) 0) 2
  rw [comm12] at e24
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e24
  have e25 := congrFun (congrFun (h 1 2 (by decide) 1 0) 2) 3
  rw [comm12] at e25
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e25
  have e26 := congrFun (congrFun (h 0 1 (by decide) 2 0) 0) 2
  rw [comm01] at e26
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e26
  have e27 := congrFun (congrFun (h 1 3 (by decide) 2 0) 2) 2
  rw [comm13] at e27
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e27
  have e28 := congrFun (congrFun (h 0 3 (by decide) 1 0) 1) 0
  rw [comm03] at e28
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e28
  have e29 := congrFun (congrFun (h 1 2 (by decide) 1 0) 1) 2
  rw [comm12] at e29
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e29
  have e30 := congrFun (congrFun (h 1 3 (by decide) 2 0) 0) 2
  rw [comm13] at e30
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e30
  have e31 := congrFun (congrFun (h 1 2 (by decide) 1 0) 3) 0
  rw [comm12] at e31
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e31
  have e32 := congrFun (congrFun (h 1 2 (by decide) 2 3) 1) 1
  rw [comm12] at e32
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e32
  have e33 := congrFun (congrFun (h 0 3 (by decide) 1 0) 1) 2
  rw [comm03] at e33
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e33
  have e34 := congrFun (congrFun (h 1 2 (by decide) 1 0) 1) 0
  rw [comm12] at e34
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e34
  have e35 := congrFun (congrFun (h 1 3 (by decide) 2 0) 0) 0
  rw [comm13] at e35
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e35
  have e36 := congrFun (congrFun (h 1 2 (by decide) 1 0) 3) 2
  rw [comm12] at e36
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e36
  have e37 := congrFun (congrFun (h 1 2 (by decide) 2 3) 1) 3
  rw [comm12] at e37
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e37
  have e38 := congrFun (congrFun (h 1 2 (by decide) 2 3) 2) 0
  rw [comm12] at e38
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e38
  have e39 := congrFun (congrFun (h 0 2 (by decide) 1 3) 1) 1
  rw [comm02] at e39
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e39
  have e40 := congrFun (congrFun (h 1 2 (by decide) 2 3) 2) 2
  rw [comm12] at e40
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e40
  have e41 := congrFun (congrFun (h 0 2 (by decide) 1 3) 1) 3
  rw [comm02] at e41
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e41
  have e42 := congrFun (congrFun (h 0 2 (by decide) 1 3) 0) 0
  rw [comm02] at e42
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e42
  have e43 := congrFun (congrFun (h 1 2 (by decide) 2 3) 3) 1
  rw [comm12] at e43
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e43
  have e44 := congrFun (congrFun (h 0 2 (by decide) 1 3) 0) 2
  rw [comm02] at e44
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e44
  have e45 := congrFun (congrFun (h 1 2 (by decide) 2 3) 3) 3
  rw [comm12] at e45
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e45
  ext i j
  fin_cases i <;> fin_cases j
  · change N 1 3 0 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e0
  · change N 1 3 0 1 = (1 : ℂ) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e1 + ((1/2 : ℂ) * I) * e2 + ((-1 : ℂ) * I) * e3 + ((-1/2 : ℂ) * I) * e4 + ((-1/2 : ℂ) * I) * e5 + ((-1/2 : ℂ) * I) * e6 + ((1/2 : ℂ) * I) * e7 + ((1 : ℂ) * I) * e8 + ((1/2 : ℂ) * I) * e9 + ((-1 : ℂ) * I) * e10 + ((1 : ℂ) * I) * e11 + ((1 : ℂ) * I) * e12 + ((1 : ℂ) * I) * e13
  · change N 1 3 0 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e14
  · change N 1 3 0 3 = (1 : ℂ) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e15 + ((-1/2 : ℂ) * I) * e16 + ((-1/2 : ℂ) * I) * e17 + ((1 : ℂ) * I) * e18 + ((-1/2 : ℂ) * I) * e19 + ((1/2 : ℂ) * I) * e20 + ((1 : ℂ) * I) * e21 + (-1 : ℂ) * e22 + ((1/2 : ℂ) * I) * e23 + ((-1 : ℂ) * I) * e24 + ((1/2 : ℂ) * I) * e25 + ((-1 : ℂ) * I) * e26 + ((1 : ℂ) * I) * e27
  · change N 1 3 1 0 = (-1 : ℂ) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e28 + ((1/2 : ℂ) * I) * e29 + ((1 : ℂ) * I) * e30 + ((1 : ℂ) * I) * e3 + ((1/2 : ℂ) * I) * e4 + ((1/2 : ℂ) * I) * e5 + ((1/2 : ℂ) * I) * e6 + ((-1/2 : ℂ) * I) * e7 + ((-1 : ℂ) * I) * e8 + ((1/2 : ℂ) * I) * e31 + ((1 : ℂ) * I) * e10 + ((-1 : ℂ) * I) * e12 + ((-1 : ℂ) * I) * e13
  · change N 1 3 1 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e32
  · change N 1 3 1 2 = (-1 : ℂ) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e33 + ((1/2 : ℂ) * I) * e34 + ((1 : ℂ) * I) * e35 + ((1/2 : ℂ) * I) * e36 + ((-1 : ℂ) * I) * e15 + ((1/2 : ℂ) * I) * e16 + ((1/2 : ℂ) * I) * e17 + ((-1 : ℂ) * I) * e18 + ((1/2 : ℂ) * I) * e19 + ((-1/2 : ℂ) * I) * e20 + ((-1 : ℂ) * I) * e21 + ((1 : ℂ) * I) * e24 + ((1 : ℂ) * I) * e26
  · change N 1 3 1 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e37
  · change N 1 3 2 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e38
  · change N 1 3 2 1 = (1 : ℂ) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((2 : ℂ) * I) * e39 + (1 : ℂ) * e33 + ((-1/2 : ℂ) * I) * e34 + ((-1 : ℂ) * I) * e35 + ((-1/2 : ℂ) * I) * e36 + ((1 : ℂ) * I) * e15 + ((-1/2 : ℂ) * I) * e16 + ((-1/2 : ℂ) * I) * e17 + ((1 : ℂ) * I) * e18 + ((-1/2 : ℂ) * I) * e19 + ((1/2 : ℂ) * I) * e20 + ((1 : ℂ) * I) * e21 + ((-1 : ℂ) * I) * e24 + ((-1 : ℂ) * I) * e26
  · change N 1 3 2 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e40
  · change N 1 3 2 3 = (1 : ℂ) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((2 : ℂ) * I) * e41 + (1 : ℂ) * e28 + ((-1/2 : ℂ) * I) * e29 + ((-1 : ℂ) * I) * e30 + ((-1 : ℂ) * I) * e3 + ((-1/2 : ℂ) * I) * e4 + ((-1/2 : ℂ) * I) * e5 + ((-1/2 : ℂ) * I) * e6 + ((1/2 : ℂ) * I) * e7 + ((1 : ℂ) * I) * e8 + ((-1/2 : ℂ) * I) * e31 + ((-1 : ℂ) * I) * e10 + ((1 : ℂ) * I) * e12 + ((1 : ℂ) * I) * e13
  · change N 1 3 3 0 = (-1 : ℂ) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-2 : ℂ) * I) * e42 + ((-1 : ℂ) * I) * e15 + ((1/2 : ℂ) * I) * e16 + ((1/2 : ℂ) * I) * e17 + ((-1 : ℂ) * I) * e18 + ((1/2 : ℂ) * I) * e19 + ((-1/2 : ℂ) * I) * e20 + ((-1 : ℂ) * I) * e21 + (1 : ℂ) * e22 + ((-1/2 : ℂ) * I) * e23 + ((1 : ℂ) * I) * e24 + ((-1/2 : ℂ) * I) * e25 + ((1 : ℂ) * I) * e26 + ((-1 : ℂ) * I) * e27
  · change N 1 3 3 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e43
  · change N 1 3 3 2 = (-1 : ℂ) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-2 : ℂ) * I) * e44 + (1 : ℂ) * e1 + ((-1/2 : ℂ) * I) * e2 + ((1 : ℂ) * I) * e3 + ((1/2 : ℂ) * I) * e4 + ((1/2 : ℂ) * I) * e5 + ((1/2 : ℂ) * I) * e6 + ((-1/2 : ℂ) * I) * e7 + ((-1 : ℂ) * I) * e8 + ((-1/2 : ℂ) * I) * e9 + ((1 : ℂ) * I) * e10 + ((-1 : ℂ) * I) * e11 + ((-1 : ℂ) * I) * e12 + ((-1 : ℂ) * I) * e13
  · change N 1 3 3 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e45

theorem tensor20 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 2 0
      = !![0, ((1 : ℂ) * I) * N 0 1 0 1, 0, ((1 : ℂ) * I) * N 0 1 0 3;
        ((-1 : ℂ) * I) * N 0 1 0 1, 0, ((-1 : ℂ) * I) * N 0 1 0 3, 0;
        0, ((1 : ℂ) * I) * N 0 1 0 3, 0, ((1 : ℂ) * I) * N 0 1 0 1;
        ((-1 : ℂ) * I) * N 0 1 0 3, 0, ((-1 : ℂ) * I) * N 0 1 0 1, 0] := by
  have e0 := congrFun (congrFun (h 1 2 (by decide) 1 0) 0) 0
  rw [comm12] at e0
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e0
  have e1 := congrFun (congrFun (h 1 2 (by decide) 1 1) 0) 2
  rw [comm12] at e1
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e1
  have e2 := congrFun (congrFun (h 0 1 (by decide) 2 1) 0) 1
  rw [comm01] at e2
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e2
  have e3 := congrFun (congrFun (h 0 3 (by decide) 2 1) 1) 1
  rw [comm03] at e3
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e3
  have e4 := congrFun (congrFun (h 1 2 (by decide) 1 1) 1) 3
  rw [comm12] at e4
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e4
  have e5 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 1
  rw [comm12] at e5
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e5
  have e6 := congrFun (congrFun (h 0 1 (by decide) 1 2) 0) 1
  rw [comm01] at e6
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e6
  have e7 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 1
  rw [comm03] at e7
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e7
  have e8 := congrFun (congrFun (h 1 2 (by decide) 1 0) 0) 2
  rw [comm12] at e8
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e8
  have e9 := congrFun (congrFun (h 0 1 (by decide) 2 1) 0) 3
  rw [comm01] at e9
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e9
  have e10 := congrFun (congrFun (h 1 2 (by decide) 1 1) 0) 0
  rw [comm12] at e10
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e10
  have e11 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 3
  rw [comm03] at e11
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e11
  have e12 := congrFun (congrFun (h 1 2 (by decide) 1 1) 1) 1
  rw [comm12] at e12
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e12
  have e13 := congrFun (congrFun (h 0 3 (by decide) 2 1) 1) 3
  rw [comm03] at e13
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e13
  have e14 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 3
  rw [comm12] at e14
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e14
  have e15 := congrFun (congrFun (h 0 1 (by decide) 1 2) 0) 3
  rw [comm01] at e15
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e15
  have e16 := congrFun (congrFun (h 1 3 (by decide) 2 0) 0) 0
  rw [comm13] at e16
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e16
  have e17 := congrFun (congrFun (h 1 2 (by decide) 1 0) 1) 1
  rw [comm12] at e17
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e17
  have e18 := congrFun (congrFun (h 1 3 (by decide) 2 0) 0) 2
  rw [comm13] at e18
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e18
  have e19 := congrFun (congrFun (h 1 2 (by decide) 1 0) 1) 3
  rw [comm12] at e19
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e19
  have e20 := congrFun (congrFun (h 1 2 (by decide) 1 0) 2) 0
  rw [comm12] at e20
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e20
  have e21 := congrFun (congrFun (h 0 1 (by decide) 2 0) 0) 0
  rw [comm01] at e21
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e21
  have e22 := congrFun (congrFun (h 1 3 (by decide) 2 0) 2) 0
  rw [comm13] at e22
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e22
  have e23 := congrFun (congrFun (h 0 1 (by decide) 0 2) 1) 1
  rw [comm01] at e23
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e23
  have e24 := congrFun (congrFun (h 1 3 (by decide) 0 2) 0) 2
  rw [comm13] at e24
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e24
  have e25 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 0
  rw [comm01] at e25
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e25
  have e26 := congrFun (congrFun (h 1 3 (by decide) 0 2) 2) 0
  rw [comm13] at e26
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e26
  have e27 := congrFun (congrFun (h 1 2 (by decide) 1 0) 2) 2
  rw [comm12] at e27
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e27
  have e28 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 2
  rw [comm01] at e28
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e28
  have e29 := congrFun (congrFun (h 1 3 (by decide) 0 2) 2) 2
  rw [comm13] at e29
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e29
  have e30 := congrFun (congrFun (h 0 1 (by decide) 2 0) 0) 2
  rw [comm01] at e30
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e30
  have e31 := congrFun (congrFun (h 1 3 (by decide) 2 0) 2) 2
  rw [comm13] at e31
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e31
  have e32 := congrFun (congrFun (h 0 1 (by decide) 0 2) 1) 3
  rw [comm01] at e32
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e32
  have e33 := congrFun (congrFun (h 1 3 (by decide) 0 2) 0) 0
  rw [comm13] at e33
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e33
  have e34 := congrFun (congrFun (h 1 2 (by decide) 1 0) 3) 1
  rw [comm12] at e34
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e34
  have e35 := congrFun (congrFun (h 1 2 (by decide) 1 0) 3) 3
  rw [comm12] at e35
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e35
  ext i j
  fin_cases i <;> fin_cases j
  · change N 2 0 0 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e0
  · change N 2 0 0 1 = ((1 : ℂ) * I) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1/2 : ℂ) * e1 + (-1 : ℂ) * e2 + (-1 : ℂ) * e3 + (-1/2 : ℂ) * e4 + (-1 : ℂ) * e5 + (-1 : ℂ) * e6 + (-1 : ℂ) * e7
  · change N 2 0 0 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e8
  · change N 2 0 0 3 = ((1 : ℂ) * I) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e9 + (1/2 : ℂ) * e10 + (-1 : ℂ) * e11 + (-1/2 : ℂ) * e12 + (-1 : ℂ) * e13 + (-1 : ℂ) * e14 + (-1 : ℂ) * e15
  · change N 2 0 1 0 = ((-1 : ℂ) * I) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e16 + (-1/2 : ℂ) * e1 + (1 : ℂ) * e2 + (1 : ℂ) * e3 + (1/2 : ℂ) * e4 + (1 : ℂ) * e5 + (1 : ℂ) * e6 + (1 : ℂ) * e7
  · change N 2 0 1 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e17
  · change N 2 0 1 2 = ((-1 : ℂ) * I) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e18 + (1 : ℂ) * e9 + (-1/2 : ℂ) * e10 + (1 : ℂ) * e11 + (1/2 : ℂ) * e12 + (1 : ℂ) * e13 + (1 : ℂ) * e14 + (1 : ℂ) * e15
  · change N 2 0 1 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e19
  · change N 2 0 2 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e20
  · change N 2 0 2 1 = ((1 : ℂ) * I) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (2 : ℂ) * e21 + (-2 : ℂ) * e22 + (3/2 : ℂ) * e10 + (1 : ℂ) * e23 + (1 : ℂ) * e24 + (1 : ℂ) * e25 + (-1 : ℂ) * e26 + (-1 : ℂ) * e11 + (1 : ℂ) * e9 + (1/2 : ℂ) * e12 + (1 : ℂ) * e13 + (-1 : ℂ) * e14 + (-1 : ℂ) * e15
  · change N 2 0 2 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e27
  · change N 2 0 2 3 = ((1 : ℂ) * I) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e2 + (3/2 : ℂ) * e1 + (1 : ℂ) * e28 + (-1 : ℂ) * e29 + (1 : ℂ) * e3 + (1/2 : ℂ) * e4 + (2 : ℂ) * e30 + (-2 : ℂ) * e31 + (1 : ℂ) * e32 + (1 : ℂ) * e33 + (-1 : ℂ) * e5 + (-1 : ℂ) * e6 + (-1 : ℂ) * e7
  · change N 2 0 3 0 = ((-1 : ℂ) * I) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e21 + (-3/2 : ℂ) * e10 + (-1 : ℂ) * e23 + (-1 : ℂ) * e24 + (-1 : ℂ) * e25 + (1 : ℂ) * e26 + (1 : ℂ) * e11 + (-1 : ℂ) * e9 + (-1/2 : ℂ) * e12 + (-1 : ℂ) * e13 + (1 : ℂ) * e14 + (1 : ℂ) * e15
  · change N 2 0 3 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e34
  · change N 2 0 3 2 = ((-1 : ℂ) * I) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e2 + (-3/2 : ℂ) * e1 + (-1 : ℂ) * e28 + (1 : ℂ) * e29 + (-1 : ℂ) * e3 + (-1/2 : ℂ) * e4 + (-2 : ℂ) * e30 + (-1 : ℂ) * e32 + (-1 : ℂ) * e33 + (1 : ℂ) * e5 + (1 : ℂ) * e6 + (1 : ℂ) * e7
  · change N 2 0 3 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e35

theorem tensor21 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 2 1
      = !![((1 : ℂ) * I) * N 0 1 0 3, 0, ((1 : ℂ) * I) * N 0 1 0 1, 0;
        0, ((-1 : ℂ) * I) * N 0 1 0 3, 0, ((-1 : ℂ) * I) * N 0 1 0 1;
        ((1 : ℂ) * I) * N 0 1 0 1, 0, ((1 : ℂ) * I) * N 0 1 0 3, 0;
        0, ((-1 : ℂ) * I) * N 0 1 0 1, 0, ((-1 : ℂ) * I) * N 0 1 0 3] := by
  have e0 := congrFun (congrFun (h 1 2 (by decide) 1 1) 0) 0
  rw [comm12] at e0
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e0
  have e1 := congrFun (congrFun (h 0 1 (by decide) 0 2) 1) 1
  rw [comm01] at e1
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e1
  have e2 := congrFun (congrFun (h 1 3 (by decide) 0 2) 0) 2
  rw [comm13] at e2
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e2
  have e3 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 0
  rw [comm01] at e3
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e3
  have e4 := congrFun (congrFun (h 1 3 (by decide) 0 2) 2) 0
  rw [comm13] at e4
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e4
  have e5 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 3
  rw [comm03] at e5
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e5
  have e6 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 3
  rw [comm12] at e6
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e6
  have e7 := congrFun (congrFun (h 0 1 (by decide) 1 2) 0) 3
  rw [comm01] at e7
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e7
  have e8 := congrFun (congrFun (h 0 1 (by decide) 2 0) 0) 1
  rw [comm01] at e8
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e8
  have e9 := congrFun (congrFun (h 1 2 (by decide) 1 0) 0) 2
  rw [comm12] at e9
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e9
  have e10 := congrFun (congrFun (h 1 2 (by decide) 1 0) 3) 1
  rw [comm12] at e10
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e10
  have e11 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 1
  rw [comm12] at e11
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e11
  have e12 := congrFun (congrFun (h 0 1 (by decide) 0 2) 1) 3
  rw [comm01] at e12
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e12
  have e13 := congrFun (congrFun (h 1 3 (by decide) 0 2) 0) 0
  rw [comm13] at e13
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e13
  have e14 := congrFun (congrFun (h 0 1 (by decide) 1 2) 0) 1
  rw [comm01] at e14
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e14
  have e15 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 2
  rw [comm01] at e15
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e15
  have e16 := congrFun (congrFun (h 1 3 (by decide) 0 2) 2) 2
  rw [comm13] at e16
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e16
  have e17 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 1
  rw [comm03] at e17
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e17
  have e18 := congrFun (congrFun (h 1 2 (by decide) 1 1) 0) 2
  rw [comm12] at e18
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e18
  have e19 := congrFun (congrFun (h 0 1 (by decide) 2 0) 0) 3
  rw [comm01] at e19
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e19
  have e20 := congrFun (congrFun (h 1 2 (by decide) 1 0) 0) 0
  rw [comm12] at e20
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e20
  have e21 := congrFun (congrFun (h 1 2 (by decide) 1 0) 3) 3
  rw [comm12] at e21
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e21
  have e22 := congrFun (congrFun (h 0 1 (by decide) 2 0) 1) 0
  rw [comm01] at e22
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e22
  have e23 := congrFun (congrFun (h 1 2 (by decide) 1 0) 1) 3
  rw [comm12] at e23
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e23
  have e24 := congrFun (congrFun (h 1 2 (by decide) 1 0) 2) 0
  rw [comm12] at e24
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e24
  have e25 := congrFun (congrFun (h 1 2 (by decide) 1 1) 1) 1
  rw [comm12] at e25
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e25
  have e26 := congrFun (congrFun (h 0 1 (by decide) 2 0) 1) 2
  rw [comm01] at e26
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e26
  have e27 := congrFun (congrFun (h 1 2 (by decide) 1 0) 1) 1
  rw [comm12] at e27
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e27
  have e28 := congrFun (congrFun (h 1 2 (by decide) 1 0) 2) 2
  rw [comm12] at e28
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e28
  have e29 := congrFun (congrFun (h 1 2 (by decide) 1 1) 1) 3
  rw [comm12] at e29
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e29
  have e30 := congrFun (congrFun (h 0 3 (by decide) 2 1) 0) 0
  rw [comm03] at e30
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e30
  have e31 := congrFun (congrFun (h 0 3 (by decide) 2 1) 0) 1
  rw [comm03] at e31
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e31
  have e32 := congrFun (congrFun (h 0 3 (by decide) 2 1) 0) 2
  rw [comm03] at e32
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e32
  have e33 := congrFun (congrFun (h 0 3 (by decide) 2 1) 0) 3
  rw [comm03] at e33
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e33
  have e34 := congrFun (congrFun (h 0 3 (by decide) 2 1) 1) 0
  rw [comm03] at e34
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e34
  have e35 := congrFun (congrFun (h 0 3 (by decide) 2 1) 1) 1
  rw [comm03] at e35
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e35
  have e36 := congrFun (congrFun (h 0 3 (by decide) 2 1) 1) 2
  rw [comm03] at e36
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e36
  have e37 := congrFun (congrFun (h 0 3 (by decide) 2 1) 1) 3
  rw [comm03] at e37
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e37
  ext i j
  fin_cases i <;> fin_cases j
  · change N 2 1 0 0 = ((1 : ℂ) * I) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e0 + (1/2 : ℂ) * e1 + (1/2 : ℂ) * e2 + (1/2 : ℂ) * e3 + (-1/2 : ℂ) * e4 + (-1 : ℂ) * e5 + (-1 : ℂ) * e6 + (-1 : ℂ) * e7
  · change N 2 1 0 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e8 + (1/2 : ℂ) * e9 + (-1/2 : ℂ) * e10
  · change N 2 1 0 2 = ((1 : ℂ) * I) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e11 + (1/2 : ℂ) * e12 + (1/2 : ℂ) * e13 + (-1 : ℂ) * e14 + (1/2 : ℂ) * e15 + (-1/2 : ℂ) * e16 + (-1 : ℂ) * e17 + (1 : ℂ) * e18
  · change N 2 1 0 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e19 + (1/2 : ℂ) * e20 + (-1/2 : ℂ) * e21
  · change N 2 1 1 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e22 + (1/2 : ℂ) * e23 + (-1/2 : ℂ) * e24
  · change N 2 1 1 1 = ((-1 : ℂ) * I) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e25 + (1 : ℂ) * e5 + (1 : ℂ) * e6 + (1 : ℂ) * e7 + (1/2 : ℂ) * e1 + (1/2 : ℂ) * e2 + (1/2 : ℂ) * e3 + (-1/2 : ℂ) * e4
  · change N 2 1 1 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e26 + (1/2 : ℂ) * e27 + (-1/2 : ℂ) * e28
  · change N 2 1 1 3 = ((-1 : ℂ) * I) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e29 + (1/2 : ℂ) * e12 + (1/2 : ℂ) * e13 + (1/2 : ℂ) * e15 + (-1/2 : ℂ) * e16 + (1 : ℂ) * e11 + (1 : ℂ) * e14 + (1 : ℂ) * e17
  · change N 2 1 2 0 = ((1 : ℂ) * I) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e30 + (-1 : ℂ) * e11 + (1/2 : ℂ) * e12 + (1/2 : ℂ) * e13 + (-1 : ℂ) * e14 + (1/2 : ℂ) * e15 + (-1/2 : ℂ) * e16 + (-1 : ℂ) * e17 + (1 : ℂ) * e18
  · change N 2 1 2 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e31 + (1 : ℂ) * e19 + (-1/2 : ℂ) * e20 + (1/2 : ℂ) * e21
  · change N 2 1 2 2 = ((1 : ℂ) * I) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e0 + (-2 : ℂ) * e32 + (1/2 : ℂ) * e1 + (1/2 : ℂ) * e2 + (1/2 : ℂ) * e3 + (-1/2 : ℂ) * e4 + (-1 : ℂ) * e5 + (-1 : ℂ) * e6 + (-1 : ℂ) * e7
  · change N 2 1 2 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e8 + (-1/2 : ℂ) * e9 + (1/2 : ℂ) * e10 + (-2 : ℂ) * e33
  · change N 2 1 3 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (2 : ℂ) * e34 + (1 : ℂ) * e26 + (-1/2 : ℂ) * e27 + (1/2 : ℂ) * e28
  · change N 2 1 3 1 = ((-1 : ℂ) * I) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (2 : ℂ) * e35 + (1 : ℂ) * e29 + (1/2 : ℂ) * e12 + (1/2 : ℂ) * e13 + (1/2 : ℂ) * e15 + (-1/2 : ℂ) * e16 + (1 : ℂ) * e11 + (1 : ℂ) * e14 + (1 : ℂ) * e17
  · change N 2 1 3 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e22 + (-1/2 : ℂ) * e23 + (1/2 : ℂ) * e24 + (2 : ℂ) * e36
  · change N 2 1 3 3 = ((-1 : ℂ) * I) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e25 + (2 : ℂ) * e37 + (1 : ℂ) * e5 + (1 : ℂ) * e6 + (1 : ℂ) * e7 + (1/2 : ℂ) * e1 + (1/2 : ℂ) * e2 + (1/2 : ℂ) * e3 + (-1/2 : ℂ) * e4

theorem tensor22 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 2 2
      = !![(-1 : ℂ) * N 0 0 0 0, 0, (-1 : ℂ) * N 0 0 0 2, 0;
        0, (-1 : ℂ) * N 0 0 0 0, 0, (-1 : ℂ) * N 0 0 0 2;
        (-1 : ℂ) * N 0 0 0 2, 0, (-1 : ℂ) * N 0 0 0 0, 0;
        0, (-1 : ℂ) * N 0 0 0 2, 0, (-1 : ℂ) * N 0 0 0 0] := by
  have e0 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 3
  rw [comm03] at e0
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e0
  have e1 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 3
  rw [comm12] at e1
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e1
  have e2 := congrFun (congrFun (h 0 1 (by decide) 1 2) 0) 3
  rw [comm01] at e2
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e2
  have e3 := congrFun (congrFun (h 0 1 (by decide) 0 1) 0) 0
  rw [comm01] at e3
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e3
  have e4 := congrFun (congrFun (h 0 1 (by decide) 0 2) 1) 1
  rw [comm01] at e4
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e4
  have e5 := congrFun (congrFun (h 1 3 (by decide) 0 2) 0) 2
  rw [comm13] at e5
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e5
  have e6 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 0
  rw [comm01] at e6
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e6
  have e7 := congrFun (congrFun (h 1 3 (by decide) 0 2) 2) 0
  rw [comm13] at e7
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e7
  have e8 := congrFun (congrFun (h 1 2 (by decide) 0 1) 3) 0
  rw [comm12] at e8
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e8
  have e9 := congrFun (congrFun (h 1 2 (by decide) 1 2) 0) 0
  rw [comm12] at e9
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e9
  have e10 := congrFun (congrFun (h 1 2 (by decide) 1 2) 0) 1
  rw [comm12] at e10
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e10
  have e11 := congrFun (congrFun (h 1 2 (by decide) 1 1) 0) 1
  rw [comm12] at e11
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e11
  have e12 := congrFun (congrFun (h 0 1 (by decide) 2 0) 0) 1
  rw [comm01] at e12
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e12
  have e13 := congrFun (congrFun (h 1 2 (by decide) 1 0) 0) 2
  rw [comm12] at e13
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e13
  have e14 := congrFun (congrFun (h 1 2 (by decide) 1 0) 3) 1
  rw [comm12] at e14
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e14
  have e15 := congrFun (congrFun (h 0 1 (by decide) 0 1) 0) 2
  rw [comm01] at e15
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e15
  have e16 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 1
  rw [comm12] at e16
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e16
  have e17 := congrFun (congrFun (h 0 1 (by decide) 0 2) 1) 3
  rw [comm01] at e17
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e17
  have e18 := congrFun (congrFun (h 1 3 (by decide) 0 2) 0) 0
  rw [comm13] at e18
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e18
  have e19 := congrFun (congrFun (h 0 1 (by decide) 1 2) 0) 1
  rw [comm01] at e19
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e19
  have e20 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 2
  rw [comm01] at e20
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e20
  have e21 := congrFun (congrFun (h 1 3 (by decide) 0 2) 2) 2
  rw [comm13] at e21
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e21
  have e22 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 1
  rw [comm03] at e22
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e22
  have e23 := congrFun (congrFun (h 1 2 (by decide) 0 1) 3) 2
  rw [comm12] at e23
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e23
  have e24 := congrFun (congrFun (h 1 2 (by decide) 1 2) 0) 2
  rw [comm12] at e24
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e24
  have e25 := congrFun (congrFun (h 1 2 (by decide) 1 2) 0) 3
  rw [comm12] at e25
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e25
  have e26 := congrFun (congrFun (h 1 2 (by decide) 1 1) 0) 3
  rw [comm12] at e26
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e26
  have e27 := congrFun (congrFun (h 0 1 (by decide) 2 0) 0) 3
  rw [comm01] at e27
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e27
  have e28 := congrFun (congrFun (h 1 2 (by decide) 1 0) 0) 0
  rw [comm12] at e28
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e28
  have e29 := congrFun (congrFun (h 1 2 (by decide) 1 0) 3) 3
  rw [comm12] at e29
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e29
  have e30 := congrFun (congrFun (h 0 1 (by decide) 2 2) 1) 3
  rw [comm01] at e30
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e30
  have e31 := congrFun (congrFun (h 0 3 (by decide) 2 2) 0) 3
  rw [comm03] at e31
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e31
  have e32 := congrFun (congrFun (h 0 1 (by decide) 2 2) 1) 2
  rw [comm01] at e32
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e32
  have e33 := congrFun (congrFun (h 0 3 (by decide) 2 2) 0) 2
  rw [comm03] at e33
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e33
  have e34 := congrFun (congrFun (h 0 3 (by decide) 2 2) 0) 1
  rw [comm03] at e34
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e34
  have e35 := congrFun (congrFun (h 0 1 (by decide) 2 2) 1) 1
  rw [comm01] at e35
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e35
  have e36 := congrFun (congrFun (h 0 3 (by decide) 2 2) 0) 0
  rw [comm03] at e36
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e36
  have e37 := congrFun (congrFun (h 0 1 (by decide) 2 2) 1) 0
  rw [comm01] at e37
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e37
  have e38 := congrFun (congrFun (h 0 1 (by decide) 2 2) 0) 0
  rw [comm01] at e38
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e38
  have e39 := congrFun (congrFun (h 0 1 (by decide) 2 2) 0) 1
  rw [comm01] at e39
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e39
  have e40 := congrFun (congrFun (h 0 1 (by decide) 2 2) 0) 2
  rw [comm01] at e40
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e40
  have e41 := congrFun (congrFun (h 0 1 (by decide) 2 2) 0) 3
  rw [comm01] at e41
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e41
  ext i j
  fin_cases i <;> fin_cases j
  · change N 2 2 0 0 = (-1 : ℂ) * N 0 0 0 0 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e0 + ((-1/2 : ℂ) * I) * e1 + ((-1 : ℂ) * I) * e2 + (-1 : ℂ) * e3 + ((1/2 : ℂ) * I) * e4 + ((1/2 : ℂ) * I) * e5 + ((-1/2 : ℂ) * I) * e6 + ((-1/2 : ℂ) * I) * e7 + ((-1/2 : ℂ) * I) * e8 + (1 : ℂ) * e9
  · change N 2 2 0 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e10 + ((-1 : ℂ) * I) * e11 + ((-1 : ℂ) * I) * e12 + ((1/2 : ℂ) * I) * e13 + ((-1/2 : ℂ) * I) * e14
  · change N 2 2 0 2 = (-1 : ℂ) * N 0 0 0 2 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e15 + ((-1/2 : ℂ) * I) * e16 + ((1/2 : ℂ) * I) * e17 + ((1/2 : ℂ) * I) * e18 + ((-1 : ℂ) * I) * e19 + ((-1/2 : ℂ) * I) * e20 + ((-1/2 : ℂ) * I) * e21 + ((-1 : ℂ) * I) * e22 + ((-1/2 : ℂ) * I) * e23 + (1 : ℂ) * e24
  · change N 2 2 0 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e25 + ((-1 : ℂ) * I) * e26 + ((-1 : ℂ) * I) * e27 + ((1/2 : ℂ) * I) * e28 + ((-1/2 : ℂ) * I) * e29
  · change N 2 2 1 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (2 : ℂ) * e30 + (-1 : ℂ) * e10 + (-2 : ℂ) * e31 + ((1 : ℂ) * I) * e11 + ((1 : ℂ) * I) * e12 + ((-1/2 : ℂ) * I) * e13 + ((1/2 : ℂ) * I) * e14
  · change N 2 2 1 1 = (-1 : ℂ) * N 0 0 0 0 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (2 : ℂ) * e32 + (-2 : ℂ) * e33 + ((-1 : ℂ) * I) * e0 + ((-1/2 : ℂ) * I) * e1 + ((-1 : ℂ) * I) * e2 + (-1 : ℂ) * e3 + ((1/2 : ℂ) * I) * e4 + ((1/2 : ℂ) * I) * e5 + ((-1/2 : ℂ) * I) * e6 + ((-1/2 : ℂ) * I) * e7 + ((-1/2 : ℂ) * I) * e8 + (1 : ℂ) * e9
  · change N 2 2 1 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e34 + (2 : ℂ) * e35 + (-1 : ℂ) * e25 + ((1 : ℂ) * I) * e26 + ((1 : ℂ) * I) * e27 + ((-1/2 : ℂ) * I) * e28 + ((1/2 : ℂ) * I) * e29
  · change N 2 2 1 3 = (-1 : ℂ) * N 0 0 0 2 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e15 + ((-1/2 : ℂ) * I) * e16 + ((1/2 : ℂ) * I) * e17 + ((1/2 : ℂ) * I) * e18 + ((-1 : ℂ) * I) * e19 + ((-1/2 : ℂ) * I) * e20 + ((-1/2 : ℂ) * I) * e21 + ((-1 : ℂ) * I) * e22 + ((-1/2 : ℂ) * I) * e23 + (1 : ℂ) * e24 + (-2 : ℂ) * e36 + (2 : ℂ) * e37
  · change N 2 2 2 0 = (-1 : ℂ) * N 0 0 0 2 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e15 + ((-1/2 : ℂ) * I) * e16 + ((1/2 : ℂ) * I) * e17 + ((1/2 : ℂ) * I) * e18 + ((-1 : ℂ) * I) * e19 + ((-1/2 : ℂ) * I) * e20 + ((-1/2 : ℂ) * I) * e21 + ((-1 : ℂ) * I) * e22 + ((-1/2 : ℂ) * I) * e23 + (1 : ℂ) * e24 + (-2 : ℂ) * e36
  · change N 2 2 2 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e34 + (-1 : ℂ) * e25 + ((1 : ℂ) * I) * e26 + ((1 : ℂ) * I) * e27 + ((-1/2 : ℂ) * I) * e28 + ((1/2 : ℂ) * I) * e29
  · change N 2 2 2 2 = (-1 : ℂ) * N 0 0 0 0 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e33 + ((-1 : ℂ) * I) * e0 + ((-1/2 : ℂ) * I) * e1 + ((-1 : ℂ) * I) * e2 + (-1 : ℂ) * e3 + ((1/2 : ℂ) * I) * e4 + ((1/2 : ℂ) * I) * e5 + ((-1/2 : ℂ) * I) * e6 + ((-1/2 : ℂ) * I) * e7 + ((-1/2 : ℂ) * I) * e8 + (1 : ℂ) * e9
  · change N 2 2 2 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e10 + (-2 : ℂ) * e31 + ((1 : ℂ) * I) * e11 + ((1 : ℂ) * I) * e12 + ((-1/2 : ℂ) * I) * e13 + ((1/2 : ℂ) * I) * e14
  · change N 2 2 3 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e38 + (1 : ℂ) * e25 + ((-1 : ℂ) * I) * e26 + ((-1 : ℂ) * I) * e27 + ((1/2 : ℂ) * I) * e28 + ((-1/2 : ℂ) * I) * e29
  · change N 2 2 3 1 = (-1 : ℂ) * N 0 0 0 2 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e39 + (-1 : ℂ) * e15 + ((-1/2 : ℂ) * I) * e16 + ((1/2 : ℂ) * I) * e17 + ((1/2 : ℂ) * I) * e18 + ((-1 : ℂ) * I) * e19 + ((-1/2 : ℂ) * I) * e20 + ((-1/2 : ℂ) * I) * e21 + ((-1 : ℂ) * I) * e22 + ((-1/2 : ℂ) * I) * e23 + (1 : ℂ) * e24
  · change N 2 2 3 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e40 + (1 : ℂ) * e10 + ((-1 : ℂ) * I) * e11 + ((-1 : ℂ) * I) * e12 + ((1/2 : ℂ) * I) * e13 + ((-1/2 : ℂ) * I) * e14
  · change N 2 2 3 3 = (-1 : ℂ) * N 0 0 0 0 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e0 + ((-1/2 : ℂ) * I) * e1 + ((-1 : ℂ) * I) * e2 + (-1 : ℂ) * e3 + ((1/2 : ℂ) * I) * e4 + ((1/2 : ℂ) * I) * e5 + ((-1/2 : ℂ) * I) * e6 + ((-1/2 : ℂ) * I) * e7 + ((-1/2 : ℂ) * I) * e8 + (1 : ℂ) * e9 + (-2 : ℂ) * e41

theorem tensor23 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 2 3
      = !![0, ((-1 : ℂ) * I) * N 0 1 0 3, 0, ((-1 : ℂ) * I) * N 0 1 0 1;
        ((-1 : ℂ) * I) * N 0 1 0 3, 0, ((-1 : ℂ) * I) * N 0 1 0 1, 0;
        0, ((-1 : ℂ) * I) * N 0 1 0 1, 0, ((-1 : ℂ) * I) * N 0 1 0 3;
        ((-1 : ℂ) * I) * N 0 1 0 1, 0, ((-1 : ℂ) * I) * N 0 1 0 3, 0] := by
  have e0 := congrFun (congrFun (h 1 2 (by decide) 1 3) 0) 0
  rw [comm12] at e0
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e0
  have e1 := congrFun (congrFun (h 0 3 (by decide) 1 0) 0) 1
  rw [comm03] at e1
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e1
  have e2 := congrFun (congrFun (h 1 2 (by decide) 1 0) 0) 3
  rw [comm12] at e2
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e2
  have e3 := congrFun (congrFun (h 1 2 (by decide) 1 1) 0) 0
  rw [comm12] at e3
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e3
  have e4 := congrFun (congrFun (h 0 1 (by decide) 0 2) 1) 1
  rw [comm01] at e4
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e4
  have e5 := congrFun (congrFun (h 1 3 (by decide) 0 2) 0) 2
  rw [comm13] at e5
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e5
  have e6 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 0
  rw [comm01] at e6
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e6
  have e7 := congrFun (congrFun (h 1 3 (by decide) 0 2) 2) 0
  rw [comm13] at e7
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e7
  have e8 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 3
  rw [comm03] at e8
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e8
  have e9 := congrFun (congrFun (h 1 2 (by decide) 1 0) 2) 1
  rw [comm12] at e9
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e9
  have e10 := congrFun (congrFun (h 0 1 (by decide) 2 0) 0) 0
  rw [comm01] at e10
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e10
  have e11 := congrFun (congrFun (h 1 3 (by decide) 2 0) 2) 0
  rw [comm13] at e11
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e11
  have e12 := congrFun (congrFun (h 1 2 (by decide) 1 3) 0) 1
  rw [comm12] at e12
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e12
  have e13 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 3
  rw [comm12] at e13
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e13
  have e14 := congrFun (congrFun (h 0 1 (by decide) 1 2) 0) 3
  rw [comm01] at e14
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e14
  have e15 := congrFun (congrFun (h 1 2 (by decide) 1 3) 0) 2
  rw [comm12] at e15
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e15
  have e16 := congrFun (congrFun (h 1 2 (by decide) 1 3) 0) 3
  rw [comm12] at e16
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e16
  have e17 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 1
  rw [comm12] at e17
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e17
  have e18 := congrFun (congrFun (h 0 1 (by decide) 0 2) 1) 3
  rw [comm01] at e18
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e18
  have e19 := congrFun (congrFun (h 1 3 (by decide) 0 2) 0) 0
  rw [comm13] at e19
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e19
  have e20 := congrFun (congrFun (h 0 1 (by decide) 1 2) 0) 1
  rw [comm01] at e20
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e20
  have e21 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 2
  rw [comm01] at e21
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e21
  have e22 := congrFun (congrFun (h 1 3 (by decide) 0 2) 2) 2
  rw [comm13] at e22
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e22
  have e23 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 1
  rw [comm03] at e23
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e23
  have e24 := congrFun (congrFun (h 0 3 (by decide) 1 0) 0) 3
  rw [comm03] at e24
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e24
  have e25 := congrFun (congrFun (h 1 2 (by decide) 1 0) 0) 1
  rw [comm12] at e25
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e25
  have e26 := congrFun (congrFun (h 1 2 (by decide) 1 1) 0) 2
  rw [comm12] at e26
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e26
  have e27 := congrFun (congrFun (h 1 2 (by decide) 1 0) 2) 3
  rw [comm12] at e27
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e27
  have e28 := congrFun (congrFun (h 0 1 (by decide) 2 0) 0) 2
  rw [comm01] at e28
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e28
  have e29 := congrFun (congrFun (h 1 3 (by decide) 2 0) 2) 2
  rw [comm13] at e29
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e29
  have e30 := congrFun (congrFun (h 0 3 (by decide) 1 0) 1) 0
  rw [comm03] at e30
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e30
  have e31 := congrFun (congrFun (h 1 2 (by decide) 1 0) 1) 2
  rw [comm12] at e31
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e31
  have e32 := congrFun (congrFun (h 1 3 (by decide) 2 0) 0) 2
  rw [comm13] at e32
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e32
  have e33 := congrFun (congrFun (h 1 2 (by decide) 1 0) 3) 0
  rw [comm12] at e33
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e33
  have e34 := congrFun (congrFun (h 1 2 (by decide) 1 3) 1) 0
  rw [comm12] at e34
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e34
  have e35 := congrFun (congrFun (h 1 2 (by decide) 1 3) 1) 1
  rw [comm12] at e35
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e35
  have e36 := congrFun (congrFun (h 1 2 (by decide) 1 3) 1) 2
  rw [comm12] at e36
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e36
  have e37 := congrFun (congrFun (h 0 3 (by decide) 1 0) 1) 2
  rw [comm03] at e37
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e37
  have e38 := congrFun (congrFun (h 1 2 (by decide) 1 0) 1) 0
  rw [comm12] at e38
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e38
  have e39 := congrFun (congrFun (h 1 3 (by decide) 2 0) 0) 0
  rw [comm13] at e39
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e39
  have e40 := congrFun (congrFun (h 1 2 (by decide) 1 0) 3) 2
  rw [comm12] at e40
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e40
  have e41 := congrFun (congrFun (h 1 2 (by decide) 1 3) 1) 3
  rw [comm12] at e41
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e41
  have e42 := congrFun (congrFun (h 1 2 (by decide) 1 3) 2) 0
  rw [comm12] at e42
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e42
  have e43 := congrFun (congrFun (h 0 1 (by decide) 2 3) 1) 1
  rw [comm01] at e43
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e43
  have e44 := congrFun (congrFun (h 1 2 (by decide) 1 3) 2) 2
  rw [comm12] at e44
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e44
  have e45 := congrFun (congrFun (h 0 1 (by decide) 2 3) 1) 3
  rw [comm01] at e45
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e45
  have e46 := congrFun (congrFun (h 0 1 (by decide) 2 3) 0) 0
  rw [comm01] at e46
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e46
  have e47 := congrFun (congrFun (h 1 2 (by decide) 1 3) 3) 1
  rw [comm12] at e47
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e47
  have e48 := congrFun (congrFun (h 0 1 (by decide) 2 3) 0) 2
  rw [comm01] at e48
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e48
  have e49 := congrFun (congrFun (h 1 2 (by decide) 1 3) 3) 3
  rw [comm12] at e49
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e49
  ext i j
  fin_cases i <;> fin_cases j
  · change N 2 3 0 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e0
  · change N 2 3 0 1 = ((-1 : ℂ) * I) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e1 + (1/2 : ℂ) * e2 + (-1 : ℂ) * e3 + (-1/2 : ℂ) * e4 + (-1/2 : ℂ) * e5 + (-1/2 : ℂ) * e6 + (1/2 : ℂ) * e7 + (1 : ℂ) * e8 + (1/2 : ℂ) * e9 + (-1 : ℂ) * e10 + (1 : ℂ) * e11 + (1 : ℂ) * e12 + (1 : ℂ) * e13 + (1 : ℂ) * e14
  · change N 2 3 0 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e15
  · change N 2 3 0 3 = ((-1 : ℂ) * I) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e16 + (1 : ℂ) * e17 + (-1/2 : ℂ) * e18 + (-1/2 : ℂ) * e19 + (1 : ℂ) * e20 + (-1/2 : ℂ) * e21 + (1/2 : ℂ) * e22 + (1 : ℂ) * e23 + ((1 : ℂ) * I) * e24 + (1/2 : ℂ) * e25 + (-1 : ℂ) * e26 + (1/2 : ℂ) * e27 + (-1 : ℂ) * e28 + (1 : ℂ) * e29
  · change N 2 3 1 0 = ((-1 : ℂ) * I) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e30 + (-1/2 : ℂ) * e31 + (-1 : ℂ) * e32 + (-1 : ℂ) * e3 + (-1/2 : ℂ) * e4 + (-1/2 : ℂ) * e5 + (-1/2 : ℂ) * e6 + (1/2 : ℂ) * e7 + (1 : ℂ) * e8 + (-1/2 : ℂ) * e33 + (-1 : ℂ) * e10 + (1 : ℂ) * e34 + (1 : ℂ) * e13 + (1 : ℂ) * e14
  · change N 2 3 1 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e35
  · change N 2 3 1 2 = ((-1 : ℂ) * I) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e36 + ((-1 : ℂ) * I) * e37 + (-1/2 : ℂ) * e38 + (-1 : ℂ) * e39 + (-1/2 : ℂ) * e40 + (1 : ℂ) * e17 + (-1/2 : ℂ) * e18 + (-1/2 : ℂ) * e19 + (1 : ℂ) * e20 + (-1/2 : ℂ) * e21 + (1/2 : ℂ) * e22 + (1 : ℂ) * e23 + (-1 : ℂ) * e26 + (-1 : ℂ) * e28
  · change N 2 3 1 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e41
  · change N 2 3 2 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e42
  · change N 2 3 2 1 = ((-1 : ℂ) * I) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e43 + (1 : ℂ) * e36 + ((-1 : ℂ) * I) * e37 + (-1/2 : ℂ) * e38 + (-1 : ℂ) * e39 + (-1/2 : ℂ) * e40 + (1 : ℂ) * e17 + (-1/2 : ℂ) * e18 + (-1/2 : ℂ) * e19 + (1 : ℂ) * e20 + (-1/2 : ℂ) * e21 + (1/2 : ℂ) * e22 + (1 : ℂ) * e23 + (-1 : ℂ) * e26 + (-1 : ℂ) * e28
  · change N 2 3 2 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e44
  · change N 2 3 2 3 = ((-1 : ℂ) * I) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e30 + (-1/2 : ℂ) * e31 + (-1 : ℂ) * e32 + (-1 : ℂ) * e3 + (-1/2 : ℂ) * e4 + (-1/2 : ℂ) * e5 + (-1/2 : ℂ) * e6 + (1/2 : ℂ) * e7 + (1 : ℂ) * e8 + (-1/2 : ℂ) * e33 + (-1 : ℂ) * e10 + (1 : ℂ) * e34 + (-2 : ℂ) * e45 + (1 : ℂ) * e13 + (1 : ℂ) * e14
  · change N 2 3 3 0 = ((-1 : ℂ) * I) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e46 + (1 : ℂ) * e16 + (1 : ℂ) * e17 + (-1/2 : ℂ) * e18 + (-1/2 : ℂ) * e19 + (1 : ℂ) * e20 + (-1/2 : ℂ) * e21 + (1/2 : ℂ) * e22 + (1 : ℂ) * e23 + ((1 : ℂ) * I) * e24 + (1/2 : ℂ) * e25 + (-1 : ℂ) * e26 + (1/2 : ℂ) * e27 + (-1 : ℂ) * e28 + (1 : ℂ) * e29
  · change N 2 3 3 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e47
  · change N 2 3 3 2 = ((-1 : ℂ) * I) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e1 + (1/2 : ℂ) * e2 + (-1 : ℂ) * e3 + (-1/2 : ℂ) * e4 + (-1/2 : ℂ) * e5 + (-1/2 : ℂ) * e6 + (1/2 : ℂ) * e7 + (1 : ℂ) * e8 + (1/2 : ℂ) * e9 + (-1 : ℂ) * e10 + (1 : ℂ) * e11 + (1 : ℂ) * e12 + (-2 : ℂ) * e48 + (1 : ℂ) * e13 + (1 : ℂ) * e14
  · change N 2 3 3 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e49

theorem tensor30 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 3 0
      = !![(-1 : ℂ) * N 0 1 0 1, 0, (-1 : ℂ) * N 0 1 0 3, 0;
        0, (1 : ℂ) * N 0 1 0 1, 0, (1 : ℂ) * N 0 1 0 3;
        (-1 : ℂ) * N 0 1 0 3, 0, (-1 : ℂ) * N 0 1 0 1, 0;
        0, (1 : ℂ) * N 0 1 0 3, 0, (1 : ℂ) * N 0 1 0 1] := by
  have e0 := congrFun (congrFun (h 0 1 (by decide) 3 1) 0) 0
  rw [comm01] at e0
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e0
  have e1 := congrFun (congrFun (h 0 2 (by decide) 3 1) 0) 0
  rw [comm02] at e1
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e1
  have e2 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 2
  rw [comm01] at e2
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e2
  have e3 := congrFun (congrFun (h 1 3 (by decide) 0 2) 2) 2
  rw [comm13] at e3
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e3
  have e4 := congrFun (congrFun (h 0 3 (by decide) 0 1) 0) 3
  rw [comm03] at e4
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e4
  have e5 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 1
  rw [comm12] at e5
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e5
  have e6 := congrFun (congrFun (h 1 2 (by decide) 0 1) 2) 3
  rw [comm12] at e6
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e6
  have e7 := congrFun (congrFun (h 0 1 (by decide) 0 2) 1) 3
  rw [comm01] at e7
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e7
  have e8 := congrFun (congrFun (h 1 3 (by decide) 0 2) 0) 0
  rw [comm13] at e8
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e8
  have e9 := congrFun (congrFun (h 0 1 (by decide) 1 2) 0) 1
  rw [comm01] at e9
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e9
  have e10 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 1
  rw [comm03] at e10
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e10
  have e11 := congrFun (congrFun (h 1 2 (by decide) 3 0) 0) 1
  rw [comm12] at e11
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e11
  have e12 := congrFun (congrFun (h 0 1 (by decide) 3 1) 0) 2
  rw [comm01] at e12
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e12
  have e13 := congrFun (congrFun (h 0 2 (by decide) 3 1) 0) 2
  rw [comm02] at e13
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e13
  have e14 := congrFun (congrFun (h 0 3 (by decide) 0 1) 0) 1
  rw [comm03] at e14
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e14
  have e15 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 3
  rw [comm12] at e15
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e15
  have e16 := congrFun (congrFun (h 0 1 (by decide) 0 2) 1) 1
  rw [comm01] at e16
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e16
  have e17 := congrFun (congrFun (h 1 3 (by decide) 0 2) 0) 2
  rw [comm13] at e17
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e17
  have e18 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 3
  rw [comm03] at e18
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e18
  have e19 := congrFun (congrFun (h 1 2 (by decide) 0 1) 2) 1
  rw [comm12] at e19
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e19
  have e20 := congrFun (congrFun (h 0 1 (by decide) 1 2) 0) 3
  rw [comm01] at e20
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e20
  have e21 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 0
  rw [comm01] at e21
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e21
  have e22 := congrFun (congrFun (h 1 3 (by decide) 0 2) 2) 0
  rw [comm13] at e22
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e22
  have e23 := congrFun (congrFun (h 1 2 (by decide) 3 0) 0) 3
  rw [comm12] at e23
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e23
  have e24 := congrFun (congrFun (h 1 2 (by decide) 3 0) 1) 0
  rw [comm12] at e24
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e24
  have e25 := congrFun (congrFun (h 0 1 (by decide) 3 1) 1) 1
  rw [comm01] at e25
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e25
  have e26 := congrFun (congrFun (h 0 2 (by decide) 3 1) 1) 1
  rw [comm02] at e26
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e26
  have e27 := congrFun (congrFun (h 0 3 (by decide) 0 1) 1) 2
  rw [comm03] at e27
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e27
  have e28 := congrFun (congrFun (h 1 2 (by decide) 0 1) 1) 0
  rw [comm12] at e28
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e28
  have e29 := congrFun (congrFun (h 1 2 (by decide) 0 1) 3) 2
  rw [comm12] at e29
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e29
  have e30 := congrFun (congrFun (h 1 2 (by decide) 3 0) 1) 2
  rw [comm12] at e30
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e30
  have e31 := congrFun (congrFun (h 0 1 (by decide) 3 1) 1) 3
  rw [comm01] at e31
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e31
  have e32 := congrFun (congrFun (h 0 2 (by decide) 3 1) 1) 3
  rw [comm02] at e32
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e32
  have e33 := congrFun (congrFun (h 0 3 (by decide) 0 1) 1) 0
  rw [comm03] at e33
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e33
  have e34 := congrFun (congrFun (h 1 2 (by decide) 0 1) 1) 2
  rw [comm12] at e34
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e34
  have e35 := congrFun (congrFun (h 1 2 (by decide) 0 1) 3) 0
  rw [comm12] at e35
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e35
  have e36 := congrFun (congrFun (h 0 1 (by decide) 3 0) 1) 0
  rw [comm01] at e36
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e36
  have e37 := congrFun (congrFun (h 1 2 (by decide) 3 0) 2) 1
  rw [comm12] at e37
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e37
  have e38 := congrFun (congrFun (h 0 1 (by decide) 3 0) 1) 2
  rw [comm01] at e38
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e38
  have e39 := congrFun (congrFun (h 1 2 (by decide) 3 0) 2) 3
  rw [comm12] at e39
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e39
  have e40 := congrFun (congrFun (h 1 2 (by decide) 3 0) 3) 0
  rw [comm12] at e40
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e40
  have e41 := congrFun (congrFun (h 0 1 (by decide) 3 0) 0) 1
  rw [comm01] at e41
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e41
  have e42 := congrFun (congrFun (h 1 2 (by decide) 3 0) 3) 2
  rw [comm12] at e42
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e42
  have e43 := congrFun (congrFun (h 0 1 (by decide) 3 0) 0) 3
  rw [comm01] at e43
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e43
  ext i j
  fin_cases i <;> fin_cases j
  · change N 3 0 0 0 = (-1 : ℂ) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e0 + ((1 : ℂ) * I) * e1 + ((-1/2 : ℂ) * I) * e2 + ((1/2 : ℂ) * I) * e3 + (-1 : ℂ) * e4 + ((-1/2 : ℂ) * I) * e5 + ((1/2 : ℂ) * I) * e6 + ((1/2 : ℂ) * I) * e7 + ((1/2 : ℂ) * I) * e8 + ((-1 : ℂ) * I) * e9 + ((-1 : ℂ) * I) * e10
  · change N 3 0 0 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e11
  · change N 3 0 0 2 = (-1 : ℂ) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e12 + ((1 : ℂ) * I) * e13 + (-1 : ℂ) * e14 + ((-1/2 : ℂ) * I) * e15 + ((1/2 : ℂ) * I) * e16 + ((1/2 : ℂ) * I) * e17 + ((-1 : ℂ) * I) * e18 + ((1/2 : ℂ) * I) * e19 + ((-1 : ℂ) * I) * e20 + ((-1/2 : ℂ) * I) * e21 + ((1/2 : ℂ) * I) * e22
  · change N 3 0 0 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e23
  · change N 3 0 1 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e24
  · change N 3 0 1 1 = (1 : ℂ) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e25 + ((-1 : ℂ) * I) * e26 + (-1 : ℂ) * e27 + ((1/2 : ℂ) * I) * e28 + ((1/2 : ℂ) * I) * e8 + ((1/2 : ℂ) * I) * e29 + ((1/2 : ℂ) * I) * e2 + ((1 : ℂ) * I) * e5 + ((-1/2 : ℂ) * I) * e7 + ((1 : ℂ) * I) * e9 + ((1/2 : ℂ) * I) * e3 + ((1 : ℂ) * I) * e10
  · change N 3 0 1 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e30
  · change N 3 0 1 3 = (1 : ℂ) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e31 + ((-1 : ℂ) * I) * e32 + (-1 : ℂ) * e33 + ((1/2 : ℂ) * I) * e34 + ((-1/2 : ℂ) * I) * e16 + ((1/2 : ℂ) * I) * e22 + ((1 : ℂ) * I) * e18 + ((1/2 : ℂ) * I) * e35 + ((1 : ℂ) * I) * e15 + ((1 : ℂ) * I) * e20 + ((1/2 : ℂ) * I) * e17 + ((1/2 : ℂ) * I) * e21
  · change N 3 0 2 0 = (-1 : ℂ) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e36 + (-1 : ℂ) * e31 + ((-1 : ℂ) * I) * e32 + (1 : ℂ) * e33 + ((-1/2 : ℂ) * I) * e34 + ((1/2 : ℂ) * I) * e16 + ((-1/2 : ℂ) * I) * e22 + ((-1 : ℂ) * I) * e18 + ((-1/2 : ℂ) * I) * e35 + ((-1 : ℂ) * I) * e15 + ((-1 : ℂ) * I) * e20 + ((-1/2 : ℂ) * I) * e17 + ((-1/2 : ℂ) * I) * e21
  · change N 3 0 2 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e37
  · change N 3 0 2 2 = (-1 : ℂ) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e27 + ((-1/2 : ℂ) * I) * e28 + ((-1/2 : ℂ) * I) * e8 + ((-1/2 : ℂ) * I) * e29 + (-1 : ℂ) * e25 + ((-1 : ℂ) * I) * e26 + (-2 : ℂ) * e38 + ((-1/2 : ℂ) * I) * e2 + ((-1 : ℂ) * I) * e5 + ((1/2 : ℂ) * I) * e7 + ((-1 : ℂ) * I) * e9 + ((-1/2 : ℂ) * I) * e3 + ((-1 : ℂ) * I) * e10
  · change N 3 0 2 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e39
  · change N 3 0 3 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e40
  · change N 3 0 3 1 = (1 : ℂ) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e41 + (-1 : ℂ) * e12 + ((1 : ℂ) * I) * e13 + (1 : ℂ) * e14 + ((1/2 : ℂ) * I) * e15 + ((-1/2 : ℂ) * I) * e16 + ((-1/2 : ℂ) * I) * e17 + ((1 : ℂ) * I) * e18 + ((-1/2 : ℂ) * I) * e19 + ((1 : ℂ) * I) * e20 + ((1/2 : ℂ) * I) * e21 + ((-1/2 : ℂ) * I) * e22
  · change N 3 0 3 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e42
  · change N 3 0 3 3 = (1 : ℂ) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1/2 : ℂ) * I) * e2 + ((-1/2 : ℂ) * I) * e3 + (1 : ℂ) * e4 + ((1/2 : ℂ) * I) * e5 + ((-1/2 : ℂ) * I) * e6 + (-1 : ℂ) * e0 + ((1 : ℂ) * I) * e1 + (-2 : ℂ) * e43 + ((-1/2 : ℂ) * I) * e7 + ((-1/2 : ℂ) * I) * e8 + ((1 : ℂ) * I) * e9 + ((1 : ℂ) * I) * e10

theorem tensor31 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 3 1
      = !![0, (-1 : ℂ) * N 0 1 0 3, 0, (-1 : ℂ) * N 0 1 0 1;
        (1 : ℂ) * N 0 1 0 3, 0, (1 : ℂ) * N 0 1 0 1, 0;
        0, (-1 : ℂ) * N 0 1 0 1, 0, (-1 : ℂ) * N 0 1 0 3;
        (1 : ℂ) * N 0 1 0 1, 0, (1 : ℂ) * N 0 1 0 3, 0] := by
  have e0 := congrFun (congrFun (h 1 2 (by decide) 3 2) 0) 0
  rw [comm12] at e0
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e0
  have e1 := congrFun (congrFun (h 0 3 (by decide) 0 1) 0) 1
  rw [comm03] at e1
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e1
  have e2 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 3
  rw [comm12] at e2
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e2
  have e3 := congrFun (congrFun (h 0 1 (by decide) 0 2) 1) 1
  rw [comm01] at e3
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e3
  have e4 := congrFun (congrFun (h 1 3 (by decide) 0 2) 0) 2
  rw [comm13] at e4
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e4
  have e5 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 3
  rw [comm03] at e5
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e5
  have e6 := congrFun (congrFun (h 1 2 (by decide) 0 1) 2) 1
  rw [comm12] at e6
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e6
  have e7 := congrFun (congrFun (h 0 1 (by decide) 1 2) 0) 3
  rw [comm01] at e7
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e7
  have e8 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 0
  rw [comm01] at e8
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e8
  have e9 := congrFun (congrFun (h 1 3 (by decide) 0 2) 2) 0
  rw [comm13] at e9
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e9
  have e10 := congrFun (congrFun (h 1 2 (by decide) 3 2) 0) 2
  rw [comm12] at e10
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e10
  have e11 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 2
  rw [comm01] at e11
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e11
  have e12 := congrFun (congrFun (h 1 3 (by decide) 0 2) 2) 2
  rw [comm13] at e12
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e12
  have e13 := congrFun (congrFun (h 0 3 (by decide) 0 1) 0) 3
  rw [comm03] at e13
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e13
  have e14 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 1
  rw [comm12] at e14
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e14
  have e15 := congrFun (congrFun (h 1 2 (by decide) 0 1) 2) 3
  rw [comm12] at e15
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e15
  have e16 := congrFun (congrFun (h 0 1 (by decide) 0 2) 1) 3
  rw [comm01] at e16
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e16
  have e17 := congrFun (congrFun (h 1 3 (by decide) 0 2) 0) 0
  rw [comm13] at e17
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e17
  have e18 := congrFun (congrFun (h 0 1 (by decide) 1 2) 0) 1
  rw [comm01] at e18
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e18
  have e19 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 1
  rw [comm03] at e19
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e19
  have e20 := congrFun (congrFun (h 0 3 (by decide) 0 1) 1) 0
  rw [comm03] at e20
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e20
  have e21 := congrFun (congrFun (h 1 2 (by decide) 0 1) 1) 2
  rw [comm12] at e21
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e21
  have e22 := congrFun (congrFun (h 1 2 (by decide) 0 1) 3) 0
  rw [comm12] at e22
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e22
  have e23 := congrFun (congrFun (h 1 2 (by decide) 3 2) 1) 1
  rw [comm12] at e23
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e23
  have e24 := congrFun (congrFun (h 0 3 (by decide) 0 1) 1) 2
  rw [comm03] at e24
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e24
  have e25 := congrFun (congrFun (h 1 2 (by decide) 0 1) 1) 0
  rw [comm12] at e25
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e25
  have e26 := congrFun (congrFun (h 1 2 (by decide) 0 1) 3) 2
  rw [comm12] at e26
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e26
  have e27 := congrFun (congrFun (h 1 2 (by decide) 3 2) 1) 3
  rw [comm12] at e27
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e27
  have e28 := congrFun (congrFun (h 1 2 (by decide) 3 2) 2) 0
  rw [comm12] at e28
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e28
  have e29 := congrFun (congrFun (h 0 2 (by decide) 3 1) 1) 1
  rw [comm02] at e29
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e29
  have e30 := congrFun (congrFun (h 1 2 (by decide) 3 2) 2) 2
  rw [comm12] at e30
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e30
  have e31 := congrFun (congrFun (h 0 2 (by decide) 3 1) 1) 3
  rw [comm02] at e31
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e31
  have e32 := congrFun (congrFun (h 0 2 (by decide) 3 1) 0) 0
  rw [comm02] at e32
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e32
  have e33 := congrFun (congrFun (h 1 2 (by decide) 3 2) 3) 1
  rw [comm12] at e33
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e33
  have e34 := congrFun (congrFun (h 0 2 (by decide) 3 1) 0) 2
  rw [comm02] at e34
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e34
  have e35 := congrFun (congrFun (h 1 2 (by decide) 3 2) 3) 3
  rw [comm12] at e35
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e35
  ext i j
  fin_cases i <;> fin_cases j
  · change N 3 1 0 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e0
  · change N 3 1 0 1 = (-1 : ℂ) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e1 + ((-1/2 : ℂ) * I) * e2 + ((1/2 : ℂ) * I) * e3 + ((1/2 : ℂ) * I) * e4 + ((-1 : ℂ) * I) * e5 + ((1/2 : ℂ) * I) * e6 + ((-1 : ℂ) * I) * e7 + ((-1/2 : ℂ) * I) * e8 + ((1/2 : ℂ) * I) * e9
  · change N 3 1 0 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e10
  · change N 3 1 0 3 = (-1 : ℂ) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1/2 : ℂ) * I) * e11 + ((1/2 : ℂ) * I) * e12 + (-1 : ℂ) * e13 + ((-1/2 : ℂ) * I) * e14 + ((1/2 : ℂ) * I) * e15 + ((1/2 : ℂ) * I) * e16 + ((1/2 : ℂ) * I) * e17 + ((-1 : ℂ) * I) * e18 + ((-1 : ℂ) * I) * e19
  · change N 3 1 1 0 = (1 : ℂ) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e20 + ((1/2 : ℂ) * I) * e21 + ((-1/2 : ℂ) * I) * e3 + ((1/2 : ℂ) * I) * e9 + ((1 : ℂ) * I) * e5 + ((1/2 : ℂ) * I) * e22 + ((1 : ℂ) * I) * e2 + ((1 : ℂ) * I) * e7 + ((1/2 : ℂ) * I) * e4 + ((1/2 : ℂ) * I) * e8
  · change N 3 1 1 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e23
  · change N 3 1 1 2 = (1 : ℂ) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e24 + ((1/2 : ℂ) * I) * e25 + ((1/2 : ℂ) * I) * e17 + ((1/2 : ℂ) * I) * e26 + ((1/2 : ℂ) * I) * e11 + ((1 : ℂ) * I) * e14 + ((-1/2 : ℂ) * I) * e16 + ((1 : ℂ) * I) * e18 + ((1/2 : ℂ) * I) * e12 + ((1 : ℂ) * I) * e19
  · change N 3 1 1 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e27
  · change N 3 1 2 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e28
  · change N 3 1 2 1 = (-1 : ℂ) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((2 : ℂ) * I) * e29 + (1 : ℂ) * e24 + ((-1/2 : ℂ) * I) * e25 + ((-1/2 : ℂ) * I) * e17 + ((-1/2 : ℂ) * I) * e26 + ((-1/2 : ℂ) * I) * e11 + ((-1 : ℂ) * I) * e14 + ((1/2 : ℂ) * I) * e16 + ((-1 : ℂ) * I) * e18 + ((-1/2 : ℂ) * I) * e12 + ((-1 : ℂ) * I) * e19
  · change N 3 1 2 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e30
  · change N 3 1 2 3 = (-1 : ℂ) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((2 : ℂ) * I) * e31 + (1 : ℂ) * e20 + ((-1/2 : ℂ) * I) * e21 + ((1/2 : ℂ) * I) * e3 + ((-1/2 : ℂ) * I) * e9 + ((-1 : ℂ) * I) * e5 + ((-1/2 : ℂ) * I) * e22 + ((-1 : ℂ) * I) * e2 + ((-1 : ℂ) * I) * e7 + ((-1/2 : ℂ) * I) * e4 + ((-1/2 : ℂ) * I) * e8
  · change N 3 1 3 0 = (1 : ℂ) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-2 : ℂ) * I) * e32 + ((1/2 : ℂ) * I) * e11 + ((-1/2 : ℂ) * I) * e12 + (1 : ℂ) * e13 + ((1/2 : ℂ) * I) * e14 + ((-1/2 : ℂ) * I) * e15 + ((-1/2 : ℂ) * I) * e16 + ((-1/2 : ℂ) * I) * e17 + ((1 : ℂ) * I) * e18 + ((1 : ℂ) * I) * e19
  · change N 3 1 3 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e33
  · change N 3 1 3 2 = (1 : ℂ) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-2 : ℂ) * I) * e34 + (1 : ℂ) * e1 + ((1/2 : ℂ) * I) * e2 + ((-1/2 : ℂ) * I) * e3 + ((-1/2 : ℂ) * I) * e4 + ((1 : ℂ) * I) * e5 + ((-1/2 : ℂ) * I) * e6 + ((1 : ℂ) * I) * e7 + ((1/2 : ℂ) * I) * e8 + ((-1/2 : ℂ) * I) * e9
  · change N 3 1 3 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e35

theorem tensor32 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 3 2
      = !![0, ((1 : ℂ) * I) * N 0 1 0 3, 0, ((1 : ℂ) * I) * N 0 1 0 1;
        ((1 : ℂ) * I) * N 0 1 0 3, 0, ((1 : ℂ) * I) * N 0 1 0 1, 0;
        0, ((1 : ℂ) * I) * N 0 1 0 1, 0, ((1 : ℂ) * I) * N 0 1 0 3;
        ((1 : ℂ) * I) * N 0 1 0 1, 0, ((1 : ℂ) * I) * N 0 1 0 3, 0] := by
  have e0 := congrFun (congrFun (h 1 2 (by decide) 3 1) 0) 0
  rw [comm12] at e0
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e0
  have e1 := congrFun (congrFun (h 0 3 (by decide) 0 1) 0) 1
  rw [comm03] at e1
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e1
  have e2 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 3
  rw [comm12] at e2
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e2
  have e3 := congrFun (congrFun (h 0 1 (by decide) 0 2) 1) 1
  rw [comm01] at e3
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e3
  have e4 := congrFun (congrFun (h 1 3 (by decide) 0 2) 0) 2
  rw [comm13] at e4
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e4
  have e5 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 3
  rw [comm03] at e5
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e5
  have e6 := congrFun (congrFun (h 1 2 (by decide) 0 1) 2) 1
  rw [comm12] at e6
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e6
  have e7 := congrFun (congrFun (h 1 2 (by decide) 3 1) 0) 1
  rw [comm12] at e7
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e7
  have e8 := congrFun (congrFun (h 0 1 (by decide) 1 2) 0) 3
  rw [comm01] at e8
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e8
  have e9 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 0
  rw [comm01] at e9
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e9
  have e10 := congrFun (congrFun (h 1 3 (by decide) 0 2) 2) 0
  rw [comm13] at e10
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e10
  have e11 := congrFun (congrFun (h 1 2 (by decide) 3 1) 0) 2
  rw [comm12] at e11
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e11
  have e12 := congrFun (congrFun (h 1 2 (by decide) 3 1) 0) 3
  rw [comm12] at e12
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e12
  have e13 := congrFun (congrFun (h 0 1 (by decide) 0 2) 0) 2
  rw [comm01] at e13
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e13
  have e14 := congrFun (congrFun (h 1 3 (by decide) 0 2) 2) 2
  rw [comm13] at e14
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e14
  have e15 := congrFun (congrFun (h 0 3 (by decide) 0 1) 0) 3
  rw [comm03] at e15
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e15
  have e16 := congrFun (congrFun (h 1 2 (by decide) 0 1) 0) 1
  rw [comm12] at e16
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e16
  have e17 := congrFun (congrFun (h 1 2 (by decide) 0 1) 2) 3
  rw [comm12] at e17
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e17
  have e18 := congrFun (congrFun (h 0 1 (by decide) 0 2) 1) 3
  rw [comm01] at e18
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e18
  have e19 := congrFun (congrFun (h 1 3 (by decide) 0 2) 0) 0
  rw [comm13] at e19
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e19
  have e20 := congrFun (congrFun (h 0 1 (by decide) 1 2) 0) 1
  rw [comm01] at e20
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e20
  have e21 := congrFun (congrFun (h 0 3 (by decide) 1 2) 1) 1
  rw [comm03] at e21
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e21
  have e22 := congrFun (congrFun (h 0 3 (by decide) 0 1) 1) 0
  rw [comm03] at e22
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e22
  have e23 := congrFun (congrFun (h 1 2 (by decide) 0 1) 1) 2
  rw [comm12] at e23
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e23
  have e24 := congrFun (congrFun (h 1 2 (by decide) 0 1) 3) 0
  rw [comm12] at e24
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e24
  have e25 := congrFun (congrFun (h 1 2 (by decide) 3 1) 1) 0
  rw [comm12] at e25
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e25
  have e26 := congrFun (congrFun (h 1 2 (by decide) 3 1) 1) 1
  rw [comm12] at e26
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e26
  have e27 := congrFun (congrFun (h 1 2 (by decide) 3 1) 1) 2
  rw [comm12] at e27
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e27
  have e28 := congrFun (congrFun (h 0 3 (by decide) 0 1) 1) 2
  rw [comm03] at e28
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e28
  have e29 := congrFun (congrFun (h 1 2 (by decide) 0 1) 1) 0
  rw [comm12] at e29
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e29
  have e30 := congrFun (congrFun (h 1 2 (by decide) 0 1) 3) 2
  rw [comm12] at e30
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e30
  have e31 := congrFun (congrFun (h 1 2 (by decide) 3 1) 1) 3
  rw [comm12] at e31
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e31
  have e32 := congrFun (congrFun (h 1 2 (by decide) 3 1) 2) 0
  rw [comm12] at e32
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e32
  have e33 := congrFun (congrFun (h 0 1 (by decide) 3 2) 1) 1
  rw [comm01] at e33
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e33
  have e34 := congrFun (congrFun (h 1 2 (by decide) 3 1) 2) 2
  rw [comm12] at e34
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e34
  have e35 := congrFun (congrFun (h 0 1 (by decide) 3 2) 1) 3
  rw [comm01] at e35
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e35
  have e36 := congrFun (congrFun (h 0 1 (by decide) 3 2) 0) 0
  rw [comm01] at e36
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e36
  have e37 := congrFun (congrFun (h 1 2 (by decide) 3 1) 3) 1
  rw [comm12] at e37
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e37
  have e38 := congrFun (congrFun (h 0 1 (by decide) 3 2) 0) 2
  rw [comm01] at e38
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e38
  have e39 := congrFun (congrFun (h 1 2 (by decide) 3 1) 3) 3
  rw [comm12] at e39
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e39
  ext i j
  fin_cases i <;> fin_cases j
  · change N 3 2 0 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e0
  · change N 3 2 0 1 = ((1 : ℂ) * I) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e1 + (-1/2 : ℂ) * e2 + (1/2 : ℂ) * e3 + (1/2 : ℂ) * e4 + (-1 : ℂ) * e5 + (1/2 : ℂ) * e6 + (1 : ℂ) * e7 + (-1 : ℂ) * e8 + (-1/2 : ℂ) * e9 + (1/2 : ℂ) * e10
  · change N 3 2 0 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e11
  · change N 3 2 0 3 = ((1 : ℂ) * I) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e12 + (-1/2 : ℂ) * e13 + (1/2 : ℂ) * e14 + ((1 : ℂ) * I) * e15 + (-1/2 : ℂ) * e16 + (1/2 : ℂ) * e17 + (1/2 : ℂ) * e18 + (1/2 : ℂ) * e19 + (-1 : ℂ) * e20 + (-1 : ℂ) * e21
  · change N 3 2 1 0 = ((1 : ℂ) * I) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e22 + (-1/2 : ℂ) * e23 + (1/2 : ℂ) * e3 + (-1/2 : ℂ) * e10 + (-1 : ℂ) * e5 + (-1/2 : ℂ) * e24 + (1 : ℂ) * e25 + (-1 : ℂ) * e2 + (-1 : ℂ) * e8 + (-1/2 : ℂ) * e4 + (-1/2 : ℂ) * e9
  · change N 3 2 1 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e26
  · change N 3 2 1 2 = ((1 : ℂ) * I) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e27 + ((-1 : ℂ) * I) * e28 + (-1/2 : ℂ) * e29 + (-1/2 : ℂ) * e19 + (-1/2 : ℂ) * e30 + (-1/2 : ℂ) * e13 + (-1 : ℂ) * e16 + (1/2 : ℂ) * e18 + (-1 : ℂ) * e20 + (-1/2 : ℂ) * e14 + (-1 : ℂ) * e21
  · change N 3 2 1 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e31
  · change N 3 2 2 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e32
  · change N 3 2 2 1 = ((1 : ℂ) * I) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e33 + (1 : ℂ) * e27 + ((-1 : ℂ) * I) * e28 + (-1/2 : ℂ) * e29 + (-1/2 : ℂ) * e19 + (-1/2 : ℂ) * e30 + (-1/2 : ℂ) * e13 + (-1 : ℂ) * e16 + (1/2 : ℂ) * e18 + (-1 : ℂ) * e20 + (-1/2 : ℂ) * e14 + (-1 : ℂ) * e21
  · change N 3 2 2 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e34
  · change N 3 2 2 3 = ((1 : ℂ) * I) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e22 + (-1/2 : ℂ) * e23 + (1/2 : ℂ) * e3 + (-1/2 : ℂ) * e10 + (-1 : ℂ) * e5 + (-1/2 : ℂ) * e24 + (1 : ℂ) * e25 + (-2 : ℂ) * e35 + (-1 : ℂ) * e2 + (-1 : ℂ) * e8 + (-1/2 : ℂ) * e4 + (-1/2 : ℂ) * e9
  · change N 3 2 3 0 = ((1 : ℂ) * I) * N 0 1 0 1 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e36 + (1 : ℂ) * e12 + (-1/2 : ℂ) * e13 + (1/2 : ℂ) * e14 + ((1 : ℂ) * I) * e15 + (-1/2 : ℂ) * e16 + (1/2 : ℂ) * e17 + (1/2 : ℂ) * e18 + (1/2 : ℂ) * e19 + (-1 : ℂ) * e20 + (-1 : ℂ) * e21
  · change N 3 2 3 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e37
  · change N 3 2 3 2 = ((1 : ℂ) * I) * N 0 1 0 3 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e1 + (-1/2 : ℂ) * e2 + (1/2 : ℂ) * e3 + (1/2 : ℂ) * e4 + (-1 : ℂ) * e5 + (1/2 : ℂ) * e6 + (1 : ℂ) * e7 + (-2 : ℂ) * e38 + (-1 : ℂ) * e8 + (-1/2 : ℂ) * e9 + (1/2 : ℂ) * e10
  · change N 3 2 3 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (1 : ℂ) * e39

theorem tensor33 (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (h : IsTensor N) :
    N 3 3
      = !![(-1 : ℂ) * N 0 0 0 0, 0, (-1 : ℂ) * N 0 0 0 2, 0;
        0, (-1 : ℂ) * N 0 0 0 0, 0, (-1 : ℂ) * N 0 0 0 2;
        (-1 : ℂ) * N 0 0 0 2, 0, (-1 : ℂ) * N 0 0 0 0, 0;
        0, (-1 : ℂ) * N 0 0 0 2, 0, (-1 : ℂ) * N 0 0 0 0] := by
  have e0 := congrFun (congrFun (h 0 3 (by decide) 0 3) 0) 0
  rw [comm03] at e0
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e0
  have e1 := congrFun (congrFun (h 0 1 (by decide) 1 3) 0) 2
  rw [comm01] at e1
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e1
  have e2 := congrFun (congrFun (h 0 2 (by decide) 1 3) 0) 2
  rw [comm02] at e2
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e2
  have e3 := congrFun (congrFun (h 0 3 (by decide) 1 0) 0) 1
  rw [comm03] at e3
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e3
  have e4 := congrFun (congrFun (h 1 2 (by decide) 1 0) 0) 3
  rw [comm12] at e4
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e4
  have e5 := congrFun (congrFun (h 1 2 (by decide) 1 0) 2) 1
  rw [comm12] at e5
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e5
  have e6 := congrFun (congrFun (h 1 3 (by decide) 2 0) 2) 0
  rw [comm13] at e6
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e6
  have e7 := congrFun (congrFun (h 0 1 (by decide) 0 3) 1) 0
  rw [comm01] at e7
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e7
  have e8 := congrFun (congrFun (h 0 1 (by decide) 1 3) 1) 3
  rw [comm01] at e8
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e8
  have e9 := congrFun (congrFun (h 0 2 (by decide) 1 3) 1) 3
  rw [comm02] at e9
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e9
  have e10 := congrFun (congrFun (h 0 3 (by decide) 1 0) 1) 0
  rw [comm03] at e10
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e10
  have e11 := congrFun (congrFun (h 1 2 (by decide) 1 0) 1) 2
  rw [comm12] at e11
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e11
  have e12 := congrFun (congrFun (h 1 3 (by decide) 2 0) 0) 2
  rw [comm13] at e12
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e12
  have e13 := congrFun (congrFun (h 1 2 (by decide) 1 0) 3) 0
  rw [comm12] at e13
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e13
  have e14 := congrFun (congrFun (h 1 2 (by decide) 3 3) 0) 1
  rw [comm12] at e14
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e14
  have e15 := congrFun (congrFun (h 0 3 (by decide) 0 3) 0) 2
  rw [comm03] at e15
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e15
  have e16 := congrFun (congrFun (h 0 3 (by decide) 1 0) 1) 2
  rw [comm03] at e16
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e16
  have e17 := congrFun (congrFun (h 1 2 (by decide) 1 0) 1) 0
  rw [comm12] at e17
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e17
  have e18 := congrFun (congrFun (h 1 3 (by decide) 2 0) 0) 0
  rw [comm13] at e18
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e18
  have e19 := congrFun (congrFun (h 0 3 (by decide) 1 0) 0) 3
  rw [comm03] at e19
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e19
  have e20 := congrFun (congrFun (h 1 2 (by decide) 1 0) 0) 1
  rw [comm12] at e20
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e20
  have e21 := congrFun (congrFun (h 1 2 (by decide) 1 0) 2) 3
  rw [comm12] at e21
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e21
  have e22 := congrFun (congrFun (h 1 3 (by decide) 2 0) 2) 2
  rw [comm13] at e22
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e22
  have e23 := congrFun (congrFun (h 1 2 (by decide) 1 0) 3) 2
  rw [comm12] at e23
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e23
  have e24 := congrFun (congrFun (h 0 1 (by decide) 0 3) 1) 2
  rw [comm01] at e24
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e24
  have e25 := congrFun (congrFun (h 0 1 (by decide) 1 3) 1) 1
  rw [comm01] at e25
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e25
  have e26 := congrFun (congrFun (h 0 2 (by decide) 1 3) 1) 1
  rw [comm02] at e26
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e26
  have e27 := congrFun (congrFun (h 0 1 (by decide) 1 3) 0) 0
  rw [comm01] at e27
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e27
  have e28 := congrFun (congrFun (h 0 2 (by decide) 1 3) 0) 0
  rw [comm02] at e28
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e28
  have e29 := congrFun (congrFun (h 1 2 (by decide) 3 3) 0) 3
  rw [comm12] at e29
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e29
  have e30 := congrFun (congrFun (h 1 2 (by decide) 3 3) 1) 0
  rw [comm12] at e30
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e30
  have e31 := congrFun (congrFun (h 0 3 (by decide) 0 3) 1) 1
  rw [comm03] at e31
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e31
  have e32 := congrFun (congrFun (h 0 1 (by decide) 0 3) 0) 1
  rw [comm01] at e32
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e32
  have e33 := congrFun (congrFun (h 1 3 (by decide) 0 0) 0) 1
  rw [comm13] at e33
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e33
  have e34 := congrFun (congrFun (h 1 2 (by decide) 3 3) 1) 2
  rw [comm12] at e34
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e34
  have e35 := congrFun (congrFun (h 0 3 (by decide) 0 3) 1) 3
  rw [comm03] at e35
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e35
  have e36 := congrFun (congrFun (h 0 1 (by decide) 0 3) 0) 3
  rw [comm01] at e36
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e36
  have e37 := congrFun (congrFun (h 1 3 (by decide) 0 0) 0) 3
  rw [comm13] at e37
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e37
  have e38 := congrFun (congrFun (h 0 1 (by decide) 3 3) 1) 0
  rw [comm01] at e38
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e38
  have e39 := congrFun (congrFun (h 1 2 (by decide) 3 3) 2) 1
  rw [comm12] at e39
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e39
  have e40 := congrFun (congrFun (h 0 1 (by decide) 3 3) 1) 2
  rw [comm01] at e40
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e40
  have e41 := congrFun (congrFun (h 1 2 (by decide) 3 3) 2) 3
  rw [comm12] at e41
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e41
  have e42 := congrFun (congrFun (h 1 2 (by decide) 3 3) 3) 0
  rw [comm12] at e42
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e42
  have e43 := congrFun (congrFun (h 0 1 (by decide) 3 3) 0) 1
  rw [comm01] at e43
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e43
  have e44 := congrFun (congrFun (h 1 2 (by decide) 3 3) 3) 2
  rw [comm12] at e44
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e44
  have e45 := congrFun (congrFun (h 0 1 (by decide) 3 3) 0) 3
  rw [comm01] at e45
  simp only [metric00, metric01, metric02, metric03, metric10, metric11, metric12, metric13, metric20, metric21, metric22, metric23, metric30, metric31, metric32, metric33, Matrix.sub_apply, Matrix.add_apply, Matrix.smul_apply, smul_eq_mul,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, Fin.isValue] at e45
  ext i j
  fin_cases i <;> fin_cases j
  · change N 3 3 0 0 = (-1 : ℂ) * N 0 0 0 0 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e0 + (-1/2 : ℂ) * e1 + ((1/2 : ℂ) * I) * e2 + (-1/2 : ℂ) * e3 + ((1/4 : ℂ) * I) * e4 + ((1/4 : ℂ) * I) * e5 + ((1/2 : ℂ) * I) * e6 + (1 : ℂ) * e7 + (1/2 : ℂ) * e8 + ((1/2 : ℂ) * I) * e9 + (-1/2 : ℂ) * e10 + ((1/4 : ℂ) * I) * e11 + ((1/2 : ℂ) * I) * e12 + ((1/4 : ℂ) * I) * e13
  · change N 3 3 0 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e14
  · change N 3 3 0 2 = (-1 : ℂ) * N 0 0 0 2 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e15 + (-1/2 : ℂ) * e16 + ((1/4 : ℂ) * I) * e17 + ((1/2 : ℂ) * I) * e18 + (-1/2 : ℂ) * e19 + ((1/4 : ℂ) * I) * e20 + ((1/4 : ℂ) * I) * e21 + ((1/2 : ℂ) * I) * e22 + ((1/4 : ℂ) * I) * e23 + (1 : ℂ) * e24 + (1/2 : ℂ) * e25 + ((1/2 : ℂ) * I) * e26 + (-1/2 : ℂ) * e27 + ((1/2 : ℂ) * I) * e28
  · change N 3 3 0 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e29
  · change N 3 3 1 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e30
  · change N 3 3 1 1 = (-1 : ℂ) * N 0 0 0 0 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e31 + (1/2 : ℂ) * e10 + ((-1/4 : ℂ) * I) * e11 + ((-1/2 : ℂ) * I) * e12 + ((-1/4 : ℂ) * I) * e13 + (-1 : ℂ) * e32 + (1/2 : ℂ) * e3 + ((-1/4 : ℂ) * I) * e4 + ((-1/4 : ℂ) * I) * e5 + ((-1/2 : ℂ) * I) * e6 + (2 : ℂ) * e33 + (-1/2 : ℂ) * e1 + ((1/2 : ℂ) * I) * e2 + (1/2 : ℂ) * e8 + ((1/2 : ℂ) * I) * e9
  · change N 3 3 1 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e34
  · change N 3 3 1 3 = (-1 : ℂ) * N 0 0 0 2 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e35 + (1/2 : ℂ) * e25 + ((1/2 : ℂ) * I) * e26 + (1/2 : ℂ) * e16 + ((-1/4 : ℂ) * I) * e17 + ((-1/2 : ℂ) * I) * e18 + (1/2 : ℂ) * e19 + ((-1/4 : ℂ) * I) * e20 + ((-1/4 : ℂ) * I) * e21 + ((-1/2 : ℂ) * I) * e22 + (-1/2 : ℂ) * e27 + ((1/2 : ℂ) * I) * e28 + (-1 : ℂ) * e36 + ((-1/4 : ℂ) * I) * e23 + (2 : ℂ) * e37
  · change N 3 3 2 0 = (-1 : ℂ) * N 0 0 0 2 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e38 + (-1 : ℂ) * e35 + (1/2 : ℂ) * e25 + ((1/2 : ℂ) * I) * e26 + (1/2 : ℂ) * e16 + ((-1/4 : ℂ) * I) * e17 + ((-1/2 : ℂ) * I) * e18 + (1/2 : ℂ) * e19 + ((-1/4 : ℂ) * I) * e20 + ((-1/4 : ℂ) * I) * e21 + ((-1/2 : ℂ) * I) * e22 + (-1/2 : ℂ) * e27 + ((1/2 : ℂ) * I) * e28 + (-1 : ℂ) * e36 + ((-1/4 : ℂ) * I) * e23 + (2 : ℂ) * e37
  · change N 3 3 2 1 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e39
  · change N 3 3 2 2 = (-1 : ℂ) * N 0 0 0 0 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e31 + (1/2 : ℂ) * e10 + ((-1/4 : ℂ) * I) * e11 + ((-1/2 : ℂ) * I) * e12 + ((-1/4 : ℂ) * I) * e13 + (-1 : ℂ) * e32 + (1/2 : ℂ) * e3 + ((-1/4 : ℂ) * I) * e4 + ((-1/4 : ℂ) * I) * e5 + ((-1/2 : ℂ) * I) * e6 + (-2 : ℂ) * e40 + (2 : ℂ) * e33 + (-1/2 : ℂ) * e1 + ((1/2 : ℂ) * I) * e2 + (1/2 : ℂ) * e8 + ((1/2 : ℂ) * I) * e9
  · change N 3 3 2 3 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((-1 : ℂ) * I) * e41
  · change N 3 3 3 0 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e42
  · change N 3 3 3 1 = (-1 : ℂ) * N 0 0 0 2 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-2 : ℂ) * e43 + (-1 : ℂ) * e15 + (-1/2 : ℂ) * e16 + ((1/4 : ℂ) * I) * e17 + ((1/2 : ℂ) * I) * e18 + (-1/2 : ℂ) * e19 + ((1/4 : ℂ) * I) * e20 + ((1/4 : ℂ) * I) * e21 + ((1/2 : ℂ) * I) * e22 + ((1/4 : ℂ) * I) * e23 + (1 : ℂ) * e24 + (1/2 : ℂ) * e25 + ((1/2 : ℂ) * I) * e26 + (-1/2 : ℂ) * e27 + ((1/2 : ℂ) * I) * e28
  · change N 3 3 3 2 = 0
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) ((1 : ℂ) * I) * e44
  · change N 3 3 3 3 = (-1 : ℂ) * N 0 0 0 0 
    linear_combination (norm := (ring_nf; try simp only [I_sq]; try ring)) (-1 : ℂ) * e0 + (-1/2 : ℂ) * e1 + ((1/2 : ℂ) * I) * e2 + (-1/2 : ℂ) * e3 + ((1/4 : ℂ) * I) * e4 + ((1/4 : ℂ) * I) * e5 + ((1/2 : ℂ) * I) * e6 + (1 : ℂ) * e7 + (1/2 : ℂ) * e8 + ((1/2 : ℂ) * I) * e9 + (-1/2 : ℂ) * e10 + ((1/4 : ℂ) * I) * e11 + ((1/2 : ℂ) * I) * e12 + ((1/4 : ℂ) * I) * e13 + (-2 : ℂ) * e45

end AimProofs.Lorentz
