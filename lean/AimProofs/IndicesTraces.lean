/- Copyright (C) 2026 Eric Brown -/
/-
Trace and spectrum facts for overlap matrices: nonnegativity of the trace of a product of positive matrices,
eigenvalues between zero and one, and the generating function and cumulants of a region's particle number.
-/
import Mathlib.Analysis.Matrix.Spectrum
import Mathlib.Analysis.Matrix.PosDef
import Mathlib.Analysis.Complex.Order
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.ExpDeriv

open Matrix Complex Finset
open scoped ComplexOrder

namespace AimProofs.Indices

variable {ι : Type*} [Fintype ι] [DecidableEq ι] {S A B : Matrix ι ι ℂ}

/-- A function of a Hermitian matrix in its eigenbasis. -/
noncomputable def spectralMap (hS : S.IsHermitian) (f : ℝ → ℂ) : Matrix ι ι ℂ :=
  Unitary.conjStarAlgAut ℂ (Matrix ι ι ℂ) hS.eigenvectorUnitary (diagonal fun i => f (hS.eigenvalues i))

theorem spectralMap_id (hS : S.IsHermitian) : spectralMap hS (fun p => (p : ℂ)) = S :=
  hS.spectral_theorem.symm

theorem spectralMap_mul (hS : S.IsHermitian) (f g : ℝ → ℂ) :
    spectralMap hS f * spectralMap hS g = spectralMap hS fun p => f p * g p := by
  simp only [spectralMap, ← map_mul, diagonal_mul_diagonal]

theorem spectralMap_add (hS : S.IsHermitian) (f g : ℝ → ℂ) :
    spectralMap hS f + spectralMap hS g = spectralMap hS fun p => f p + g p := by
  simp only [spectralMap, ← map_add, diagonal_add]

theorem spectralMap_sub (hS : S.IsHermitian) (f g : ℝ → ℂ) :
    spectralMap hS f - spectralMap hS g = spectralMap hS fun p => f p - g p := by
  simp only [spectralMap, ← map_sub, diagonal_sub]

theorem spectralMap_smul (hS : S.IsHermitian) (c : ℂ) (f : ℝ → ℂ) :
    c • spectralMap hS f = spectralMap hS fun p => c * f p := by
  simp only [spectralMap, ← map_smul, ← diagonal_smul]
  rfl

theorem spectralMap_one (hS : S.IsHermitian) : spectralMap hS (fun _ => 1) = 1 := by
  simp [spectralMap]

theorem trace_spectralMap (hS : S.IsHermitian) (f : ℝ → ℂ) :
    (spectralMap hS f).trace = ∑ i, f (hS.eigenvalues i) := by
  rw [spectralMap, Unitary.conjStarAlgAut_apply, trace_mul_cycle, Unitary.coe_star_mul_self, one_mul,
    trace_diagonal]

theorem det_spectralMap (hS : S.IsHermitian) (f : ℝ → ℂ) :
    (spectralMap hS f).det = ∏ i, f (hS.eigenvalues i) := by
  rw [spectralMap, Unitary.conjStarAlgAut_apply, det_mul, det_mul, mul_right_comm, ← det_mul,
    Unitary.mul_star_self_of_mem hS.eigenvectorUnitary.2, det_one, one_mul, det_diagonal]

/-- The trace of a product of two positive semidefinite matrices is not negative. -/
theorem trace_mul_nonneg (hA : A.PosSemidef) (hB : B.PosSemidef) : 0 ≤ (A * B).trace := by
  set U : Matrix ι ι ℂ := (hA.1.eigenvectorUnitary : Matrix ι ι ℂ) with hU
  have h : A = U * diagonal (fun i => (hA.1.eigenvalues i : ℂ)) * Uᴴ := by
    conv_lhs => rw [← spectralMap_id hA.1]
    rw [spectralMap, Unitary.conjStarAlgAut_apply]
    rfl
  have e : (A * B).trace = (diagonal (fun i => (hA.1.eigenvalues i : ℂ)) * (Uᴴ * B * U)).trace := by
    conv_lhs => rw [h]
    rw [Matrix.mul_assoc, Matrix.mul_assoc, trace_mul_comm]
    simp only [Matrix.mul_assoc]
  rw [e, trace]
  refine sum_nonneg fun i _ => ?_
  rw [Matrix.diag, diagonal_mul]
  exact mul_nonneg (by exact_mod_cast hA.eigenvalues_nonneg i) ((hB.conjTranspose_mul_mul_same U).diag_nonneg)

section Between

variable (h0 : S.PosSemidef) (h1 : (1 - S).PosSemidef)
include h0 h1

/-- If `S` and `1 - S` are positive semidefinite the eigenvalues of `S` lie between 0 and 1. -/
theorem eigenvalues_mem_unit (i : ι) : 0 ≤ h0.1.eigenvalues i ∧ h0.1.eigenvalues i ≤ 1 := by
  refine ⟨h0.eigenvalues_nonneg i, ?_⟩
  have h := h1.dotProduct_mulVec_nonneg (h0.1.eigenvectorBasis i).ofLp
  have n : star (h0.1.eigenvectorBasis i).ofLp ⬝ᵥ (h0.1.eigenvectorBasis i).ofLp = 1 := by
    rw [dotProduct_comm, ← EuclideanSpace.inner_eq_star_dotProduct, inner_self_eq_norm_sq_to_K,
      h0.1.eigenvectorBasis.orthonormal.1 i]
    simp
  rw [sub_mulVec, one_mulVec, h0.1.mulVec_eigenvectorBasis, dotProduct_sub, dotProduct_smul, n,
    Complex.real_smul, mul_one] at h
  have := (Complex.nonneg_iff.1 h).1
  simp at this
  linarith

omit h1 in
theorem trace_eq_sum_eigenvalues : S.trace = ∑ i, (h0.1.eigenvalues i : ℂ) := by
  conv_lhs => rw [← spectralMap_id h0.1]
  rw [trace_spectralMap]

omit h1 in
theorem trace_sub_sq : (S - S * S).trace
    = ((∑ i, h0.1.eigenvalues i * (1 - h0.1.eigenvalues i) : ℝ) : ℂ) := by
  have : S - S * S = spectralMap h0.1 fun p => (p : ℂ) - p * p := by
    conv_lhs => rw [← spectralMap_id h0.1, spectralMap_mul, spectralMap_sub]
  rw [this, trace_spectralMap]
  push_cast
  exact sum_congr rfl fun i _ => by ring

omit h1 in
theorem trace_third : (S - (3 : ℂ) • (S * S) + (2 : ℂ) • (S * S * S)).trace
    = ((∑ i, h0.1.eigenvalues i * (1 - h0.1.eigenvalues i) * (1 - 2 * h0.1.eigenvalues i) : ℝ) : ℂ) := by
  have : S - (3 : ℂ) • (S * S) + (2 : ℂ) • (S * S * S)
      = spectralMap h0.1 fun p => (p : ℂ) - 3 * (p * p) + 2 * (p * p * p) := by
    conv_lhs => rw [← spectralMap_id h0.1]
    simp only [spectralMap_mul, spectralMap_smul, spectralMap_sub, spectralMap_add]
  rw [this, trace_spectralMap]
  push_cast
  exact sum_congr rfl fun i _ => by ring

/-- `tr (S - S^2)` is not negative. -/
theorem trace_sub_sq_nonneg : 0 ≤ (S - S * S).trace.re := by
  rw [trace_sub_sq h0, ofReal_re]
  exact sum_nonneg fun i _ => mul_nonneg (eigenvalues_mem_unit h0 h1 i).1
    (sub_nonneg.2 (eigenvalues_mem_unit h0 h1 i).2)

/-- `tr (S - S^2)` is at most a quarter of the dimension. -/
theorem trace_sub_sq_le : (S - S * S).trace.re ≤ Fintype.card ι / 4 := by
  rw [trace_sub_sq h0, ofReal_re]
  refine (sum_le_sum (g := fun _ => (1 : ℝ) / 4) fun i _ => ?_).trans_eq ?_
  · nlinarith [sq_nonneg (h0.1.eigenvalues i - 1 / 2)]
  · simp [div_eq_mul_inv]

/-- `tr (S - S^2)` vanishes exactly when `S` is a projection. -/
theorem trace_sub_sq_eq_zero_iff : (S - S * S).trace.re = 0 ↔ S * S = S := by
  constructor
  · intro h
    rw [trace_sub_sq h0, ofReal_re, sum_eq_zero_iff_of_nonneg fun i _ => mul_nonneg
      (eigenvalues_mem_unit h0 h1 i).1 (sub_nonneg.2 (eigenvalues_mem_unit h0 h1 i).2)] at h
    conv_lhs => rw [← spectralMap_id h0.1, spectralMap_mul]
    conv_rhs => rw [← spectralMap_id h0.1]
    unfold spectralMap
    refine congrArg _ (congrArg _ (funext fun i => ?_))
    have : h0.1.eigenvalues i * h0.1.eigenvalues i = h0.1.eigenvalues i := by
      linear_combination -(h i (mem_univ i))
    dsimp only
    exact_mod_cast this
  · intro h
    rw [h, sub_self, trace_zero, zero_re]

omit h1 in
/-- The generating polynomial of the region's particle number factorises over the eigenvalues. -/
theorem det_generating (z : ℂ) :
    (1 - S + z • S).det = ∏ i, (1 - (h0.1.eigenvalues i : ℂ) + z * h0.1.eigenvalues i) := by
  have : 1 - S + z • S = spectralMap h0.1 fun p => 1 - (p : ℂ) + z * p := by
    conv_lhs => rw [← spectralMap_id h0.1, ← spectralMap_one h0.1]
    simp only [spectralMap_smul, spectralMap_sub, spectralMap_add]
  rw [this, det_spectralMap]

end Between

/-- The chance of finding exactly `n` particles, for independent two-valued variables with chances `p i`. -/
noncomputable def bernoulliCount (p : ι → ℝ) (n : ℕ) : ℝ :=
  ∑ T ∈ univ.powersetCard n, (∏ i ∈ T, p i) * ∏ i ∈ univ \ T, (1 - p i)

theorem bernoulliCount_nonneg {p : ι → ℝ} (h : ∀ i, 0 ≤ p i ∧ p i ≤ 1) (n : ℕ) : 0 ≤ bernoulliCount p n :=
  sum_nonneg fun _ _ => mul_nonneg (prod_nonneg fun i _ => (h i).1)
    (prod_nonneg fun i _ => sub_nonneg.2 (h i).2)

theorem sum_bernoulliCount (p : ι → ℝ) (z : ℂ) :
    ∑ n ∈ range (Fintype.card ι + 1), (bernoulliCount p n : ℂ) * z ^ n
      = ∏ i, (1 - (p i : ℂ) + z * p i) := by
  have : ∀ i, 1 - (p i : ℂ) + z * p i = z * p i + (1 - (p i : ℂ)) := fun i => by ring
  simp_rw [this]
  rw [prod_add, sum_powerset, card_univ]
  refine sum_congr rfl fun n _ => ?_
  simp only [bernoulliCount]
  push_cast
  rw [sum_mul]
  refine sum_congr rfl fun T hT => ?_
  rw [prod_mul_distrib, prod_const, (mem_powersetCard.1 hT).2]
  ring

/-- The determinant `det (1 - S + z S)` is a polynomial in `z` whose coefficients are those of a sum of
independent two-valued variables with the eigenvalues of `S` as chances. -/
theorem det_generating_coeffs (h0 : S.PosSemidef) (z : ℂ) :
    (1 - S + z • S).det = ∑ n ∈ range (Fintype.card ι + 1), (bernoulliCount h0.1.eigenvalues n : ℂ) * z ^ n := by
  rw [det_generating h0, sum_bernoulliCount]

section Cumulants

/-- The cumulant generating function of independent two-valued variables with chances `p i`. -/
noncomputable def cgf' (p : ι → ℝ) (t : ℝ) : ℝ :=
  ∑ i, Real.log (1 - p i + p i * Real.exp t)

variable {p : ι → ℝ} (h : ∀ i, 0 ≤ p i ∧ p i ≤ 1)
include h

omit [Fintype ι] [DecidableEq ι] in
theorem arg_pos (i : ι) (t : ℝ) : 0 < 1 - p i + p i * Real.exp t := by
  rcases (h i).2.lt_or_eq with c | c
  · have := mul_nonneg (h i).1 (Real.exp_pos t).le
    linarith
  · rw [c]
    simpa using Real.exp_pos t

omit [DecidableEq ι] in
/-- First derivative of the cumulant generating function. -/
theorem hasDerivAt_cgf' (t : ℝ) :
    HasDerivAt (cgf' p) (∑ i, p i * Real.exp t / (1 - p i + p i * Real.exp t)) t := by
  unfold cgf'
  refine HasDerivAt.fun_sum fun i _ => ?_
  exact (((Real.hasDerivAt_exp t).const_mul (p i)).const_add (1 - p i)).log (arg_pos h i t).ne'

omit [DecidableEq ι] in
theorem hasDerivAt_cgf'_two (t : ℝ) :
    HasDerivAt (fun s => ∑ i, p i * Real.exp s / (1 - p i + p i * Real.exp s))
      (∑ i, p i * (1 - p i) * Real.exp t / (1 - p i + p i * Real.exp t) ^ 2) t := by
  refine HasDerivAt.fun_sum fun i _ => ?_
  have n := (Real.hasDerivAt_exp t).const_mul (p i)
  refine (n.div (n.const_add (1 - p i)) (arg_pos h i t).ne').congr_deriv ?_
  ring

omit [DecidableEq ι] in
theorem hasDerivAt_cgf'_three :
    HasDerivAt (fun s => ∑ i, p i * (1 - p i) * Real.exp s / (1 - p i + p i * Real.exp s) ^ 2)
      (∑ i, p i * (1 - p i) * (1 - 2 * p i)) 0 := by
  refine HasDerivAt.fun_sum fun i _ => ?_
  have n := (Real.hasDerivAt_exp 0).const_mul (p i * (1 - p i))
  have d := (((Real.hasDerivAt_exp 0).const_mul (p i)).const_add (1 - p i)).fun_pow 2
  refine (n.div d (pow_ne_zero 2 (arg_pos h i 0).ne')).congr_deriv ?_
  simp only [Real.exp_zero, mul_one, sub_add_cancel]
  push_cast
  ring

omit [DecidableEq ι] in
/-- The first three cumulants: `sum p`, `sum p (1 - p)` and `sum p (1 - p) (1 - 2 p)`. -/
theorem cumulants_one_two_three :
    deriv (cgf' p) 0 = ∑ i, p i ∧ deriv (deriv (cgf' p)) 0 = ∑ i, p i * (1 - p i)
      ∧ deriv (deriv (deriv (cgf' p))) 0 = ∑ i, p i * (1 - p i) * (1 - 2 * p i) := by
  have d1 : deriv (cgf' p) = fun s => ∑ i, p i * Real.exp s / (1 - p i + p i * Real.exp s) :=
    funext fun s => (hasDerivAt_cgf' h s).deriv
  have d2 : deriv (deriv (cgf' p))
      = fun s => ∑ i, p i * (1 - p i) * Real.exp s / (1 - p i + p i * Real.exp s) ^ 2 := by
    rw [d1]
    exact funext fun s => (hasDerivAt_cgf'_two h s).deriv
  refine ⟨?_, ?_, ?_⟩
  · rw [d1]
    simp
  · rw [d2]
    simp
  · rw [d2]
    exact (hasDerivAt_cgf'_three h).deriv

end Cumulants

/-- For `S` between 0 and 1 the cumulant generating function built from its eigenvalues is the logarithm of
`det (1 - S + e^t S)`, and its first three derivatives at 0 are `tr S`, `tr (S - S^2)` and
`tr (S - 3 S^2 + 2 S^3)`. -/
theorem region_cumulants (h0 : S.PosSemidef) (h1 : (1 - S).PosSemidef) :
    (∀ t : ℝ, cgf' h0.1.eigenvalues t = Real.log (1 - S + (Real.exp t : ℂ) • S).det.re)
      ∧ ((deriv (cgf' h0.1.eigenvalues) (0 : ℝ) : ℝ) : ℂ) = S.trace
      ∧ ((deriv (deriv (cgf' h0.1.eigenvalues)) (0 : ℝ) : ℝ) : ℂ) = (S - S * S).trace
      ∧ ((deriv (deriv (deriv (cgf' h0.1.eigenvalues))) (0 : ℝ) : ℝ) : ℂ)
          = (S - (3 : ℂ) • (S * S) + (2 : ℂ) • (S * S * S)).trace := by
  have h := eigenvalues_mem_unit h0 h1
  obtain ⟨c1, c2, c3⟩ := cumulants_one_two_three h
  refine ⟨fun t => ?_, ?_, ?_, ?_⟩
  · have : (1 - S + (Real.exp t : ℂ) • S).det
        = ((∏ i, (1 - h0.1.eigenvalues i + h0.1.eigenvalues i * Real.exp t) : ℝ) : ℂ) := by
      rw [det_generating h0]
      push_cast
      exact prod_congr rfl fun i _ => by ring
    rw [this, ofReal_re, Real.log_prod fun i _ => (arg_pos h i t).ne']
    rfl
  · rw [c1, trace_eq_sum_eigenvalues h0]
    push_cast
    rfl
  · rw [c2, trace_sub_sq h0]
  · rw [c3, trace_third h0]

end AimProofs.Indices
