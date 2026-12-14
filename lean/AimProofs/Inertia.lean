/- Copyright (C) 2026 Eric Brown -/
/-
Rank and signature of a real symmetric matrix, as used for the type (rank, signature) of a critical point of the
electron density. The matrix `H` stands for the Hessian at the critical point.

Sylvester's law of inertia itself is Mathlib's (`Mathlib/LinearAlgebra/QuadraticForm/Signature.lean`); the
statements here connect it to the eigenvalue counts of a matrix.
-/
import Mathlib.Analysis.Matrix.Spectrum
import Mathlib.LinearAlgebra.QuadraticForm.Signature
import Mathlib.LinearAlgebra.QuadraticForm.Basic

open Matrix QuadraticMap

namespace AimProofs

variable {m : Type*} [Fintype m] [DecidableEq m]

/-- Number of positive eigenvalues of a real symmetric matrix, with multiplicity. -/
noncomputable def numPos {H : Matrix m m ℝ} (hH : H.IsHermitian) : ℕ :=
  {i | 0 < hH.eigenvalues i}.ncard

/-- Number of negative eigenvalues of a real symmetric matrix, with multiplicity. -/
noncomputable def numNeg {H : Matrix m m ℝ} (hH : H.IsHermitian) : ℕ :=
  {i | hH.eigenvalues i < 0}.ncard

/-- A congruence by an invertible matrix gives an equivalent quadratic form. -/
theorem equivalent_congruence (H P : Matrix m m ℝ) (hP : IsUnit P.det) :
    Equivalent H.toQuadraticForm' (Pᵀ * H * P).toQuadraticForm' := by
  have hP' : IsUnit P := (Matrix.isUnit_iff_isUnit_det P).2 hP
  let e : (m → ℝ) ≃ₗ[ℝ] (m → ℝ) := Matrix.toLinearEquiv' P hP'.invertible
  have key : (Pᵀ * H * P).toQuadraticForm' = H.toQuadraticForm'.comp (e : (m → ℝ) →ₗ[ℝ] (m → ℝ)) := by
    ext x
    have he : (e : (m → ℝ) →ₗ[ℝ] (m → ℝ)) x = P *ᵥ x := by
      simp [e, Matrix.toLinearEquiv'_apply]
    rw [QuadraticMap.comp_apply, he]
    simp only [Matrix.toQuadraticForm', LinearMap.BilinMap.toQuadraticMap_apply,
      Matrix.toLinearMap₂'_apply']
    rw [← Matrix.mulVec_mulVec, ← Matrix.mulVec_mulVec, Matrix.dotProduct_mulVec, Matrix.vecMul_transpose]
  rw [key]
  exact ⟨isometryEquivOfCompLinearEquiv _ e⟩

/-- The quadratic form of a diagonal matrix is a weighted sum of squares. -/
theorem toQuadraticForm_diagonal (d : m → ℝ) :
    (Matrix.diagonal d).toQuadraticForm' = weightedSumSquares ℝ d := by
  ext x
  simp only [Matrix.toQuadraticForm', LinearMap.BilinMap.toQuadraticMap_apply,
    Matrix.toLinearMap₂'_apply', weightedSumSquares_apply, dotProduct, Matrix.mulVec_diagonal,
    smul_eq_mul]
  exact Finset.sum_congr rfl fun i _ => by ring

/-- A real symmetric matrix has the quadratic form of the weighted sum of squares of its eigenvalues. -/
theorem equivalent_eigenvalues {H : Matrix m m ℝ} (hH : H.IsHermitian) :
    Equivalent H.toQuadraticForm' (weightedSumSquares ℝ hH.eigenvalues) := by
  set U : Matrix m m ℝ := (hH.eigenvectorUnitary : Matrix m m ℝ) with hU
  have hUU : Uᵀ * U = 1 := by
    have := Unitary.coe_star_mul_self hH.eigenvectorUnitary
    rwa [Matrix.star_eq_conjTranspose, Matrix.conjTranspose_eq_transpose_of_trivial] at this
  have hdet : IsUnit U.det := by
    have := congrArg Matrix.det hUU
    rw [Matrix.det_mul, Matrix.det_one] at this
    exact IsUnit.of_mul_eq_one_right _ this
  have hD : Uᵀ * H * U = Matrix.diagonal hH.eigenvalues := by
    have := hH.conjStarAlgAut_star_eigenvectorUnitary
    rw [Unitary.conjStarAlgAut_star_apply, Matrix.star_eq_conjTranspose,
      Matrix.conjTranspose_eq_transpose_of_trivial] at this
    simpa [hU, Function.comp_def] using this
  have := equivalent_congruence H U hdet
  rwa [hD, toQuadraticForm_diagonal] at this

/-- The positive index of the quadratic form is the number of positive eigenvalues. -/
theorem sigPos_eq_numPos {H : Matrix m m ℝ} (hH : H.IsHermitian) :
    sigPos H.toQuadraticForm' = numPos hH :=
  QuadraticForm.sigPos_of_equiv_weightedSumSquares (equivalent_eigenvalues hH)

/-- The negative index of the quadratic form is the number of negative eigenvalues. -/
theorem sigNeg_eq_numNeg {H : Matrix m m ℝ} (hH : H.IsHermitian) :
    sigNeg H.toQuadraticForm' = numNeg hH :=
  QuadraticForm.sigNeg_of_equiv_weightedSumSquares (equivalent_eigenvalues hH)

/-- The rank is the number of positive plus the number of negative eigenvalues. -/
theorem rank_eq_numPos_add_numNeg {H : Matrix m m ℝ} (hH : H.IsHermitian) :
    H.rank = numPos hH + numNeg hH := by
  classical
  rw [hH.rank_eq_card_non_zero_eigs, numPos, numNeg, Fintype.card_subtype, ← Set.ncard_union_eq,
    ← Set.ncard_coe_finset]
  · congr 1
    ext i
    simp only [Finset.coe_filter, Finset.mem_univ, true_and, Set.mem_union, Set.mem_ofPred_eq]
    rw [ne_iff_lt_or_gt, or_comm]
  · rw [Set.disjoint_left]
    intro i hi hi'
    exact lt_asymm (α := ℝ) hi hi'

/-- The type of a critical point does not depend on the linear coordinates: for invertible `P`, the matrices
`H` and `Pᵀ H P` have the same numbers of positive and of negative eigenvalues, and the same rank. -/
theorem type_invariant_under_congruence {H P : Matrix m m ℝ} (hH : H.IsHermitian) (hP : IsUnit P.det)
    (hH' : (Pᵀ * H * P).IsHermitian) :
    numPos hH' = numPos hH ∧ numNeg hH' = numNeg hH ∧ (Pᵀ * H * P).rank = H.rank := by
  have h := equivalent_congruence H P hP
  have hp : numPos hH' = numPos hH := by
    rw [← sigPos_eq_numPos, ← sigPos_eq_numPos]
    exact h.sigPos_eq.symm
  have hn : numNeg hH' = numNeg hH := by
    rw [← sigNeg_eq_numNeg, ← sigNeg_eq_numNeg]
    exact h.sigNeg_eq.symm
  refine ⟨hp, hn, ?_⟩
  rw [rank_eq_numPos_add_numNeg hH', rank_eq_numPos_add_numNeg hH, hp, hn]

end AimProofs
