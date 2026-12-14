/- Copyright (C) 2026 Eric Brown -/
/-
Two explicit antisymmetric two-particle states on four points. They show that for correlated states the
delocalization index can be negative and so can the localization index, although the sum rule still holds.
-/
import Mathlib.Analysis.Real.Sqrt
import Mathlib.LinearAlgebra.Matrix.Notation
import AimProofs.IndicesStatistics

open MeasureTheory Set Finset

namespace AimProofs.Indices

/-- The law of two particles on four points with chance `T a b ^ 2` of the ordered positions `(a, b)`. -/
noncomputable def tableLaw (T : Fin 4 → Fin 4 → ℝ) : Measure (Fin 2 → Fin 4) :=
  ∑ x : Fin 2 → Fin 4, ENNReal.ofReal (T (x 0) (x 1) ^ 2) • Measure.dirac x

theorem integral_tableLaw (T : Fin 4 → Fin 4 → ℝ) (f : (Fin 2 → Fin 4) → ℝ) :
    ∫ x, f x ∂tableLaw T = ∑ a, ∑ b, T a b ^ 2 * f ![a, b] := by
  unfold tableLaw
  rw [integral_finsetSum_measure fun x _ => (integrable_dirac (by simp)).smul_measure ENNReal.ofReal_ne_top]
  simp_rw [integral_smul_measure, integral_dirac, ENNReal.toReal_ofReal (sq_nonneg _), smul_eq_mul]
  rw [← (finTwoArrowEquiv (Fin 4)).symm.sum_comp, Fintype.sum_prod_type]
  rfl

/-- Amplitudes: `c` on the determinant of points 0 and 1, `s` on that of points 2 and 3. -/
def twoPairs (c s : ℝ) : Fin 4 → Fin 4 → ℝ :=
  ![![0, c, 0, 0], ![-c, 0, 0, 0], ![0, 0, 0, s], ![0, 0, -s, 0]]

theorem twoPairs_antisymm (c s : ℝ) (a b : Fin 4) : twoPairs c s a b = -twoPairs c s b a := by
  fin_cases a <;> fin_cases b <;> simp [twoPairs]

theorem twoPairs_norm (c s : ℝ) : ∑ a, ∑ b, twoPairs c s a b ^ 2 = 2 * c ^ 2 + 2 * s ^ 2 := by
  simp [twoPairs, Fin.sum_univ_four]
  ring

/-- **A negative delocalization index.** There is a normalised antisymmetric two-particle amplitude and two disjoint
regions whose delocalization index is negative. -/
theorem exists_negative_deloc :
    ∃ T : Fin 4 → Fin 4 → ℝ, (∀ a b, T a b = -T b a) ∧ ∑ a, ∑ b, T a b ^ 2 = 1
      ∧ Disjoint ({0} : Set (Fin 4)) {1} ∧ deloc (tableLaw T) {0} {1} = -(1 / 2) := by
  refine ⟨twoPairs (1 / 2) (1 / 2), twoPairs_antisymm _ _, ?_, by simp, ?_⟩
  · rw [twoPairs_norm]
    norm_num
  simp only [deloc, ncov, pop, integral_tableLaw, count, Fin.sum_univ_two]
  simp [twoPairs, Fin.sum_univ_four]
  norm_num

/-- **A negative localization index.** There is a normalised antisymmetric two-particle amplitude and a region whose
localization index is negative: its number variance exceeds its population. -/
theorem exists_negative_loc :
    ∃ T : Fin 4 → Fin 4 → ℝ, (∀ a b, T a b = -T b a) ∧ ∑ a, ∑ b, T a b ^ 2 = 1
      ∧ loc (tableLaw T) ({0, 1} : Set (Fin 4)) = -(1 / 4) := by
  have h1 : Real.sqrt (1 / 8) ^ 2 = 1 / 8 := Real.sq_sqrt (by norm_num)
  have h3 : Real.sqrt (3 / 8) ^ 2 = 3 / 8 := Real.sq_sqrt (by norm_num)
  refine ⟨twoPairs (Real.sqrt (1 / 8)) (Real.sqrt (3 / 8)), twoPairs_antisymm _ _, ?_, ?_⟩
  · rw [twoPairs_norm, h1, h3]
    norm_num
  simp only [loc, ncov, pop, integral_tableLaw, count, Fin.sum_univ_two]
  simp [twoPairs, Fin.sum_univ_four, h1, h3]
  norm_num

end AimProofs.Indices
