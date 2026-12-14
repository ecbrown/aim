/- Copyright (C) 2026 Eric Brown -/
/-
Populations, number covariances and localization and delocalization indices of a single determinant of orthonormal
spin orbitals (register G1, B3, B2). `α` may be space times spin with the sum over spin in `μ`.
-/
import AimProofs.IndicesAndreief
import AimProofs.IndicesStatistics
import AimProofs.IndicesTraces

open MeasureTheory Set Matrix Complex ComplexConjugate Finset
open scoped ComplexOrder

namespace AimProofs.Indices

variable {α : Type*} [MeasurableSpace α] {μ : Measure α} [SigmaFinite μ] {N : ℕ} {φ : Fin N → α → ℂ}

theorem ofReal_indicator (A : Set α) (y : α) :
    ((A.indicator (fun _ => (1 : ℝ)) y : ℝ) : ℂ) = A.indicator (fun _ => (1 : ℂ)) y := by
  by_cases h : y ∈ A <;> simp [h]

variable (hφ : ∀ i, MemLp (φ i) 2 μ) (ho : Orthonormal' μ φ)
include hφ ho

/-- The population of a region is the trace of its overlap matrix. -/
theorem pop_detLaw {A : Set α} (hA : MeasurableSet A) :
    (pop (detLaw μ φ) A : ℂ) = (aom μ φ A).trace := by
  have := isProbabilityMeasure_detLaw hφ ho
  have e : (pop (detLaw μ φ) A : ℂ) = ∑ j : Fin N, ∫ x, A.indicator (fun _ => (1 : ℂ)) (x j) ∂detLaw μ φ := by
    unfold pop count
    rw [integral_finsetSum _ fun j _ => integrable_ind hA j, ofReal_sum]
    refine sum_congr rfl fun j _ => ?_
    rw [← integral_complex_ofReal]
    simp_rw [ofReal_indicator]
  rcases Nat.eq_zero_or_pos N with h | h
  · subst h
    rw [e]
    simp [Matrix.trace]
  have hN : (N : ℂ) ≠ 0 := by exact_mod_cast h.ne'
  refine mul_left_cancel₀ hN ?_
  rw [e, mul_sum, sum_congr rfl fun j _ => integral_one_particle hφ ho hA j]
  simp

/-- The mean number of ordered pairs in `A × B` is `tr S^A tr S^B - tr (S^A S^B)`. -/
theorem pairs_detLaw {A B : Set α} (hA : MeasurableSet A) (hB : MeasurableSet B) :
    (pairs (detLaw μ φ) A B : ℂ)
      = (aom μ φ A).trace * (aom μ φ B).trace - (aom μ φ A * aom μ φ B).trace := by
  have := isProbabilityMeasure_detLaw hφ ho
  set T := (aom μ φ A).trace * (aom μ φ B).trace - (aom μ φ A * aom μ φ B).trace with hT
  have e : (pairs (detLaw μ φ) A B : ℂ) = ∑ j : Fin N, ∑ k ∈ univ.erase j,
      ∫ x, A.indicator (fun _ => (1 : ℂ)) (x j) * B.indicator (fun _ => (1 : ℂ)) (x k) ∂detLaw μ φ := by
    unfold pairs
    rw [integral_finsetSum _ fun j _ => integrable_finsetSum _ fun k _ => integrable_ind_mul hA hB j k,
      ofReal_sum]
    refine sum_congr rfl fun j _ => ?_
    rw [integral_finsetSum _ fun k _ => integrable_ind_mul hA hB j k, ofReal_sum]
    refine sum_congr rfl fun k _ => ?_
    rw [← integral_complex_ofReal]
    simp_rw [ofReal_mul, ofReal_indicator]
  match N, φ, hφ, ho, T, hT, e with
  | 0, φ, _, _, T, hT, e =>
    rw [e, hT]
    simp [Matrix.trace]
  | 1, φ, _, _, T, hT, e =>
    rw [e, hT]
    simp [Matrix.trace, Matrix.mul_apply]
  | n + 2, φ, hφ, ho, T, hT, e =>
    have hN : ((n + 2 : ℕ) : ℂ) * (((n + 2 : ℕ) : ℂ) - 1) ≠ 0 := by
      refine mul_ne_zero (by exact_mod_cast Nat.succ_ne_zero (n + 1)) ?_
      have : ((n + 2 : ℕ) : ℂ) - 1 = ((n + 1 : ℕ) : ℂ) := by
        push_cast
        ring
      rw [this]
      exact_mod_cast Nat.succ_ne_zero n
    refine mul_left_cancel₀ hN ?_
    have : ∀ j : Fin (n + 2), ∀ k ∈ univ.erase j, ((n + 2 : ℕ) : ℂ) * (((n + 2 : ℕ) : ℂ) - 1)
        * ∫ x, A.indicator (fun _ => (1 : ℂ)) (x j) * B.indicator (fun _ => (1 : ℂ)) (x k) ∂detLaw μ φ = T := by
      intro j k hk
      rw [hT]
      exact integral_two_particles hφ ho hA hB (ne_of_mem_erase hk).symm
    rw [e, mul_sum]
    simp_rw [mul_sum]
    rw [sum_congr rfl fun j _ => sum_congr rfl (this j)]
    simp only [sum_const, card_erase_of_mem (mem_univ _), card_univ, Fintype.card_fin, nsmul_eq_mul]
    push_cast
    ring

/-- The number covariance of two regions is `tr S^(A ∩ B) - tr (S^A S^B)`. -/
theorem ncov_detLaw {A B : Set α} (hA : MeasurableSet A) (hB : MeasurableSet B) :
    (ncov (detLaw μ φ) A B : ℂ) = (aom μ φ (A ∩ B)).trace - (aom μ φ A * aom μ φ B).trace := by
  have := isProbabilityMeasure_detLaw hφ ho
  rw [ncov_eq_pairs hA hB]
  push_cast
  rw [pairs_detLaw hφ ho hA hB, pop_detLaw hφ ho (hA.inter hB), pop_detLaw hφ ho hA, pop_detLaw hφ ho hB]
  ring

/-- The localization index of a region is `tr (S^A S^A)`. -/
theorem loc_detLaw {A : Set α} (hA : MeasurableSet A) :
    (loc (detLaw μ φ) A : ℂ) = (aom μ φ A * aom μ φ A).trace := by
  rw [loc, ofReal_sub, pop_detLaw hφ ho hA, ncov_detLaw hφ ho hA hA, inter_self]
  ring

/-- The delocalization index of two disjoint regions is `2 tr (S^A S^B)`. -/
theorem deloc_detLaw {A B : Set α} (hA : MeasurableSet A) (hB : MeasurableSet B) (h : Disjoint A B) :
    (deloc (detLaw μ φ) A B : ℂ) = 2 * (aom μ φ A * aom μ φ B).trace := by
  rw [deloc, ofReal_mul, ncov_detLaw hφ ho hA hB, h.inter_eq]
  have : aom μ φ (∅ : Set α) = 0 := by
    ext i j
    simp [aom]
  rw [this, trace_zero]
  push_cast
  ring

/-- For a determinant: the localization index is not negative. -/
theorem loc_detLaw_nonneg {A : Set α} (hA : MeasurableSet A) : 0 ≤ loc (detLaw μ φ) A := by
  have h := trace_mul_nonneg (aom_posSemidef hφ A) (aom_posSemidef hφ A)
  rw [← loc_detLaw hφ ho hA] at h
  exact_mod_cast h

/-- For a determinant: the delocalization index of disjoint regions is not negative. -/
theorem deloc_detLaw_nonneg {A B : Set α} (hA : MeasurableSet A) (hB : MeasurableSet B) (h : Disjoint A B) :
    0 ≤ deloc (detLaw μ φ) A B := by
  have h' := mul_nonneg (zero_le_two (α := ℂ)) (trace_mul_nonneg (aom_posSemidef hφ A) (aom_posSemidef hφ B))
  rw [← deloc_detLaw hφ ho hA hB h] at h'
  exact_mod_cast h'

/-- For a determinant: half the delocalization index of disjoint regions is at most the number variance of
either, hence at most its population. -/
theorem half_deloc_le_ncov {A B : Set α} (hA : MeasurableSet A) (hB : MeasurableSet B) (h : Disjoint A B) :
    deloc (detLaw μ φ) A B / 2 ≤ ncov (detLaw μ φ) A A := by
  have rest := trace_mul_nonneg (aom_posSemidef hφ A) (aom_posSemidef hφ (A ∪ B)ᶜ)
  have split : aom μ φ (A ∪ B)ᶜ = 1 - aom μ φ A - aom μ φ B := by
    have u : aom μ φ (A ∪ B) = aom μ φ A + aom μ φ B := by
      ext i j
      exact setIntegral_union h hB (integrable_conj_mul hφ i j).integrableOn
        (integrable_conj_mul hφ i j).integrableOn
    rw [← ho, ← aom_add_compl hφ (hA.union hB), u]
    abel
  have e : (aom μ φ A * aom μ φ (A ∪ B)ᶜ).trace
      = (ncov (detLaw μ φ) A A : ℂ) - (deloc (detLaw μ φ) A B : ℂ) / 2 := by
    rw [split, ncov_detLaw hφ ho hA hA, deloc_detLaw hφ ho hA hB h, inter_self, Matrix.mul_sub, Matrix.mul_sub,
      Matrix.mul_one, trace_sub, trace_sub]
    ring
  rw [e] at rest
  have : (0 : ℝ) ≤ ncov (detLaw μ φ) A A - deloc (detLaw μ φ) A B / 2 := by exact_mod_cast rest
  linarith

/-- For a determinant: the number variance of a region is at most a quarter of the number of particles. -/
theorem ncov_detLaw_le_quarter {A : Set α} (hA : MeasurableSet A) : ncov (detLaw μ φ) A A ≤ N / 4 := by
  have e : (ncov (detLaw μ φ) A A : ℂ) = (aom μ φ A - aom μ φ A * aom μ φ A).trace := by
    rw [ncov_detLaw hφ ho hA hA, inter_self, trace_sub]
  have h := trace_sub_sq_le (aom_posSemidef hφ A) (one_sub_aom_posSemidef hφ ho hA)
  rw [← e, ofReal_re, Fintype.card_fin] at h
  exact h

/-- For a determinant: the localization index equals the population exactly when the overlap matrix of the region
is a projection. -/
theorem loc_eq_pop_iff {A : Set α} (hA : MeasurableSet A) :
    loc (detLaw μ φ) A = pop (detLaw μ φ) A ↔ aom μ φ A * aom μ φ A = aom μ φ A := by
  rw [← trace_sub_sq_eq_zero_iff (aom_posSemidef hφ A) (one_sub_aom_posSemidef hφ ho hA)]
  have e : (aom μ φ A - aom μ φ A * aom μ φ A).trace.re = ncov (detLaw μ φ) A A := by
    rw [trace_sub, ← pop_detLaw hφ ho hA, ← loc_detLaw hφ ho hA, ← ofReal_sub, ofReal_re, loc]
    ring
  rw [e, loc, sub_eq_self]

omit ho in
/-- A region partition of the one-particle space is almost surely a partition for every particle of the
determinant. -/
theorem surePartition_detLaw {κ : Type*} [Fintype κ] {P : κ → Set α} (hP : RegionPartition μ P) :
    SurePartition (detLaw μ φ) P := by
  have one : ∀ᵐ y ∂μ, ∃! a, y ∈ P a := by
    have d : ∀ᵐ y ∂μ, ∀ a b, y ∈ P a → y ∈ P b → a = b := by
      refine ae_all_iff.2 fun a => ae_all_iff.2 fun b => ?_
      by_cases h : a = b
      · exact Filter.Eventually.of_forall fun _ _ _ => h
      refine (measure_eq_zero_iff_ae_notMem.1 (hP.disjoint h)).mono fun y hy ha hb => ?_
      exact absurd ⟨ha, hb⟩ hy
    filter_upwards [hP.covers, d] with y ⟨a, ha⟩ h
    exact ⟨a, ha, fun b hb => h b a hb ha⟩
  have all : ∀ᵐ x ∂(Measure.pi fun _ : Fin N => μ), ∀ j, ∃! a, x j ∈ P a :=
    ae_all_iff.2 fun j => (Measure.quasiMeasurePreserving_eval (μ := fun _ : Fin N => μ) j).ae one
  exact (withDensity_absolutelyContinuous _ _).ae_le all

/-- **Sum rule for a determinant**, in overlap matrices, derived from the state. -/
theorem sum_rule_detLaw {κ : Type*} [Fintype κ] [DecidableEq κ] {P : κ → Set α} (hP : RegionPartition μ P)
    (a : κ) : loc (detLaw μ φ) (P a) + 1 / 2 * ∑ b ∈ univ.erase a, deloc (detLaw μ φ) (P a) (P b)
      = pop (detLaw μ φ) (P a) := by
  have := isProbabilityMeasure_detLaw hφ ho
  exact loc_add_half_sum_deloc hP.measurable (surePartition_detLaw hφ hP) a

end AimProofs.Indices

namespace AimProofs.Indices

variable {α : Type*} [MeasurableSpace α] {μ : Measure α} [SigmaFinite μ] {φ : Fin 1 → α → ℂ}

/-- **One particle.** There are no pairs, the localization index is the square of the population and the
delocalization index of disjoint regions is twice the product of the populations. -/
theorem one_particle (hφ : ∀ i, MemLp (φ i) 2 μ) (ho : Orthonormal' μ φ) {A B : Set α} (hA : MeasurableSet A)
    (hB : MeasurableSet B) :
    pairs (detLaw μ φ) A B = 0 ∧ loc (detLaw μ φ) A = pop (detLaw μ φ) A ^ 2
      ∧ (Disjoint A B → deloc (detLaw μ φ) A B = 2 * pop (detLaw μ φ) A * pop (detLaw μ φ) B) := by
  have := isProbabilityMeasure_detLaw hφ ho
  have z : ∀ C D : Set α, pairs (detLaw μ φ) C D = 0 := by
    intro C D
    have : ∀ j : Fin 1, univ.erase j = ∅ := fun j => by
      rw [Subsingleton.elim j 0]
      rfl
    simp [pairs, this]
  refine ⟨z A B, ?_, fun h => ?_⟩
  · rw [loc_eq_pairs hA, z, sub_zero]
  · rw [deloc_eq_pairs hA hB h, z, sub_zero, mul_assoc]

end AimProofs.Indices
