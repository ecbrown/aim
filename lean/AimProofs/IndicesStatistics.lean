/- Copyright (C) 2026 Eric Brown -/
/-
Particle numbers of regions for any probability law of the positions of `N` particles: populations, number
covariances, localization and delocalization indices, their sum rule and their group (additivity) formulas.

No antisymmetry, wave function or independence is used: `ν` is any probability measure on configurations, so the
statements hold for every normalised state whose position distribution is `ν` (register B2). The partition into
regions is assumed (register S3).
-/
import Mathlib.MeasureTheory.Integral.Bochner.Set

open MeasureTheory Set Finset

namespace AimProofs.Indices

variable {α : Type*} [MeasurableSpace α] {N : ℕ} {κ : Type*}

/-- The number of the `N` particles of the configuration `x` that lie in `A`. -/
noncomputable def count (A : Set α) (x : Fin N → α) : ℝ :=
  ∑ j, A.indicator (fun _ => (1 : ℝ)) (x j)

/-- The population of a region: the mean number of particles in it. -/
noncomputable def pop (ν : Measure (Fin N → α)) (A : Set α) : ℝ :=
  ∫ x, count A x ∂ν

/-- The covariance of the particle numbers of two regions. -/
noncomputable def ncov (ν : Measure (Fin N → α)) (A B : Set α) : ℝ :=
  (∫ x, count A x * count B x ∂ν) - pop ν A * pop ν B

/-- The localization index: population minus number variance. -/
noncomputable def loc (ν : Measure (Fin N → α)) (A : Set α) : ℝ :=
  pop ν A - ncov ν A A

/-- The delocalization index of two regions: minus twice the number covariance. -/
noncomputable def deloc (ν : Measure (Fin N → α)) (A B : Set α) : ℝ :=
  -2 * ncov ν A B

/-- The mean number of ordered pairs of distinct particles, the first in `A` and the second in `B`: the integral of
the pair density (normalised to `N (N - 1)`) over `A × B`. -/
noncomputable def pairs (ν : Measure (Fin N → α)) (A B : Set α) : ℝ :=
  ∫ x, ∑ j, ∑ k ∈ univ.erase j,
    A.indicator (fun _ => (1 : ℝ)) (x j) * B.indicator (fun _ => (1 : ℝ)) (x k) ∂ν

/-- Almost surely every particle lies in exactly one of the regions `P a`. -/
def SurePartition (ν : Measure (Fin N → α)) (P : κ → Set α) : Prop :=
  ∀ᵐ x ∂ν, ∀ j, ∃! a, x j ∈ P a

/-- Almost surely no particle lies in two of the regions `P a` with `a` in `G`. -/
def SureDisjoint (ν : Measure (Fin N → α)) (P : κ → Set α) (G : Finset κ) : Prop :=
  ∀ᵐ x ∂ν, ∀ j, ∀ a ∈ G, ∀ b ∈ G, x j ∈ P a → x j ∈ P b → a = b

variable {ν : Measure (Fin N → α)}

theorem measurable_ind {A : Set α} (hA : MeasurableSet A) (j : Fin N) :
    Measurable fun x : Fin N → α => A.indicator (fun _ => (1 : ℝ)) (x j) :=
  (measurable_const.indicator hA).comp (measurable_pi_apply j)

theorem ind_nonneg (A : Set α) (y : α) : 0 ≤ A.indicator (fun _ => (1 : ℝ)) y :=
  indicator_nonneg (fun _ _ => zero_le_one) y

theorem ind_le_one (A : Set α) (y : α) : A.indicator (fun _ => (1 : ℝ)) y ≤ 1 :=
  indicator_le_self' (fun _ _ => zero_le_one) y

theorem count_nonneg (A : Set α) (x : Fin N → α) : 0 ≤ count A x :=
  sum_nonneg fun _ _ => ind_nonneg A _

theorem count_le (A : Set α) (x : Fin N → α) : count A x ≤ N := by
  refine (sum_le_sum fun j _ => ind_le_one A (x j)).trans ?_
  simp

theorem measurable_count {A : Set α} (hA : MeasurableSet A) : Measurable (count (N := N) A) :=
  Finset.measurable_fun_sum _ fun j _ => measurable_ind hA j

theorem integrable_ind [IsFiniteMeasure ν] {A : Set α} (hA : MeasurableSet A) (j : Fin N) :
    Integrable (fun x : Fin N → α => A.indicator (fun _ => (1 : ℝ)) (x j)) ν := by
  refine Integrable.of_bound (measurable_ind hA j).aestronglyMeasurable 1 (Filter.Eventually.of_forall fun x => ?_)
  rw [Real.norm_of_nonneg (ind_nonneg _ _)]
  exact ind_le_one _ _

theorem integrable_ind_mul [IsFiniteMeasure ν] {A B : Set α} (hA : MeasurableSet A) (hB : MeasurableSet B)
    (j k : Fin N) : Integrable (fun x : Fin N → α =>
      A.indicator (fun _ => (1 : ℝ)) (x j) * B.indicator (fun _ => (1 : ℝ)) (x k)) ν := by
  refine (integrable_ind hB k).bdd_mul (c := 1) (measurable_ind hA j).aestronglyMeasurable
    (Filter.Eventually.of_forall fun x => ?_)
  rw [Real.norm_of_nonneg (ind_nonneg _ _)]
  exact ind_le_one _ _

theorem integrable_count [IsFiniteMeasure ν] {A : Set α} (hA : MeasurableSet A) : Integrable (count A) ν :=
  integrable_finsetSum _ fun j _ => integrable_ind hA j

theorem integrable_count_mul [IsFiniteMeasure ν] {A B : Set α} (hA : MeasurableSet A) (hB : MeasurableSet B) :
    Integrable (fun x : Fin N → α => count A x * count B x) ν := by
  simp_rw [count, sum_mul_sum]
  exact integrable_finsetSum _ fun j _ => integrable_finsetSum _ fun k _ => integrable_ind_mul hA hB j k

theorem pop_nonneg (A : Set α) : 0 ≤ pop ν A :=
  integral_nonneg fun x => count_nonneg A x

theorem ncov_comm (A B : Set α) : ncov ν A B = ncov ν B A := by
  unfold ncov
  simp_rw [mul_comm]

theorem deloc_comm (A B : Set α) : deloc ν A B = deloc ν B A := by
  rw [deloc, deloc, ncov_comm]

/-- The covariance is the mean product of the deviations from the means. -/
theorem ncov_eq_integral [IsProbabilityMeasure ν] {A B : Set α} (hA : MeasurableSet A) (hB : MeasurableSet B) :
    ncov ν A B = ∫ x, (count A x - pop ν A) * (count B x - pop ν B) ∂ν := by
  have e : ∀ x : Fin N → α, (count A x - pop ν A) * (count B x - pop ν B)
      = count A x * count B x - pop ν B * count A x - pop ν A * count B x + pop ν A * pop ν B := fun x => by ring
  simp_rw [e]
  have h1 := integrable_count_mul (ν := ν) hA hB
  have h2 := (integrable_count (ν := ν) hA).const_mul (pop ν B)
  have h3 := (integrable_count (ν := ν) hB).const_mul (pop ν A)
  rw [integral_add, integral_sub, integral_sub, integral_const_mul, integral_const_mul, integral_const]
  · simp only [ncov, pop, probReal_univ, one_smul]
    ring
  exacts [h1, h2, h1.sub h2, h3, (h1.sub h2).sub h3, integrable_const _]

/-- A number variance is not negative. -/
theorem ncov_self_nonneg [IsProbabilityMeasure ν] {A : Set α} (hA : MeasurableSet A) : 0 ≤ ncov ν A A := by
  rw [ncov_eq_integral hA hA]
  exact integral_nonneg fun x => mul_self_nonneg _

/-- The localization index of a region never exceeds its population, for every state. -/
theorem loc_le_pop [IsProbabilityMeasure ν] {A : Set α} (hA : MeasurableSet A) : loc ν A ≤ pop ν A :=
  sub_le_self _ (ncov_self_nonneg hA)

/-- Number covariance from the pair density: `cov(A, B) = pairs(A, B) + N(A ∩ B) - N(A) N(B)`. -/
theorem ncov_eq_pairs [IsFiniteMeasure ν] {A B : Set α} (hA : MeasurableSet A) (hB : MeasurableSet B) :
    ncov ν A B = pairs ν A B + pop ν (A ∩ B) - pop ν A * pop ν B := by
  have e : ∀ x : Fin N → α, count A x * count B x
      = (∑ j, ∑ k ∈ univ.erase j, A.indicator (fun _ => (1 : ℝ)) (x j) * B.indicator (fun _ => (1 : ℝ)) (x k))
        + count (A ∩ B) x := by
    intro x
    rw [count, count, count, sum_mul_sum, ← sum_add_distrib]
    refine sum_congr rfl fun j _ => ?_
    rw [← sum_erase_add univ _ (mem_univ j)]
    congr 1
    by_cases ha : x j ∈ A <;> by_cases hb : x j ∈ B <;> simp [ha, hb]
  simp_rw [ncov, pairs, pop, e]
  rw [integral_add _ (integrable_count (hA.inter hB))]
  exact integrable_finsetSum _ fun j _ => integrable_finsetSum _ fun k _ => integrable_ind_mul hA hB j k

/-- The localization index is minus the exchange-correlation count of the region with itself,
`N(A)^2 - pairs(A, A)`. -/
theorem loc_eq_pairs [IsFiniteMeasure ν] {A : Set α} (hA : MeasurableSet A) :
    loc ν A = pop ν A ^ 2 - pairs ν A A := by
  rw [loc, ncov_eq_pairs hA hA, inter_self]
  ring

/-- For disjoint regions the delocalization index is `2 (N(A) N(B) - pairs(A, B))`. -/
theorem deloc_eq_pairs [IsFiniteMeasure ν] {A B : Set α} (hA : MeasurableSet A) (hB : MeasurableSet B)
    (h : Disjoint A B) : deloc ν A B = 2 * (pop ν A * pop ν B - pairs ν A B) := by
  rw [deloc, ncov_eq_pairs hA hB, h.inter_eq]
  have : pop ν (∅ : Set α) = 0 := by simp [pop, count]
  rw [this]
  ring

section Partition

variable [Fintype κ] {P : κ → Set α}

theorem sum_count (h : SurePartition ν P) : ∀ᵐ x ∂ν, ∑ a, count (P a) x = N := by
  classical
  filter_upwards [h] with x hx
  simp only [count]
  rw [sum_comm]
  have : ∀ j : Fin N, ∑ a, (P a).indicator (fun _ => (1 : ℝ)) (x j) = 1 := by
    intro j
    obtain ⟨a, ha, hu⟩ := hx j
    rw [sum_eq_single a]
    · simp [ha]
    · intro b _ hb
      exact indicator_of_notMem (fun c => hb (hu b c)) _
    · simp
  simp [this]

/-- Over a partition the populations add to the number of particles. -/
theorem sum_pop [IsProbabilityMeasure ν] (hm : ∀ a, MeasurableSet (P a)) (h : SurePartition ν P) :
    ∑ a, pop ν (P a) = N := by
  unfold pop
  rw [← integral_finsetSum _ fun a _ => integrable_count (hm a), integral_congr_ae (sum_count h)]
  simp

/-- The number covariances of any region with the regions of a partition add to zero. -/
theorem sum_ncov [IsProbabilityMeasure ν] (hm : ∀ a, MeasurableSet (P a)) (h : SurePartition ν P) {A : Set α}
    (hA : MeasurableSet A) : ∑ b, ncov ν A (P b) = 0 := by
  have : ∑ b, ∫ x, count A x * count (P b) x ∂ν = pop ν A * N := by
    rw [← integral_finsetSum _ fun b _ => integrable_count_mul hA (hm b), pop, ← integral_mul_const]
    refine integral_congr_ae ?_
    filter_upwards [sum_count h] with x hx
    rw [← mul_sum, hx]
  simp only [ncov]
  rw [sum_sub_distrib, this, ← mul_sum, sum_pop hm h, sub_self]

/-- **Sum rule.** For every state and every partition, the localization index of a region plus half the sum of its
delocalization indices with all other regions equals its population. -/
theorem loc_add_half_sum_deloc [IsProbabilityMeasure ν] [DecidableEq κ] (hm : ∀ a, MeasurableSet (P a))
    (h : SurePartition ν P) (a : κ) :
    loc ν (P a) + 1 / 2 * ∑ b ∈ univ.erase a, deloc ν (P a) (P b) = pop ν (P a) := by
  have s := sum_ncov hm h (hm a)
  rw [← sum_erase_add univ _ (mem_univ a)] at s
  simp only [deloc, loc, ← mul_sum]
  linear_combination -s

/-- Summed over all regions: all localization indices plus half of all ordered delocalization indices give `N`. -/
theorem sum_loc_add_half_sum_deloc [IsProbabilityMeasure ν] [DecidableEq κ] (hm : ∀ a, MeasurableSet (P a))
    (h : SurePartition ν P) :
    ∑ a, loc ν (P a) + 1 / 2 * ∑ a, ∑ b ∈ univ.erase a, deloc ν (P a) (P b) = N := by
  rw [mul_sum, ← sum_add_distrib, sum_congr rfl fun a _ => loc_add_half_sum_deloc hm h a, sum_pop hm h]

theorem sureDisjoint_of_surePartition (h : SurePartition ν P) (G : Finset κ) : SureDisjoint ν P G := by
  filter_upwards [h] with x hx j a _ b _ ha hb
  exact (hx j).unique ha hb

end Partition

section Groups

variable {P : κ → Set α} {G H : Finset κ}

theorem count_biUnion (h : SureDisjoint ν P G) :
    ∀ᵐ x ∂ν, count (⋃ a ∈ G, P a) x = ∑ a ∈ G, count (P a) x := by
  classical
  filter_upwards [h] with x hx
  simp only [count]
  rw [sum_comm]
  refine sum_congr rfl fun j _ => ?_
  by_cases c : x j ∈ ⋃ a ∈ G, P a
  · obtain ⟨a, ha, hj⟩ := mem_iUnion₂.1 c
    rw [indicator_of_mem c, sum_eq_single a, indicator_of_mem hj]
    · intro b hb ne
      exact indicator_of_notMem (fun m => ne (hx j b hb a ha m hj)) _
    · exact fun n => absurd ha n
  · rw [indicator_of_notMem c, sum_eq_zero]
    intro a ha
    exact indicator_of_notMem (fun m => c (mem_iUnion₂.2 ⟨a, ha, m⟩)) _

/-- The population of a group of disjoint regions is the sum of their populations. -/
theorem pop_group [IsFiniteMeasure ν] (hm : ∀ a, MeasurableSet (P a)) (h : SureDisjoint ν P G) :
    pop ν (⋃ a ∈ G, P a) = ∑ a ∈ G, pop ν (P a) := by
  unfold pop
  rw [integral_congr_ae (count_biUnion h), integral_finsetSum _ fun a _ => integrable_count (hm a)]

/-- Number covariance is additive in both groups. -/
theorem ncov_group [IsFiniteMeasure ν] (hm : ∀ a, MeasurableSet (P a)) (hG : SureDisjoint ν P G)
    (hH : SureDisjoint ν P H) :
    ncov ν (⋃ a ∈ G, P a) (⋃ b ∈ H, P b) = ∑ a ∈ G, ∑ b ∈ H, ncov ν (P a) (P b) := by
  have : ∫ x, count (⋃ a ∈ G, P a) x * count (⋃ b ∈ H, P b) x ∂ν
      = ∑ a ∈ G, ∑ b ∈ H, ∫ x, count (P a) x * count (P b) x ∂ν := by
    have e : (fun x => count (⋃ a ∈ G, P a) x * count (⋃ b ∈ H, P b) x)
        =ᵐ[ν] fun x => ∑ a ∈ G, ∑ b ∈ H, count (P a) x * count (P b) x := by
      filter_upwards [count_biUnion hG, count_biUnion hH] with x h1 h2
      rw [h1, h2, sum_mul_sum]
    rw [integral_congr_ae e, integral_finsetSum _ fun a _ =>
      integrable_finsetSum _ fun b _ => integrable_count_mul (hm a) (hm b)]
    exact sum_congr rfl fun a _ => integral_finsetSum _ fun b _ => integrable_count_mul (hm a) (hm b)
  simp only [ncov]
  rw [this, pop_group hm hG, pop_group hm hH, sum_mul_sum, ← sum_sub_distrib]
  exact sum_congr rfl fun a _ => (sum_sub_distrib _ _).symm

/-- The delocalization index between two groups is the sum over all pairs of their members. -/
theorem deloc_group [IsFiniteMeasure ν] (hm : ∀ a, MeasurableSet (P a)) (hG : SureDisjoint ν P G)
    (hH : SureDisjoint ν P H) :
    deloc ν (⋃ a ∈ G, P a) (⋃ b ∈ H, P b) = ∑ a ∈ G, ∑ b ∈ H, deloc ν (P a) (P b) := by
  simp only [deloc, ncov_group hm hG hH, mul_sum]

/-- The localization index of a group is the sum of its members' localization indices plus half the sum of the
delocalization indices over ordered pairs of distinct members. -/
theorem loc_group [IsFiniteMeasure ν] [DecidableEq κ] (hm : ∀ a, MeasurableSet (P a)) (h : SureDisjoint ν P G) :
    loc ν (⋃ a ∈ G, P a)
      = ∑ a ∈ G, loc ν (P a) + 1 / 2 * ∑ a ∈ G, ∑ b ∈ G.erase a, deloc ν (P a) (P b) := by
  rw [loc, pop_group hm h, ncov_group hm h h, mul_sum, ← sum_add_distrib, ← sum_sub_distrib]
  refine sum_congr rfl fun a ha => ?_
  rw [← sum_erase_add G _ ha, loc]
  simp only [deloc, ← mul_sum]
  ring

end Groups

end AimProofs.Indices
