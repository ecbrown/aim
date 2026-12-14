/- Copyright (C) 2026 Eric Brown -/
import Mathlib.Topology.Order.IntermediateValue
import AimProofs.Selector

open Filter Set
open scoped Topology

namespace AimProofs.BKChartCrossing

abbrev Space := AimProofs.Select.Space

/-- A continuous signed level, positive at launch and negative later, has a zero.
If every zero is followed only by negative values, that zero is unique. -/
theorem existsUnique_levelCrossing
    (f : ℝ → ℝ) (T : ℝ)
    (hT : 0 < T)
    (hf : ContinuousOn f (Icc 0 T))
    (hstart : 0 < f 0)
    (hfinish : f T < 0)
    (hpost : ∀ t, 0 < t → f t = 0 → ∀ u, t < u → f u < 0) :
    ∃! t : ℝ, 0 < t ∧ f t = 0 := by
  have hzero_mem : (0 : ℝ) ∈ Icc (f T) (f 0) := by
    constructor <;> linarith
  have hzero_img : (0 : ℝ) ∈ f '' Icc 0 T :=
    (intermediate_value_Icc' hT.le hf) hzero_mem
  rcases hzero_img with ⟨t, htI, hft⟩
  have ht_nonneg : 0 ≤ t := htI.1
  have ht_pos : 0 < t := by
    by_contra hn
    have ht_eq : t = 0 := le_antisymm (not_lt.mp hn) ht_nonneg
    subst t
    exact (ne_of_gt hstart) hft
  refine ⟨t, ⟨ht_pos, hft⟩, ?_⟩
  intro u hu
  rcases hu with ⟨hu_pos, hfu⟩
  rcases lt_trichotomy t u with htu | htu | hut
  · linarith [hpost t ht_pos hft u htu]
  · exact htu.symm
  · linarith [hpost u hu_pos hfu t hut]

/-- A trajectory witnessing `Select.basinOf` crosses any continuous signed chart
once if it starts on the positive side, the attractor is on the negative side, and
all later points after a zero are on the negative side. -/
theorem basinOf_levelCrossing
    {V : Space → Space} {a x : Space}
    (hbasin : x ∈ AimProofs.Select.basinOf V a)
    (q : Space → ℝ)
    (hq : Continuous q)
    (hstart : 0 < q x)
    (hattractor : q a < 0)
    (hpost : ∀ γ : ℝ → Space, γ 0 = x →
      (∀ t, 0 ≤ t → HasDerivAt γ (V (γ t)) t) →
      ∀ t, 0 < t → q (γ t) = 0 → ∀ u, t < u → q (γ u) < 0) :
    ∃ γ : ℝ → Space,
      γ 0 = x ∧
      (∀ t, 0 ≤ t → HasDerivAt γ (V (γ t)) t) ∧
      Tendsto γ atTop (𝓝 a) ∧
      (∃! t : ℝ, 0 < t ∧ q (γ t) = 0) := by
  rcases hbasin with ⟨γ, hinit, hderiv, hlim⟩
  let f : ℝ → ℝ := fun t => q (γ t)
  have hflim : Tendsto f atTop (𝓝 (q a)) := by
    dsimp [f]
    exact hq.continuousAt.tendsto.comp hlim
  have hevent : ∀ᶠ t in atTop, f t ∈ Iio 0 :=
    hflim.eventually (isOpen_Iio.mem_nhds hattractor)
  rcases eventually_atTop.1 hevent with ⟨T₀, hT₀⟩
  let T : ℝ := max T₀ 1
  have hT : 0 < T := by
    dsimp [T]
    exact lt_of_lt_of_le zero_lt_one (le_max_right T₀ 1)
  have hfinish : f T < 0 := by
    have hTle : T₀ ≤ T := le_max_left T₀ 1
    exact hT₀ T hTle
  have hfcont : ContinuousOn f (Icc 0 T) := by
    dsimp [f]
    apply hq.comp_continuousOn
    intro t ht
    exact (hderiv t ht.1).continuousAt.continuousWithinAt
  have hstartf : 0 < f 0 := by
    dsimp [f]
    simpa [hinit] using hstart
  have hpostf : ∀ t, 0 < t → f t = 0 → ∀ u, t < u → f u < 0 := by
    intro t ht_pos ht u htu
    exact hpost γ hinit hderiv t ht_pos ht u htu
  refine ⟨γ, hinit, hderiv, hlim, ?_⟩
  simpa [f] using existsUnique_levelCrossing f T hT hfcont hstartf hfinish hpostf

end AimProofs.BKChartCrossing
