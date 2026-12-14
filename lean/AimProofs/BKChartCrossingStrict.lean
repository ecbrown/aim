/- Copyright (C) 2026 Eric Brown -/
import Mathlib.Analysis.Calculus.Deriv.Slope
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Topology.Order.Compact
import AimProofs.BKChartCrossing

open Filter Set
open scoped Topology

namespace AimProofs.BKChartCrossing

/-- At a zero, a strictly negative derivative forces positive values immediately to
the left. The one-sided domain here is the actual left neighborhood of the zero. -/
theorem eventually_pos_left_of_hasDerivAt_neg
    {f f' : ℝ → ℝ} {t : ℝ}
    (hd : HasDerivAt f (f' t) t) (hzero : f t = 0) (hderiv : f' t < 0) :
    ∀ᶠ s in 𝓝[<] t, f s > 0 := by
  have hquot : ∀ᶠ s in 𝓝[<] t, slope f t s < 0 := by
    have hquot' : ∀ᶠ s in 𝓝[≠] t, slope f t s < 0 :=
      hd.tendsto_slope.eventually (isOpen_Iio.mem_nhds hderiv)
    exact hquot'.filter_mono <| nhdsWithin_mono t (by
      intro s hs
      simp only [mem_compl_iff, mem_singleton_iff]
      exact ne_of_lt hs)
  filter_upwards [hquot, self_mem_nhdsWithin] with s hs hst
  have hinv : (s - t)⁻¹ < 0 := inv_neg''.2 (sub_neg.mpr hst)
  have hslope : (s - t)⁻¹ • (f s - f t) < 0 := by
    simpa only [slope_def_module, vsub_eq_sub] using hs
  have hval : 0 < f s - f t := (smul_neg_iff_of_neg_left hinv).mp hslope
  simpa [hzero] using hval

/-- At a zero, a strictly negative derivative forces negative values immediately
to the right. -/
theorem eventually_neg_right_of_hasDerivAt_neg
    {f f' : ℝ → ℝ} {t : ℝ}
    (hd : HasDerivAt f (f' t) t) (hzero : f t = 0) (hderiv : f' t < 0) :
    ∀ᶠ s in 𝓝[>] t, f s < 0 := by
  have hquot : ∀ᶠ s in 𝓝[>] t, slope f t s < 0 := by
    have hquot' : ∀ᶠ s in 𝓝[≠] t, slope f t s < 0 :=
      hd.tendsto_slope.eventually (isOpen_Iio.mem_nhds hderiv)
    exact hquot'.filter_mono <| nhdsWithin_mono t (by
      intro s hs
      simp only [mem_compl_iff, mem_singleton_iff]
      exact ne_of_gt hs)
  filter_upwards [hquot, self_mem_nhdsWithin] with s hs hts
  have hinv : 0 < (s - t)⁻¹ := inv_pos.mpr (sub_pos.mpr hts)
  have hslope : (s - t)⁻¹ • (f s - f t) < 0 := by
    simpa only [slope_def_module, vsub_eq_sub] using hs
  have hval : f s - f t < 0 := (smul_neg_iff_of_pos_left hinv).mp hslope
  simpa [hzero] using hval

/-- If every forward zero has strictly negative derivative, then no forward
trajectory can return to zero or to the positive side after that zero.

The hypotheses are deliberately restricted to the forward time interval: only
continuity on [t,u] and differentiability at nonnegative times are used. -/
theorem negative_after_zero_of_deriv_neg
    (f f' : ℝ → ℝ)
    (hcont : ∀ a b, 0 ≤ a → a ≤ b → ContinuousOn f (Icc a b))
    (hderiv : ∀ s, 0 ≤ s → HasDerivAt f (f' s) s)
    (htrans : ∀ s, 0 ≤ s → f s = 0 → f' s < 0)
    {t : ℝ} (ht : 0 ≤ t) (hzero : f t = 0) :
    ∀ u, t < u → f u < 0 := by
  intro u htu
  have hright := eventually_neg_right_of_hasDerivAt_neg
    (hderiv t ht) hzero (htrans t ht hzero)
  have hbelow' : ∀ᶠ s in 𝓝 t, s < u := by
    filter_upwards [Iio_mem_nhds htu] with s hs
    exact hs
  have hbelow : ∀ᶠ s in 𝓝[>] t, s < u := hbelow'.filter_mono nhdsWithin_le_nhds
  have hevent : ∀ᶠ s in 𝓝[>] t, f s < 0 ∧ s < u ∧ t < s :=
    by filter_upwards [hright, hbelow, self_mem_nhdsWithin] with s hneg hu hs
       exact ⟨hneg, hu, hs⟩
  obtain ⟨v, hvneg, hvu, htv⟩ := hevent.exists
  by_contra hnot
  have hu_nonneg : 0 ≤ f u := le_of_not_gt hnot
  have hcontvu : ContinuousOn f (Icc v u) := by
    apply hcont v u (le_trans ht (le_of_lt htv)) (le_of_lt hvu)
  have hzero_mem : (0 : ℝ) ∈ Icc (f v) (f u) := by
    constructor <;> linarith
  have hzero_exists : 0 ∈ f '' Icc v u :=
    (intermediate_value_Icc (le_of_lt hvu) hcontvu) hzero_mem
  rcases hzero_exists with ⟨r, hrI, hfr⟩
  let K : Set ℝ := Icc v u ∩ f ⁻¹' ({0} : Set ℝ)
  have hrK : r ∈ K := by
    change r ∈ Icc v u ∧ f r ∈ ({0} : Set ℝ)
    exact ⟨hrI, hfr⟩
  have hKclosed : IsClosed K := by
    dsimp [K]
    exact hcontvu.preimage_isClosed_of_isClosed isClosed_Icc isClosed_singleton
  have hKcompact : IsCompact K :=
    isCompact_Icc.of_isClosed_subset hKclosed (by
      intro s hs
      exact hs.1)
  obtain ⟨s, hsK, hsmin⟩ := hKcompact.exists_isMinOn ⟨r, hrK⟩ continuousOn_id
  have hst : f s = 0 := hsK.2
  have hvs : v < s := by
    have hvsle : v ≤ s := hsK.1.1
    by_contra hnot
    have hse : s = v := le_antisymm (le_of_not_gt hnot) hvsle
    subst s
    exact (ne_of_lt hvneg) hst
  have hsu : s ≤ u := hsK.1.2
  have hsnonneg : 0 ≤ s := le_trans (le_trans ht (le_of_lt htv)) hvs.le
  have hleft := eventually_pos_left_of_hasDerivAt_neg
    (hderiv s hsnonneg) hst (htrans s hsnonneg hst)
  have habove' : ∀ᶠ w in 𝓝 s, v < w := by
    filter_upwards [Ioi_mem_nhds hvs] with w hw
    exact hw
  have habove : ∀ᶠ w in 𝓝[<] s, v < w := habove'.filter_mono nhdsWithin_le_nhds
  have hw_event : ∀ᶠ w in 𝓝[<] s, f w > 0 ∧ v < w ∧ w < s :=
    by filter_upwards [hleft, habove, self_mem_nhdsWithin] with w hwpos hvw hws
       exact ⟨hwpos, hvw, hws⟩
  obtain ⟨w, hwpos, hvw, hws⟩ := hw_event.exists
  have hcontvw : ContinuousOn f (Icc v w) := by
    apply hcont v w (le_trans ht (le_of_lt htv)) (le_of_lt hvw)
  have hzero_vw : (0 : ℝ) ∈ Icc (f v) (f w) := by
    constructor <;> linarith
  have hzvw : 0 ∈ f '' Icc v w :=
    (intermediate_value_Icc (le_of_lt hvw) hcontvw) hzero_vw
  rcases hzvw with ⟨z, hzI, hfz⟩
  have hzK : z ∈ K := by
    change z ∈ Icc v u ∧ f z ∈ ({0} : Set ℝ)
    refine ⟨?_, hfz⟩
    constructor
    · exact hzI.1
    · exact le_trans hzI.2 (le_of_lt (lt_of_lt_of_le hws hsu))
  have hmin : s ≤ z := hsmin hzK
  linarith [hzI.2]

/-- A differentiable signed chart has a unique positive-time crossing on any
trajectory witnessing a basin, when its Lie derivative is strictly negative on
the zero level set. The trajectory equation is used only for nonnegative times. -/
theorem basinOf_levelCrossing_of_lieDerivative_neg
    {V : Space → Space} {a x : Space}
    (hbasin : x ∈ AimProofs.Select.basinOf V a)
    (q : Space → ℝ)
    (hq : Differentiable ℝ q)
    (hstart : 0 < q x)
    (hattractor : q a < 0)
    (htrans : ∀ z, q z = 0 → (fderiv ℝ q z) (V z) < 0) :
    ∃ γ : ℝ → Space,
      γ 0 = x ∧
      (∀ t, 0 ≤ t → HasDerivAt γ (V (γ t)) t) ∧
      Tendsto γ atTop (𝓝 a) ∧
      (∃! t : ℝ, 0 < t ∧ q (γ t) = 0) := by
  rcases hbasin with ⟨γ, hinit, hγderiv, hlim⟩
  have hpost : ∀ γ' : ℝ → Space, γ' 0 = x →
      (∀ t, 0 ≤ t → HasDerivAt γ' (V (γ' t)) t) →
      ∀ t, 0 < t → q (γ' t) = 0 → ∀ u, t < u → q (γ' u) < 0 := by
    intro γ' hγ'init hγ'deriv t ht hzero u htu
    let f : ℝ → ℝ := fun s => q (γ' s)
    let f' : ℝ → ℝ := fun s => (fderiv ℝ q (γ' s)) (V (γ' s))
    have hfderiv : ∀ s, 0 ≤ s → HasDerivAt f (f' s) s := by
      intro s hs
      have hc := (hq (γ' s)).hasFDerivAt.comp_hasDerivAt s (hγ'deriv s hs)
      simpa [f, f', Function.comp_def] using hc
    have hfcont : ∀ a b, 0 ≤ a → a ≤ b → ContinuousOn f (Icc a b) := by
      intro l r hl hr z hz
      exact (hfderiv z (le_trans hl hz.1)).continuousAt.continuousWithinAt
    have hftrans : ∀ s, 0 ≤ s → f s = 0 → f' s < 0 := by
      intro s _ hz
      exact htrans (γ' s) hz
    exact negative_after_zero_of_deriv_neg f f' hfcont hfderiv hftrans
      (le_of_lt ht) hzero u htu
  have hbasin' : x ∈ AimProofs.Select.basinOf V a := ⟨γ, hinit, hγderiv, hlim⟩
  exact AimProofs.BKChartCrossing.basinOf_levelCrossing
    hbasin' q hq.continuous hstart hattractor hpost

end AimProofs.BKChartCrossing
