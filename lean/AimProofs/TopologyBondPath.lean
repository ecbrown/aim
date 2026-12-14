/- Copyright (C) 2026 Eric Brown -/
/-
Existence of gradient paths between two critical points joined by a segment along which the gradient is tangent,
as happens on a symmetry axis.
-/
import AimProofs.TopologyPoincareHopf
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Analysis.Calculus.Deriv.Inverse
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Topology.Order.MonotoneContinuity

open MeasureTheory Set Filter
open scoped Topology

namespace AimProofs.Topo

variable {n : ℕ}

/-- On an interval between two zeros of a `C^1` function that is positive between them, there is a solution of
`s' = g s` for all times, running from the lower zero to the upper one. -/
theorem exists_orbit_between_zeros {g : ℝ → ℝ} (hg : ContDiff ℝ 1 g) {c b : ℝ} (hcb : c < b)
    (hc : g c = 0) (hb : g b = 0) (hpos : ∀ s ∈ Ioo c b, 0 < g s) :
    ∃ γ : ℝ → ℝ, (∀ t, γ t ∈ Ioo c b ∧ HasDerivAt γ (g (γ t)) t)
      ∧ Tendsto γ atBot (𝓝 c) ∧ Tendsto γ atTop (𝓝 b) := by
  obtain ⟨K, hK, hbound⟩ : ∃ K > 0, ∀ x ∈ Icc c b, ∀ y ∈ Icc c b, |g y - g x| ≤ K * |y - x| := by
    obtain ⟨C, hC⟩ := (isCompact_Icc (a := c) (b := b)).exists_bound_of_continuousOn
      (hg.continuous_deriv le_rfl).continuousOn
    refine ⟨max C 1, lt_of_lt_of_le one_pos (le_max_right _ _), fun x hx y hy => ?_⟩
    have := (convex_Icc c b).norm_image_sub_le_of_norm_deriv_le (f := g) (C := max C 1)
      (fun z _ => (hg.differentiable one_ne_zero).differentiableAt)
      (fun z hz => (hC z hz).trans (le_max_left _ _)) hx hy
    simpa [Real.norm_eq_abs] using this
  set m : ℝ := (c + b) / 2 with hm
  have hmI : m ∈ Ioo c b := ⟨by rw [hm]; linarith, by rw [hm]; linarith⟩
  set T : ℝ → ℝ := fun s => ∫ u in m..s, (g u)⁻¹ with hT
  have hcont : ContinuousOn (fun u => (g u)⁻¹) (Ioo c b) :=
    hg.continuous.continuousOn.inv₀ fun u hu => (hpos u hu).ne'
  have hder : ∀ s ∈ Ioo c b, HasDerivAt T (g s)⁻¹ s := by
    intro s hs
    have hsub : uIcc m s ⊆ Ioo c b := ordConnected_Ioo.uIcc_subset hmI hs
    exact intervalIntegral.integral_hasDerivAt_right ((hcont.mono hsub).intervalIntegrable)
      (hcont.stronglyMeasurableAtFilter isOpen_Ioo s hs) (hcont.continuousAt (isOpen_Ioo.mem_nhds hs))
  have hTm : T m = 0 := intervalIntegral.integral_same
  have hTc : ContinuousOn T (Ioo c b) := fun s hs => (hder s hs).continuousAt.continuousWithinAt
  have hmono : StrictMonoOn T (Ioo c b) := by
    refine strictMonoOn_of_deriv_pos (convex_Ioo c b) hTc fun s hs => ?_
    rw [interior_Ioo] at hs
    rw [(hder s hs).deriv]
    exact inv_pos.2 (hpos s hs)
  have hmonoAdd : ∀ (f f' : ℝ → ℝ), (∀ s ∈ Ioo c b, HasDerivAt f (f' s) s) → (∀ s ∈ Ioo c b, 0 ≤ f' s) →
      MonotoneOn f (Ioo c b) := by
    intro f f' h1 h2
    refine monotoneOn_of_deriv_nonneg (convex_Ioo c b)
      (fun s hs => (h1 s hs).continuousAt.continuousWithinAt) ?_ ?_
    · rw [interior_Ioo]
      exact fun s hs => (h1 s hs).differentiableAt.differentiableWithinAt
    · rw [interior_Ioo]
      intro s hs
      rw [(h1 s hs).deriv]
      exact h2 s hs
  have hup : MonotoneOn (fun s => T s + Real.log (b - s) / K) (Ioo c b) := by
    refine hmonoAdd _ (fun s => (g s)⁻¹ + (-1 / (b - s)) / K) (fun s hs => ?_) fun s hs => ?_
    · have h1 : HasDerivAt (fun s => b - s) (-1) s := by simpa using (hasDerivAt_id s).const_sub b
      exact (hder s hs).add ((h1.log (sub_pos.2 hs.2).ne').div_const K)
    · have h1 := hbound b (right_mem_Icc.2 hcb.le) s (Ioo_subset_Icc_self hs)
      rw [hb, sub_zero, abs_of_pos (hpos s hs), abs_sub_comm, abs_of_pos (sub_pos.2 hs.2)] at h1
      have h2 := inv_anti₀ (hpos s hs) h1
      have : (-1 / (b - s)) / K = -(K * (b - s))⁻¹ := by
        field_simp
      rw [this]; linarith
  have hdown : MonotoneOn (fun s => T s - Real.log (s - c) / K) (Ioo c b) := by
    refine hmonoAdd _ (fun s => (g s)⁻¹ - (1 / (s - c)) / K) (fun s hs => ?_) fun s hs => ?_
    · have h1 : HasDerivAt (fun s => s - c) 1 s := by simpa using (hasDerivAt_id s).sub_const c
      exact (hder s hs).sub ((h1.log (sub_pos.2 hs.1).ne').div_const K)
    · have h1 := hbound c (left_mem_Icc.2 hcb.le) s (Ioo_subset_Icc_self hs)
      rw [hc, sub_zero, abs_of_pos (hpos s hs), abs_of_pos (sub_pos.2 hs.1)] at h1
      have h2 := inv_anti₀ (hpos s hs) h1
      have : (1 / (s - c)) / K = (K * (s - c))⁻¹ := by
        field_simp
      rw [this]; linarith
  have hhigh : ∀ M : ℝ, 0 ≤ M → ∃ s ∈ Ioo c b, M ≤ T s := by
    intro M hM
    set s := b - (b - m) * Real.exp (-(K * M)) with hs
    have he1 : Real.exp (-(K * M)) ≤ 1 := Real.exp_le_one_iff.2 (neg_nonpos.2 (mul_nonneg hK.le hM))
    have hbm : 0 < b - m := sub_pos.2 hmI.2
    have hms : m ≤ s := by
      have := mul_le_mul_of_nonneg_left he1 hbm.le
      rw [hs]; linarith
    have hsb : s < b := by
      have := mul_pos hbm (Real.exp_pos (-(K * M)))
      rw [hs]; linarith
    have hsI : s ∈ Ioo c b := ⟨lt_of_lt_of_le hmI.1 hms, hsb⟩
    refine ⟨s, hsI, ?_⟩
    have := hup hmI hsI hms
    have hlog : Real.log (b - s) = Real.log (b - m) - K * M := by
      rw [show b - s = (b - m) * Real.exp (-(K * M)) by rw [hs]; ring,
        Real.log_mul hbm.ne' (Real.exp_pos _).ne', Real.log_exp]
      ring
    simp only [hTm, zero_add, hlog, sub_div, mul_div_cancel_left₀ M hK.ne'] at this
    linarith
  have hlow : ∀ M : ℝ, M ≤ 0 → ∃ s ∈ Ioo c b, T s ≤ M := by
    intro M hM
    set s := c + (m - c) * Real.exp (K * M) with hs
    have he1 : Real.exp (K * M) ≤ 1 := Real.exp_le_one_iff.2 (mul_nonpos_of_nonneg_of_nonpos hK.le hM)
    have hmc : 0 < m - c := sub_pos.2 hmI.1
    have hsm : s ≤ m := by
      have := mul_le_mul_of_nonneg_left he1 hmc.le
      rw [hs]; linarith
    have hcs : c < s := by
      have := mul_pos hmc (Real.exp_pos (K * M))
      rw [hs]; linarith
    have hsI : s ∈ Ioo c b := ⟨hcs, lt_of_le_of_lt hsm hmI.2⟩
    refine ⟨s, hsI, ?_⟩
    have := hdown hsI hmI hsm
    have hlog : Real.log (s - c) = Real.log (m - c) + K * M := by
      rw [show s - c = (m - c) * Real.exp (K * M) by rw [hs]; ring,
        Real.log_mul hmc.ne' (Real.exp_pos _).ne', Real.log_exp]
    simp only [hTm, zero_sub, hlog, add_div, mul_div_cancel_left₀ M hK.ne'] at this
    linarith
  have hsurj : ∀ t : ℝ, ∃ s ∈ Ioo c b, T s = t := by
    intro t
    obtain ⟨x, hx, hxt⟩ := hlow (min t 0) (min_le_right _ _)
    obtain ⟨y, hy, hyt⟩ := hhigh (max t 0) (le_max_right _ _)
    have h1 : T x ≤ t := hxt.trans (min_le_left _ _)
    have h2 : t ≤ T y := (le_max_left _ _).trans hyt
    have hxy : x ≤ y := (hmono.le_iff_le hx hy).1 (h1.trans h2)
    have hsub : Icc x y ⊆ Ioo c b := ordConnected_Ioo.out hx hy
    obtain ⟨s, hs, h⟩ := intermediate_value_Icc hxy (hTc.mono hsub) ⟨h1, h2⟩
    exact ⟨s, hsub hs, h⟩
  choose γ hγI hγT using hsurj
  have hγmono : Monotone γ := fun s t h =>
    (hmono.le_iff_le (hγI s) (hγI t)).1 (by rw [hγT, hγT]; exact h)
  have hγinv : ∀ s ∈ Ioo c b, γ (T s) = s := fun s hs => hmono.injOn (hγI _) hs (hγT _)
  have hrange : range γ = Ioo c b := by
    refine Subset.antisymm (range_subset_iff.2 hγI) fun s hs => ⟨T s, hγinv s hs⟩
  have hγc : Continuous γ := by
    refine continuous_iff_continuousAt.2 fun t => ?_
    refine continuousAt_of_monotoneOn_of_image_mem_nhds (hγmono.monotoneOn univ) univ_mem ?_
    rw [image_univ, hrange]
    exact isOpen_Ioo.mem_nhds (hγI t)
  refine ⟨γ, fun t => ⟨hγI t, ?_⟩, ?_, ?_⟩
  · have := HasDerivAt.of_local_left_inverse hγc.continuousAt (hder _ (hγI t))
      (inv_ne_zero (hpos _ (hγI t)).ne') (Eventually.of_forall hγT)
    rwa [inv_inv] at this
  · refine tendsto_order.2 ⟨fun a ha => Eventually.of_forall fun t => lt_trans ha (hγI t).1, fun a ha => ?_⟩
    obtain ⟨s, hs1, hs2⟩ := exists_between (lt_min ha hcb)
    have hsI : s ∈ Ioo c b := ⟨hs1, lt_of_lt_of_le hs2 (min_le_right _ _)⟩
    filter_upwards [eventually_le_atBot (T s)] with t ht
    have := hγmono ht
    rw [hγinv s hsI] at this
    exact lt_of_le_of_lt this (lt_of_lt_of_le hs2 (min_le_left _ _))
  · refine tendsto_order.2 ⟨fun a ha => ?_, fun a ha => Eventually.of_forall fun t => lt_trans (hγI t).2 ha⟩
    obtain ⟨s, hs1, hs2⟩ := exists_between (max_lt ha hcb)
    have hsI : s ∈ Ioo c b := ⟨lt_of_le_of_lt (le_max_right _ _) hs1, hs2⟩
    filter_upwards [eventually_ge_atTop (T s)] with t ht
    have := hγmono ht
    rw [hγinv s hsI] at this
    exact lt_of_lt_of_le (lt_of_le_of_lt (le_max_left _ _) hs1) this

/-- A gradient path of `ρ` for all times, from the limit `x` to the limit `y`, inside the set `U`. -/
def AscentPath (ρ : Pt n → ℝ) (U : Set (Pt n)) (x y : Pt n) : Prop :=
  ∃ γ : ℝ → Pt n, (∀ t, γ t ∈ U ∧ HasDerivAt γ (grad ρ (γ t)) t)
    ∧ Tendsto γ atBot (𝓝 x) ∧ Tendsto γ atTop (𝓝 y)

/-- **Bond path on an axis, one branch.** Suppose that on the line `p + s v` the gradient of `ρ` is `g s` times
`v`, with `g` `C^1`, zero at `c < b` and positive between. Then a gradient path runs along the segment from
`p + c v` to `p + b v`. -/
theorem ascentPath_on_line {ρ : Pt n → ℝ} {p v : Pt n} {g : ℝ → ℝ} (hg : ContDiff ℝ 1 g)
    (htan : ∀ s, grad ρ (p + s • v) = g s • v) {c b : ℝ} (hcb : c < b) (hc : g c = 0) (hb : g b = 0)
    (hpos : ∀ s ∈ Ioo c b, 0 < g s) :
    AscentPath ρ ((fun s : ℝ => p + s • v) '' Ioo c b) (p + c • v) (p + b • v) := by
  obtain ⟨γ, h, h1, h2⟩ := exists_orbit_between_zeros hg hcb hc hb hpos
  have hl : Continuous fun s : ℝ => p + s • v := by fun_prop
  refine ⟨fun t => p + γ t • v, fun t => ⟨⟨γ t, (h t).1, rfl⟩, ?_⟩,
    (hl.tendsto c).comp h1, (hl.tendsto b).comp h2⟩
  rw [htan]
  exact ((h t).2.smul_const v).const_add p

/-- **Bond path on an axis, both branches.** With zeros of `g` at `a < c < b`, `g` negative on `(a, c)` and
positive on `(c, b)`, gradient paths run from `p + c v` to both `p + a v` and `p + b v`. -/
theorem bondPath_on_line {ρ : Pt n → ℝ} {p v : Pt n} {g : ℝ → ℝ} (hg : ContDiff ℝ 1 g)
    (htan : ∀ s, grad ρ (p + s • v) = g s • v) {a c b : ℝ} (hac : a < c) (hcb : c < b)
    (ha : g a = 0) (hc : g c = 0) (hb : g b = 0) (hneg : ∀ s ∈ Ioo a c, g s < 0)
    (hpos : ∀ s ∈ Ioo c b, 0 < g s) :
    AscentPath ρ ((fun s : ℝ => p + s • v) '' Ioo a c) (p + c • v) (p + a • v)
      ∧ AscentPath ρ ((fun s : ℝ => p + s • v) '' Ioo c b) (p + c • v) (p + b • v) := by
  refine ⟨?_, ascentPath_on_line hg htan hcb hc hb hpos⟩
  have h := ascentPath_on_line (ρ := ρ) (p := p) (v := -v) (g := fun s => -g (-s))
    (hg.comp contDiff_neg).neg (fun s => by
      rw [show p + s • -v = p + (-s) • v by rw [smul_neg, neg_smul], htan, neg_smul, smul_neg, neg_neg])
    (neg_lt_neg hac) (by rw [neg_neg, hc, neg_zero]) (by rw [neg_neg, ha, neg_zero])
    (fun s hs => by
      have := hneg (-s) ⟨by linarith [hs.2], by linarith [hs.1]⟩
      linarith)
  have himg : (fun s : ℝ => p + s • -v) '' Ioo (-c) (-a) = (fun s : ℝ => p + s • v) '' Ioo a c := by
    rw [show (fun s : ℝ => p + s • -v) = (fun s : ℝ => p + s • v) ∘ Neg.neg by
      funext s; simp, image_comp, image_neg_eq_neg, neg_Ioo, neg_neg, neg_neg]
  rw [himg] at h
  simpa only [neg_smul_neg] using h

end AimProofs.Topo
