/- Copyright (C) 2026 Eric Brown -/
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Topology.MetricSpace.HausdorffDistance
import AimProofs.SurfaceLawRegion
import AimProofs.SelectorDetermination
import AimProofs.BasinBoundaryFlux

/-!
# The surface law, part 3: pointwise zero flux on a regular boundary gives invariance

`Invariant.fderiv_boundary_eq_zero` shows that the boundary of a region that no gradient path enters or leaves has
zero flux at each point where it has a defining function. This module proves the converse, under stated conditions.

* `exists_flow_mem_of_isLittleO` is an invariance theorem for closed sets, of the kind known as Nagumo's. A closed
  set `Z` through `x` that the flow of a Lipschitz field leaves only by `o(s)` in time `s`, from each of its points
  near `x`, holds the orbit of `x` for a short time. The proof compares the distance from the orbit to `Z` with an
  exponential, by the one-sided slope comparison of Mathlib.
* `exists_zero_near` is the estimate that a function with a derivative bounded below along a fixed direction has a
  zero near each point, within a fixed multiple of the size of the function there.
* `IsDefiningAt.flow_mem_frontier` is the local statement. Let `g` be a defining function at the boundary point `x`
  with a derivative that is not zero, and let the field be tangent to the level set of `g` (zero derivative of `g`
  along the field at nearby frontier points). Then the orbit of `x` stays in the frontier of `Ω` for a short time,
  in both directions. Only continuous differentiability of `g` is used: no second derivative, no Peano existence theorem
  for solutions of a differential equation with a merely continuous right side.
* `invariant_of_zero_flux` is the global statement. For a tame field, a regular open region whose frontier is regular
  off a set `S` of null saturation, and zero flux at the regular frontier points, the region is invariant.
* `ae_eq_basin_of_zero_flux` joins it to the determination theorem: such a region around a point `a`, with no other
  peak of the density in its closure, agrees almost everywhere with the basin of `a`.
-/

open Filter Set MeasureTheory
open scoped Topology NNReal

namespace AimProofs.SurfaceLaw

open AimProofs.BasinInt

variable {n : ℕ} {V : (Fin n → ℝ) → (Fin n → ℝ)}

/-! ### An invariance theorem for closed sets -/

/-- The exponential bound that the Lipschitz estimate of the flow leaves: for small positive `σ`,
`exp (L σ) ≤ 1 + (L + 1) σ`. -/
theorem eventually_exp_le (L : ℝ) : ∀ᶠ σ in 𝓝[>] (0 : ℝ), Real.exp (L * σ) ≤ 1 + (L + 1) * σ := by
  have hd : HasDerivAt (fun σ : ℝ => Real.exp (L * σ)) (Real.exp (L * 0) * (L * 1)) 0 :=
    ((hasDerivAt_id' (0 : ℝ)).const_mul L).exp
  have hd' : HasDerivAt (fun σ : ℝ => Real.exp (L * σ)) L 0 := by simpa using hd
  have hs := hasDerivAt_iff_tendsto_slope.1 hd'
  have hlt : ∀ᶠ σ in 𝓝[≠] (0 : ℝ), slope (fun σ : ℝ => Real.exp (L * σ)) 0 σ < L + 1 :=
    hs.eventually (gt_mem_nhds (lt_add_one L))
  have hlt' : ∀ᶠ σ in 𝓝[>] (0 : ℝ), slope (fun σ : ℝ => Real.exp (L * σ)) 0 σ < L + 1 :=
    hlt.filter_mono (nhdsWithin_mono _ fun t ht => ne_of_gt ht)
  filter_upwards [hlt', self_mem_nhdsWithin] with σ hσ hpos
  have hpos' : (0 : ℝ) < σ := hpos
  rw [slope_def_field] at hσ
  simp only [mul_zero, Real.exp_zero, sub_zero] at hσ
  rw [div_lt_iff₀ hpos'] at hσ
  linarith

/-- **A closed set that the flow can leave only to higher order holds the orbit of a point for a short time.** Let `Z`
be closed and `x` a point of `Z`. Suppose that from every point `z` of `Z` within `r` of `x` the flow leaves `Z` by
`o(s)` in time `s`: the distance from the point `φ_s z` to `Z` is at most `ε s` for every `ε > 0` and small `s > 0`.
Then for some `T > 0` the point `φ_t x` lies in `Z` for `0 ≤ t ≤ T`. The field is tame, so the flow is Lipschitz in the
starting point; the proof bounds the distance from the orbit to `Z` by an exponential. -/
theorem exists_flow_mem_of_isLittleO (h : Tame V) {Z : Set (Fin n → ℝ)} (hZ : IsClosed Z) {x : Fin n → ℝ}
    (hx : x ∈ Z) {r : ℝ} (hr : 0 < r)
    (tang : ∀ z ∈ Z, dist z x ≤ r → ∀ ε > 0, ∀ᶠ s in 𝓝[>] (0 : ℝ), Metric.infDist (flow h s z) Z ≤ ε * s) :
    ∃ T > 0, ∀ t ∈ Icc (0 : ℝ) T, flow h t x ∈ Z := by
  obtain ⟨M, hM⟩ := h.bounded
  obtain ⟨K, hK⟩ := h.lipschitz
  have hM0 : 0 ≤ M := (norm_nonneg _).trans (hM x)
  set L : ℝ := (K : ℝ) with hL
  have hL0 : 0 ≤ L := K.coe_nonneg
  set T : ℝ := r / (4 * (M + 1)) with hT
  have hTpos : 0 < T := by positivity
  have hT4 : 4 * (M + 1) * T = r := by rw [hT]; field_simp
  refine ⟨T, hTpos, ?_⟩
  have hZne : Z.Nonempty := ⟨x, hx⟩
  set D : ℝ → ℝ := fun t => Metric.infDist (flow h t x) Z with hD
  have horb : Continuous fun t : ℝ => flow h t x :=
    (continuous_flow h).comp (continuous_id.prodMk continuous_const)
  have hDcont : Continuous D := (Metric.continuous_infDist_pt Z).comp horb
  have hD0 : D 0 = 0 := by
    simp only [hD, flow_zero]
    exact Metric.infDist_zero_of_mem hx
  have hDnn : ∀ t, 0 ≤ D t := fun t => Metric.infDist_nonneg
  -- the slope bound at each time before `T`
  have key : ∀ t ∈ Ico (0 : ℝ) T, ∀ r' : ℝ, (L + 1) * D t < r' → ∃ᶠ s in 𝓝[>] t, slope D t s < r' := by
    intro t ht r' hr'
    obtain ⟨z, hzZ, hz⟩ := hZ.exists_infDist_eq_dist hZne (flow h t x)
    have hDt : D t = dist (flow h t x) z := hz
    have hzx : dist z x ≤ r := by
      have h1 : dist (flow h t x) x ≤ M * t := by
        have := norm_flow_sub_le h hM 0 t x
        rw [flow_zero, Real.norm_of_nonneg (by simpa using ht.1)] at this
        simpa [dist_eq_norm] using this
      have h2 : D t ≤ dist (flow h t x) x := Metric.infDist_le_dist_of_mem hx
      have h3 : dist z x ≤ dist z (flow h t x) + dist (flow h t x) x := dist_triangle _ _ _
      rw [dist_comm z (flow h t x), ← hDt] at h3
      have h4 : M * t ≤ M * T := mul_le_mul_of_nonneg_left ht.2.le hM0
      nlinarith
    have htz := tang z hzZ hzx
    set ε : ℝ := (r' - (L + 1) * D t) / 2 with hε
    have hεpos : 0 < ε := by rw [hε]; linarith
    have ev : ∀ᶠ σ in 𝓝[>] (0 : ℝ), D (t + σ) ≤ D t + ((L + 1) * D t + ε) * σ := by
      filter_upwards [htz ε hεpos, eventually_exp_le L, self_mem_nhdsWithin] with σ h1 h2 hσ
      have hσ' : (0 : ℝ) < σ := hσ
      have hdist := dist_flow_le_of_nonneg h hK hσ'.le (flow h t x) z
      rw [← hDt] at hdist
      have hflow : flow h (t + σ) x = flow h σ (flow h t x) := by rw [add_comm, flow_add]
      have h5 : D (t + σ) ≤ Metric.infDist (flow h σ z) Z + dist (flow h σ (flow h t x)) (flow h σ z) := by
        simp only [hD]
        rw [hflow]
        exact Metric.infDist_le_infDist_add_dist
      have h6 : D t * Real.exp (L * σ) ≤ D t * (1 + (L + 1) * σ) := mul_le_mul_of_nonneg_left h2 (hDnn t)
      nlinarith
    obtain ⟨u, hu, hsub⟩ := mem_nhdsGT_iff_exists_Ioo_subset.1 ev
    have hu' : (0 : ℝ) < u := hu
    have hev2 : ∀ᶠ s in 𝓝[>] t, D s ≤ D t + ((L + 1) * D t + ε) * (s - t) := by
      filter_upwards [Ioo_mem_nhdsGT (show t < t + u by linarith)] with s hs
      have := hsub (show s - t ∈ Ioo 0 u from ⟨by linarith [hs.1], by linarith [hs.2]⟩)
      simpa using this
    have hr'eq : r' = (L + 1) * D t + 2 * ε := by rw [hε]; ring
    refine (hev2.and self_mem_nhdsWithin).frequently.mono fun s ⟨hs, hst⟩ => ?_
    have hst' : t < s := hst
    rw [slope_def_field, div_lt_iff₀ (sub_pos.2 hst')]
    nlinarith [mul_pos hεpos (sub_pos.2 hst')]
  -- the comparison with an exponential
  have fence : ∀ ε₀ : ℝ, 0 < ε₀ → ∀ t ∈ Icc (0 : ℝ) T, D t ≤ ε₀ * Real.exp ((L + 2) * t) := by
    intro ε₀ hε₀
    have hB : ∀ t : ℝ, HasDerivAt (fun t : ℝ => ε₀ * Real.exp ((L + 2) * t))
        (ε₀ * (Real.exp ((L + 2) * t) * ((L + 2) * 1))) t :=
      fun t => (((hasDerivAt_id' t).const_mul (L + 2)).exp).const_mul ε₀
    refine image_le_of_liminf_slope_right_lt_deriv_boundary (f := D) (f' := fun t => (L + 1) * D t)
      hDcont.continuousOn key (B := fun t : ℝ => ε₀ * Real.exp ((L + 2) * t)) ?_ hB ?_
    · simpa [hD0] using hε₀.le
    · intro t ht heq
      have hpos := mul_pos hε₀ (Real.exp_pos ((L + 2) * t))
      change (L + 1) * D t < ε₀ * (Real.exp ((L + 2) * t) * ((L + 2) * 1))
      have heq' : D t = ε₀ * Real.exp ((L + 2) * t) := heq
      rw [heq']
      nlinarith
  intro t ht
  have hle : D t = 0 := by
    by_contra hne
    have hpos : 0 < D t := lt_of_le_of_ne (hDnn t) (Ne.symm hne)
    set E : ℝ := Real.exp ((L + 2) * T) with hE
    have hEpos : 0 < E := Real.exp_pos _
    have h1 := fence (D t / (2 * E)) (by positivity) t ht
    have hexp : Real.exp ((L + 2) * t) ≤ E :=
      Real.exp_le_exp.2 (mul_le_mul_of_nonneg_left ht.2 (by positivity))
    have h2 : D t / (2 * E) * Real.exp ((L + 2) * t) ≤ D t / (2 * E) * E :=
      mul_le_mul_of_nonneg_left hexp (by positivity)
    have h3 : D t / (2 * E) * E = D t / 2 := by field_simp
    linarith
  exact (hZ.mem_iff_infDist_zero hZne).2 hle

/-! ### A zero of a function near each point -/

/-- **A function whose derivative is bounded below along a fixed direction has a zero near each point.** Let `g` be
differentiable on a ball, with `g' u > 1/2` along a fixed direction `u` everywhere on it. If the segment of length
`2 ‖u‖ |g y|` about the point `y`, in the direction `u`, stays in the ball, then `g` has a zero within `2 ‖u‖ |g y|`
of `y`. The zero is found by the intermediate value theorem: `g` changes by more than `|g y|` along each half of
the segment. -/
theorem exists_zero_near {g : (Fin n → ℝ) → ℝ} {x u y : Fin n → ℝ} {R : ℝ}
    (hdiff : ∀ w ∈ Metric.ball x R, DifferentiableAt ℝ g w)
    (hder : ∀ w ∈ Metric.ball x R, (1 / 2 : ℝ) < fderiv ℝ g w u)
    (hy : dist y x + 2 * ‖u‖ * |g y| < R) :
    ∃ z, g z = 0 ∧ dist z y ≤ 2 * ‖u‖ * |g y| := by
  rcases eq_or_ne (g y) 0 with h0 | hne
  · exact ⟨y, h0, by simp [h0]⟩
  · set η := g y with hη
    set σ : ℝ := 2 * |η| with hσ
    have hηpos : 0 < |η| := abs_pos.2 hne
    have hσpos : 0 < σ := by positivity
    have hseg : ∀ s ∈ Icc (-σ) σ, y + s • u ∈ Metric.ball x R := by
      intro s hs
      rw [Metric.mem_ball]
      have habs : |s| ≤ σ := abs_le.2 hs
      calc dist (y + s • u) x ≤ dist (y + s • u) y + dist y x := dist_triangle _ _ _
        _ = |s| * ‖u‖ + dist y x := by
          rw [dist_eq_norm, add_sub_cancel_left, norm_smul, Real.norm_eq_abs]
        _ ≤ σ * ‖u‖ + dist y x := by gcongr
        _ < R := by rw [hσ]; nlinarith [norm_nonneg u]
    set φ : ℝ → ℝ := fun s => g (y + s • u) with hφ
    have hφd : ∀ s ∈ Icc (-σ) σ, HasDerivAt φ (fderiv ℝ g (y + s • u) u) s := by
      intro s hs
      have hline : HasDerivAt (fun s : ℝ => y + s • u) u s := by
        simpa using ((hasDerivAt_id s).smul_const u).const_add y
      exact ((hdiff _ (hseg s hs)).hasFDerivAt).comp_hasDerivAt s hline
    have hcont : ContinuousOn φ (Icc (-σ) σ) := fun s hs => (hφd s hs).continuousAt.continuousWithinAt
    have hdo : DifferentiableOn ℝ φ (interior (Icc (-σ) σ)) := fun s hs =>
      (hφd s (interior_subset hs)).differentiableAt.differentiableWithinAt
    have hge : ∀ s ∈ interior (Icc (-σ) σ), (1 / 2 : ℝ) ≤ deriv φ s := by
      intro s hs
      rw [(hφd s (interior_subset hs)).deriv]
      exact (hder _ (hseg s (interior_subset hs))).le
    have hmvt := Convex.mul_sub_le_image_sub_of_le_deriv (convex_Icc (-σ) σ) hcont hdo hge
    have hφ0 : φ 0 = η := by simp [hφ, hη]
    have hz : ∃ s ∈ Icc (-σ) σ, φ s = 0 := by
      rcases lt_or_gt_of_ne hne with hneg | hpos
      · have habs : |η| = -η := abs_of_neg hneg
        have h1 := hmvt 0 ⟨by linarith, hσpos.le⟩ σ ⟨by linarith, le_rfl⟩ hσpos.le
        have h2 : 0 ≤ φ σ := by rw [hφ0] at h1; nlinarith
        have hmem : (0 : ℝ) ∈ Icc (φ 0) (φ σ) := ⟨by rw [hφ0]; exact hneg.le, h2⟩
        have hsub : Icc (0 : ℝ) σ ⊆ Icc (-σ) σ := Icc_subset_Icc (by linarith) le_rfl
        obtain ⟨s, hs, hs0⟩ := intermediate_value_Icc hσpos.le (hcont.mono hsub) hmem
        exact ⟨s, hsub hs, hs0⟩
      · have habs : |η| = η := abs_of_pos hpos
        have h1 := hmvt (-σ) ⟨le_rfl, by linarith⟩ 0 ⟨by linarith, hσpos.le⟩ (by linarith)
        have h2 : φ (-σ) ≤ 0 := by rw [hφ0] at h1; nlinarith
        have hmem : (0 : ℝ) ∈ Icc (φ (-σ)) (φ 0) := ⟨h2, by rw [hφ0]; exact hpos.le⟩
        have hsub : Icc (-σ) (0 : ℝ) ⊆ Icc (-σ) σ := Icc_subset_Icc le_rfl hσpos.le
        obtain ⟨s, hs, hs0⟩ := intermediate_value_Icc (by linarith : -σ ≤ (0 : ℝ)) (hcont.mono hsub) hmem
        exact ⟨s, hsub hs, hs0⟩
    obtain ⟨s, hs, hs0⟩ := hz
    refine ⟨y + s • u, hs0, ?_⟩
    rw [dist_eq_norm, add_sub_cancel_left, norm_smul, Real.norm_eq_abs]
    have habs : |s| ≤ σ := abs_le.2 hs
    calc |s| * ‖u‖ ≤ σ * ‖u‖ := by gcongr
      _ = 2 * ‖u‖ * |η| := by rw [hσ]; ring

/-! ### The flow leaves a zero set of a function only to higher order -/

/-- **The flow leaves the zero set of a tangent function only to higher order.** Let `g` be differentiable on the
ball of radius `R` about `x`, with `g' u > 1/2` there, and let the field `V` be tangent to the zero set of `g`
(`g' (V w) = 0` where `g w = 0`). Put `Z = {w : dist w x ≤ ρ and g w = 0}`, with `2 ρ < R`. From a point `z` of `Z`
within `ρ / 2` of `x` the flow reaches, in small time `s`, a point whose distance to `Z` is at most `ε s`. -/
theorem infDist_flow_le (h : Tame V) {g : (Fin n → ℝ) → ℝ} {x u : Fin n → ℝ} {R ρ : ℝ}
    (hdiff : ∀ w ∈ Metric.ball x R, DifferentiableAt ℝ g w)
    (hder : ∀ w ∈ Metric.ball x R, (1 / 2 : ℝ) < fderiv ℝ g w u)
    (htan : ∀ w ∈ Metric.ball x R, g w = 0 → fderiv ℝ g w (V w) = 0)
    (hρ : 0 < ρ) (hρR : 2 * ρ < R) {z : Fin n → ℝ} (hz : dist z x ≤ ρ / 2) (hgz : g z = 0) {ε : ℝ}
    (hε : 0 < ε) :
    ∀ᶠ s in 𝓝[>] (0 : ℝ), Metric.infDist (flow h s z) {w | dist w x ≤ ρ ∧ g w = 0} ≤ ε * s := by
  obtain ⟨M, hM⟩ := h.bounded
  have hM0 : 0 ≤ M := (norm_nonneg _).trans (hM x)
  have hzball : z ∈ Metric.ball x R := by
    rw [Metric.mem_ball]
    linarith
  have hu0 : 0 ≤ ‖u‖ := norm_nonneg u
  -- the line through `z` in the direction of the field
  have hline : HasDerivAt (fun s : ℝ => z + s • V z) (V z) 0 := by
    simpa using ((hasDerivAt_id (0 : ℝ)).smul_const (V z)).const_add z
  have h1 : HasFDerivAt g (fderiv ℝ g z) (z + (0 : ℝ) • V z) := by
    simpa using (hdiff z hzball).hasFDerivAt
  have hgd : HasDerivAt (fun s : ℝ => g (z + s • V z)) (fderiv ℝ g z (V z)) 0 := h1.comp_hasDerivAt 0 hline
  rw [htan z hzball hgz] at hgd
  have hflowd : HasDerivAt (fun s : ℝ => flow h s z) (V z) 0 := by
    simpa only [flow_zero] using sol_flow h z 0
  -- the two little-o estimates
  set c₁ : ℝ := min 1 (ε / (4 * (‖u‖ + 1))) with hc₁
  have hc₁pos : 0 < c₁ := lt_min one_pos (by positivity)
  have ev1 : ∀ᶠ s in 𝓝 (0 : ℝ), |g (z + s • V z)| ≤ c₁ * |s| := by
    have := hgd.isLittleO.def hc₁pos
    filter_upwards [this] with s hs
    simpa [hgz, Real.norm_eq_abs] using hs
  have ev2 : ∀ᶠ s in 𝓝 (0 : ℝ), ‖flow h s z - (z + s • V z)‖ ≤ (ε / 2) * |s| := by
    have := hflowd.isLittleO.def (show 0 < ε / 2 by positivity)
    filter_upwards [this] with s hs
    simpa [flow_zero, Real.norm_eq_abs, sub_sub] using hs
  set s₁ : ℝ := min (ρ / (4 * (M + 1))) (ρ / (8 * (‖u‖ + 1))) with hs₁
  have hs₁pos : 0 < s₁ := lt_min (by positivity) (by positivity)
  have ev3 : ∀ᶠ s in 𝓝[>] (0 : ℝ), s < s₁ := by
    filter_upwards [Ioo_mem_nhdsGT hs₁pos] with s hs
    exact hs.2
  filter_upwards [nhdsWithin_le_nhds ev1, nhdsWithin_le_nhds ev2, ev3, self_mem_nhdsWithin] with s h1' h2' h3' h4'
  have hs0 : (0 : ℝ) < s := h4'
  set y : Fin n → ℝ := z + s • V z with hy
  have hs_abs : |s| = s := abs_of_pos hs0
  rw [hs_abs] at h1' h2'
  have hsM : s * M ≤ ρ / 4 := by
    have h5 : s ≤ ρ / (4 * (M + 1)) := (h3'.trans_le (min_le_left _ _)).le
    calc s * M ≤ ρ / (4 * (M + 1)) * M := by gcongr
      _ ≤ ρ / 4 := by
        rw [div_mul_eq_mul_div, div_le_div_iff₀ (by positivity) (by positivity)]
        nlinarith
  have hsg : s ≤ ρ / (8 * (‖u‖ + 1)) := (h3'.trans_le (min_le_right _ _)).le
  have hgy : |g y| ≤ s := by
    have : c₁ * s ≤ 1 * s := mul_le_mul_of_nonneg_right (min_le_left _ _) hs0.le
    linarith
  have hgy2 : |g y| ≤ ε / (4 * (‖u‖ + 1)) * s := by
    have : c₁ * s ≤ ε / (4 * (‖u‖ + 1)) * s := mul_le_mul_of_nonneg_right (min_le_right _ _) hs0.le
    linarith
  have hyx : dist y x ≤ 3 * ρ / 4 := by
    have h5 : dist y z ≤ s * M := by
      rw [hy, dist_eq_norm, add_sub_cancel_left, norm_smul, Real.norm_eq_abs, hs_abs]
      exact mul_le_mul_of_nonneg_left (hM z) hs0.le
    have h6 := dist_triangle y z x
    linarith
  have hug : 2 * ‖u‖ * |g y| ≤ ρ / 4 := by
    have h5 : 2 * ‖u‖ * |g y| ≤ 2 * ‖u‖ * (ρ / (8 * (‖u‖ + 1))) :=
      mul_le_mul_of_nonneg_left (hgy.trans hsg) (by positivity)
    have h6 : 2 * ‖u‖ * (ρ / (8 * (‖u‖ + 1))) ≤ ρ / 4 := by
      rw [mul_div_assoc', div_le_div_iff₀ (by positivity) (by positivity)]
      nlinarith
    linarith
  obtain ⟨z', hz'0, hz'y⟩ := exists_zero_near hdiff hder (y := y) (by linarith)
  have hz'Z : z' ∈ {w : Fin n → ℝ | dist w x ≤ ρ ∧ g w = 0} := by
    refine ⟨?_, hz'0⟩
    have h6 := dist_triangle z' y x
    linarith
  calc Metric.infDist (flow h s z) {w : Fin n → ℝ | dist w x ≤ ρ ∧ g w = 0}
      ≤ dist (flow h s z) z' := Metric.infDist_le_dist_of_mem hz'Z
    _ ≤ dist (flow h s z) y + dist y z' := dist_triangle _ _ _
    _ ≤ (ε / 2) * s + 2 * ‖u‖ * |g y| := by
        rw [dist_eq_norm, dist_comm y z']
        exact add_le_add h2' hz'y
    _ ≤ (ε / 2) * s + 2 * ‖u‖ * (ε / (4 * (‖u‖ + 1)) * s) := by
        gcongr
    _ ≤ ε * s := by
        have h7 : 2 * ‖u‖ * (ε / (4 * (‖u‖ + 1)) * s) ≤ ε / 2 * s := by
          have h8 : 2 * ‖u‖ * (ε / (4 * (‖u‖ + 1)) * s) = (‖u‖ / (‖u‖ + 1)) * (ε / 2 * s) := by
            field_simp
            ring
          rw [h8]
          have h9 : ‖u‖ / (‖u‖ + 1) ≤ 1 := by
            rw [div_le_one (by positivity)]
            linarith
          have h10 : 0 ≤ ε / 2 * s := by positivity
          nlinarith
        linarith

/-! ### Frontier points and defining functions -/

/-- A point of the frontier of `Ω` at which a function is continuous and negative exactly on `Ω` (near the point)
is a zero of that function. -/
theorem eq_zero_of_mem_frontier {X : Type*} [TopologicalSpace X] {Ω : Set X} {g : X → ℝ} {z : X}
    (hg : ContinuousAt g z) (hΩ : ∀ᶠ w in 𝓝 z, w ∈ Ω ↔ g w < 0) (hz : z ∈ frontier Ω) : g z = 0 := by
  apply le_antisymm
  · by_contra hpos
    rw [not_le] at hpos
    have h1 : ∀ᶠ w in 𝓝 z, 0 < g w := hg.eventually (lt_mem_nhds hpos)
    obtain ⟨w, ⟨hw1, hw3⟩, hw2⟩ := mem_closure_iff_nhds.1 hz.1 _ (h1.and hΩ)
    have := hw3.1 hw2
    linarith
  · by_contra hneg
    rw [not_le] at hneg
    have h1 : ∀ᶠ w in 𝓝 z, g w < 0 := hg.eventually (gt_mem_nhds hneg)
    apply hz.2
    rw [mem_interior_iff_mem_nhds]
    filter_upwards [h1, hΩ] with w hw1 hw2 using hw2.2 hw1

/-- **A boundary point with a defining function of nonzero derivative lies in the frontier.** -/
theorem IsDefiningAt.mem_frontier {Ω : Set (Fin n → ℝ)} {g : (Fin n → ℝ) → ℝ} {z : Fin n → ℝ}
    (hg : IsDefiningAt Ω g z) (hne : fderiv ℝ g z ≠ 0) : z ∈ frontier Ω := by
  have hzΩ : z ∉ Ω := by
    intro hz
    have := (hg.2.2.self_of_nhds).1 hz
    linarith [hg.2.1]
  -- a direction in which `g` decreases
  obtain ⟨w, hw⟩ : ∃ w : Fin n → ℝ, fderiv ℝ g z w ≠ 0 := by
    by_contra hcon
    exact hne (ContinuousLinearMap.ext fun v => by
      by_contra hv
      exact hcon ⟨v, hv⟩)
  obtain ⟨v, hv⟩ : ∃ v : Fin n → ℝ, fderiv ℝ g z v < 0 := by
    rcases lt_or_gt_of_ne hw with hlt | hgt
    · exact ⟨w, hlt⟩
    · exact ⟨-w, by rw [map_neg]; linarith⟩
  have hcl : z ∈ closure Ω := by
    refine mem_closure_of_tendsto (f := fun t : ℝ => z + t • v) (b := 𝓝[>] (0 : ℝ)) ?_ (hg.eventually_mem hv)
    have h0 : Tendsto (fun t : ℝ => z + t • v) (𝓝 (0 : ℝ)) (𝓝 (z + (0 : ℝ) • v)) :=
      (continuous_const.add (continuous_id.smul continuous_const)).continuousAt.tendsto
    simpa using h0.mono_left nhdsWithin_le_nhds
  exact ⟨hcl, fun hint => hzΩ (interior_subset hint)⟩

/-! ### Local invariance of a regular piece of the frontier -/

/-- **Local invariance (Nagumo, Bony and Brezis).** Let `g` be a defining function of `Ω` at `x` with a nonzero
derivative, and let the tame field `V` be tangent to the frontier of `Ω` near `x`: `g' (V z) = 0` at the frontier
points `z` near `x`. Then the orbit of `x` stays in the frontier of `Ω` for a short time, forward and backward. Only the
continuous differentiability of `g` is used. -/
theorem IsDefiningAt.flow_mem_frontier (h : Tame V) {Ω : Set (Fin n → ℝ)} {g : (Fin n → ℝ) → ℝ}
    {x : Fin n → ℝ} (hg : IsDefiningAt Ω g x) (hne : fderiv ℝ g x ≠ 0)
    (tangent : ∀ᶠ z in 𝓝 x, z ∈ frontier Ω → fderiv ℝ g z (V z) = 0) :
    ∀ᶠ t in 𝓝 (0 : ℝ), flow h t x ∈ frontier Ω := by
  obtain ⟨hC, hgx, hΩ⟩ := hg
  -- a direction in which `g` has derivative one
  obtain ⟨u₁, hu₁⟩ : ∃ u : Fin n → ℝ, fderiv ℝ g x u ≠ 0 := by
    by_contra hcon
    exact hne (ContinuousLinearMap.ext fun v => by
      by_contra hv
      exact hcon ⟨v, hv⟩)
  set u : Fin n → ℝ := (fderiv ℝ g x u₁)⁻¹ • u₁ with hu
  have hxu : fderiv ℝ g x u = 1 := by
    rw [hu, map_smul, smul_eq_mul, inv_mul_cancel₀ hu₁]
  -- the facts that hold near `x`
  have F1 : ∀ᶠ y in 𝓝 x, ContDiffAt ℝ 1 g y := hC.eventually (by simp)
  have hcont : ContinuousAt (fun y => fderiv ℝ g y u) x :=
    (hC.fderiv_right (m := 0) (by norm_num)).continuousAt.clm_apply continuousAt_const
  have F2 : ∀ᶠ y in 𝓝 x, (1 / 2 : ℝ) < fderiv ℝ g y u :=
    hcont.eventually (lt_mem_nhds (by
      show (1 / 2 : ℝ) < fderiv ℝ g x u
      rw [hxu]
      norm_num))
  have F3 : ∀ᶠ y in 𝓝 x, ∀ᶠ w in 𝓝 y, (w ∈ Ω ↔ g w < 0) := hΩ.eventually_nhds
  obtain ⟨R, hR, hball⟩ := Metric.eventually_nhds_iff_ball.1 (F1.and (F2.and (F3.and tangent)))
  have hdiff : ∀ w ∈ Metric.ball x R, DifferentiableAt ℝ g w := fun w hw =>
    (hball w hw).1.differentiableAt (by norm_num)
  have hder : ∀ w ∈ Metric.ball x R, (1 / 2 : ℝ) < fderiv ℝ g w u := fun w hw => (hball w hw).2.1
  have hne' : ∀ w ∈ Metric.ball x R, fderiv ℝ g w ≠ 0 := by
    intro w hw h0
    have := hder w hw
    rw [h0] at this
    norm_num at this
  have hdef : ∀ w ∈ Metric.ball x R, g w = 0 → IsDefiningAt Ω g w := fun w hw hgw =>
    ⟨(hball w hw).1, hgw, (hball w hw).2.2.1⟩
  have htan : ∀ w ∈ Metric.ball x R, g w = 0 → fderiv ℝ g w (V w) = 0 := fun w hw hgw =>
    (hball w hw).2.2.2 ((hdef w hw hgw).mem_frontier (hne' w hw))
  have htan' : ∀ w ∈ Metric.ball x R, g w = 0 → fderiv ℝ g w ((fun y => -V y) w) = 0 := by
    intro w hw hgw
    simp [htan w hw hgw]
  -- the compact piece of the zero set
  set ρ : ℝ := R / 3 with hρdef
  have hρ : 0 < ρ := by positivity
  have hρR : 2 * ρ < R := by rw [hρdef]; linarith
  set Z : Set (Fin n → ℝ) := {w | dist w x ≤ ρ ∧ g w = 0} with hZ
  have hcb : Metric.closedBall x ρ ⊆ Metric.ball x R := fun w hw => by
    rw [Metric.mem_closedBall] at hw
    rw [Metric.mem_ball]
    linarith
  have hZclosed : IsClosed Z := by
    have hco : ContinuousOn g (Metric.closedBall x ρ) := fun w hw =>
      (hdiff w (hcb hw)).continuousAt.continuousWithinAt
    have := hco.preimage_isClosed_of_isClosed Metric.isClosed_closedBall (isClosed_singleton (x := (0 : ℝ)))
    have hZeq : Z = Metric.closedBall x ρ ∩ g ⁻¹' {0} := by
      ext w
      simp [hZ, Metric.mem_closedBall]
    rw [hZeq]
    exact this
  have hxZ : x ∈ Z := ⟨by simp [hρ.le], hgx⟩
  have hZfront : ∀ w ∈ Z, w ∈ frontier Ω := fun w hw =>
    (hdef w (hcb (Metric.mem_closedBall.2 hw.1)) hw.2).mem_frontier (hne' w (hcb (Metric.mem_closedBall.2 hw.1)))
  obtain ⟨T₁, hT₁, hfw⟩ := exists_flow_mem_of_isLittleO h hZclosed hxZ (r := ρ / 2) (by positivity)
    (fun z hzZ hzx ε hε => infDist_flow_le h hdiff hder htan hρ hρR hzx hzZ.2 hε)
  obtain ⟨T₂, hT₂, hbw⟩ := exists_flow_mem_of_isLittleO (tame_neg h) hZclosed hxZ (r := ρ / 2) (by positivity)
    (fun z hzZ hzx ε hε => infDist_flow_le (tame_neg h) hdiff hder htan' hρ hρR hzx hzZ.2 hε)
  have hmem : Ioo (-T₂) T₁ ∈ 𝓝 (0 : ℝ) := Ioo_mem_nhds (by linarith) hT₁
  filter_upwards [hmem] with t ht
  by_cases ht0 : 0 ≤ t
  · exact hZfront _ (hfw t ⟨ht0, ht.2.le⟩)
  · have := hbw (-t) ⟨by linarith, by linarith [ht.1]⟩
    rw [flow_neg_field h, neg_neg] at this
    exact hZfront _ this

/-! ### From the local statement to the whole orbit -/

/-- Zero flux at the regular frontier points gives the tangency that `IsDefiningAt.flow_mem_frontier` asks for: the
derivative of the defining function `g` along `V` is zero at every frontier point near `y`. (The same `g` is a defining
function with a nonzero derivative at each such point, so the flux hypothesis applies to it there.) -/
theorem tangent_of_flux {Ω : Set (Fin n → ℝ)} {g : (Fin n → ℝ) → ℝ} {y : Fin n → ℝ}
    (hg : IsDefiningAt Ω g y) (hne : fderiv ℝ g y ≠ 0)
    (flux : ∀ x ∈ frontier Ω, ∀ g, IsDefiningAt Ω g x → fderiv ℝ g x ≠ 0 → fderiv ℝ g x (V x) = 0) :
    ∀ᶠ z in 𝓝 y, z ∈ frontier Ω → fderiv ℝ g z (V z) = 0 := by
  obtain ⟨hC, hgy, hΩ⟩ := hg
  have F1 : ∀ᶠ z in 𝓝 y, ContDiffAt ℝ 1 g z := hC.eventually (by simp)
  have hcont : ContinuousAt (fderiv ℝ g) y := (hC.fderiv_right (m := 0) (by norm_num)).continuousAt
  have F2 : ∀ᶠ z in 𝓝 y, fderiv ℝ g z ≠ 0 := hcont.eventually_ne hne
  have F3 : ∀ᶠ z in 𝓝 y, ∀ᶠ w in 𝓝 z, (w ∈ Ω ↔ g w < 0) := hΩ.eventually_nhds
  filter_upwards [F1, F2, F3] with z h1 h2 h3 hz
  have hz0 : g z = 0 := eq_zero_of_mem_frontier h1.continuousAt h3 hz
  exact flux z hz g ⟨h1, hz0, h3⟩ h2

/-- The local statement for the reversed field, from the local statement for the field. -/
theorem local_flow_neg (h : Tame V) {Ω : Set (Fin n → ℝ)} {S : Set (Fin n → ℝ)}
    (hloc : ∀ y ∈ frontier Ω, y ∉ S → ∀ᶠ t in 𝓝 (0 : ℝ), flow h t y ∈ frontier Ω) :
    ∀ y ∈ frontier Ω, y ∉ S → ∀ᶠ t in 𝓝 (0 : ℝ), flow (tame_neg h) t y ∈ frontier Ω := by
  intro y hy hyS
  have hneg : Tendsto (fun t : ℝ => -t) (𝓝 (0 : ℝ)) (𝓝 0) := by
    simpa using (continuous_neg (G := ℝ)).tendsto 0
  filter_upwards [hneg.eventually (hloc y hy hyS)] with t ht
  rwa [flow_neg_field h]

/-- **Forward orbits of points of `Ω` that avoid `S` stay in `Ω`.** Let `Ω` be open and let the orbit of each frontier
point outside `S` stay in the frontier for a short time. A point of `Ω` whose orbit never meets `S` keeps its
forward orbit in `Ω`: at the first time the orbit left `Ω` it would stand at a frontier point outside `S`, and just
before that time it would lie in the frontier and in `Ω` at once. -/
theorem forward_mem (h : Tame V) {Ω : Set (Fin n → ℝ)} (hΩ : IsOpen Ω) {S : Set (Fin n → ℝ)}
    (hloc : ∀ y ∈ frontier Ω, y ∉ S → ∀ᶠ t in 𝓝 (0 : ℝ), flow h t y ∈ frontier Ω)
    {x : Fin n → ℝ} (hx : x ∈ Ω) (hxS : ∀ t, flow h t x ∉ S) : ∀ t, 0 ≤ t → flow h t x ∈ Ω := by
  by_contra hcon
  push Not at hcon
  obtain ⟨t₁, ht₁, hnot⟩ := hcon
  set A : Set ℝ := {t | 0 ≤ t ∧ flow h t x ∉ Ω} with hA
  have horb : Continuous fun t : ℝ => flow h t x :=
    (continuous_flow h).comp (continuous_id.prodMk continuous_const)
  have hAclosed : IsClosed A := by
    have : A = Ici 0 ∩ (fun t => flow h t x) ⁻¹' Ωᶜ := by
      ext t
      simp [hA]
    rw [this]
    exact isClosed_Ici.inter (hΩ.isClosed_compl.preimage horb)
  have hAne : A.Nonempty := ⟨t₁, ht₁, hnot⟩
  have hAbdd : BddBelow A := ⟨0, fun t ht => ht.1⟩
  set t' := sInf A with ht'
  have ht'A : t' ∈ A := hAclosed.csInf_mem hAne hAbdd
  have ht'pos : 0 < t' := by
    refine lt_of_le_of_ne ht'A.1 fun h0 => ?_
    have h1 : flow h t' x ∉ Ω := ht'A.2
    rw [← h0, flow_zero] at h1
    exact h1 hx
  have hbefore : ∀ t, 0 ≤ t → t < t' → flow h t x ∈ Ω := by
    intro t ht0 htt'
    by_contra hnot'
    exact absurd (csInf_le hAbdd ⟨ht0, hnot'⟩) (not_le.2 htt')
  set y := flow h t' x with hy
  have hycl : y ∈ closure Ω := by
    refine mem_closure_of_tendsto (f := fun t => flow h t x) (b := 𝓝[<] t') ?_ ?_
    · exact (horb.continuousAt).tendsto.mono_left nhdsWithin_le_nhds
    · filter_upwards [Ioo_mem_nhdsLT ht'pos] with t ht
      exact hbefore t ht.1.le ht.2
  have hyfront : y ∈ frontier Ω := ⟨hycl, fun hint => ht'A.2 (interior_subset hint)⟩
  obtain ⟨δ, hδ, hball⟩ := Metric.eventually_nhds_iff.1 (hloc y hyfront (hxS t'))
  set τ : ℝ := min (δ / 2) (t' / 2) with hτ
  have hτpos : 0 < τ := lt_min (by positivity) (by positivity)
  have hτδ : τ < δ := lt_of_le_of_lt (min_le_left _ _) (by linarith)
  have hτt : τ < t' := lt_of_le_of_lt (min_le_right _ _) (by linarith)
  have h1 : flow h (-τ) y ∈ frontier Ω := by
    refine hball ?_
    rw [Real.dist_eq, sub_zero, abs_neg, abs_of_pos hτpos]
    exact hτδ
  have h2 : flow h (-τ) y = flow h (t' - τ) x := by
    rw [hy, flow_add, neg_add_eq_sub]
  have h3 : flow h (t' - τ) x ∈ Ω := hbefore _ (by linarith) (by linarith)
  rw [h2, hΩ.frontier_eq] at h1
  exact h1.2 h3

/-- **Orbits of points of `Ω` that avoid `S` stay in `Ω`, forward and backward.** -/
theorem orbit_mem_of_local (h : Tame V) {Ω : Set (Fin n → ℝ)} (hΩ : IsOpen Ω) {S : Set (Fin n → ℝ)}
    (hloc : ∀ y ∈ frontier Ω, y ∉ S → ∀ᶠ t in 𝓝 (0 : ℝ), flow h t y ∈ frontier Ω)
    {x : Fin n → ℝ} (hx : x ∈ Ω) (hxS : ∀ t, flow h t x ∉ S) (t : ℝ) : flow h t x ∈ Ω := by
  rcases le_total 0 t with ht | ht
  · exact forward_mem h hΩ hloc hx hxS t ht
  · have hxS' : ∀ s, flow (tame_neg h) s x ∉ S := fun s => by
      rw [flow_neg_field h]
      exact hxS (-s)
    have := forward_mem (tame_neg h) hΩ (local_flow_neg h hloc) hx hxS' (-t) (neg_nonneg.2 ht)
    rwa [flow_neg_field h, neg_neg] at this

/-- **Each flow map sends the closure of `Ω` into itself.** Let `Ω` be open, let the orbit of each frontier point outside
`S` stay in the frontier for a short time, and let the set of points whose orbit meets `S` have volume zero. Points of
`Ω` outside that set keep their orbits in `Ω`, and they are dense in `Ω`. -/
theorem flow_mapsTo_closure (h : Tame V) {Ω : Set (Fin n → ℝ)} (hΩ : IsOpen Ω) {S : Set (Fin n → ℝ)}
    (hloc : ∀ y ∈ frontier Ω, y ∉ S → ∀ᶠ t in 𝓝 (0 : ℝ), flow h t y ∈ frontier Ω)
    (hsat : volume {x | ∃ t, flow h t x ∈ S} = 0) (t : ℝ) :
    MapsTo (flow h t) (closure Ω) (closure Ω) := by
  set N : Set (Fin n → ℝ) := {x | ∃ t, flow h t x ∈ S} with hN
  have hdense : Ω ⊆ closure (Ω \ N) := by
    intro x₀ hx₀
    rw [mem_closure_iff]
    intro U hU hx₀U
    have hpos : 0 < volume (U ∩ Ω) := (hU.inter hΩ).measure_pos volume ⟨x₀, hx₀U, hx₀⟩
    by_contra hcon
    have hsub : U ∩ Ω ⊆ N := by
      intro y hy
      by_contra hyN
      exact hcon ⟨y, hy.1, hy.2, hyN⟩
    have : volume (U ∩ Ω) ≤ volume N := measure_mono hsub
    rw [hsat] at this
    exact absurd hpos (not_lt.2 (le_of_le_of_eq this rfl))
  have hmaps : MapsTo (flow h t) (Ω \ N) Ω := by
    intro y hy
    exact orbit_mem_of_local h hΩ hloc hy.1 (fun s hs => hy.2 ⟨s, hs⟩) t
  intro x₀ hx₀
  have hx₀' : x₀ ∈ closure (Ω \ N) := closure_minimal hdense isClosed_closure hx₀
  exact map_mem_closure (continuous_flow_right h t) hx₀' hmaps

/-- **The closure of `Ω` is invariant.** -/
theorem invariant_closure_of_local (h : Tame V) {Ω : Set (Fin n → ℝ)} (hΩ : IsOpen Ω) {S : Set (Fin n → ℝ)}
    (hloc : ∀ y ∈ frontier Ω, y ∉ S → ∀ᶠ t in 𝓝 (0 : ℝ), flow h t y ∈ frontier Ω)
    (hsat : volume {x | ∃ t, flow h t x ∈ S} = 0) : Invariant V (closure Ω) := by
  intro γ hγ h0 t
  have e := congrFun (Sol.eq_flow h hγ) t
  rw [e]
  exact flow_mapsTo_closure h hΩ hloc hsat t h0

/-! ### Zero flux at the regular frontier points -/

/-- **Zero flux gives the local statement at every regular frontier point.** -/
theorem local_of_zero_flux (h : Tame V) {Ω : Set (Fin n → ℝ)} {S : Set (Fin n → ℝ)}
    (hS : ∀ x ∈ frontier Ω, x ∉ S → RegularAt Ω x)
    (flux : ∀ x ∈ frontier Ω, ∀ g, IsDefiningAt Ω g x → fderiv ℝ g x ≠ 0 → fderiv ℝ g x (V x) = 0) :
    ∀ y ∈ frontier Ω, y ∉ S → ∀ᶠ t in 𝓝 (0 : ℝ), flow h t y ∈ frontier Ω := by
  intro y hy hyS
  obtain ⟨g, hg, hne⟩ := hS y hy hyS
  exact hg.flow_mem_frontier h hne (tangent_of_flux hg hne flux)

/-- **The closure of a region with zero flux on its regular frontier is invariant.** Let `Ω` be open and let its frontier
be regular off `S`, with the field tangent to the frontier at the regular points. If the set of points whose orbit
meets `S` has volume zero, no solution enters or leaves the closure of `Ω`. -/
theorem invariant_closure_of_zero_flux (h : Tame V) {Ω : Set (Fin n → ℝ)} (hΩ : IsOpen Ω)
    {S : Set (Fin n → ℝ)} (hS : ∀ x ∈ frontier Ω, x ∉ S → RegularAt Ω x)
    (flux : ∀ x ∈ frontier Ω, ∀ g, IsDefiningAt Ω g x → fderiv ℝ g x ≠ 0 → fderiv ℝ g x (V x) = 0)
    (hsat : volume {x | ∃ t, flow h t x ∈ S} = 0) : Invariant V (closure Ω) :=
  invariant_closure_of_local h hΩ (local_of_zero_flux h hS flux) hsat

/-- **Pointwise zero flux on a regular boundary gives invariance** (the converse of
`Invariant.fderiv_boundary_eq_zero`). Let `V` be a tame field and `Ω` a regular open set (`interior (closure Ω) = Ω`).
Let its frontier be regular off a set `S`: at each other frontier point `Ω` is locally the negative set of a
continuously differentiable function with a nonzero derivative. Let `V` have zero flux there: every such defining
function has zero derivative along `V`. If the points whose orbits meet `S` form a null set, then no solution of
`x' = V x` enters or leaves `Ω`. -/
theorem invariant_of_zero_flux (h : Tame V) {Ω : Set (Fin n → ℝ)}
    (hreg : interior (closure Ω) = Ω) {S : Set (Fin n → ℝ)}
    (hS : ∀ x ∈ frontier Ω, x ∉ S → RegularAt Ω x)
    (flux : ∀ x ∈ frontier Ω, ∀ g, IsDefiningAt Ω g x → fderiv ℝ g x ≠ 0 → fderiv ℝ g x (V x) = 0)
    (hsat : volume {x | ∃ t, flow h t x ∈ S} = 0) : Invariant V Ω := by
  have hΩ : IsOpen Ω := by
    rw [← hreg]
    exact isOpen_interior
  have hloc := local_of_zero_flux h hS flux
  have hcl : ∀ t x, flow h t x ∈ closure Ω ↔ x ∈ closure Ω := by
    intro t x
    refine ⟨fun hx => ?_, fun hx => flow_mapsTo_closure h hΩ hloc hsat t hx⟩
    have := flow_mapsTo_closure h hΩ hloc hsat (-t) hx
    rwa [flow_neg_flow] at this
  have key : ∀ t x, flow h t x ∈ Ω ↔ x ∈ Ω := by
    intro t x
    have hpre : (flowHomeomorph h t) ⁻¹' closure Ω = closure Ω := by
      ext y
      exact hcl t y
    have h1 : (flowHomeomorph h t) ⁻¹' interior (closure Ω) = interior (closure Ω) := by
      rw [Homeomorph.preimage_interior, hpre]
    rw [hreg] at h1
    exact Set.ext_iff.1 h1 x
  intro γ hγ h0 t
  have e := congrFun (Sol.eq_flow h hγ) t
  rw [e]
  exact (key t (γ 0)).2 h0

/-- **A region with zero flux on its regular frontier is the basin up to volume zero.** With the hypotheses of
`invariant_of_zero_flux`, a point `a` of `Ω`, and a set `P` of points (the peaks) such that every point of `P` in the
closure of `Ω` is `a` and almost every point lies in the basin of some point of `P`, the region and the basin of `a`
agree almost everywhere. -/
theorem ae_eq_basin_of_zero_flux_of_cover (h : Tame V) {Ω : Set (Fin n → ℝ)}
    (hreg : interior (closure Ω) = Ω) {S : Set (Fin n → ℝ)}
    (hS : ∀ x ∈ frontier Ω, x ∉ S → RegularAt Ω x)
    (flux : ∀ x ∈ frontier Ω, ∀ g, IsDefiningAt Ω g x → fderiv ℝ g x ≠ 0 → fderiv ℝ g x (V x) = 0)
    (hsat : volume {x | ∃ t, flow h t x ∈ S} = 0) {P : Set (Fin n → ℝ)} {a : Fin n → ℝ} (ha : a ∈ Ω)
    (only : ∀ b ∈ P, b ∈ closure Ω → b = a)
    (cover : ∀ᵐ x : Fin n → ℝ, ∃ b ∈ P, x ∈ Basins.basin V b) :
    ∀ᵐ x : Fin n → ℝ, (x ∈ Ω ↔ x ∈ Basins.basin V a) := by
  have hΩ : IsOpen Ω := by
    rw [← hreg]
    exact isOpen_interior
  exact Determination.ae_mem_iff_mem_basin h (invariant_of_zero_flux h hreg hS flux hsat) hΩ ha only cover

/-- **A region with zero flux on its regular frontier is the basin of its peak, up to volume zero.** Let `ρ` be a
twice continuously differentiable density, positive almost everywhere, vanishing at infinity, with countably many
critical points at positive density, and with a tame gradient field. Let `Ω` be a regular open set around `a` whose
frontier is regular off a set `S` of null saturation, with zero flux of the gradient of `ρ` at the regular frontier
points, and with no peak of `ρ` other than `a` in its closure. Then `Ω` and the basin of `a` agree almost
everywhere. -/
theorem ae_eq_basin_of_zero_flux {ρ : (Fin n → ℝ) → ℝ} (hρ : ContDiff ℝ 2 ρ)
    (tame : Tame (Basins.gradient ρ)) (pos : ∀ᵐ x : Fin n → ℝ, 0 < ρ x)
    (dec : Tendsto ρ (cocompact (Fin n → ℝ)) (𝓝 0)) (count : (Basins.criticalSet ρ).Countable)
    {Ω : Set (Fin n → ℝ)} (hreg : interior (closure Ω) = Ω) {S : Set (Fin n → ℝ)}
    (hS : ∀ x ∈ frontier Ω, x ∉ S → RegularAt Ω x)
    (flux : ∀ x ∈ frontier Ω, ∀ g, IsDefiningAt Ω g x → fderiv ℝ g x ≠ 0 →
      fderiv ℝ g x (Basins.gradient ρ x) = 0)
    (hsat : volume {x | ∃ t, flow tame t x ∈ S} = 0) {a : Fin n → ℝ} (ha : a ∈ Ω)
    (only : ∀ b ∈ Basins.peaks ρ, b ∈ closure Ω → b = a) :
    ∀ᵐ x : Fin n → ℝ, (x ∈ Ω ↔ x ∈ Basins.basin (Basins.gradient ρ) a) :=
  ae_eq_basin_of_zero_flux_of_cover tame hreg hS flux hsat ha only (Basins.ae_basin_peak hρ pos dec count)

end AimProofs.SurfaceLaw
