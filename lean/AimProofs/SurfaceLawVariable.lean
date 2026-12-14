/- Copyright (C) 2026 Eric Brown -/
import Mathlib.MeasureTheory.Measure.Hausdorff
import Mathlib.MeasureTheory.Measure.Haar.InnerProductSpace
import Mathlib.Analysis.SpecialFunctions.Trigonometric.ArctanDeriv
import AimProofs.SurfaceLawVariableProfile

/-!
# The surface law, part 3: a variable angle still has two atoms for a Gaussian

Let `α` be a continuous function of the field value and the length of the gradient with values in `[0, π/2]`, and let it
be below a right angle at one pair of values. Then for some Gaussian there are two admissible regions about its peak,
different in positive volume, each satisfying the two-sided angle condition of `α`. This is the step of the surface law
that shows no continuous angle other than a right angle is determining (`SurfaceLawLevel` has balls, the case of the
angle zero).

On a Gaussian the pair (field value, length of the gradient) at a point at distance `r` from the peak is
`(φ r, 2 r φ r)` with `φ r = A exp (-r²)`, so the angle prescribed at the point is a function `ã(r)` of `r` alone.
Either `ã` vanishes at two radii, and the balls of those radii serve, or `ã` is bounded away from `0` and from `π/2` on
an interval `[r₁, r₂]`. In the second case the regions are the profile regions `{‖x‖ < R_τ(ϑ)}` of
`SurfaceLawVariableProfile` with `R_τ(ϑ) = ψ (τ + T(ϑ))`, where `ψ` solves `ψ' = ρ tan (ã ρ)`.

* `angle_dichotomy`: the two cases, for a function that is continuous and below `π/2` at one radius.
* `radialSpeed`: the continuous radial speed `ρ tan (ã ρ)` on `[r₁, r₂]`, extended by its end values.
* `hausdorffMeasure_latitude_eq_zero`: a sphere of codimension two in `ℝ^(m+1)` has zero `m`-dimensional Hausdorff
  measure; the creases of the profile regions lie on such spheres.
* `exists_two_regions_of_angle`: the statement.
-/

open MeasureTheory Filter Set InnerProductGeometry InnerProductSpace
open scoped Topology Real NNReal ENNReal InnerProductSpace

namespace AimProofs.SurfaceLaw

/-! ### The two cases for the prescribed angle -/

section Dichotomy

/-- Near a radius where the angle function is below a right angle, there are either two radii at which it vanishes
or an interval on which it is bounded between two numbers in `(0, π/2)`. -/
theorem angle_dichotomy {a : ℝ → ℝ} (ha : ∀ r, 0 < r → ContinuousAt a r)
    (hrange : ∀ r, 0 < r → 0 ≤ a r ∧ a r ≤ π / 2) {r₀ : ℝ} (hr₀ : 0 < r₀) (h : a r₀ < π / 2) :
    (∃ ρ₁ ρ₂ : ℝ, 0 < ρ₁ ∧ ρ₁ < ρ₂ ∧ a ρ₁ = 0 ∧ a ρ₂ = 0) ∨
    (∃ r₁ r₂ c ᾱ : ℝ, 0 < r₁ ∧ r₁ < r₂ ∧ 0 < c ∧ ᾱ < π / 2 ∧ ∀ r ∈ Icc r₁ r₂, c ≤ a r ∧ a r ≤ ᾱ) := by
  set ᾱ : ℝ := (a r₀ + π / 2) / 2 with hᾱ
  have hᾱ1 : a r₀ < ᾱ := by rw [hᾱ]; linarith
  have hᾱ2 : ᾱ < π / 2 := by rw [hᾱ]; linarith
  obtain ⟨η, hη, hηa⟩ := Metric.eventually_nhds_iff.1 ((ha r₀ hr₀).eventually (gt_mem_nhds hᾱ1))
  set ε : ℝ := min η r₀ with hε
  have hε0 : 0 < ε := lt_min hη hr₀
  have hεη : ε ≤ η := min_le_left _ _
  have hεr : ε ≤ r₀ := min_le_right _ _
  have key : ∀ p : ℝ, |p - r₀| ≤ ε / 2 → 0 < a p →
      ∃ r₁ r₂ c ᾱ' : ℝ, 0 < r₁ ∧ r₁ < r₂ ∧ 0 < c ∧ ᾱ' < π / 2 ∧
        ∀ r ∈ Icc r₁ r₂, c ≤ a r ∧ a r ≤ ᾱ' := by
    intro p hp hap
    have hp0 : 0 < p := by
      have := (abs_le.1 hp).1
      linarith
    obtain ⟨η₂, hη₂, hη₂a⟩ := Metric.eventually_nhds_iff.1
      ((ha p hp0).eventually (lt_mem_nhds (half_lt_self hap)))
    set δ : ℝ := min (η₂ / 2) (ε / 4) with hδ
    have hδ0 : 0 < δ := lt_min (half_pos hη₂) (by linarith)
    have hδ1 : δ ≤ η₂ / 2 := min_le_left _ _
    have hδ2 : δ ≤ ε / 4 := min_le_right _ _
    refine ⟨p - δ, p + δ, a p / 2, ᾱ, ?_, by linarith, half_pos hap, hᾱ2, fun r hr => ?_⟩
    · have := (abs_le.1 hp).1
      linarith
    · have hrp : dist r p < η₂ := by
        rw [Real.dist_eq, abs_lt]
        constructor <;> linarith [hr.1, hr.2]
      have hrr : dist r r₀ < η := by
        rw [Real.dist_eq, abs_lt]
        have := abs_le.1 hp
        constructor <;> linarith [hr.1, hr.2, this.1, this.2]
      exact ⟨(hη₂a hrp).le, (hηa hrr).le⟩
  set p₁ : ℝ := r₀ - ε / 2 with hp₁
  set p₂ : ℝ := r₀ + ε / 2 with hp₂
  have hp₁0 : 0 < p₁ := by rw [hp₁]; linarith
  have hp₂0 : 0 < p₂ := by rw [hp₂]; linarith
  by_cases h1 : a p₁ = 0
  · by_cases h2 : a p₂ = 0
    · exact Or.inl ⟨p₁, p₂, hp₁0, by rw [hp₁, hp₂]; linarith, h1, h2⟩
    · refine Or.inr (key p₂ (by rw [hp₂, add_sub_cancel_left, abs_of_pos (by linarith)]) ?_)
      exact lt_of_le_of_ne (hrange p₂ hp₂0).1 (Ne.symm h2)
  · refine Or.inr (key p₁ (by rw [hp₁, sub_sub_cancel_left, abs_neg, abs_of_pos (by linarith)]) ?_)
    exact lt_of_le_of_ne (hrange p₁ hp₁0).1 (Ne.symm h1)

end Dichotomy

/-! ### The radial speed -/

section Speed

/-- The radial speed `ρ ↦ ρ̃ tan (a ρ̃)`, where `ρ̃` is the projection of `ρ` onto `[r₁, r₂]`. -/
noncomputable def radialSpeed (a : ℝ → ℝ) (r₁ r₂ ρ : ℝ) : ℝ :=
  max r₁ (min ρ r₂) * Real.tan (a (max r₁ (min ρ r₂)))

theorem clamp_mem {r₁ r₂ : ℝ} (h : r₁ ≤ r₂) (ρ : ℝ) : max r₁ (min ρ r₂) ∈ Icc r₁ r₂ :=
  ⟨le_max_left _ _, max_le h (min_le_right _ _)⟩

theorem clamp_eq {r₁ r₂ ρ : ℝ} (h : ρ ∈ Icc r₁ r₂) : max r₁ (min ρ r₂) = ρ := by
  rw [min_eq_left h.2, max_eq_right h.1]

/-- The radial speed is continuous when the angle function is, and below `π/2`, on the interval. -/
theorem continuous_radialSpeed {a : ℝ → ℝ} {r₁ r₂ ᾱ : ℝ} (ha : ∀ r, 0 < r → ContinuousAt a r)
    (hr₁ : 0 < r₁) (hr : r₁ ≤ r₂) (hᾱ : ᾱ < π / 2) (hbd : ∀ r ∈ Icc r₁ r₂, 0 ≤ a r ∧ a r ≤ ᾱ) :
    Continuous (radialSpeed a r₁ r₂) := by
  refine continuous_iff_continuousAt.2 fun ρ => ?_
  have hc := clamp_mem hr ρ
  have hc0 : 0 < max r₁ (min ρ r₂) := lt_of_lt_of_le hr₁ hc.1
  have hcos : Real.cos (a (max r₁ (min ρ r₂))) ≠ 0 := by
    refine (Real.cos_pos_of_mem_Ioo ⟨?_, ?_⟩).ne'
    · linarith [(hbd _ hc).1, Real.pi_pos]
    · linarith [(hbd _ hc).2]
  have h1 : ContinuousAt (fun u : ℝ => u * Real.tan (a u)) (max r₁ (min ρ r₂)) :=
    continuousAt_id.mul ((Real.continuousAt_tan.2 hcos).comp (ha _ hc0))
  have h2 : ContinuousAt (fun ρ : ℝ => max r₁ (min ρ r₂)) ρ :=
    (continuous_const.max (continuous_id.min continuous_const)).continuousAt
  exact ContinuousAt.comp (g := fun u : ℝ => u * Real.tan (a u)) (f := fun ρ : ℝ => max r₁ (min ρ r₂)) h1 h2

/-- On the interval the radial speed is `ρ tan (a ρ)`. -/
theorem radialSpeed_eq {a : ℝ → ℝ} {r₁ r₂ ρ : ℝ} (h : ρ ∈ Icc r₁ r₂) :
    radialSpeed a r₁ r₂ ρ = ρ * Real.tan (a ρ) := by
  unfold radialSpeed
  rw [clamp_eq h]

/-- The radial speed is bounded between two positive numbers. -/
theorem radialSpeed_bounds {a : ℝ → ℝ} {r₁ r₂ c ᾱ : ℝ} (hr₁ : 0 < r₁) (hr : r₁ ≤ r₂) (hc : 0 < c)
    (hᾱ : ᾱ < π / 2) (hbd : ∀ r ∈ Icc r₁ r₂, c ≤ a r ∧ a r ≤ ᾱ) (ρ : ℝ) :
    r₁ * Real.tan c ≤ radialSpeed a r₁ r₂ ρ ∧ radialSpeed a r₁ r₂ ρ ≤ r₂ * Real.tan ᾱ := by
  have hm := clamp_mem hr ρ
  have hb := hbd _ hm
  have hu0 : 0 < max r₁ (min ρ r₂) := lt_of_lt_of_le hr₁ hm.1
  have htc : 0 < Real.tan c := Real.tan_pos_of_pos_of_lt_pi_div_two hc (by linarith)
  have hlow : Real.tan c ≤ Real.tan (a (max r₁ (min ρ r₂))) :=
    Real.strictMonoOn_tan.monotoneOn ⟨by linarith [Real.pi_pos], by linarith⟩
      ⟨by linarith [Real.pi_pos], by linarith [hb.2]⟩ hb.1
  have hup : Real.tan (a (max r₁ (min ρ r₂))) ≤ Real.tan ᾱ :=
    Real.strictMonoOn_tan.monotoneOn ⟨by linarith [Real.pi_pos, hb.1, hc], by linarith [hb.2]⟩
      ⟨by linarith [Real.pi_pos, hb.1, hc], by linarith⟩ hb.2
  unfold radialSpeed
  constructor
  · exact mul_le_mul hm.1 hlow htc.le hu0.le
  · exact mul_le_mul hm.2 hup (htc.le.trans hlow) (hr₁.le.trans hr)

end Speed

/-! ### The spheres of the creases have zero area -/

section Latitude

/-- The sphere of squared radius `q` in `Fin m → ℝ`, for the Euclidean norm, has volume zero. -/
theorem volume_sumSq_eq_zero (m : ℕ) (hm : 1 ≤ m) (q : ℝ) :
    volume {v : Fin m → ℝ | ∑ i, v i ^ 2 = q} = 0 := by
  have : Nonempty (Fin m) := ⟨⟨0, hm⟩⟩
  by_cases hq : q < 0
  · have : {v : Fin m → ℝ | ∑ i, v i ^ 2 = q} = ∅ := by
      ext v
      simp only [Set.mem_ofPred_eq, mem_empty_iff_false, iff_false]
      intro h
      have : 0 ≤ ∑ i, v i ^ 2 := Finset.sum_nonneg fun i _ => sq_nonneg _
      linarith
    rw [this]
    exact measure_empty
  · rw [not_lt] at hq
    have hsub : {v : Fin m → ℝ | ∑ i, v i ^ 2 = q} ⊆
        (WithLp.toLp 2 : (Fin m → ℝ) → EuclideanSpace ℝ (Fin m)) ⁻¹' Metric.sphere 0 (√q) := by
      intro v hv
      simp only [Set.mem_ofPred_eq] at hv
      simp only [mem_preimage, mem_sphere_iff_norm, sub_zero, EuclideanSpace.norm_eq, Real.norm_eq_abs, sq_abs]
      rw [hv]
    refine measure_mono_null hsub ?_
    have hpres := PiLp.volume_preserving_toLp (Fin m)
    rw [hpres.measure_preimage (Metric.isClosed_sphere.measurableSet.nullMeasurableSet)]
    exact Measure.addHaar_sphere volume 0 _

/-- Prepending a coordinate is `1`-Lipschitz for the sup metric. -/
theorem lipschitzWith_cons (m : ℕ) (c : ℝ) :
    LipschitzWith 1 (fun v : Fin m → ℝ => (Fin.cons c v : Fin (m + 1) → ℝ)) := by
  refine LipschitzWith.of_dist_le_mul fun v w => ?_
  rw [NNReal.coe_one, one_mul]
  refine (dist_pi_le_iff dist_nonneg).2 fun i => ?_
  refine Fin.cases ?_ (fun k => ?_) i
  · simp only [Fin.cons_zero, dist_self]
    exact dist_nonneg
  · simp only [Fin.cons_succ]
    exact dist_le_pi_dist v w k

/-- **A latitude sphere has zero `m`-dimensional Hausdorff measure in `m + 1` dimensions.** -/
theorem hausdorffMeasure_latitude_eq_zero (m : ℕ) (hm : 1 ≤ m) (c q : ℝ) :
    Measure.hausdorffMeasure (m : ℝ)
      {x : Fin (m + 1) → ℝ | x 0 = c ∧ ∑ i : Fin m, x i.succ ^ 2 = q} = 0 := by
  set S : Set (Fin m → ℝ) := {v | ∑ i, v i ^ 2 = q} with hS
  have hsub : {x : Fin (m + 1) → ℝ | x 0 = c ∧ ∑ i : Fin m, x i.succ ^ 2 = q} ⊆
      (fun v : Fin m → ℝ => (Fin.cons c v : Fin (m + 1) → ℝ)) '' S := by
    rintro x ⟨hx0, hxq⟩
    refine ⟨fun i => x i.succ, hxq, ?_⟩
    funext i
    refine Fin.cases ?_ (fun k => ?_) i
    · simp [hx0]
    · simp
  refine measure_mono_null hsub ?_
  have h1 := (lipschitzWith_cons m c).hausdorffMeasure_image_le (d := (m : ℝ)) (Nat.cast_nonneg m) S
  have h2 : Measure.hausdorffMeasure (m : ℝ) S = 0 := by
    have := (hausdorffMeasure_pi_real (ι := Fin m))
    simp only [Fintype.card_fin] at this
    rw [this]
    exact volume_sumSq_eq_zero m hm q
  rw [h2] at h1
  simpa using h1

end Latitude

/-! ### The singular frontier of a profile region -/

section Singular

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- A frontier point where `sin (N ϑ) = 0` lies on the sphere `{⟨e, y⟩ = c, ‖y‖ = ρ}` of a crease: the angle is a
multiple of `π / N`. -/
theorem frontier_crease_subset {e x : E} (he : ‖e‖ = 1) {R : ℝ → ℝ} (hRc : Continuous R) (hpos : ∀ t, 0 < R t)
    {N : ℕ} (hN : 0 < N) (hx : x ∈ frontier (profile e R)) (hs : Real.sin (N * angle e x) = 0) :
    ∃ j : ℤ, ⟪e, x⟫_ℝ = R (j * π / N) * Real.cos (j * π / N) ∧ ‖x‖ = R (j * π / N) := by
  have he0 : e ≠ 0 := by
    intro h
    rw [h, norm_zero] at he
    exact zero_ne_one he
  rw [frontier_profile he0 hRc hpos] at hx
  obtain ⟨-, hxn⟩ := hx
  obtain ⟨j, hj⟩ := Real.sin_eq_zero_iff.1 hs
  have hN' : (N : ℝ) ≠ 0 := Nat.cast_ne_zero.2 hN.ne'
  have hϑ : angle e x = j * π / N := by
    rw [eq_div_iff hN']
    linarith
  have hcos : Real.cos (angle e x) * ‖x‖ = ⟪e, x⟫_ℝ := by
    have := cos_angle_mul_norm_mul_norm e x
    rw [he, one_mul] at this
    exact this
  refine ⟨j, ?_, ?_⟩
  · rw [← hcos, hxn, hϑ]
    ring
  · rw [hxn, hϑ]

end Singular

section Gaussian

variable {n : ℕ}

/-- The angle prescribed by `α` at a point at distance `r` from the peak of the Gaussian `gauss A 1`, where the field
value is `A exp (-r²)` and the length of the gradient is `2 r A exp (-r²)`. -/
noncomputable def gaussAngle (α : ℝ → ℝ → ℝ) (A r : ℝ) : ℝ :=
  α (A * Real.exp (-(1 * r ^ 2))) (2 * 1 * (A * Real.exp (-(1 * r ^ 2))) * r)

/-- At a point of the Gaussian the pair (value, length of the gradient) gives the angle `gaussAngle α A ‖x‖`. -/
theorem alpha_gauss_eq {A : ℝ} (hA : 0 < A) (α : ℝ → ℝ → ℝ) (x : Fin n → ℝ) :
    α (gauss A 1 x) ‖egrad (gauss A 1) x‖ =
      gaussAngle α A ‖(WithLp.toLp 2 x : EuclideanSpace ℝ (Fin n))‖ := by
  rw [gauss_norm_egrad hA one_pos, gauss_eq_norm]
  rfl

/-- The prescribed angle along the radius is continuous at every positive radius. -/
theorem continuousAt_gaussAngle {A : ℝ} (hA : 0 < A) {α : ℝ → ℝ → ℝ}
    (hα : ContinuousOn (fun p : ℝ × ℝ => α p.1 p.2) (Ioi 0 ×ˢ Ioi 0)) {r : ℝ} (hr : 0 < r) :
    ContinuousAt (gaussAngle α A) r := by
  set f : ℝ → ℝ × ℝ := fun r => (A * Real.exp (-(1 * r ^ 2)), 2 * 1 * (A * Real.exp (-(1 * r ^ 2))) * r) with hf
  have hfc : Continuous f := by
    rw [hf]
    fun_prop
  have hmem : f r ∈ Ioi (0 : ℝ) ×ˢ Ioi (0 : ℝ) := by
    refine ⟨?_, ?_⟩
    · exact mul_pos hA (Real.exp_pos _)
    · have : 0 < A * Real.exp (-(1 * r ^ 2)) := mul_pos hA (Real.exp_pos _)
      change 0 < 2 * 1 * (A * Real.exp (-(1 * r ^ 2))) * r
      positivity
  have hopen : IsOpen (Ioi (0 : ℝ) ×ˢ Ioi (0 : ℝ)) := isOpen_Ioi.prod isOpen_Ioi
  have h1 := hα.continuousAt (hopen.mem_nhds hmem)
  exact h1.comp (f := f) hfc.continuousAt

/-- The prescribed angle along the radius lies in `[0, π/2]`. -/
theorem gaussAngle_range {A : ℝ} (hA : 0 < A) {α : ℝ → ℝ → ℝ}
    (hrange : ∀ s γ : ℝ, 0 < s → 0 < γ → 0 ≤ α s γ ∧ α s γ ≤ π / 2) {r : ℝ} (hr : 0 < r) :
    0 ≤ gaussAngle α A r ∧ gaussAngle α A r ≤ π / 2 := by
  have hs : 0 < A * Real.exp (-(1 * r ^ 2)) := mul_pos hA (Real.exp_pos _)
  exact hrange _ _ hs (by positivity)

end Gaussian

/-! ### The singular frontier of a profile region has zero area -/

section SingularNull

variable {m : ℕ}

/-- **The singular frontier of a pulled-back profile region has zero area.** The frontier points that are not regular
lie on the spheres of the creases and the poles, which are latitude spheres. -/
theorem hausdorffMeasure_singularSet_profile (hm : 1 ≤ m) {R : ℝ → ℝ} (hRc : Continuous R)
    (hpos : ∀ t, 0 < R t) {N : ℕ} (hN : 0 < N) (hsm : ∀ ϑ, Real.sin (N * ϑ) ≠ 0 → ContDiffAt ℝ 1 R ϑ) :
    Measure.hausdorffMeasure (((m + 1 : ℕ) : ℝ) - 1)
      (SingularSet (WithLp.toLp 2 ⁻¹' profile (EuclideanSpace.single (0 : Fin (m + 1)) (1 : ℝ)) R :
        Set (Fin (m + 1) → ℝ))) = 0 := by
  set e : EuclideanSpace ℝ (Fin (m + 1)) := EuclideanSpace.single 0 1 with he_def
  have he : ‖e‖ = 1 := by
    rw [he_def, PiLp.norm_single]
    simp
  have he0 : e ≠ 0 := by
    intro h
    rw [h, norm_zero] at he
    exact zero_ne_one he
  have hexp : (((m + 1 : ℕ) : ℝ) - 1) = (m : ℝ) := by push_cast; ring
  rw [hexp]
  set T : (Fin (m + 1) → ℝ) ≃L[ℝ] EuclideanSpace ℝ (Fin (m + 1)) := (EuclideanSpace.equiv (Fin (m + 1)) ℝ).symm
    with hT
  have hcover : SingularSet (WithLp.toLp 2 ⁻¹' profile e R : Set (Fin (m + 1) → ℝ)) ⊆
      ⋃ j : ℤ, {x : Fin (m + 1) → ℝ | x 0 = R (j * π / N) * Real.cos (j * π / N) ∧
        ∑ i : Fin m, x i.succ ^ 2 = R (j * π / N) ^ 2 - (R (j * π / N) * Real.cos (j * π / N)) ^ 2} := by
    rintro x ⟨hxf, hnr⟩
    have hfr : T x ∈ frontier (profile e R) := by
      have := T.toHomeomorph.preimage_frontier (profile e R)
      have hx' : x ∈ T.toHomeomorph ⁻¹' frontier (profile e R) := by
        rw [this]
        exact hxf
      exact hx'
    by_cases hs : Real.sin (N * angle e (T x)) = 0
    · obtain ⟨j, hj1, hj2⟩ := frontier_crease_subset he hRc hpos hN hfr hs
      refine mem_iUnion.2 ⟨j, ?_, ?_⟩
      · have h0 : ⟪e, T x⟫_ℝ = x 0 := by
          rw [he_def, EuclideanSpace.inner_single_left]
          simp [hT]
        rw [← h0]
        exact hj1
      · have hsq : ‖T x‖ ^ 2 = ∑ i : Fin (m + 1), x i ^ 2 := by
          rw [show (T x : EuclideanSpace ℝ (Fin (m + 1))) = WithLp.toLp 2 x from rfl, EuclideanSpace.norm_sq_eq]
          simp
        rw [Fin.sum_univ_succ, hj2] at hsq
        have h0 : ⟪e, T x⟫_ℝ = x 0 := by
          rw [he_def, EuclideanSpace.inner_single_left]
          simp [hT]
        rw [h0] at hj1
        show ∑ i : Fin m, x i.succ ^ 2 = _
        rw [hj1] at hsq
        linarith
    · exfalso
      apply hnr
      have hfr' := hfr
      rw [frontier_profile he0 hRc hpos] at hfr'
      obtain ⟨hx0, hxn⟩ := hfr'
      have hsin : Real.sin (angle e (T x)) ≠ 0 := fun h => hs (sin_nat_mul_eq_zero h)
      have hreg := regularAt_profile he hpos hxn hx0 hsin (hsm _ hs)
      exact (regularAt_preimage_equiv T).2 hreg
  refine measure_mono_null hcover (measure_iUnion_null fun j => ?_)
  exact hausdorffMeasure_latitude_eq_zero m hm _ _

end SingularNull

/-! ### A profile region about the first axis -/

section Region

/-- **A profile region about the first axis is admissible and satisfies the angle condition.** Let the profile be
continuous and positive, continuously differentiable off its creases (the zeros of `sin (N ϑ)`, for a positive
whole number `N`), with squared logarithmic slope `tan² (ã R)` there, where `ã` is the
angle prescribed along the radius of the Gaussian `gauss A 1` and is below a right angle on the values of the profile.
Then the region, pulled back to coordinate space, is admissible for the peak of the Gaussian and satisfies the
two-sided angle condition of `α`. The dimension is `m + 1`, with `m ≥ 1`. -/
theorem profile_region {m : ℕ} (hm : 1 ≤ m) {A : ℝ} (hA : 0 < A) {α : ℝ → ℝ → ℝ}
    (hα : ContinuousOn (fun p : ℝ × ℝ => α p.1 p.2) (Ioi 0 ×ˢ Ioi 0))
    (hrange : ∀ s γ : ℝ, 0 < s → 0 < γ → 0 ≤ α s γ ∧ α s γ ≤ π / 2)
    {R : ℝ → ℝ} (hRc : Continuous R) (hpos : ∀ t, 0 < R t) {N : ℕ} (hN : 0 < N)
    (hsm : ∀ ϑ, Real.sin (N * ϑ) ≠ 0 → ContDiffAt ℝ 1 R ϑ)
    (hslope : ∀ ϑ, Real.sin (N * ϑ) ≠ 0 →
      (deriv R ϑ / R ϑ) ^ 2 = Real.tan (gaussAngle α A (R ϑ)) ^ 2)
    (hrg : ∀ ϑ, gaussAngle α A (R ϑ) < π / 2) :
    IsAdmissible (gauss A 1) 0
      (WithLp.toLp 2 ⁻¹' profile (EuclideanSpace.single (0 : Fin (m + 1)) (1 : ℝ)) R :
        Set (Fin (m + 1) → ℝ)) ∧
    TwoSidedAngle α (gauss A 1)
      (WithLp.toLp 2 ⁻¹' profile (EuclideanSpace.single (0 : Fin (m + 1)) (1 : ℝ)) R :
        Set (Fin (m + 1) → ℝ)) := by
  set e : EuclideanSpace ℝ (Fin (m + 1)) := EuclideanSpace.single 0 1 with he_def
  have he : ‖e‖ = 1 := by
    rw [he_def, PiLp.norm_single]
    simp
  have he0 : e ≠ 0 := by
    intro h
    rw [h, norm_zero] at he
    exact zero_ne_one he
  have hv : ∃ v : EuclideanSpace ℝ (Fin (m + 1)), ‖v‖ = 1 ∧ ⟪e, v⟫_ℝ = 0 := by
    refine ⟨EuclideanSpace.single ⟨1, by omega⟩ 1, by rw [PiLp.norm_single]; simp, ?_⟩
    rw [he_def, EuclideanSpace.inner_single_left]
    simp [Fin.ext_iff]
  have hrg' : ∀ ϑ, 0 ≤ gaussAngle α A (R ϑ) ∧ gaussAngle α A (R ϑ) < π / 2 := fun ϑ =>
    ⟨(gaussAngle_range hA hrange (hpos ϑ)).1, hrg ϑ⟩
  have hrad : RadialAngle (profile e R) (fun x => gaussAngle α A ‖x‖) :=
    radialAngle_varProfile he hv hRc hpos hN (fun r hr => continuousAt_gaussAngle hA hα hr) hsm hslope hrg'
  refine ⟨isAdmissible_preimage_toLp (interior_closure_profile he0 hRc hpos) (zero_mem_profile e hpos) ?_
    (hausdorffMeasure_singularSet_profile hm hRc hpos hN hsm), ?_⟩
  · intro b hb _
    rw [gauss_peaks hA one_pos] at hb
    exact hb
  · refine twoSidedAngle_of_radialAngle hrad (gauss_egrad_radial hA one_pos) ?_
    intro x hx hne
    have hx0 : (WithLp.toLp 2 x : EuclideanSpace ℝ (Fin (m + 1))) ≠ 0 := by
      intro h
      apply hne
      obtain ⟨c, -, hc⟩ := gauss_egrad_radial hA (one_pos : (0 : ℝ) < 1) x
      rw [hc, h, smul_zero]
    have hr : 0 < ‖(WithLp.toLp 2 x : EuclideanSpace ℝ (Fin (m + 1)))‖ := norm_pos_iff.2 hx0
    rw [alpha_gauss_eq hA α x]
    have hg := gaussAngle_range hA hrange hr
    exact (abs_of_nonneg (Real.cos_nonneg_of_mem_Icc ⟨by linarith [hg.1, Real.pi_pos], hg.2⟩)).symm

end Region

/-! ### Two profile regions that differ -/

section Volume

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- **A larger profile leaves an open set outside the smaller region.** If `R < R'` everywhere, the region of `R'`
minus the closure of the region of `R` is an open, nonempty subset of the difference of the regions. -/
theorem exists_open_diff_profile {e : E} (he : ‖e‖ = 1) {R R' : ℝ → ℝ} (hRc : Continuous R)
    (hpos : ∀ t, 0 < R t) (hRc' : Continuous R') (hpos' : ∀ t, 0 < R' t) (hlt : ∀ t, R t < R' t) :
    ∃ U : Set E, IsOpen U ∧ U.Nonempty ∧ U ⊆ profile e R' \ profile e R := by
  have he0 : e ≠ 0 := by
    intro h
    rw [h, norm_zero] at he
    exact zero_ne_one he
  refine ⟨profile e R' \ closure (profile e R),
    (isOpen_profile he0 hRc' hpos').sdiff isClosed_closure, ?_,
    fun x hx => ⟨hx.1, fun h => hx.2 (subset_closure h)⟩⟩
  have hc : 0 < (R 0 + R' 0) / 2 := by linarith [hpos 0, hpos' 0]
  have hlt0 := hlt 0
  refine ⟨((R 0 + R' 0) / 2) • e, ?_, ?_⟩
  · change ‖((R 0 + R' 0) / 2) • e‖ < R' (angle e (((R 0 + R' 0) / 2) • e))
    rw [angle_smul_right_of_pos _ _ hc, angle_self he0, norm_smul, he, mul_one, Real.norm_of_nonneg hc.le]
    linarith
  · intro hcl
    rcases closure_profile_subset he0 hRc hcl with h | h
    · exact (smul_ne_zero hc.ne' he0) h
    · rw [angle_smul_right_of_pos _ _ hc, angle_self he0, norm_smul, he, mul_one,
        Real.norm_of_nonneg hc.le] at h
      linarith

/-- **Two profile regions that differ everywhere differ in positive volume.** -/
theorem volume_diff_profile_pos {n : ℕ} {e : EuclideanSpace ℝ (Fin n)} (he : ‖e‖ = 1) {R R' : ℝ → ℝ}
    (hRc : Continuous R) (hpos : ∀ t, 0 < R t) (hRc' : Continuous R') (hpos' : ∀ t, 0 < R' t)
    (hlt : ∀ t, R t < R' t) :
    0 < volume ((WithLp.toLp 2 ⁻¹' profile e R' : Set (Fin n → ℝ)) \ WithLp.toLp 2 ⁻¹' profile e R) := by
  obtain ⟨U, hU, hne, hsub⟩ := exists_open_diff_profile he hRc hpos hRc' hpos' hlt
  set T : (Fin n → ℝ) ≃L[ℝ] EuclideanSpace ℝ (Fin n) := (EuclideanSpace.equiv (Fin n) ℝ).symm with hT
  have hopen : IsOpen (T ⁻¹' U) := hU.preimage T.continuous
  obtain ⟨y, hy⟩ := hne
  have hne' : (T ⁻¹' U).Nonempty := ⟨WithLp.ofLp y, by simpa [hT] using hy⟩
  exact lt_of_lt_of_le (hopen.measure_pos volume hne') (measure_mono fun x hx => hsub hx)

end Volume

/-! ### The two cases and the statement -/

section Assembly

variable {n : ℕ}

/-- A ball satisfies the two-sided angle condition when the prescribed angle vanishes at its radius. -/
theorem twoSidedAngle_ball_angle {ρ : ℝ} (hρ : 0 < ρ) {A : ℝ} (hA : 0 < A) {α : ℝ → ℝ → ℝ}
    (hzero : gaussAngle α A ρ = 0) :
    TwoSidedAngle α (gauss A 1)
      (WithLp.toLp 2 ⁻¹' Metric.ball (0 : EuclideanSpace ℝ (Fin n)) ρ : Set (Fin n → ℝ)) := by
  refine twoSidedAngle_of_radialAngle (radialAngle_ball hρ) (gauss_egrad_radial hA (one_pos : (0 : ℝ) < 1)) ?_
  intro x hx _
  set T : (Fin n → ℝ) ≃L[ℝ] EuclideanSpace ℝ (Fin n) := (EuclideanSpace.equiv (Fin n) ℝ).symm with hT
  have hfr : T x ∈ frontier (Metric.ball (0 : EuclideanSpace ℝ (Fin n)) ρ) := by
    have := T.toHomeomorph.preimage_frontier (Metric.ball (0 : EuclideanSpace ℝ (Fin n)) ρ)
    have hx' : x ∈ T.toHomeomorph ⁻¹' frontier (Metric.ball (0 : EuclideanSpace ℝ (Fin n)) ρ) := by
      rw [this]
      exact hx
    exact hx'
  have hxρ : ‖(WithLp.toLp 2 x : EuclideanSpace ℝ (Fin n))‖ = ρ := by
    rw [frontier_ball (0 : EuclideanSpace ℝ (Fin n)) hρ.ne'] at hfr
    have h : ‖T x‖ = ρ := by simpa using hfr
    exact h
  rw [alpha_gauss_eq hA α x, hxρ, hzero]
  simp

/-- **Case A: the prescribed angle vanishes at two radii.** Two balls serve. -/
theorem two_regions_balls (hn : 1 ≤ n) {A : ℝ} (hA : 0 < A) {α : ℝ → ℝ → ℝ} {ρ₁ ρ₂ : ℝ} (hρ₁ : 0 < ρ₁)
    (hρ : ρ₁ < ρ₂) (h₁ : gaussAngle α A ρ₁ = 0) (h₂ : gaussAngle α A ρ₂ = 0) :
    ∃ Ω Ω' : Set (Fin n → ℝ), IsAdmissible (gauss A 1) 0 Ω ∧ IsAdmissible (gauss A 1) 0 Ω' ∧
      TwoSidedAngle α (gauss A 1) Ω ∧ TwoSidedAngle α (gauss A 1) Ω' ∧ 0 < volume (Ω' \ Ω) :=
  ⟨WithLp.toLp 2 ⁻¹' Metric.ball (0 : EuclideanSpace ℝ (Fin n)) ρ₁,
    WithLp.toLp 2 ⁻¹' Metric.ball (0 : EuclideanSpace ℝ (Fin n)) ρ₂,
    isAdmissible_ball hA one_pos hρ₁, isAdmissible_ball hA one_pos (hρ₁.trans hρ),
    twoSidedAngle_ball_angle hρ₁ hA h₁, twoSidedAngle_ball_angle (hρ₁.trans hρ) hA h₂,
    volume_diff_ball_pos hn hρ₁ hρ⟩

/-- **Case B: the prescribed angle is bounded away from `0` and `π/2` on an interval of radii.** The profile regions
`ψ (τ + T(ϑ))`, for two values of `τ`, serve. -/
theorem two_regions_profile {m : ℕ} (hm : 1 ≤ m) {A : ℝ} (hA : 0 < A) {α : ℝ → ℝ → ℝ}
    (hα : ContinuousOn (fun p : ℝ × ℝ => α p.1 p.2) (Ioi 0 ×ˢ Ioi 0))
    (hrange : ∀ s γ : ℝ, 0 < s → 0 < γ → 0 ≤ α s γ ∧ α s γ ≤ π / 2) {r₁ r₂ c ᾱ : ℝ} (hr₁ : 0 < r₁)
    (hr : r₁ < r₂) (hc : 0 < c) (hᾱ : ᾱ < π / 2)
    (hbd : ∀ r ∈ Icc r₁ r₂, c ≤ gaussAngle α A r ∧ gaussAngle α A r ≤ ᾱ) :
    ∃ Ω Ω' : Set (Fin (m + 1) → ℝ), IsAdmissible (gauss A 1) 0 Ω ∧ IsAdmissible (gauss A 1) 0 Ω' ∧
      TwoSidedAngle α (gauss A 1) Ω ∧ TwoSidedAngle α (gauss A 1) Ω' ∧ 0 < volume (Ω' \ Ω) := by
  set a : ℝ → ℝ := gaussAngle α A with ha_def
  have ha : ∀ r, 0 < r → ContinuousAt a r := fun r hr0 => continuousAt_gaussAngle hA hα hr0
  have hbd0 : ∀ r ∈ Icc r₁ r₂, 0 ≤ a r ∧ a r ≤ ᾱ := fun r hr' => ⟨hc.le.trans (hbd r hr').1, (hbd r hr').2⟩
  set κ : ℝ → ℝ := radialSpeed a r₁ r₂ with hκ_def
  have hκc : Continuous κ := continuous_radialSpeed ha hr₁ hr.le hᾱ hbd0
  have hκb := radialSpeed_bounds (a := a) hr₁ hr.le hc hᾱ hbd
  have hm0 : 0 < r₁ * Real.tan c := mul_pos hr₁ (Real.tan_pos_of_pos_of_lt_pi_div_two hc (by linarith [(hbd r₁ ⟨le_rfl, hr.le⟩).1, (hbd r₁ ⟨le_rfl, hr.le⟩).2]))
  obtain ⟨ψ, hψ0, hψmono, hψ⟩ := exists_flow hκc hm0 (fun u => (hκb u).1) (fun u => (hκb u).2) r₁
  have hψc : Continuous ψ := continuous_iff_continuousAt.2 fun τ => (hψ τ).continuousAt
  -- a positive time at which `ψ` is still below `r₂`
  obtain ⟨ε, hε, hψε⟩ : ∃ ε : ℝ, 0 < ε ∧ ψ ε < r₂ := by
    have h1 : ∀ᶠ s in 𝓝 (0 : ℝ), ψ s < r₂ :=
      hψc.continuousAt.eventually (gt_mem_nhds (by rw [hψ0]; exact hr))
    obtain ⟨s, hs1, hs2⟩ := ((h1.filter_mono nhdsWithin_le_nhds).and
      (self_mem_nhdsWithin : ∀ᶠ s in 𝓝[>] (0 : ℝ), s ∈ Ioi 0)).exists
    exact ⟨s, hs2, hs1⟩
  -- the number of teeth
  obtain ⟨N, hN, hNε⟩ : ∃ N : ℕ, 0 < N ∧ π / N ≤ ε / 2 := by
    refine ⟨⌈2 * π / ε⌉₊ + 1, Nat.succ_pos _, ?_⟩
    have h1 : 2 * π / ε ≤ ((⌈2 * π / ε⌉₊ + 1 : ℕ) : ℝ) := by
      push_cast
      linarith [Nat.le_ceil (2 * π / ε)]
    have hN0 : (0 : ℝ) < ((⌈2 * π / ε⌉₊ + 1 : ℕ) : ℝ) := by positivity
    rw [div_le_iff₀ hN0]
    rw [div_le_iff₀ hε] at h1
    linarith
  -- the data for the profile `ψ (τ + T ϑ)`
  have key : ∀ τ : ℝ, 0 ≤ τ → τ + π / N ≤ ε →
      IsAdmissible (gauss A 1) 0 (WithLp.toLp 2 ⁻¹' profile (EuclideanSpace.single (0 : Fin (m + 1)) (1 : ℝ))
        (varRadius ψ N τ) : Set (Fin (m + 1) → ℝ)) ∧
      TwoSidedAngle α (gauss A 1) (WithLp.toLp 2 ⁻¹' profile (EuclideanSpace.single (0 : Fin (m + 1)) (1 : ℝ))
        (varRadius ψ N τ) : Set (Fin (m + 1) → ℝ)) := by
    intro τ hτ hτε
    have hmem : ∀ ϑ, varRadius ψ N τ ϑ ∈ Icc r₁ r₂ := fun ϑ => by
      have := varRadius_mem hψmono N hτ hτε ϑ
      rw [hψ0] at this
      exact ⟨this.1, (this.2.trans_lt hψε).le⟩
    have hpos : ∀ t, 0 < varRadius ψ N τ t := fun t => lt_of_lt_of_le hr₁ (hmem t).1
    refine profile_region hm hA hα hrange (continuous_varRadius hψc N τ) hpos hN
      (fun ϑ hs => contDiffAt_varRadius hκc hψ hs) (fun ϑ hs => ?_) (fun ϑ => ?_)
    · have hκeq : κ (varRadius ψ N τ ϑ) =
          varRadius ψ N τ ϑ * Real.tan (gaussAngle α A (varRadius ψ N τ ϑ)) := radialSpeed_eq (hmem ϑ)
      rw [varRadius_slope_sq hψ hN hs, hκeq, mul_div_cancel_left₀ _ (hpos ϑ).ne']
    · exact lt_of_le_of_lt (hbd _ (hmem ϑ)).2 hᾱ
  have hN0 : (0 : ℝ) ≤ π / N := div_nonneg Real.pi_pos.le (Nat.cast_nonneg N)
  obtain ⟨hA1, hT1⟩ := key 0 le_rfl (by linarith)
  obtain ⟨hA2, hT2⟩ := key (ε / 2) (by linarith) (by linarith)
  have hmem0 : ∀ ϑ, varRadius ψ N 0 ϑ ∈ Icc r₁ r₂ := fun ϑ => by
    have := varRadius_mem hψmono N le_rfl (by linarith : (0 : ℝ) + π / N ≤ ε) ϑ
    rw [hψ0] at this
    exact ⟨this.1, (this.2.trans_lt hψε).le⟩
  have hmem1 : ∀ ϑ, varRadius ψ N (ε / 2) ϑ ∈ Icc r₁ r₂ := fun ϑ => by
    have := varRadius_mem hψmono N (by linarith : (0 : ℝ) ≤ ε / 2) (by linarith : ε / 2 + π / N ≤ ε) ϑ
    rw [hψ0] at this
    exact ⟨this.1, (this.2.trans_lt hψε).le⟩
  refine ⟨_, _, hA1, hA2, hT1, hT2, ?_⟩
  refine volume_diff_profile_pos (n := m + 1) ?_ (continuous_varRadius hψc N 0)
    (fun t => lt_of_lt_of_le hr₁ (hmem0 t).1) (continuous_varRadius hψc N (ε / 2))
    (fun t => lt_of_lt_of_le hr₁ (hmem1 t).1) (fun t => varRadius_lt hψmono N (by linarith) t)
  rw [PiLp.norm_single]
  simp

/-- **A variable angle still has two atoms for a Gaussian.** Let `α`, a function of the field value and the length of
the gradient, be continuous on the positive quadrant with values in `[0, π/2]`, and below a right angle at one pair of
positive values `(s₀, γ₀)`. In dimension at least two there is a Gaussian `gauss A 1` and two regions, admissible for
its peak, that satisfy the two-sided angle condition of `α` and differ in positive volume. -/
theorem exists_two_regions_of_angle (hn : 2 ≤ n) {α : ℝ → ℝ → ℝ}
    (hα : ContinuousOn (fun p : ℝ × ℝ => α p.1 p.2) (Ioi 0 ×ˢ Ioi 0))
    (hrange : ∀ s γ : ℝ, 0 < s → 0 < γ → 0 ≤ α s γ ∧ α s γ ≤ π / 2) {s₀ γ₀ : ℝ} (hs₀ : 0 < s₀)
    (hγ₀ : 0 < γ₀) (h : α s₀ γ₀ < π / 2) :
    ∃ A : ℝ, 0 < A ∧ ∃ Ω Ω' : Set (Fin n → ℝ), IsAdmissible (gauss A 1) 0 Ω ∧
      IsAdmissible (gauss A 1) 0 Ω' ∧ TwoSidedAngle α (gauss A 1) Ω ∧ TwoSidedAngle α (gauss A 1) Ω' ∧
      0 < volume (Ω' \ Ω) := by
  obtain ⟨m, rfl⟩ : ∃ m, n = m + 1 := ⟨n - 1, by omega⟩
  have hm : 1 ≤ m := by omega
  obtain ⟨A, hA, x, hxn, hxg, hxγ⟩ :=
    gauss_exists_values (n := m + 1) (a := 1) one_pos (by omega) hs₀ hγ₀
  refine ⟨A, hA, ?_⟩
  set a : ℝ → ℝ := gaussAngle α A with ha_def
  have hr₀ : 0 < ‖(WithLp.toLp 2 x : EuclideanSpace ℝ (Fin (m + 1)))‖ := by
    rw [hxn]
    positivity
  have hax : a ‖(WithLp.toLp 2 x : EuclideanSpace ℝ (Fin (m + 1)))‖ = α s₀ γ₀ := by
    have := alpha_gauss_eq hA α x
    rw [hxg, hxγ] at this
    exact this.symm
  rcases angle_dichotomy (a := a) (fun r hr => continuousAt_gaussAngle hA hα hr)
      (fun r hr => gaussAngle_range hA hrange hr) hr₀ (by rw [hax]; exact h) with
    ⟨ρ₁, ρ₂, hρ₁, hρ, h₁, h₂⟩ | ⟨r₁, r₂, c, ᾱ, hr₁, hr, hc, hᾱ, hbd⟩
  · exact two_regions_balls (by omega) hA hρ₁ hρ h₁ h₂
  · exact two_regions_profile hm hA hα hrange hr₁ hr hc hᾱ hbd

end Assembly

end AimProofs.SurfaceLaw
