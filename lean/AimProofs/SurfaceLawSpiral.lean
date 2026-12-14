/- Copyright (C) 2026 Eric Brown -/
import AimProofs.SurfaceLawLevel

/-!
# The surface law, part 3: a constant angle other than a right angle does not determine the atom

For a unit vector `e`, a slope `k ≥ 0` and a scale `r₀ > 0`, the spiral region is
`egg e k r₀ = {x | ‖x‖ < r₀ exp (k ϑ(x))}`, with `ϑ(x)` the angle between `e` and `x`: the inside of the surface of
revolution of a logarithmic spiral. It is the profile region of `R(ϑ) = r₀ exp (k ϑ)`.

In a real Hilbert space with a unit vector orthogonal to the unit axis `e`, for `k > 0` every local defining function
`g` satisfies `⟪gradient g x, x⟫ = cos (arctan k) * (‖gradient g x‖ * ‖x‖)` on the frontier (`radialAngle_egg`); this
gives the angle `arctan k` where the gradient is nonzero. The surface is conical at its two points on the axis, where
every defining function has gradient zero, and every other frontier point is regular (`regularAt_egg`). So for every radially decreasing field (every Gaussian), the region satisfies the two-sided angle
condition with the constant angle `arctan k` (`twoSidedAngle_egg`) and the outward condition with the angle
`π - arctan k` (`outwardAngle_egg`). Two scales `r₀ < r₁` give regions that differ in positive volume. So no constant
angle in `[0, π / 2)` determines the atom of a Gaussian in dimension at least two
(`constant_angle_not_determining`); the angle zero is the level-surface case of `SurfaceLawLevel`.
-/

open MeasureTheory Filter Set InnerProductGeometry
open scoped Topology InnerProductSpace Real

namespace AimProofs.SurfaceLaw

section Egg

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- The spiral region: the inside of the surface of revolution `r = r₀ exp (k ϑ)` about the axis through `e`. -/
noncomputable def egg (e : E) (k r₀ : ℝ) : Set E :=
  profile e (fun t : ℝ => r₀ * Real.exp (k * t))

theorem egg_pos {r₀ : ℝ} (k : ℝ) (hr : 0 < r₀) (t : ℝ) : 0 < r₀ * Real.exp (k * t) :=
  mul_pos hr (Real.exp_pos _)

theorem continuous_egg_radius (k r₀ : ℝ) : Continuous (fun t : ℝ => r₀ * Real.exp (k * t)) := by fun_prop

theorem hasDerivAt_egg_radius (k r₀ t : ℝ) :
    HasDerivAt (fun t : ℝ => r₀ * Real.exp (k * t)) (k * (r₀ * Real.exp (k * t))) t := by
  have h : HasDerivAt (fun t : ℝ => r₀ * Real.exp (k * t)) (r₀ * (Real.exp (k * t) * (k * 1))) t :=
    (((hasDerivAt_id' t).const_mul k).exp).const_mul r₀
  convert h using 1
  ring

theorem deriv_egg_radius (k r₀ t : ℝ) : deriv (fun t : ℝ => r₀ * Real.exp (k * t)) t = k * (r₀ * Real.exp (k * t)) :=
  (hasDerivAt_egg_radius k r₀ t).deriv

theorem contDiff_egg_radius (k r₀ : ℝ) : ContDiff ℝ 1 (fun t : ℝ => r₀ * Real.exp (k * t)) := by
  have : ContDiff ℝ 1 (fun t : ℝ => Real.exp (k * t)) := Real.contDiff_exp.comp (contDiff_const.mul contDiff_id)
  exact contDiff_const.mul this

theorem zero_mem_egg (e : E) (k : ℝ) {r₀ : ℝ} (hr : 0 < r₀) : (0 : E) ∈ egg e k r₀ :=
  zero_mem_profile e (egg_pos k hr)

/-- **The spiral region is open.** -/
theorem isOpen_egg {e : E} (he : e ≠ 0) (k : ℝ) {r₀ : ℝ} (hr : 0 < r₀) : IsOpen (egg e k r₀) :=
  isOpen_profile he (continuous_egg_radius k r₀) (egg_pos k hr)

/-- **The spiral region is regular open.** -/
theorem interior_closure_egg {e : E} (he : e ≠ 0) (k : ℝ) {r₀ : ℝ} (hr : 0 < r₀) :
    interior (closure (egg e k r₀)) = egg e k r₀ :=
  interior_closure_profile he (continuous_egg_radius k r₀) (egg_pos k hr)

/-- **The frontier of the spiral region.** -/
theorem frontier_egg {e : E} (he : e ≠ 0) (k : ℝ) {r₀ : ℝ} (hr : 0 < r₀) :
    frontier (egg e k r₀) = {x : E | x ≠ 0 ∧ ‖x‖ = r₀ * Real.exp (k * angle e x)} :=
  frontier_profile he (continuous_egg_radius k r₀) (egg_pos k hr)

/-- For `k ≥ 0` the spiral region is bounded. -/
theorem egg_subset_ball (e : E) {k r₀ : ℝ} (hk : 0 ≤ k) (hr : 0 < r₀) :
    egg e k r₀ ⊆ Metric.ball (0 : E) (r₀ * Real.exp (k * π) + 1) := by
  intro x hx
  have h2 : Real.exp (k * angle e x) ≤ Real.exp (k * π) :=
    Real.exp_le_exp.2 (mul_le_mul_of_nonneg_left (angle_le_pi e x) hk)
  have : ‖x‖ < r₀ * Real.exp (k * π) + 1 :=
    lt_of_lt_of_le hx (le_trans (mul_le_mul_of_nonneg_left h2 hr.le) (le_add_of_nonneg_right zero_le_one))
  simpa using this

/-- Spiral regions of larger scale contain those of smaller scale. -/
theorem egg_mono (e : E) (k : ℝ) {r₀ r₁ : ℝ} (h : r₀ ≤ r₁) : egg e k r₀ ⊆ egg e k r₁ := by
  intro x hx
  exact lt_of_lt_of_le hx (mul_le_mul_of_nonneg_right h (Real.exp_pos _).le)

/-- The shell between two spiral regions of different scale contains a nonempty open set. -/
theorem egg_diff_open {e : E} (he : ‖e‖ = 1) (k : ℝ) {r₀ r₁ : ℝ} (h0 : 0 < r₀) (h : r₀ < r₁) :
    ∃ U : Set E, IsOpen U ∧ U.Nonempty ∧ U ⊆ egg e k r₁ \ egg e k r₀ := by
  have he0 : e ≠ 0 := by
    intro h'
    rw [h', norm_zero] at he
    exact zero_ne_one he
  refine ⟨{x | x ≠ 0 ∧ r₀ * Real.exp (k * angle e x) < ‖x‖ ∧ ‖x‖ < r₁ * Real.exp (k * angle e x)}, ?_, ?_, ?_⟩
  · rw [isOpen_iff_mem_nhds]
    rintro x ⟨hx0, hx1, hx2⟩
    have hc : ∀ r : ℝ, ContinuousAt (fun y : E => r * Real.exp (k * angle e y) - ‖y‖) x := by
      intro r
      have h1 := continuousAt_profile_radius he0 (continuous_egg_radius k r) hx0
      exact h1.sub continuous_norm.continuousAt
    have e1 := (hc r₀).eventually (gt_mem_nhds (sub_neg.2 hx1))
    have e2 := (hc r₁).eventually (lt_mem_nhds (sub_pos.2 hx2))
    filter_upwards [e1, e2, isOpen_ne.mem_nhds hx0] with y h1 h2 h3
    exact ⟨h3, sub_neg.1 h1, sub_pos.1 h2⟩
  · have hc : 0 < (r₀ + r₁) / 2 := by linarith
    refine ⟨((r₀ + r₁) / 2) • e, smul_ne_zero hc.ne' he0, ?_, ?_⟩
    · rw [angle_smul_right_of_pos _ _ hc, angle_self he0, mul_zero, Real.exp_zero, mul_one, norm_smul, he, mul_one,
        Real.norm_of_nonneg hc.le]
      linarith
    · rw [angle_smul_right_of_pos _ _ hc, angle_self he0, mul_zero, Real.exp_zero, mul_one, norm_smul, he, mul_one,
        Real.norm_of_nonneg hc.le]
      linarith
  · intro x hx
    exact ⟨hx.2.2, fun hx' => lt_asymm hx.2.1 hx'⟩

end Egg

section EggCompleteSpace

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [CompleteSpace E]

/-- **The spiral region satisfies the constant radial-angle identity.** For `k > 0`, at every frontier point `x`,
every local defining function `g` satisfies `⟪gradient g x, x⟫ = cos (arctan k) * (‖gradient g x‖ * ‖x‖)`. This gives
the angle `arctan k` where the gradient is nonzero. At the two poles every defining function has gradient zero. A unit
vector orthogonal to the unit axis is assumed. -/
theorem radialAngle_egg {e : E} (he : ‖e‖ = 1) (hv : ∃ v : E, ‖v‖ = 1 ∧ ⟪e, v⟫_ℝ = 0) {k r₀ : ℝ} (hk : 0 < k)
    (hr : 0 < r₀) : RadialAngle (egg e k r₀) (fun _ => Real.arctan k) := by
  have h := radialAngle_profile he hv (contDiff_egg_radius k r₀) (egg_pos k hr)
    (by rw [deriv_egg_radius]; simp [hk.ne', hr.ne'])
    (by rw [deriv_egg_radius]; exact mul_ne_zero hk.ne' (egg_pos k hr π).ne')
  have hθ : (fun x : E => Real.arctan (deriv (fun t : ℝ => r₀ * Real.exp (k * t)) (angle e x) /
      (r₀ * Real.exp (k * angle e x)))) = fun _ => Real.arctan k := by
    funext x
    rw [deriv_egg_radius, mul_div_assoc, div_self (egg_pos k hr _).ne', mul_one]
  rw [hθ] at h
  exact h

/-- **Every frontier point of the spiral region other than its two points on the axis is regular.** -/
theorem regularAt_egg {e x : E} (he : ‖e‖ = 1) {k r₀ : ℝ} (hr : 0 < r₀) (hx : x ∈ frontier (egg e k r₀))
    (hsin : Real.sin (angle e x) ≠ 0) : RegularAt (egg e k r₀) x := by
  have he0 : e ≠ 0 := by
    intro h'
    rw [h', norm_zero] at he
    exact zero_ne_one he
  rw [frontier_egg he0 k hr] at hx
  exact regularAt_profile he (egg_pos k hr) hx.2 hx.1 hsin (contDiff_egg_radius k r₀).contDiffAt

end EggCompleteSpace

section Coordinate

variable {n : ℕ}

/-- **The spiral region satisfies the two-sided angle condition with the constant angle `arctan k`** for every
radially decreasing field, in particular every Gaussian. -/
theorem twoSidedAngle_egg {e : EuclideanSpace ℝ (Fin n)} (he : ‖e‖ = 1)
    (hv : ∃ v : EuclideanSpace ℝ (Fin n), ‖v‖ = 1 ∧ ⟪e, v⟫_ℝ = 0) {k r₀ : ℝ} (hk : 0 < k) (hr : 0 < r₀)
    {f : (Fin n → ℝ) → ℝ}
    (hf : ∀ x, ∃ c : ℝ, c < 0 ∧ egrad f x = c • (WithLp.toLp 2 x : EuclideanSpace ℝ (Fin n))) :
    TwoSidedAngle (fun _ _ => Real.arctan k) f (WithLp.toLp 2 ⁻¹' egg e k r₀ : Set (Fin n → ℝ)) :=
  twoSidedAngle_of_radialAngle (radialAngle_egg he hv hk hr) hf fun _ _ _ => by
    rw [abs_of_pos (Real.cos_arctan_pos k)]

/-- **The spiral region satisfies the outward angle condition with the constant angle `π - arctan k`** for every
radially decreasing field: the gradient of the field makes an obtuse angle with the outward normal (it points into the
region). -/
theorem outwardAngle_egg {e : EuclideanSpace ℝ (Fin n)} (he : ‖e‖ = 1)
    (hv : ∃ v : EuclideanSpace ℝ (Fin n), ‖v‖ = 1 ∧ ⟪e, v⟫_ℝ = 0) {k r₀ : ℝ} (hk : 0 < k) (hr : 0 < r₀)
    {f : (Fin n → ℝ) → ℝ}
    (hf : ∀ x, ∃ c : ℝ, c < 0 ∧ egrad f x = c • (WithLp.toLp 2 x : EuclideanSpace ℝ (Fin n))) :
    OutwardAngle (fun _ _ => π - Real.arctan k) f (WithLp.toLp 2 ⁻¹' egg e k r₀ : Set (Fin n → ℝ)) :=
  outwardAngle_of_radialAngle (radialAngle_egg he hv hk hr) hf fun _ _ _ => by
    rw [Real.cos_pi_sub]

/-- **The spiral region, pulled back to coordinate space, is admissible for the peak of a Gaussian.** The proof shows
that its frontier is regular off two points on the axis (`regularAt_egg`, `frontier_profile_axis`), so that the singular
frontier has zero `(n - 1)`-dimensional Hausdorff measure. -/
theorem isAdmissible_egg (hn : 2 ≤ n) {e : EuclideanSpace ℝ (Fin n)} (he : ‖e‖ = 1) {A a k r₀ : ℝ}
    (hA : 0 < A) (ha : 0 < a) (hr : 0 < r₀) :
    IsAdmissible (gauss A a) 0 (WithLp.toLp 2 ⁻¹' egg e k r₀ : Set (Fin n → ℝ)) := by
  have he0 : e ≠ 0 := by
    intro h'
    rw [h', norm_zero] at he
    exact zero_ne_one he
  set T : (Fin n → ℝ) ≃L[ℝ] EuclideanSpace ℝ (Fin n) := (EuclideanSpace.equiv (Fin n) ℝ).symm with hT
  refine isAdmissible_preimage_toLp (interior_closure_egg he0 k hr) (zero_mem_egg e k hr)
    (fun b hb _ => by simpa [gauss_peaks hA ha] using hb) ?_
  have hsub : SingularSet (WithLp.toLp 2 ⁻¹' egg e k r₀ : Set (Fin n → ℝ)) ⊆
      {T.symm ((r₀ * Real.exp (k * 0)) • e), T.symm ((-(r₀ * Real.exp (k * π))) • e)} := by
    intro x hx
    obtain ⟨hxfr, hxreg⟩ := hx
    have hfr : T x ∈ frontier (egg e k r₀) := by
      have := T.toHomeomorph.preimage_frontier (egg e k r₀)
      have hx' : x ∈ T.toHomeomorph ⁻¹' frontier (egg e k r₀) := by
        rw [this]
        exact hxfr
      exact hx'
    by_cases hsin : Real.sin (angle e (T x)) = 0
    · rcases frontier_profile_axis he (continuous_egg_radius k r₀) (egg_pos k hr) hfr hsin with h | h
      · left
        rw [← h]
        exact (T.symm_apply_apply x).symm
      · right
        rw [mem_singleton_iff, ← h]
        exact (T.symm_apply_apply x).symm
    · exact absurd ((regularAt_preimage_equiv T).2 (regularAt_egg he hr hfr hsin)) hxreg
  have hd : (0 : ℝ) < (n : ℝ) - 1 := by
    have : (2 : ℝ) ≤ n := by exact_mod_cast hn
    linarith
  have := Measure.nullSingletonClass_hausdorff (Fin n → ℝ) hd
  exact measure_mono_null hsub ((Set.toFinite _).countable.measure_zero _)

/-- Spiral regions of different scale differ in positive volume. -/
theorem volume_diff_egg_pos {e : EuclideanSpace ℝ (Fin n)} (he : ‖e‖ = 1) {k r₀ r₁ : ℝ}
    (h₀ : 0 < r₀) (h : r₀ < r₁) :
    0 < volume (WithLp.toLp 2 ⁻¹' egg e k r₁ \ WithLp.toLp 2 ⁻¹' egg e k r₀ : Set (Fin n → ℝ)) := by
  set T : (Fin n → ℝ) ≃L[ℝ] EuclideanSpace ℝ (Fin n) := (EuclideanSpace.equiv (Fin n) ℝ).symm with hT
  obtain ⟨U, hUo, ⟨y, hy⟩, hUs⟩ := egg_diff_open he k h₀ h
  have hU : IsOpen (T ⁻¹' U) := hUo.preimage T.continuous
  have hne : (T ⁻¹' U).Nonempty := ⟨T.symm y, by simpa using hy⟩
  have hsub : T ⁻¹' U ⊆ WithLp.toLp 2 ⁻¹' egg e k r₁ \ WithLp.toLp 2 ⁻¹' egg e k r₀ :=
    fun x hx => hUs hx
  exact lt_of_lt_of_le (hU.measure_pos volume hne) (measure_mono hsub)

/-- **A constant angle other than a right angle does not determine the atom.** For every Gaussian and every angle
`α₀` in `[0, π / 2)`, in dimension at least two, there are two bounded admissible regions for its peak that satisfy
the two-sided angle condition with the constant angle `α₀` and differ in positive volume. The proof takes balls for the
angle zero and, for a positive angle, the spirals `‖x‖ < r₀ exp (tan α₀ ϑ)`. -/
theorem constant_angle_not_determining (hn : 2 ≤ n) {A a α₀ : ℝ} (hA : 0 < A) (ha : 0 < a) (h0 : 0 ≤ α₀)
    (h1 : α₀ < π / 2) :
    ∃ Ω Ω' : Set (Fin n → ℝ), IsAdmissible (gauss A a) 0 Ω ∧ IsAdmissible (gauss A a) 0 Ω' ∧
      Bornology.IsBounded Ω ∧ Bornology.IsBounded Ω' ∧
      TwoSidedAngle (fun _ _ => α₀) (gauss A a) Ω ∧ TwoSidedAngle (fun _ _ => α₀) (gauss A a) Ω' ∧
      0 < volume (Ω' \ Ω) := by
  rcases h0.lt_or_eq with hpos | hzero
  · set e : EuclideanSpace ℝ (Fin n) := EuclideanSpace.single ⟨0, by omega⟩ 1 with he_def
    set v : EuclideanSpace ℝ (Fin n) := EuclideanSpace.single ⟨1, by omega⟩ 1 with hv_def
    have he : ‖e‖ = 1 := by rw [he_def, PiLp.norm_single, norm_one]
    have hv : ‖v‖ = 1 := by rw [hv_def, PiLp.norm_single, norm_one]
    have hev : ⟪e, v⟫_ℝ = 0 := by
      rw [he_def, EuclideanSpace.inner_single_left]
      simp [hv_def, Fin.ext_iff]
    have hk : 0 < Real.tan α₀ := Real.tan_pos_of_pos_of_lt_pi_div_two hpos h1
    have hat : Real.arctan (Real.tan α₀) = α₀ := Real.arctan_tan (by linarith [Real.pi_pos]) h1
    have hT : ∀ r₀ : ℝ, 0 < r₀ →
        TwoSidedAngle (fun _ _ => α₀) (gauss A a) (WithLp.toLp 2 ⁻¹' egg e (Real.tan α₀) r₀ : Set (Fin n → ℝ)) := by
      intro r₀ hr
      have := twoSidedAngle_egg he ⟨v, hv, hev⟩ hk hr (gauss_egrad_radial hA ha)
      rwa [hat] at this
    have hB : ∀ r₀ : ℝ, 0 < r₀ →
        Bornology.IsBounded (WithLp.toLp 2 ⁻¹' egg e (Real.tan α₀) r₀ : Set (Fin n → ℝ)) := by
      intro r₀ hr
      exact (isBounded_ball_preimage (n := n) (ρ := r₀ * Real.exp (Real.tan α₀ * π) + 1)).subset
        (Set.preimage_mono (egg_subset_ball e hk.le hr))
    exact ⟨WithLp.toLp 2 ⁻¹' egg e (Real.tan α₀) 1, WithLp.toLp 2 ⁻¹' egg e (Real.tan α₀) 2,
      isAdmissible_egg hn he hA ha one_pos, isAdmissible_egg hn he hA ha two_pos, hB 1 one_pos, hB 2 two_pos,
      hT 1 one_pos, hT 2 two_pos, volume_diff_egg_pos he one_pos one_lt_two⟩
  · subst hzero
    exact level_surface_not_determining hA ha (by omega)

end Coordinate

end AimProofs.SurfaceLaw
