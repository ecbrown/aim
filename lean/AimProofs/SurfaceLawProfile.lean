/- Copyright (C) 2026 Eric Brown -/
import Mathlib.Analysis.InnerProductSpace.Calculus
import Mathlib.Analysis.InnerProductSpace.Rayleigh
import Mathlib.Analysis.Calculus.Gradient.Basic
import Mathlib.Geometry.Euclidean.Angle.Unoriented.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.InverseDeriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Arctan
import Mathlib.Analysis.SpecialFunctions.Sqrt
import AimProofs.SurfaceLawRegion

/-!
# The surface law, part 3: regions bounded by a surface of revolution `r = R(ϑ)`

Fix a unit vector `e` and let `ϑ(x) = angle e x ∈ [0, π]` be the angle between `e` and `x`. For a positive continuous
profile `R`, the region `profile e R = {x | ‖x‖ < R (ϑ x)}` is the inside of the surface of revolution `r = R(ϑ)` about
the axis `ℝ e`. The spiral regions and the balls of the rigidity statement are the profiles `R(ϑ) = r₀ exp (k ϑ)` and
`R(ϑ) = ρ`. This module collects what holds for every profile.

* The region is open, contains the origin and is regular open (`interior (closure Ω) = Ω`); its frontier is
  `{x ≠ 0 | ‖x‖ = R (ϑ x)}`.
* Off the axis the angle `ϑ` is smooth with gradient orthogonal to `x` and of length `1/‖x‖`.
* In a complete real inner product space, a nonzero off-axis point satisfying `‖x‖ = R (angle e x)`, where `R` is
  continuously differentiable at its polar angle, is a regular boundary point, with defining function
  `‖y‖² - R(ϑ y)²`. Every local defining function satisfies the radial inner-product identity; when its gradient is
  nonzero, its angle with the radial direction has tangent `|R'|/R`.
* If an orthogonal unit direction exists, then at a pole of the surface on the axis, where `R` has a nonzero one-sided
  derivative, every local defining function has derivative zero (the boundary is conical there).
-/

open InnerProductGeometry InnerProductSpace Filter Set
open scoped Topology Real

namespace AimProofs.SurfaceLaw

section Angle

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- The derivative of the norm at a nonzero point. -/
theorem hasFDerivAt_norm_ne {x : E} (hx : x ≠ 0) :
    HasFDerivAt (fun y : E => ‖y‖) (‖x‖⁻¹ • innerSL ℝ x) x := by
  have hn : 0 < ‖x‖ := norm_pos_iff.2 hx
  have h1 : HasFDerivAt (fun y : E => ‖y‖ ^ 2) (2 • innerSL ℝ x) x :=
    (hasStrictFDerivAt_norm_sq x).hasFDerivAt
  have h2 := h1.sqrt (by positivity)
  have e1 : (fun y : E => √(‖y‖ ^ 2)) = fun y => ‖y‖ := by
    funext y
    exact Real.sqrt_sq (norm_nonneg y)
  rw [e1, Real.sqrt_sq hn.le] at h2
  convert h2 using 1
  ext v
  simp only [smul_apply, innerSL_apply_apply, smul_eq_mul, nsmul_eq_mul]
  push_cast
  field_simp

/-- The angle with a unit vector `e` is differentiable off the axis; this is its derivative. -/
theorem hasFDerivAt_angle {e x : E} (he : ‖e‖ = 1) (hx : x ≠ 0) (hs : Real.sin (angle e x) ≠ 0) :
    HasFDerivAt (fun y : E => angle e y)
      ((-(Real.sin (angle e x) * ‖x‖)⁻¹) •
        (innerSL ℝ e - (Real.cos (angle e x) / ‖x‖) • innerSL ℝ x)) x := by
  have hn : 0 < ‖x‖ := norm_pos_iff.2 hx
  set ϑ := angle e x with hϑ
  have hcos : Real.cos ϑ * ‖x‖ = ⟪e, x⟫_ℝ := by
    have := cos_angle_mul_norm_mul_norm e x
    rw [he, one_mul] at this
    exact this
  have hsin_pos : 0 < Real.sin ϑ := lt_of_le_of_ne (sin_angle_nonneg e x) (Ne.symm hs)
  have hN : HasFDerivAt (fun y : E => ⟪e, y⟫_ℝ) (innerSL ℝ e) x := (innerSL ℝ e).hasFDerivAt
  have hD : HasFDerivAt (fun y : E => ‖y‖⁻¹) ((-(‖x‖ ^ 2)⁻¹) • (‖x‖⁻¹ • innerSL ℝ x)) x :=
    (hasDerivAt_inv hn.ne').comp_hasFDerivAt x (hasFDerivAt_norm_ne hx)
  have hu := hN.mul hD
  have hcosne1 : Real.cos ϑ ≠ 1 := by
    intro h
    have : Real.sin ϑ ^ 2 = 0 := by nlinarith [Real.sin_sq_add_cos_sq ϑ]
    exact hs (pow_eq_zero_iff two_ne_zero |>.1 this)
  have hcosne2 : Real.cos ϑ ≠ -1 := by
    intro h
    have : Real.sin ϑ ^ 2 = 0 := by nlinarith [Real.sin_sq_add_cos_sq ϑ]
    exact hs (pow_eq_zero_iff two_ne_zero |>.1 this)
  have hux : ⟪e, x⟫_ℝ * ‖x‖⁻¹ = Real.cos ϑ := by
    rw [← hcos]
    field_simp
  have harc := (Real.hasDerivAt_arccos (x := ⟪e, x⟫_ℝ * ‖x‖⁻¹) (by rw [hux]; exact hcosne2)
    (by rw [hux]; exact hcosne1)).comp_hasFDerivAt x hu
  have hfun : (fun y : E => angle e y) = Real.arccos ∘ fun y : E => ⟪e, y⟫_ℝ * ‖y‖⁻¹ := by
    funext y
    simp [angle, he, div_eq_mul_inv]
  rw [hfun]
  convert harc using 1
  have hsq : √(1 - (⟪e, x⟫_ℝ * ‖x‖⁻¹) ^ 2) = Real.sin ϑ := by
    have : 1 - Real.cos ϑ ^ 2 = Real.sin ϑ ^ 2 := by linarith [Real.sin_sq_add_cos_sq ϑ]
    rw [hux, this, Real.sqrt_sq hsin_pos.le]
  rw [hsq, ← hcos]
  ext v
  simp only [smul_apply, add_apply, sub_apply,
    innerSL_apply_apply, smul_eq_mul]
  field_simp
  ring

/-- The angle with a unit vector `e` is smooth off the axis. -/
theorem contDiffAt_angle {e x : E} (he : ‖e‖ = 1) (hx : x ≠ 0) (hs : Real.sin (angle e x) ≠ 0)
    {m : WithTop ℕ∞} : ContDiffAt ℝ m (fun y : E => angle e y) x := by
  have hn : ‖x‖ ≠ 0 := norm_ne_zero_iff.2 hx
  set ϑ := angle e x with hϑ
  have hcos : Real.cos ϑ * ‖x‖ = ⟪e, x⟫_ℝ := by
    have := cos_angle_mul_norm_mul_norm e x
    rw [he, one_mul] at this
    exact this
  have hux : ⟪e, x⟫_ℝ * ‖x‖⁻¹ = Real.cos ϑ := by
    rw [← hcos]
    field_simp
  have hcosne1 : Real.cos ϑ ≠ 1 := by
    intro h
    have : Real.sin ϑ ^ 2 = 0 := by nlinarith [Real.sin_sq_add_cos_sq ϑ]
    exact hs (pow_eq_zero_iff two_ne_zero |>.1 this)
  have hcosne2 : Real.cos ϑ ≠ -1 := by
    intro h
    have : Real.sin ϑ ^ 2 = 0 := by nlinarith [Real.sin_sq_add_cos_sq ϑ]
    exact hs (pow_eq_zero_iff two_ne_zero |>.1 this)
  have hu : ContDiffAt ℝ m (fun y : E => ⟪e, y⟫_ℝ * ‖y‖⁻¹) x :=
    (innerSL ℝ e).contDiff.contDiffAt.mul ((contDiffAt_norm ℝ hx).inv hn)
  have harc := (Real.contDiffAt_arccos (x := ⟪e, x⟫_ℝ * ‖x‖⁻¹) (by rw [hux]; exact hcosne2)
    (by rw [hux]; exact hcosne1) (n := m)).comp x hu
  have hfun : (fun y : E => angle e y) = Real.arccos ∘ fun y : E => ⟪e, y⟫_ℝ * ‖y‖⁻¹ := by
    funext y
    simp [angle, he, div_eq_mul_inv]
  rw [hfun]
  exact harc

end Angle

section Gradient

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [CompleteSpace E]

/-- The gradient of the angle with a unit vector `e` off the axis. -/
theorem hasGradientAt_angle {e x : E} (he : ‖e‖ = 1) (hx : x ≠ 0) (hs : Real.sin (angle e x) ≠ 0) :
    HasGradientAt (fun y : E => angle e y)
      ((-(Real.sin (angle e x) * ‖x‖)⁻¹) • (e - (Real.cos (angle e x) / ‖x‖) • x)) x := by
  rw [hasGradientAt_iff_hasFDerivAt]
  convert hasFDerivAt_angle he hx hs using 1
  ext v
  simp only [toDual_apply_apply, smul_apply, sub_apply,
    innerSL_apply_apply, smul_eq_mul, real_inner_smul_left, inner_sub_left]

/-- The gradient of the angle is orthogonal to the radial direction: the angle does not change along a ray. -/
theorem inner_gradient_angle_self {e x : E} (he : ‖e‖ = 1) (hx : x ≠ 0) (hs : Real.sin (angle e x) ≠ 0) :
    ⟪gradient (fun y : E => angle e y) x, x⟫_ℝ = 0 := by
  have hn : ‖x‖ ≠ 0 := norm_ne_zero_iff.2 hx
  have hcos : Real.cos (angle e x) * ‖x‖ = ⟪e, x⟫_ℝ := by
    have := cos_angle_mul_norm_mul_norm e x
    rw [he, one_mul] at this
    exact this
  rw [(hasGradientAt_angle he hx hs).gradient, real_inner_smul_left, inner_sub_left, real_inner_smul_left,
    real_inner_self_eq_norm_sq, ← hcos]
  field_simp
  ring

/-- The gradient of the angle has length `1 / ‖x‖`. -/
theorem norm_gradient_angle {e x : E} (he : ‖e‖ = 1) (hx : x ≠ 0) (hs : Real.sin (angle e x) ≠ 0) :
    ‖gradient (fun y : E => angle e y) x‖ = ‖x‖⁻¹ := by
  have hn : 0 < ‖x‖ := norm_pos_iff.2 hx
  set ϑ := angle e x with hϑ
  have hsin_pos : 0 < Real.sin ϑ := lt_of_le_of_ne (sin_angle_nonneg e x) (Ne.symm hs)
  have hcos : Real.cos ϑ * ‖x‖ = ⟪e, x⟫_ℝ := by
    have := cos_angle_mul_norm_mul_norm e x
    rw [he, one_mul] at this
    exact this
  have hw : ‖e - (Real.cos ϑ / ‖x‖) • x‖ = Real.sin ϑ := by
    have h2 : ‖e - (Real.cos ϑ / ‖x‖) • x‖ ^ 2 = Real.sin ϑ ^ 2 := by
      rw [norm_sub_sq_real, norm_smul, real_inner_smul_right, he, ← hcos]
      rw [Real.norm_eq_abs, mul_pow, sq_abs, div_pow]
      field_simp
      nlinarith [Real.sin_sq_add_cos_sq ϑ]
    exact (pow_left_inj₀ (norm_nonneg _) hsin_pos.le two_ne_zero).1 h2
  rw [(hasGradientAt_angle he hx hs).gradient, norm_smul, hw, Real.norm_eq_abs, abs_neg,
    abs_of_pos (inv_pos.2 (mul_pos hsin_pos hn))]
  field_simp

end Gradient

section Region

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- The region inside the surface of revolution `r = R ϑ` about the axis through `e`, where `ϑ` is the angle between
`e` and the point. (Mathlib's angle with the zero vector is a right angle, so the origin lies in the region whenever
`R (π / 2) > 0`.) -/
def profile (e : E) (R : ℝ → ℝ) : Set E :=
  {x | ‖x‖ < R (angle e x)}

theorem zero_mem_profile (e : E) {R : ℝ → ℝ} (hpos : ∀ t, 0 < R t) : (0 : E) ∈ profile e R := by
  change ‖(0 : E)‖ < R (angle e 0)
  rw [norm_zero]
  exact hpos _

/-- The composite `y ↦ R (angle e y)` is continuous away from the origin. -/
theorem continuousAt_profile_radius {e : E} (he : e ≠ 0) {R : ℝ → ℝ} (hR : Continuous R) {x : E}
    (hx : x ≠ 0) : ContinuousAt (fun y : E => R (angle e y)) x := by
  have ha : ContinuousAt (fun y : E => angle e y) x :=
    (continuousAt_angle (x := (e, x)) he hx).comp
      (by fun_prop : Continuous fun y : E => (e, y)).continuousAt
  exact hR.continuousAt.comp ha

/-- A positive continuous profile has a positive lower bound over the angles in `[0, π]`. -/
theorem exists_pos_le_profile {R : ℝ → ℝ} (hR : Continuous R) (hpos : ∀ t, 0 < R t) :
    ∃ m : ℝ, 0 < m ∧ ∀ t ∈ Icc (0 : ℝ) π, m ≤ R t := by
  obtain ⟨t₀, -, hmin⟩ := isCompact_Icc.exists_isMinOn (nonempty_Icc.2 Real.pi_pos.le) hR.continuousOn
  exact ⟨R t₀, hpos t₀, fun t ht => hmin ht⟩

/-- **The region is open.** -/
theorem isOpen_profile {e : E} (he : e ≠ 0) {R : ℝ → ℝ} (hR : Continuous R) (hpos : ∀ t, 0 < R t) :
    IsOpen (profile e R) := by
  rw [isOpen_iff_mem_nhds]
  intro x hx
  by_cases hx0 : x = 0
  · subst hx0
    obtain ⟨m, hm, hmle⟩ := exists_pos_le_profile hR hpos
    refine Filter.mem_of_superset (Metric.ball_mem_nhds 0 hm) fun y hy => ?_
    rw [Metric.mem_ball, dist_zero_right] at hy
    exact lt_of_lt_of_le hy (hmle _ ⟨angle_nonneg e y, angle_le_pi e y⟩)
  · have hc : ContinuousAt (fun y : E => R (angle e y) - ‖y‖) x :=
      (continuousAt_profile_radius he hR hx0).sub continuous_norm.continuousAt
    have hpos' : 0 < R (angle e x) - ‖x‖ := sub_pos.2 hx
    filter_upwards [hc.eventually (lt_mem_nhds hpos')] with y hy
    exact sub_pos.1 hy

/-- The origin together with the points satisfying `‖y‖ ≤ R (angle e y)` form a closed set, when `e ≠ 0` and `R` is
continuous. -/
theorem isClosed_profile_hull {e : E} (he : e ≠ 0) {R : ℝ → ℝ} (hR : Continuous R) :
    IsClosed {y : E | y = 0 ∨ ‖y‖ ≤ R (angle e y)} := by
  rw [← isOpen_compl_iff, isOpen_iff_mem_nhds]
  intro x hx
  simp only [mem_compl_iff, mem_ofPred_eq, not_or, not_le] at hx
  obtain ⟨hx0, hx1⟩ := hx
  have hc : ContinuousAt (fun y : E => R (angle e y) - ‖y‖) x :=
    (continuousAt_profile_radius he hR hx0).sub continuous_norm.continuousAt
  filter_upwards [hc.eventually (gt_mem_nhds (sub_neg.2 hx1)), isOpen_ne.mem_nhds hx0] with y hy hy0
  simp only [mem_compl_iff, mem_ofPred_eq, not_or, not_le]
  exact ⟨hy0, sub_neg.1 hy⟩

theorem closure_profile_subset {e : E} (he : e ≠ 0) {R : ℝ → ℝ} (hR : Continuous R) :
    closure (profile e R) ⊆ {y : E | y = 0 ∨ ‖y‖ ≤ R (angle e y)} :=
  closure_minimal (fun _ hy => Or.inr (le_of_lt hy)) (isClosed_profile_hull he hR)

/-- **The frontier of the region** is the surface `‖x‖ = R (ϑ x)`, without the origin. -/
theorem frontier_profile {e : E} (he : e ≠ 0) {R : ℝ → ℝ} (hR : Continuous R) (hpos : ∀ t, 0 < R t) :
    frontier (profile e R) = {x : E | x ≠ 0 ∧ ‖x‖ = R (angle e x)} := by
  rw [(isOpen_profile he hR hpos).frontier_eq]
  ext x
  constructor
  · rintro ⟨hcl, hnot⟩
    have hx0 : x ≠ 0 := fun h => hnot (h ▸ zero_mem_profile e hpos)
    rcases closure_profile_subset he hR hcl with h | h
    · exact absurd h hx0
    · exact ⟨hx0, le_antisymm h (not_lt.1 hnot)⟩
  · rintro ⟨hx0, hxeq⟩
    refine ⟨?_, fun h => (show ‖x‖ < R (angle e x) from h).ne hxeq⟩
    have hlim : Tendsto (fun l : ℝ => l • x) (𝓝[<] (1 : ℝ)) (𝓝 x) := by
      have h0 : Tendsto (fun l : ℝ => l • x) (𝓝 (1 : ℝ)) (𝓝 ((1 : ℝ) • x)) :=
        (continuous_id.smul continuous_const).continuousAt.tendsto
      simpa using h0.mono_left nhdsWithin_le_nhds
    refine mem_closure_of_tendsto hlim ?_
    filter_upwards [Ioo_mem_nhdsLT (show (0 : ℝ) < 1 by norm_num)] with l hl
    change ‖l • x‖ < R (angle e (l • x))
    rw [angle_smul_right_of_pos _ _ hl.1, norm_smul, Real.norm_of_nonneg hl.1.le, ← hxeq]
    exact (mul_lt_iff_lt_one_left (norm_pos_iff.2 hx0)).2 hl.2

/-- **The region is regular open**: it is the interior of its closure. -/
theorem interior_closure_profile {e : E} (he : e ≠ 0) {R : ℝ → ℝ} (hR : Continuous R) (hpos : ∀ t, 0 < R t) :
    interior (closure (profile e R)) = profile e R := by
  have hopen := isOpen_profile he hR hpos
  apply le_antisymm
  · intro y hy
    by_contra hnot
    have hyfr : y ∈ frontier (profile e R) := by
      rw [hopen.frontier_eq]
      exact ⟨interior_subset hy, hnot⟩
    rw [frontier_profile he hR hpos] at hyfr
    obtain ⟨hy0, hyeq⟩ := hyfr
    have hlim : Tendsto (fun l : ℝ => l • y) (𝓝[>] (1 : ℝ)) (𝓝 y) := by
      have h0 : Tendsto (fun l : ℝ => l • y) (𝓝 (1 : ℝ)) (𝓝 ((1 : ℝ) • y)) :=
        (continuous_id.smul continuous_const).continuousAt.tendsto
      simpa using h0.mono_left nhdsWithin_le_nhds
    have hmem : closure (profile e R) ∈ 𝓝 y := mem_interior_iff_mem_nhds.1 hy
    have hev : ∀ᶠ l in 𝓝[>] (1 : ℝ), l • y ∈ closure (profile e R) := hlim.eventually hmem
    obtain ⟨l, hl, hl1⟩ := (hev.and self_mem_nhdsWithin).exists
    have hl1' : (1 : ℝ) < l := hl1
    have hlpos : 0 < l := by linarith
    rcases closure_profile_subset he hR hl with h | h
    · exact hy0 ((smul_eq_zero.1 h).resolve_left hlpos.ne')
    · rw [angle_smul_right_of_pos _ _ hlpos, norm_smul, Real.norm_of_nonneg hlpos.le, ← hyeq] at h
      have hyn : 0 < ‖y‖ := norm_pos_iff.2 hy0
      nlinarith
  · exact hopen.subset_interior_closure

end Region

section Normal

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [CompleteSpace E]

omit [CompleteSpace E] in
/-- At a nonzero point of the surface `‖x‖ = R (angle e x)` off the axis (a frontier point), where the profile is
continuously differentiable, `‖y‖² - R(ϑ y)²` is a defining function of the region. -/
theorem isDefiningAt_profile_sq {e x : E} (he : ‖e‖ = 1) {R : ℝ → ℝ} (hpos : ∀ t, 0 < R t)
    (hx : ‖x‖ = R (angle e x)) (hx0 : x ≠ 0) (hsin : Real.sin (angle e x) ≠ 0)
    (hRc : ContDiffAt ℝ 1 R (angle e x)) :
    IsDefiningAt (profile e R) (fun y : E => ‖y‖ ^ 2 - R (angle e y) ^ 2) x := by
  refine ⟨?_, by show ‖x‖ ^ 2 - R (angle e x) ^ 2 = 0; rw [hx]; ring, Filter.Eventually.of_forall fun y => ?_⟩
  · exact (contDiff_norm_sq ℝ).contDiffAt.sub ((hRc.comp x (contDiffAt_angle he hx0 hsin)).pow 2)
  · change ‖y‖ < R (angle e y) ↔ ‖y‖ ^ 2 - R (angle e y) ^ 2 < 0
    rw [sub_neg, sq_lt_sq₀ (norm_nonneg y) (hpos _).le]

/-- At a nonzero point `x` off the unit axis, where `R` is continuously differentiable at `angle e x`, the function
`‖y‖² - R (angle e y)²` has gradient `2 • x - (2 * R (angle e x) * deriv R (angle e x)) • gradient (angle e ·) x`. -/
theorem hasGradientAt_profile_sq {e x : E} (he : ‖e‖ = 1) {R : ℝ → ℝ} (hx0 : x ≠ 0)
    (hsin : Real.sin (angle e x) ≠ 0) (hRc : ContDiffAt ℝ 1 R (angle e x)) :
    HasGradientAt (fun y : E => ‖y‖ ^ 2 - R (angle e y) ^ 2)
      ((2 : ℝ) • x - (2 * R (angle e x) * deriv R (angle e x)) • gradient (fun y : E => angle e y) x) x := by
  have hθ := hasGradientAt_angle he hx0 hsin
  have hRd : HasDerivAt R (deriv R (angle e x)) (angle e x) :=
    (hRc.differentiableAt (by norm_num)).hasDerivAt
  have hS : HasDerivAt (fun t => R t ^ 2) (2 * R (angle e x) * deriv R (angle e x)) (angle e x) := by
    have h := hRd.mul hRd
    convert h using 1
    · funext t
      simp [sq]
    · ring
  have h1 := hS.comp_hasFDerivAt x (hθ : HasFDerivAt (fun y : E => angle e y) _ x)
  have h2 : HasFDerivAt (fun y : E => ‖y‖ ^ 2) (2 • innerSL ℝ x) x :=
    (hasStrictFDerivAt_norm_sq x).hasFDerivAt
  rw [hasGradientAt_iff_hasFDerivAt, hθ.gradient]
  convert h2.sub h1 using 1
  · rfl
  · ext v
    simp only [map_sub, map_smul, sub_apply, smul_apply,
      toDual_apply_apply, innerSL_apply_apply, smul_eq_mul, nsmul_eq_mul]
    push_cast
    ring

/-- At a nonzero point `x` off the unit axis, where `R` is continuously differentiable at the polar angle, the
gradient of `‖y‖² - R (angle e y)²` pairs with `x` to give `2 ‖x‖²`. -/
theorem inner_gradient_profile_sq {e x : E} (he : ‖e‖ = 1) {R : ℝ → ℝ} (hx0 : x ≠ 0)
    (hsin : Real.sin (angle e x) ≠ 0) (hRc : ContDiffAt ℝ 1 R (angle e x)) :
    ⟪gradient (fun y : E => ‖y‖ ^ 2 - R (angle e y) ^ 2) x, x⟫_ℝ = 2 * ‖x‖ ^ 2 := by
  rw [(hasGradientAt_profile_sq he hx0 hsin hRc).gradient, inner_sub_left, real_inner_smul_left,
    real_inner_smul_left, inner_gradient_angle_self he hx0 hsin, real_inner_self_eq_norm_sq]
  ring

theorem norm_gradient_profile_sq_sq {e x : E} (he : ‖e‖ = 1) {R : ℝ → ℝ} (hx0 : x ≠ 0)
    (hsin : Real.sin (angle e x) ≠ 0) (hRc : ContDiffAt ℝ 1 R (angle e x)) :
    ‖gradient (fun y : E => ‖y‖ ^ 2 - R (angle e y) ^ 2) x‖ ^ 2 =
      4 * ‖x‖ ^ 2 + 4 * R (angle e x) ^ 2 * deriv R (angle e x) ^ 2 / ‖x‖ ^ 2 := by
  have hn : 0 < ‖x‖ := norm_pos_iff.2 hx0
  rw [(hasGradientAt_profile_sq he hx0 hsin hRc).gradient, norm_sub_sq_real, norm_smul, norm_smul,
    real_inner_smul_left, real_inner_smul_right, real_inner_comm, inner_gradient_angle_self he hx0 hsin,
    norm_gradient_angle he hx0 hsin]
  rw [Real.norm_eq_abs, Real.norm_eq_abs, mul_pow, mul_pow, sq_abs, sq_abs]
  field_simp
  ring

/-- At a nonzero point off the unit axis, where `R` is continuously differentiable at the polar angle, the function
`‖y‖² - R (angle e y)²` has a nonzero derivative. -/
theorem fderiv_profile_sq_ne_zero {e x : E} (he : ‖e‖ = 1) {R : ℝ → ℝ} (hx0 : x ≠ 0)
    (hsin : Real.sin (angle e x) ≠ 0) (hRc : ContDiffAt ℝ 1 R (angle e x)) :
    fderiv ℝ (fun y : E => ‖y‖ ^ 2 - R (angle e y) ^ 2) x ≠ 0 := by
  intro h
  have h1 := inner_gradient_profile_sq he hx0 hsin hRc
  have h2 : ⟪gradient (fun y : E => ‖y‖ ^ 2 - R (angle e y) ^ 2) x, x⟫_ℝ = 0 := by
    unfold gradient
    rw [toDual_symm_apply, h]
    rfl
  rw [h2] at h1
  have hn : 0 < ‖x‖ := norm_pos_iff.2 hx0
  nlinarith

/-- **A point of the surface `‖x‖ = R (angle e x)` off the axis is a regular boundary point** (the profile being
continuously differentiable at its angle). -/
theorem regularAt_profile {e x : E} (he : ‖e‖ = 1) {R : ℝ → ℝ} (hpos : ∀ t, 0 < R t)
    (hx : ‖x‖ = R (angle e x)) (hx0 : x ≠ 0) (hsin : Real.sin (angle e x) ≠ 0)
    (hRc : ContDiffAt ℝ 1 R (angle e x)) : RegularAt (profile e R) x :=
  ⟨_, isDefiningAt_profile_sq he hpos hx hx0 hsin hRc, fderiv_profile_sq_ne_zero he hx0 hsin hRc⟩

/-- **The normal of a profile region makes a fixed angle with the radial direction.** At a nonzero point `x` of the
surface `‖x‖ = R (angle e x)` off the axis (a frontier point), where the profile is continuously differentiable with
derivative `R'`, every local defining function `g` of the region has a gradient that pairs with `x` to give
`cos(arctan(R'/R)) ‖∇g‖ ‖x‖` (not negative: the gradient points out of the region, or is zero). -/
theorem profile_normal_angle {e x : E} (he : ‖e‖ = 1) {R : ℝ → ℝ} (hpos : ∀ t, 0 < R t)
    (hx : ‖x‖ = R (angle e x)) (hx0 : x ≠ 0) (hsin : Real.sin (angle e x) ≠ 0)
    (hRc : ContDiffAt ℝ 1 R (angle e x)) {g : E → ℝ} (hg : IsDefiningAt (profile e R) g x) :
    ⟪gradient g x, x⟫_ℝ =
      (1 / √(1 + (deriv R (angle e x) / R (angle e x)) ^ 2)) * (‖gradient g x‖ * ‖x‖) := by
  obtain ⟨c, hc, hgc⟩ := hg.fderiv_eq_smul (isDefiningAt_profile_sq he hpos hx hx0 hsin hRc)
    (fderiv_profile_sq_ne_zero he hx0 hsin hRc)
  have hgrad : gradient g x = c • gradient (fun y : E => ‖y‖ ^ 2 - R (angle e y) ^ 2) x := by
    unfold gradient
    rw [hgc, map_smul]
  set R₀ := R (angle e x) with hR₀
  set R' := deriv R (angle e x) with hR'
  have hR₀pos : 0 < R₀ := hpos _
  have hP2 : ‖gradient (fun y : E => ‖y‖ ^ 2 - R (angle e y) ^ 2) x‖ ^ 2 = 4 * R₀ ^ 2 + 4 * R' ^ 2 := by
    rw [norm_gradient_profile_sq_sq he hx0 hsin hRc, hx, ← hR₀, ← hR']
    field_simp
  have hs : 0 < √(1 + (R' / R₀) ^ 2) := Real.sqrt_pos.2 (by positivity)
  have hnorm : ‖gradient (fun y : E => ‖y‖ ^ 2 - R (angle e y) ^ 2) x‖ = 2 * R₀ * √(1 + (R' / R₀) ^ 2) := by
    refine (pow_left_inj₀ (norm_nonneg _) (by positivity) two_ne_zero).1 ?_
    rw [hP2, mul_pow, Real.sq_sqrt (by positivity)]
    field_simp
    norm_num
  rw [hgrad, real_inner_smul_left, inner_gradient_profile_sq he hx0 hsin hRc, norm_smul, hnorm, hx,
    Real.norm_of_nonneg hc]
  field_simp

end Normal

section Poles

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- A continuous linear functional that vanishes along the cone `κ e + r v`, for every unit vector `v` orthogonal to
the unit vector `e`, is zero (there being such a `v`, and `κ`, `r` nonzero). -/
theorem eq_zero_of_conical {e : E} (he : ‖e‖ = 1) (hv : ∃ v : E, ‖v‖ = 1 ∧ ⟪e, v⟫_ℝ = 0) (ℓ : E →L[ℝ] ℝ)
    {κ r : ℝ} (hκ : κ ≠ 0) (hr : r ≠ 0)
    (h : ∀ v : E, ‖v‖ = 1 → ⟪e, v⟫_ℝ = 0 → ℓ (κ • e + r • v) = 0) : ℓ = 0 := by
  obtain ⟨v₀, hv₀, hev₀⟩ := hv
  have h1 := h v₀ hv₀ hev₀
  have h2 := h (-v₀) (by rw [norm_neg]; exact hv₀) (by rw [inner_neg_right, hev₀, neg_zero])
  simp only [smul_neg, map_add, map_neg, map_smul, smul_eq_mul] at h1 h2
  have hle : ℓ e = 0 := by
    have : κ * ℓ e = 0 := by linarith
    exact (mul_eq_zero.1 this).resolve_left hκ
  have hperp : ∀ v : E, ‖v‖ = 1 → ⟪e, v⟫_ℝ = 0 → ℓ v = 0 := by
    intro v hv hev
    have := h v hv hev
    simp only [map_add, map_smul, smul_eq_mul, hle, mul_zero, zero_add] at this
    exact (mul_eq_zero.1 this).resolve_left hr
  ext w
  set w' := w - ⟪e, w⟫_ℝ • e with hw'
  have hew' : ⟪e, w'⟫_ℝ = 0 := by
    rw [hw', inner_sub_right, real_inner_smul_right, real_inner_self_eq_norm_sq, he]
    ring
  have hℓw' : ℓ w' = 0 := by
    by_cases h0 : w' = 0
    · rw [h0, map_zero]
    · have hn : ‖w'‖ ≠ 0 := norm_ne_zero_iff.2 h0
      have hunit : ‖(‖w'‖⁻¹) • w'‖ = 1 := by
        rw [norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ hn]
      have := hperp _ hunit (by rw [real_inner_smul_right, hew', mul_zero])
      rw [map_smul, smul_eq_mul] at this
      exact (mul_eq_zero.1 this).resolve_left (inv_ne_zero hn)
  have hw : w = ⟪e, w⟫_ℝ • e + w' := by
    rw [hw']
    abel
  rw [hw]
  simp [map_add, map_smul, hle, hℓw']

/-- The point of the unit circle in the plane of `e` and `v` at angle `s` from `e` has angle `s` with `e`, for `s` in
`[0, π]`, and it is a unit vector. -/
theorem angle_meridian {e v : E} (he : ‖e‖ = 1) (hv : ‖v‖ = 1) (hev : ⟪e, v⟫_ℝ = 0) {s : ℝ} (hs0 : 0 ≤ s)
    (hsπ : s ≤ π) :
    angle e (Real.cos s • e + Real.sin s • v) = s ∧ ‖Real.cos s • e + Real.sin s • v‖ = 1 := by
  have hn : ‖Real.cos s • e + Real.sin s • v‖ = 1 := by
    have h2 : ‖Real.cos s • e + Real.sin s • v‖ ^ 2 = 1 := by
      rw [norm_add_sq_real, norm_smul, norm_smul, real_inner_smul_left, real_inner_smul_right, hev, he, hv,
        Real.norm_eq_abs, Real.norm_eq_abs, mul_pow, mul_pow, sq_abs, sq_abs]
      nlinarith [Real.sin_sq_add_cos_sq s]
    exact (pow_left_inj₀ (norm_nonneg _) zero_le_one two_ne_zero).1 (by rw [h2]; norm_num)
  refine ⟨?_, hn⟩
  unfold angle
  rw [hn, he, mul_one, div_one, inner_add_right, real_inner_smul_right, real_inner_smul_right, hev,
    real_inner_self_eq_norm_sq, he]
  simp [Real.arccos_cos hs0 hsπ]

/-- For a continuous positive profile and orthogonal unit vectors `e` and `v`, the meridian points
`R s (cos s e + sin s v)`, for `s` in `[0, π]`, lie on the frontier of the profile region about `e`. -/
theorem meridian_mem_frontier {e v : E} (he : ‖e‖ = 1) (hv : ‖v‖ = 1) (hev : ⟪e, v⟫_ℝ = 0) {R : ℝ → ℝ}
    (hR : Continuous R) (hpos : ∀ t, 0 < R t) {s : ℝ} (hs0 : 0 ≤ s) (hsπ : s ≤ π) :
    R s • (Real.cos s • e + Real.sin s • v) ∈ frontier (profile e R) := by
  have he0 : e ≠ 0 := by
    intro h
    rw [h, norm_zero] at he
    exact zero_ne_one he
  obtain ⟨ha, hn⟩ := angle_meridian he hv hev hs0 hsπ
  rw [frontier_profile he0 hR hpos]
  refine ⟨?_, ?_⟩
  · intro h0
    have := congrArg norm h0
    rw [norm_smul, hn, norm_zero, mul_one, Real.norm_of_nonneg (hpos s).le] at this
    exact (hpos s).ne' this
  · rw [angle_smul_right_of_pos _ _ (hpos s), ha, norm_smul, hn, mul_one, Real.norm_of_nonneg (hpos s).le]

/-- **A conical point of the boundary.** Let `x` be a point such that, for every unit vector `v` orthogonal to the unit
vector `e`, a curve through `x` runs locally in the frontier from the right with velocity `κ e + r v`, where `κ` and
`r` are nonzero. Assume that an orthogonal unit direction exists. Then every local defining function of the region at
`x` has derivative zero there. -/
theorem IsDefiningAt.fderiv_eq_zero_of_meridians {e x : E} {Ω : Set E} (he : ‖e‖ = 1)
    (hv : ∃ v : E, ‖v‖ = 1 ∧ ⟪e, v⟫_ℝ = 0) {κ r : ℝ} (hκ : κ ≠ 0) (hr : r ≠ 0)
    (hcurve : ∀ v : E, ‖v‖ = 1 → ⟪e, v⟫_ℝ = 0 → ∃ c : ℝ → E, c 0 = x ∧
      HasDerivWithinAt c (κ • e + r • v) (Ici 0) 0 ∧ ∀ᶠ s in 𝓝[≥] (0 : ℝ), c s ∈ frontier Ω)
    {g : E → ℝ} (hg : IsDefiningAt Ω g x) : fderiv ℝ g x = 0 := by
  refine eq_zero_of_conical he hv (fderiv ℝ g x) hκ hr fun v hv1 hv2 => ?_
  obtain ⟨c, hc0, hc, hfr⟩ := hcurve v hv1 hv2
  exact hg.fderiv_curve_eq_zero hc0 hc hfr

/-- For arbitrary vectors `e` and `v`, the curve `s ↦ cos s • e + sin s • v` has derivative `v` at `s = 0`. -/
theorem hasDerivAt_meridian_zero (e v : E) :
    HasDerivAt (fun s : ℝ => Real.cos s • e + Real.sin s • v) v 0 := by
  have h1 : HasDerivAt (fun s : ℝ => Real.cos s • e) (-Real.sin 0 • e) 0 := (Real.hasDerivAt_cos 0).smul_const e
  have h2 : HasDerivAt (fun s : ℝ => Real.sin s • v) (Real.cos 0 • v) 0 := (Real.hasDerivAt_sin 0).smul_const v
  convert h1.add h2 using 1
  simp

/-- For arbitrary vectors `e` and `v`, the curve `s ↦ cos s • e + sin s • v` has derivative `-v` at `s = π`. -/
theorem hasDerivAt_meridian_pi (e v : E) :
    HasDerivAt (fun s : ℝ => Real.cos s • e + Real.sin s • v) (-v) π := by
  have h1 : HasDerivAt (fun s : ℝ => Real.cos s • e) (-Real.sin π • e) π := (Real.hasDerivAt_cos π).smul_const e
  have h2 : HasDerivAt (fun s : ℝ => Real.sin s • v) (Real.cos π • v) π := (Real.hasDerivAt_sin π).smul_const v
  convert h1.add h2 using 1
  simp

/-- **The north pole.** If `g` is a local defining function of the profile region at `R 0 • e` on the axis, and `R` has
a nonzero right derivative at the angle `0`, then `g` has derivative zero there: the boundary is conical. -/
theorem profile_northPole_fderiv {e : E} (he : ‖e‖ = 1) (hv : ∃ v : E, ‖v‖ = 1 ∧ ⟪e, v⟫_ℝ = 0) {R : ℝ → ℝ}
    (hR : Continuous R) (hpos : ∀ t, 0 < R t) {R' : ℝ} (hRd : HasDerivWithinAt R R' (Ici 0) 0) (hR' : R' ≠ 0)
    {g : E → ℝ} (hg : IsDefiningAt (profile e R) g (R 0 • e)) : fderiv ℝ g (R 0 • e) = 0 := by
  refine IsDefiningAt.fderiv_eq_zero_of_meridians he hv hR' (hpos 0).ne' ?_ hg
  intro v hv1 hv2
  refine ⟨fun s => R s • (Real.cos s • e + Real.sin s • v), by simp, ?_, ?_⟩
  · have h := hRd.smul (hasDerivAt_meridian_zero e v).hasDerivWithinAt
    convert h using 1
    simp [add_comm]
  · have hmem : Icc (0 : ℝ) π ∈ 𝓝[≥] (0 : ℝ) := Icc_mem_nhdsGE Real.pi_pos
    filter_upwards [hmem] with s hs
    exact meridian_mem_frontier he hv1 hv2 hR hpos hs.1 hs.2

/-- **The south pole.** If `g` is a local defining function of the profile region at `-(R π) • e` on the axis, and `R`
has a nonzero left derivative at the angle `π`, then `g` has derivative zero there. -/
theorem profile_southPole_fderiv {e : E} (he : ‖e‖ = 1) (hv : ∃ v : E, ‖v‖ = 1 ∧ ⟪e, v⟫_ℝ = 0) {R : ℝ → ℝ}
    (hR : Continuous R) (hpos : ∀ t, 0 < R t) {R' : ℝ} (hRd : HasDerivWithinAt R R' (Iic π) π) (hR' : R' ≠ 0)
    {g : E → ℝ} (hg : IsDefiningAt (profile e R) g ((-R π) • e)) : fderiv ℝ g ((-R π) • e) = 0 := by
  refine IsDefiningAt.fderiv_eq_zero_of_meridians he hv hR' (hpos π).ne' ?_ hg
  intro v hv1 hv2
  refine ⟨fun s => R (π - s) • (Real.cos (π - s) • e + Real.sin (π - s) • v), by simp, ?_, ?_⟩
  · have h2 := hRd.smul (hasDerivAt_meridian_pi e v).hasDerivWithinAt
    have hlin : HasDerivWithinAt (fun s : ℝ => π - s) (-1) (Ici 0) 0 :=
      ((hasDerivAt_id (0 : ℝ)).const_sub π).hasDerivWithinAt
    have hmaps : MapsTo (fun s : ℝ => π - s) (Ici 0) (Iic π) := fun s hs => by
      simp only [mem_Ici] at hs
      simp only [mem_Iic]
      linarith
    have h2' : HasDerivWithinAt (fun t : ℝ => R t • (Real.cos t • e + Real.sin t • v))
        (R π • -v + R' • (Real.cos π • e + Real.sin π • v)) (Iic π) ((fun s : ℝ => π - s) 0) := by
      rw [show (fun s : ℝ => π - s) 0 = π by simp]
      exact h2
    have h3 := h2'.scomp (0 : ℝ) hlin hmaps
    convert h3 using 1
    · rfl
    · simp only [Real.cos_pi, Real.sin_pi, zero_smul, add_zero, smul_neg, neg_smul, one_smul, neg_neg,
        neg_add_rev]
  · have hmem : Icc (0 : ℝ) π ∈ 𝓝[≥] (0 : ℝ) := Icc_mem_nhdsGE Real.pi_pos
    filter_upwards [hmem] with s hs
    exact meridian_mem_frontier he hv1 hv2 hR hpos (by linarith [hs.2]) (by linarith [hs.1])

/-- **A frontier point on the axis is one of the two poles** `R 0 • e` and `(-R π) • e`. -/
theorem frontier_profile_axis {e x : E} (he : ‖e‖ = 1) {R : ℝ → ℝ} (hR : Continuous R) (hpos : ∀ t, 0 < R t)
    (hx : x ∈ frontier (profile e R)) (hsin : Real.sin (angle e x) = 0) :
    x = R 0 • e ∨ x = (-R π) • e := by
  have he0 : e ≠ 0 := by
    intro h
    rw [h, norm_zero] at he
    exact zero_ne_one he
  rw [frontier_profile he0 hR hpos] at hx
  obtain ⟨hx0, hxn⟩ := hx
  have hrange : angle e x = 0 ∨ angle e x = π := by
    rcases (angle_nonneg e x).lt_or_eq with h0 | h0
    · rcases (angle_le_pi e x).lt_or_eq with h1 | h1
      · exact absurd hsin (Real.sin_pos_of_pos_of_lt_pi h0 h1).ne'
      · exact Or.inr h1
    · exact Or.inl h0.symm
  rcases hrange with h0 | h0
  · left
    obtain ⟨-, r, hr, hxr⟩ := angle_eq_zero_iff.1 h0
    have hn : ‖x‖ = r := by rw [hxr, norm_smul, he, mul_one, Real.norm_of_nonneg hr.le]
    rw [h0] at hxn
    rw [hxr, ← hn, hxn]
  · right
    obtain ⟨-, r, hr, hxr⟩ := angle_eq_pi_iff.1 h0
    have hn : ‖x‖ = -r := by rw [hxr, norm_smul, he, mul_one, Real.norm_eq_abs, abs_of_neg hr]
    rw [h0] at hxn
    rw [hxr]
    have : r = -R π := by linarith
    rw [this]

end Poles

section RadialAngle

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [CompleteSpace E]

/-- Every local defining function `g` of `Ω` at each frontier point `x` satisfies the radial identity
`⟪gradient g x, x⟫ = cos (θ x) * (‖gradient g x‖ * ‖x‖)`. The definition permits any real `θ x` and zero gradients; it
does not assert that `θ x` is the unoriented angle. -/
def RadialAngle (Ω : Set E) (θ : E → ℝ) : Prop :=
  ∀ x ∈ frontier Ω, ∀ g : E → ℝ, IsDefiningAt Ω g x →
    ⟪gradient g x, x⟫_ℝ = Real.cos (θ x) * (‖gradient g x‖ * ‖x‖)

/-- **The radial identity holds on the whole frontier of a profile region.** Let the profile be continuously
differentiable, positive everywhere, and have nonzero derivatives at both ends of `[0, π]`, with a unit axis and an
orthogonal unit direction in a complete real inner product space. Every local defining function satisfies the radial
inner-product identity with cosine `cos (arctan (R'/R))`, evaluated at the polar angle of the point. For a nonzero
gradient the unoriented angle is `|arctan (R'/R)|`; at the two poles every defining function has gradient zero. -/
theorem radialAngle_profile {e : E} (he : ‖e‖ = 1) (hv : ∃ v : E, ‖v‖ = 1 ∧ ⟪e, v⟫_ℝ = 0) {R : ℝ → ℝ}
    (hR : ContDiff ℝ 1 R) (hpos : ∀ t, 0 < R t) (h0 : deriv R 0 ≠ 0) (hπ : deriv R π ≠ 0) :
    RadialAngle (profile e R) (fun x => Real.arctan (deriv R (angle e x) / R (angle e x))) := by
  have he0 : e ≠ 0 := by
    intro h
    rw [h, norm_zero] at he
    exact zero_ne_one he
  have hRc : Continuous R := hR.continuous
  intro x hx g hg
  have hx' := hx
  rw [frontier_profile he0 hRc hpos] at hx'
  obtain ⟨hx0, hxn⟩ := hx'
  by_cases hsin : Real.sin (angle e x) = 0
  · have hzero : fderiv ℝ g x = 0 := by
      rcases frontier_profile_axis he hRc hpos hx hsin with hp | hp
      · rw [hp] at hg ⊢
        exact profile_northPole_fderiv he hv hRc hpos
          ((hR.differentiable one_ne_zero 0).hasDerivAt.hasDerivWithinAt) h0 hg
      · rw [hp] at hg ⊢
        exact profile_southPole_fderiv he hv hRc hpos
          ((hR.differentiable one_ne_zero π).hasDerivAt.hasDerivWithinAt) hπ hg
    have hgrad : gradient g x = 0 := by
      unfold gradient
      rw [hzero, map_zero]
    rw [hgrad]
    simp
  · rw [profile_normal_angle he hpos hxn hx0 hsin (hR.contDiffAt) hg, Real.cos_arctan]

end RadialAngle

end AimProofs.SurfaceLaw
