/- Copyright (C) 2026 Eric Brown -/
import AimProofs.SurfaceLawAtom
import AimProofs.SurfaceLawGauss

/-!
# The surface law, part 3: level surfaces do not determine the atom

A ball about the peak of a radially decreasing field is bounded by a level surface of the field: the normal is parallel
to the gradient, the angle between them is zero. Two balls of different radii about the peak of a Gaussian both satisfy
the two-sided angle condition with angle zero, are admissible regions for the peak, and differ in positive volume. So
the condition that the normal is parallel to the gradient does not determine the atom of the Gaussian.

* `radialAngle_ball`: on a sphere, every local defining function of the ball has a gradient along the radius.
* `isAdmissible_ball`, `twoSidedAngle_ball`: the pulled-back ball is admissible for the peak `0` of a Gaussian, and
  satisfies the two-sided angle condition with angle zero for every radially decreasing field.
* `level_surface_not_determining`: for every Gaussian two admissible regions with angle zero differ in positive volume.
-/

open MeasureTheory Filter Set
open scoped Topology InnerProductSpace

namespace AimProofs.SurfaceLaw

section Ball

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [CompleteSpace E]

/-- The gradient of `‖y‖² - ρ²`. -/
theorem hasGradientAt_normSq_sub (ρ : ℝ) (x : E) :
    HasGradientAt (fun y : E => ‖y‖ ^ 2 - ρ ^ 2) ((2 : ℝ) • x) x := by
  rw [hasGradientAt_iff_hasFDerivAt]
  have h1 : HasFDerivAt (fun y : E => ‖y‖ ^ 2) (2 • innerSL ℝ x) x :=
    (hasStrictFDerivAt_norm_sq x).hasFDerivAt
  convert h1.sub_const (ρ ^ 2) using 1
  ext y
  simp only [InnerProductSpace.toDual_apply_apply, real_inner_smul_left, smul_apply,
    innerSL_apply_apply, nsmul_eq_mul]
  push_cast
  ring

omit [CompleteSpace E] in
/-- At a point of the sphere, `‖y‖² - ρ²` is a local defining function of the ball. -/
theorem isDefiningAt_ball {ρ : ℝ} {x : E} (hx : ‖x‖ = ρ) :
    IsDefiningAt (Metric.ball (0 : E) ρ) (fun y : E => ‖y‖ ^ 2 - ρ ^ 2) x := by
  have hρ : 0 ≤ ρ := hx ▸ norm_nonneg x
  refine ⟨((contDiff_norm_sq ℝ).sub contDiff_const).contDiffAt, by simp [hx],
    Filter.Eventually.of_forall fun y => ?_⟩
  rw [Metric.mem_ball, dist_zero_right]
  constructor
  · intro hy
    have := norm_nonneg y
    nlinarith
  · intro hy
    by_contra hge
    rw [not_lt] at hge
    nlinarith [norm_nonneg y]

/-- **A ball has the angle zero.** On the sphere, the gradient of every local defining function of the ball is zero
or points straight out along the radius: it is a nonnegative multiple of the radial vector. -/
theorem radialAngle_ball {ρ : ℝ} (hρ : 0 < ρ) : RadialAngle (Metric.ball (0 : E) ρ) (fun _ => 0) := by
  intro x hx g hg
  have hxρ : ‖x‖ = ρ := by
    rw [frontier_ball (0 : E) hρ.ne'] at hx
    simpa using hx
  have hx0 : x ≠ 0 := by
    intro h0
    rw [h0, norm_zero] at hxρ
    exact hρ.ne hxρ
  have hdef := isDefiningAt_ball (E := E) hxρ
  have hgrad0 : gradient (fun y : E => ‖y‖ ^ 2 - ρ ^ 2) x = (2 : ℝ) • x := (hasGradientAt_normSq_sub ρ x).gradient
  have hne : fderiv ℝ (fun y : E => ‖y‖ ^ 2 - ρ ^ 2) x ≠ 0 := by
    intro h
    have h1 : ⟪gradient (fun y : E => ‖y‖ ^ 2 - ρ ^ 2) x, x⟫_ℝ = 0 := by
      unfold gradient
      rw [InnerProductSpace.toDual_symm_apply, h]
      rfl
    rw [hgrad0, real_inner_smul_left, real_inner_self_eq_norm_sq] at h1
    have : 0 < ‖x‖ := norm_pos_iff.2 hx0
    nlinarith
  obtain ⟨c, hc, hgc⟩ := hg.fderiv_eq_smul hdef hne
  have hgrad : gradient g x = c • ((2 : ℝ) • x) := by
    unfold gradient
    rw [hgc, map_smul]
    unfold gradient at hgrad0
    rw [hgrad0]
  rw [hgrad, norm_smul, norm_smul, real_inner_smul_left, real_inner_smul_left, real_inner_self_eq_norm_sq,
    Real.norm_of_nonneg hc, Real.cos_zero]
  have : ‖(2 : ℝ)‖ = 2 := by norm_num
  rw [this]
  ring

end Ball

section Coordinate

variable {n : ℕ}

/-- The ball, pulled back to coordinate space, satisfies the two-sided angle condition with angle zero for every
radially decreasing field. -/
theorem twoSidedAngle_ball {ρ : ℝ} (hρ : 0 < ρ) {f : (Fin n → ℝ) → ℝ}
    (hf : ∀ x, ∃ c : ℝ, c < 0 ∧ egrad f x = c • (WithLp.toLp 2 x : EuclideanSpace ℝ (Fin n))) :
    TwoSidedAngle (fun _ _ => 0) f (WithLp.toLp 2 ⁻¹' Metric.ball (0 : EuclideanSpace ℝ (Fin n)) ρ) :=
  twoSidedAngle_of_radialAngle (radialAngle_ball hρ) hf fun _ _ _ => by simp

/-- Every frontier point of the pulled-back ball is a regular boundary point. -/
theorem regularAt_ball {ρ : ℝ} (hρ : 0 < ρ) {x : Fin n → ℝ}
    (hx : x ∈ frontier (WithLp.toLp 2 ⁻¹' Metric.ball (0 : EuclideanSpace ℝ (Fin n)) ρ : Set (Fin n → ℝ))) :
    RegularAt (WithLp.toLp 2 ⁻¹' Metric.ball (0 : EuclideanSpace ℝ (Fin n)) ρ : Set (Fin n → ℝ)) x := by
  set T : (Fin n → ℝ) ≃L[ℝ] EuclideanSpace ℝ (Fin n) := (EuclideanSpace.equiv (Fin n) ℝ).symm with hT
  have hfr : T x ∈ frontier (Metric.ball (0 : EuclideanSpace ℝ (Fin n)) ρ) := by
    have := T.toHomeomorph.preimage_frontier (Metric.ball (0 : EuclideanSpace ℝ (Fin n)) ρ)
    have hx' : x ∈ T.toHomeomorph ⁻¹' frontier (Metric.ball (0 : EuclideanSpace ℝ (Fin n)) ρ) := by
      rw [this]
      exact hx
    exact hx'
  have hxρ : ‖T x‖ = ρ := by
    rw [frontier_ball (0 : EuclideanSpace ℝ (Fin n)) hρ.ne'] at hfr
    simpa using hfr
  have hx0 : T x ≠ 0 := by
    intro h0
    rw [h0, norm_zero] at hxρ
    exact hρ.ne hxρ
  refine (regularAt_preimage_equiv T).2 ⟨fun y => ‖y‖ ^ 2 - ρ ^ 2, isDefiningAt_ball hxρ, ?_⟩
  intro h
  have h1 : ⟪gradient (fun y : EuclideanSpace ℝ (Fin n) => ‖y‖ ^ 2 - ρ ^ 2) (T x), T x⟫_ℝ = 0 := by
    unfold gradient
    rw [InnerProductSpace.toDual_symm_apply, h]
    rfl
  rw [(hasGradientAt_normSq_sub ρ (T x)).gradient, real_inner_smul_left, real_inner_self_eq_norm_sq] at h1
  have : 0 < ‖T x‖ := norm_pos_iff.2 hx0
  nlinarith

/-- **The pulled-back ball is admissible for the peak of a Gaussian.** -/
theorem isAdmissible_ball {A a ρ : ℝ} (hA : 0 < A) (ha : 0 < a) (hρ : 0 < ρ) :
    IsAdmissible (gauss A a) 0
      (WithLp.toLp 2 ⁻¹' Metric.ball (0 : EuclideanSpace ℝ (Fin n)) ρ : Set (Fin n → ℝ)) := by
  refine isAdmissible_preimage_toLp ?_ (by simpa using hρ)
    (fun b hb _ => by simpa [gauss_peaks hA ha] using hb) ?_
  · rw [closure_ball _ hρ.ne', interior_closedBall _ hρ.ne']
  · have : SingularSet (WithLp.toLp 2 ⁻¹' Metric.ball (0 : EuclideanSpace ℝ (Fin n)) ρ : Set (Fin n → ℝ)) = ∅ := by
      ext x
      simp only [SingularSet, mem_ofPred_eq, mem_empty_iff_false, iff_false, not_and, not_not]
      exact fun hx => regularAt_ball hρ hx
    rw [this]
    exact measure_empty

/-- The pulled-back ball is bounded in coordinate space. -/
theorem isBounded_ball_preimage {ρ : ℝ} :
    Bornology.IsBounded (WithLp.toLp 2 ⁻¹' Metric.ball (0 : EuclideanSpace ℝ (Fin n)) ρ : Set (Fin n → ℝ)) := by
  refine (Metric.isBounded_ball (x := (0 : Fin n → ℝ)) (r := max ρ 1)).subset fun x hx => ?_
  rw [Metric.mem_ball, dist_zero_right]
  have hx' : ‖(WithLp.toLp 2 x : EuclideanSpace ℝ (Fin n))‖ < ρ := by simpa using hx
  have h1 : ‖x‖ ≤ ‖(WithLp.toLp 2 x : EuclideanSpace ℝ (Fin n))‖ := by
    refine (pi_norm_le_iff_of_nonneg (norm_nonneg _)).2 fun i => ?_
    exact PiLp.norm_apply_le (WithLp.toLp 2 x : EuclideanSpace ℝ (Fin n)) i
  have h2 : ρ ≤ max ρ 1 := le_max_left _ _
  have h3 : 0 < max ρ 1 := lt_of_lt_of_le one_pos (le_max_right _ _)
  linarith

/-- The point on the first coordinate axis at distance `r` from the origin has Euclidean norm `r`. -/
theorem norm_toLp_single {r : ℝ} (hr : 0 ≤ r) (hn : 1 ≤ n) :
    ‖(WithLp.toLp 2 (Pi.single (⟨0, hn⟩ : Fin n) r : Fin n → ℝ) : EuclideanSpace ℝ (Fin n))‖ = r := by
  change ‖(EuclideanSpace.single ⟨0, hn⟩ r : EuclideanSpace ℝ (Fin n))‖ = r
  rw [PiLp.norm_single, Real.norm_of_nonneg hr]

/-- In dimension at least one, the larger of two concentric balls of different positive radii has positive volume
outside the smaller. -/
theorem volume_diff_ball_pos (hn : 1 ≤ n) {ρ₁ ρ₂ : ℝ} (h₁ : 0 < ρ₁) (h : ρ₁ < ρ₂) :
    0 < volume (WithLp.toLp 2 ⁻¹' Metric.ball (0 : EuclideanSpace ℝ (Fin n)) ρ₂ \
      WithLp.toLp 2 ⁻¹' Metric.ball (0 : EuclideanSpace ℝ (Fin n)) ρ₁ : Set (Fin n → ℝ)) := by
  set T : (Fin n → ℝ) ≃L[ℝ] EuclideanSpace ℝ (Fin n) := (EuclideanSpace.equiv (Fin n) ℝ).symm with hT
  have hU : IsOpen (T ⁻¹' (Metric.ball (0 : EuclideanSpace ℝ (Fin n)) ρ₂ \ Metric.closedBall 0 ρ₁)) :=
    (Metric.isOpen_ball.sdiff Metric.isClosed_closedBall).preimage T.continuous
  have hsub : T ⁻¹' (Metric.ball (0 : EuclideanSpace ℝ (Fin n)) ρ₂ \ Metric.closedBall 0 ρ₁) ⊆
      WithLp.toLp 2 ⁻¹' Metric.ball (0 : EuclideanSpace ℝ (Fin n)) ρ₂ \
        WithLp.toLp 2 ⁻¹' Metric.ball (0 : EuclideanSpace ℝ (Fin n)) ρ₁ :=
    fun x hx => ⟨hx.1, fun h' => hx.2 (Metric.ball_subset_closedBall h')⟩
  have hne : (T ⁻¹' (Metric.ball (0 : EuclideanSpace ℝ (Fin n)) ρ₂ \ Metric.closedBall 0 ρ₁)).Nonempty := by
    have hnorm := norm_toLp_single (r := (ρ₁ + ρ₂) / 2) (by linarith) hn
    refine ⟨Pi.single ⟨0, hn⟩ ((ρ₁ + ρ₂) / 2), ?_, ?_⟩
    · show _ ∈ Metric.ball (0 : EuclideanSpace ℝ (Fin n)) ρ₂
      rw [Metric.mem_ball, dist_zero_right]
      show ‖(WithLp.toLp 2 (Pi.single (⟨0, hn⟩ : Fin n) ((ρ₁ + ρ₂) / 2) : Fin n → ℝ) :
        EuclideanSpace ℝ (Fin n))‖ < ρ₂
      rw [hnorm]
      linarith
    · show _ ∉ Metric.closedBall (0 : EuclideanSpace ℝ (Fin n)) ρ₁
      rw [Metric.mem_closedBall, dist_zero_right, not_le]
      show ρ₁ < ‖(WithLp.toLp 2 (Pi.single (⟨0, hn⟩ : Fin n) ((ρ₁ + ρ₂) / 2) : Fin n → ℝ) :
        EuclideanSpace ℝ (Fin n))‖
      rw [hnorm]
      linarith
  exact lt_of_lt_of_le (hU.measure_pos volume hne) (measure_mono hsub)

/-- **Level surfaces do not determine the atom.** For every Gaussian field there are two bounded regions, admissible
for its peak, that satisfy the two-sided angle condition with angle zero (at a frontier point where the field has a
nonzero gradient, the gradient of every local defining function is parallel to it) and
differ in positive volume. The dimension is at least one. The proof takes the balls of radius 1 and 2 about the peak,
whose boundaries are level surfaces of the field. -/
theorem level_surface_not_determining {A a : ℝ} (hA : 0 < A) (ha : 0 < a) (hn : 1 ≤ n) :
    ∃ Ω Ω' : Set (Fin n → ℝ), IsAdmissible (gauss A a) 0 Ω ∧ IsAdmissible (gauss A a) 0 Ω' ∧
      Bornology.IsBounded Ω ∧ Bornology.IsBounded Ω' ∧
      TwoSidedAngle (fun _ _ => 0) (gauss A a) Ω ∧ TwoSidedAngle (fun _ _ => 0) (gauss A a) Ω' ∧
      0 < volume (Ω' \ Ω) :=
  ⟨WithLp.toLp 2 ⁻¹' Metric.ball (0 : EuclideanSpace ℝ (Fin n)) 1,
    WithLp.toLp 2 ⁻¹' Metric.ball (0 : EuclideanSpace ℝ (Fin n)) 2, isAdmissible_ball hA ha one_pos,
    isAdmissible_ball hA ha two_pos, isBounded_ball_preimage, isBounded_ball_preimage,
    twoSidedAngle_ball one_pos (gauss_egrad_radial hA ha), twoSidedAngle_ball two_pos (gauss_egrad_radial hA ha),
    volume_diff_ball_pos hn one_pos one_lt_two⟩

end Coordinate

end AimProofs.SurfaceLaw
