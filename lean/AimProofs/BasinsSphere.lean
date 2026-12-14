/- Copyright (C) 2026 Eric Brown -/
/-
A ball about a rest point of a once continuously differentiable flow into which the flow points strictly: the ball is
kept by the flow and lies in the basin of its centre. The flow need not be a gradient.

Distances here are Euclidean and written as sums of squares, because the norm that Lean gives `Fin n → ℝ` is the
largest absolute coordinate, whose balls are cubes.
-/
import AimProofs.BasinsGradient

open Filter Set Metric
open scoped Topology

namespace AimProofs.Basins

variable {n : ℕ} {V : (Fin n → ℝ) → (Fin n → ℝ)} {a : Fin n → ℝ} {R : ℝ}

/-- The squared Euclidean distance from `a` along a path with velocity `v` at time `t`. -/
theorem hasDerivAt_sum_sq_sub {γ : ℝ → (Fin n → ℝ)} {v : Fin n → ℝ} {t : ℝ} (d : HasDerivAt γ v t)
    (a : Fin n → ℝ) : HasDerivAt (fun s => ∑ i, (γ s i - a i) ^ 2) (2 * ∑ i, v i * (γ t i - a i)) t := by
  rw [Finset.mul_sum]
  refine HasDerivAt.fun_sum fun i _ => ?_
  refine (((hasDerivAt_pi.1 d i).sub_const (a i)).pow 2).congr_deriv ?_
  norm_num
  ring

/-- The Euclidean ball of radius `|R|` lies in the cube of half side `|R|`. -/
theorem mem_cube_of_sum_sq_le {y : Fin n → ℝ} (hy : ∑ i, (y i - a i) ^ 2 ≤ R ^ 2) : y ∈ closedBall a |R| := by
  refine mem_closedBall.2 ((dist_pi_le_iff (abs_nonneg R)).2 fun k => ?_)
  rw [Real.dist_eq]
  exact sq_le_sq.1 ((Finset.single_le_sum (f := fun i => (y i - a i) ^ 2) (fun i _ => sq_nonneg _)
    (Finset.mem_univ k)).trans hy)

/-- In the whole ball, the centre included, the flow does not point outward. -/
theorem sum_mul_sub_nonpos_of_inward
    (inward : ∀ x, 0 < ∑ i, (x i - a i) ^ 2 → ∑ i, (x i - a i) ^ 2 ≤ R ^ 2 → ∑ i, V x i * (x i - a i) < 0)
    {y : Fin n → ℝ} (hy : ∑ i, (y i - a i) ^ 2 ≤ R ^ 2) : ∑ i, V y i * (y i - a i) ≤ 0 := by
  rcases (Finset.sum_nonneg fun i (_ : i ∈ Finset.univ) => sq_nonneg (y i - a i)).lt_or_eq with c | c
  · exact (inward y c hy).le
  · have z : ∀ i, y i - a i = 0 := fun i =>
      (pow_eq_zero_iff two_ne_zero).1
        ((Finset.sum_eq_zero_iff_of_nonneg fun i _ => sq_nonneg (y i - a i)).1 c.symm i (Finset.mem_univ i))
    simp [z]

/-- Every point of the ball has a trajectory for all later times that stays in the ball. -/
theorem exists_traj_in_inward_ball (hV : ContDiff ℝ 1 V) (ha : V a = 0)
    (inward : ∀ x, 0 < ∑ i, (x i - a i) ^ 2 → ∑ i, (x i - a i) ^ 2 ≤ R ^ 2 → ∑ i, V x i * (x i - a i) < 0)
    {x : Fin n → ℝ} (hx : ∑ i, (x i - a i) ^ 2 ≤ R ^ 2) :
    ∃ γ, Traj V x γ ∧ ∀ t, 0 ≤ t → ∑ i, (γ t i - a i) ^ 2 ≤ R ^ 2 := by
  by_cases e : x = a
  · subst e
    exact ⟨fun _ => x, ⟨rfl, fun t _ => by rw [ha]; exact hasDerivAt_const t x⟩, fun _ _ => hx⟩
  have q0 : 0 < ∑ i, (x i - a i) ^ 2 := by
    obtain ⟨k, hk⟩ := Function.ne_iff.1 e
    have : x k - a k ≠ 0 := sub_ne_zero.2 hk
    exact Finset.sum_pos' (fun i _ => sq_nonneg _) ⟨k, Finset.mem_univ k, by positivity⟩
  -- a field with compact support that agrees with `V` on the ball
  let χ : ContDiffBump a := ⟨|R| + 1, |R| + 2, by positivity, by linarith⟩
  set W : (Fin n → ℝ) → (Fin n → ℝ) := fun y => χ y • V y with hW
  have cW : ContDiff ℝ 1 W := χ.contDiff.smul hV
  have sW : HasCompactSupport W := χ.hasCompactSupport.smul_right
  obtain ⟨γ, hγ⟩ := exists_traj_of_compactSupport cW sW x
  have one : ∀ y : Fin n → ℝ, ∑ i, (y i - a i) ^ 2 ≤ R ^ 2 → χ y = 1 := fun y hy =>
    χ.one_of_mem_closedBall (closedBall_subset_closedBall (le_add_of_nonneg_right zero_le_one)
      (mem_cube_of_sum_sq_le hy))
  have stay : ∀ T, 0 ≤ T → ∑ i, (γ T i - a i) ^ 2 ≤ R ^ 2 := by
    intro T hT
    refine image_le_of_deriv_right_lt_deriv_boundary (f := fun s => ∑ i, (γ s i - a i) ^ 2)
      (f' := fun s => 2 * ∑ i, W (γ s) i * (γ s i - a i)) (a := 0) (b := T)
      (B := fun _ => R ^ 2) (B' := fun _ => 0)
      (fun s hs => (hasDerivAt_sum_sq_sub (hγ.2 s hs.1) a).continuousAt.continuousWithinAt)
      (fun s hs => (hasDerivAt_sum_sq_sub (hγ.2 s hs.1) a).hasDerivWithinAt)
      (by simp only [hγ.1]; exact hx) (fun s => hasDerivAt_const s _) (fun s _ on => ?_) (right_mem_Icc.2 hT)
    -- on the sphere the field points strictly inward
    have c : χ (γ s) = 1 := one _ on.le
    have pos : 0 < ∑ i, (γ s i - a i) ^ 2 := by
      rw [show ∑ i, (γ s i - a i) ^ 2 = R ^ 2 from on]
      exact q0.trans_le hx
    have := inward _ pos on.le
    simp only [hW, c, one_smul]
    linarith
  refine ⟨γ, ⟨hγ.1, fun t ht => ?_⟩, stay⟩
  have := hγ.2 t ht
  simp only [hW, one _ (stay t ht), one_smul] at this
  exact this

/-- **A ball into which the flow points is kept.** `V` once continuously differentiable with `V a = 0`, and
`V x · (x - a) < 0` wherever `0 < |x - a|² ≤ R²`. Along every trajectory that starts in the ball `|x - a|² ≤ R²` the
distance from `a` never increases, so the trajectory stays in the ball. -/
theorem inward_ball_kept (hV : ContDiff ℝ 1 V) (ha : V a = 0)
    (inward : ∀ x, 0 < ∑ i, (x i - a i) ^ 2 → ∑ i, (x i - a i) ^ 2 ≤ R ^ 2 → ∑ i, V x i * (x i - a i) < 0)
    {x : Fin n → ℝ} (hx : ∑ i, (x i - a i) ^ 2 ≤ R ^ 2) {γ : ℝ → (Fin n → ℝ)} (hγ : Traj V x γ) :
    AntitoneOn (fun t => ∑ i, (γ t i - a i) ^ 2) (Ici 0) ∧ ∀ t, 0 ≤ t → ∑ i, (γ t i - a i) ^ 2 ≤ R ^ 2 := by
  obtain ⟨δ, hδ, stay⟩ := exists_traj_in_inward_ball hV ha inward hx
  have e : EqOn γ δ (Ici 0) := Traj.unique hV hγ hδ
  have inball : ∀ t, 0 ≤ t → ∑ i, (γ t i - a i) ^ 2 ≤ R ^ 2 := fun t ht => by
    rw [e ht]
    exact stay t ht
  refine ⟨?_, inball⟩
  exact antitoneOn_of_hasDerivWithinAt_nonpos (convex_Ici 0)
    (f' := fun t => 2 * ∑ i, V (γ t) i * (γ t i - a i))
    (fun t ht => (hasDerivAt_sum_sq_sub (hγ.2 t ht) a).continuousAt.continuousWithinAt)
    (fun t ht => (hasDerivAt_sum_sq_sub (hγ.2 t (interior_subset ht : t ∈ Ici (0 : ℝ))) a).hasDerivWithinAt)
    fun t ht => mul_nonpos_of_nonneg_of_nonpos zero_le_two
      (sum_mul_sub_nonpos_of_inward inward (inball t (interior_subset ht : t ∈ Ici (0 : ℝ))))

/-- **Every point of a ball into which the flow points lies in the basin of its centre.** `V` once continuously
differentiable with `V a = 0`, and `V x · (x - a) < 0` wherever `0 < |x - a|² ≤ R²`. -/
theorem inward_ball_subset_basin (hV : ContDiff ℝ 1 V) (ha : V a = 0)
    (inward : ∀ x, 0 < ∑ i, (x i - a i) ^ 2 → ∑ i, (x i - a i) ^ 2 ≤ R ^ 2 → ∑ i, V x i * (x i - a i) < 0) :
    {x | ∑ i, (x i - a i) ^ 2 ≤ R ^ 2} ⊆ basin V a := by
  intro x hx
  obtain ⟨γ, hγ, stay⟩ := exists_traj_in_inward_ball hV ha inward hx
  have anti := (inward_ball_kept hV ha inward hx hγ).1
  set q : ℝ → ℝ := fun t => ∑ i, (γ t i - a i) ^ 2 with hq
  have q0 : ∀ t, 0 ≤ q t := fun t => Finset.sum_nonneg fun _ _ => sq_nonneg _
  have small : ∀ c > 0, ∃ T, 0 ≤ T ∧ q T < c := by
    intro c c0
    by_contra no
    push Not at no
    -- the shell between the radii `√c` and `|R|`, where the inward component is bounded away from zero
    set K : Set (Fin n → ℝ) := {y | c ≤ ∑ i, (y i - a i) ^ 2 ∧ ∑ i, (y i - a i) ^ 2 ≤ R ^ 2} with hK
    have cq : Continuous fun y : Fin n → ℝ => ∑ i, (y i - a i) ^ 2 := by fun_prop
    have compact : IsCompact K :=
      (isCompact_closedBall a |R|).of_isClosed_subset
        ((isClosed_le continuous_const cq).inter (isClosed_le cq continuous_const))
        fun y hy => mem_cube_of_sum_sq_le hy.2
    have ne : K.Nonempty := ⟨γ 0, no 0 le_rfl, stay 0 le_rfl⟩
    have cg : Continuous fun y : Fin n → ℝ => ∑ i, V y i * (y i - a i) :=
      continuous_finsetSum _ fun i _ =>
        ((continuous_apply i).comp hV.continuous).mul ((continuous_apply i).sub continuous_const)
    obtain ⟨y, hy, top⟩ := compact.exists_isMaxOn ne cg.continuousOn
    set δ := -∑ i, V y i * (y i - a i) with hδ
    have δ0 : 0 < δ := neg_pos.2 (inward y (c0.trans_le hy.1) hy.2)
    have D : ∀ t, 0 ≤ t → HasDerivAt (fun s => q s + 2 * δ * s) (2 * (∑ i, V (γ t) i * (γ t i - a i)) + 2 * δ) t :=
      fun t ht => ((hasDerivAt_sum_sq_sub (hγ.2 t ht) a).add ((hasDerivAt_id t).const_mul (2 * δ))).congr_deriv
        (by rw [mul_one])
    have fall : AntitoneOn (fun s => q s + 2 * δ * s) (Ici 0) := by
      refine antitoneOn_of_hasDerivWithinAt_nonpos (convex_Ici 0)
        (f' := fun t => 2 * (∑ i, V (γ t) i * (γ t i - a i)) + 2 * δ)
        (fun t ht => (D t ht).continuousAt.continuousWithinAt)
        (fun t ht => (D t (interior_subset ht : t ∈ Ici (0 : ℝ))).hasDerivWithinAt) fun t ht => ?_
      have t0 : 0 ≤ t := (interior_subset ht : t ∈ Ici (0 : ℝ))
      have mem : γ t ∈ K := ⟨no t t0, stay t t0⟩
      have : ∑ i, V (γ t) i * (γ t i - a i) ≤ ∑ i, V y i * (y i - a i) := top mem
      linarith
    set T := q 0 / (2 * δ) + 1 with hT
    have T0 : 0 ≤ T := add_nonneg (div_nonneg (q0 0) (by linarith)) zero_le_one
    have : q T + 2 * δ * T ≤ q 0 + 2 * δ * 0 := fall self_mem_Ici T0 T0
    have e : 2 * δ * T = q 0 + 2 * δ := by
      rw [hT]
      field_simp
    linarith [q0 T]
  have lim : Tendsto q atTop (𝓝 0) := by
    rw [Metric.tendsto_atTop]
    intro c c0
    obtain ⟨T, T0, hT⟩ := small c c0
    refine ⟨T, fun t ht => ?_⟩
    rw [Real.dist_eq, sub_zero, abs_of_nonneg (q0 t)]
    exact lt_of_le_of_lt (anti T0 (T0.trans ht) ht) hT
  refine ⟨γ, hγ, tendsto_iff_norm_sub_tendsto_zero.2 ?_⟩
  have root : Tendsto (fun t => Real.sqrt (q t)) atTop (𝓝 0) := by
    have := (Real.continuous_sqrt.tendsto 0).comp lim
    rwa [Real.sqrt_zero] at this
  exact squeeze_zero (fun _ => norm_nonneg _) (fun t => Real.le_sqrt_of_sq_le (sq_norm_le_sum (γ t - a))) root

/-- If moreover `R ≠ 0`, the centre is an interior point of its basin. -/
theorem mem_interior_basin_of_inward (hV : ContDiff ℝ 1 V) (ha : V a = 0) (R0 : R ≠ 0)
    (inward : ∀ x, 0 < ∑ i, (x i - a i) ^ 2 → ∑ i, (x i - a i) ^ 2 ≤ R ^ 2 → ∑ i, V x i * (x i - a i) < 0) :
    a ∈ interior (basin V a) := by
  have cq : Continuous fun y : Fin n → ℝ => ∑ i, (y i - a i) ^ 2 := by fun_prop
  refine mem_interior.2 ⟨{y | ∑ i, (y i - a i) ^ 2 < R ^ 2}, fun y hy => ?_, isOpen_lt cq continuous_const, ?_⟩
  · exact inward_ball_subset_basin hV ha inward (le_of_lt (show ∑ i, (y i - a i) ^ 2 < R ^ 2 from hy))
  · change ∑ i, (a i - a i) ^ 2 < R ^ 2
    simp only [sub_self, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, Finset.sum_const_zero]
    positivity

end AimProofs.Basins
