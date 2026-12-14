/- Copyright (C) 2026 Eric Brown -/
/-
What fails when a hypothesis of the S3 theorems is dropped: a sphere of maxima (smooth, positive, decaying
density, and a state of the J0 selector), constant fields, a density without decay, a degenerate critical point
that is not a maximum, and a cusp.
-/
import AimProofs.BasinsExamples

open MeasureTheory Filter Set Metric Matrix
open scoped Topology

namespace AimProofs.Basins

open AimProofs.Select (Space)

/-! ### A sphere of maxima -/

/-- The exponent of the shell density. -/
def shellQ (x : Space) : ℝ :=
  (x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2 - 1) ^ 2

theorem contDiff_shellQ : ContDiff ℝ 2 shellQ :=
  (contDiff_ballQ.sub contDiff_const).pow 2

/-- A density that is largest on the unit sphere (`shell_maxima`). -/
noncomputable def shellDensity (x : Space) : ℝ :=
  Real.exp (-shellQ x)

theorem contDiff_shellDensity : ContDiff ℝ 2 shellDensity :=
  contDiff_shellQ.neg.exp

/-- Every point of the unit sphere is a maximum. -/
theorem shell_maxima (a x : Space) (ha : a 0 ^ 2 + a 1 ^ 2 + a 2 ^ 2 = 1) : shellDensity x ≤ shellDensity a := by
  have z : shellQ a = 0 := by simp [shellQ, ha]
  unfold shellDensity
  rw [z]
  refine Real.exp_le_exp.2 (neg_le_neg ?_)
  unfold shellQ
  positivity

/-- The scalar factor of the shell gradient. -/
noncomputable def shellFactor (x : Space) : ℝ :=
  shellDensity x * (-(4 * (x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2 - 1)))

theorem continuous_shellFactor : Continuous shellFactor :=
  contDiff_shellDensity.continuous.mul
    (continuous_const.mul (contDiff_ballQ.continuous.sub continuous_const)).neg

theorem gradient_shell (x : Space) : gradient shellDensity x = shellFactor x • x := by
  have c : ∀ i : Fin 3, HasFDerivAt (fun y : Space => y i) (ContinuousLinearMap.proj i) x :=
    fun i => (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) i).hasFDerivAt
  have q := ((((((c 0).pow 2).add ((c 1).pow 2)).add ((c 2).pow 2)).sub_const 1).pow 2)
  have d : HasFDerivAt shellDensity _ x := q.neg.exp
  funext k
  unfold gradient
  rw [d.fderiv]
  fin_cases k <;> simp [shellDensity, shellQ, shellFactor] <;> ring

theorem shell_origin : HasUnstableDirection (gradient shellDensity) 0 := by
  refine hasUnstable_gradient contDiff_shellDensity ⟨Pi.single 0 1, ?_⟩
  have e : Pi.single 0 1 ⬝ᵥ hessian shellDensity 0 *ᵥ Pi.single 0 1
      = fderiv ℝ (gradient shellDensity) 0 (Pi.single 0 1) 0 := by
    rw [single_one_dotProduct, fderiv_gradient]
  rw [e]
  have d : DifferentiableAt ℝ (gradient shellDensity) 0 :=
    (contDiff_gradient contDiff_shellDensity).differentiable one_ne_zero 0
  have line : HasDerivAt (fun t : ℝ => (Pi.single 0 t : Space)) (Pi.single 0 1) 0 := by
    refine hasDerivAt_pi.2 fun k => ?_
    fin_cases k
    · exact (hasDerivAt_id (0 : ℝ)).congr_of_eventuallyEq (Eventually.of_forall fun t => by simp)
    · exact (hasDerivAt_const (0 : ℝ) (0 : ℝ)).congr_of_eventuallyEq (Eventually.of_forall fun t => by simp)
    · exact (hasDerivAt_const (0 : ℝ) (0 : ℝ)).congr_of_eventuallyEq (Eventually.of_forall fun t => by simp)
  have at0 : (Pi.single 0 (0 : ℝ) : Space) = 0 := Pi.single_zero 0
  have chain : HasDerivAt (fun t : ℝ => gradient shellDensity (Pi.single 0 t))
      (fderiv ℝ (gradient shellDensity) 0 (Pi.single 0 1)) 0 := by
    have := d.hasFDerivAt
    rw [← at0] at this
    have := this.comp_hasDerivAt (0 : ℝ) line
    rwa [at0] at this
  have first := hasDerivAt_pi.1 chain 0
  have f : (fun t : ℝ => gradient shellDensity (Pi.single 0 t) 0)
      = fun t => Real.exp (-(t ^ 2 - 1) ^ 2) * (-(4 * (t ^ 2 - 1))) * t := by
    funext t
    rw [gradient_shell]
    simp [shellFactor, shellDensity, shellQ]
  rw [f] at first
  have direct : HasDerivAt (fun t : ℝ => Real.exp (-(t ^ 2 - 1) ^ 2) * (-(4 * (t ^ 2 - 1))) * t)
      (Real.exp (-1) * 4) 0 := by
    have a : HasDerivAt (fun t : ℝ => t ^ 2 - 1) 0 0 := by
      simpa using ((hasDerivAt_pow 2 (0 : ℝ)).sub_const 1)
    have b : HasDerivAt (fun t : ℝ => Real.exp (-(t ^ 2 - 1) ^ 2)) 0 0 := by
      simpa using ((a.pow 2).neg).exp
    have c : HasDerivAt (fun t : ℝ => -(4 * (t ^ 2 - 1))) 0 0 := by
      refine ((a.const_mul 4).neg.congr_of_eventuallyEq (Eventually.of_forall fun t => ?_)).congr_deriv ?_
      · simp
      · norm_num
    refine ((b.mul c).mul (hasDerivAt_id (0 : ℝ))).congr_deriv ?_
    norm_num
  rw [first.unique direct]
  positivity

/-- Trajectories of the shell gradient stay on the ray through their starting point. -/
theorem shell_radial {x : Space} {γ : ℝ → Space} (hγ : Traj (gradient shellDensity) x γ) {T : ℝ} (hT : 0 ≤ T)
    (j k : Fin 3) : γ T j * x k = γ T k * x j := by
  set w : ℝ → ℝ := fun t => γ t j * x k - γ t k * x j with hw
  have D : ∀ t, 0 ≤ t → HasDerivAt w (shellFactor (γ t) * w t) t := by
    intro t ht
    have d := hasDerivAt_pi.1 (hγ.2 t ht)
    refine (((d j).mul_const (x k)).sub ((d k).mul_const (x j))).congr_deriv ?_
    rw [gradient_shell]
    simp only [hw, Pi.smul_apply, smul_eq_mul]
    ring
  have cf : ContinuousOn (fun t => shellFactor (γ t)) (Icc 0 T) :=
    continuous_shellFactor.comp_continuousOn (hγ.continuousOn.mono Icc_subset_Ici_self)
  obtain ⟨K, hK⟩ := isCompact_Icc.exists_bound_of_continuousOn cf
  have zero := eq_zero_of_abs_deriv_le_mul_abs_self_of_eq_zero_right (f := w)
    (f' := fun t => shellFactor (γ t) * w t) (K := K) (a := 0) (b := T)
    (fun t ht => (D t ht.1).continuousAt.continuousWithinAt)
    (fun t ht => (D t ht.1).hasDerivWithinAt)
    (by simp only [hw, hγ.1]; ring)
    (fun t ht => by
      rw [norm_mul]
      exact mul_le_mul_of_nonneg_right (hK t (Ico_subset_Icc_self ht)) (norm_nonneg _))
    T (right_mem_Icc.2 hT)
  exact sub_eq_zero.1 zero

/-- Every single basin of the shell density has measure zero. -/
theorem shell_basin_null (a : Space) : volume (basin (gradient shellDensity) a) = 0 := by
  by_cases ha : a = 0
  · subst ha
    exact volume_basin_zero (contDiff_gradient contDiff_shellDensity) shell_origin
  have : ∃ k, a k ≠ 0 := by
    by_contra c
    push Not at c
    exact ha (funext c)
  obtain ⟨k, hk⟩ := this
  have line : basin (gradient shellDensity) a ⊆ (Submodule.span ℝ {a} : Set Space) := by
    rintro x ⟨γ, hγ, hl⟩
    have c : ∀ j, a j * x k = a k * x j := by
      intro j
      have l := tendsto_pi_nhds.1 hl
      exact tendsto_nhds_unique ((l j).mul_const (x k))
        (((l k).mul_const (x j)).congr' ((eventually_ge_atTop 0).mono fun T hT => (shell_radial hγ hT j k).symm))
    refine Submodule.mem_span_singleton.2 ⟨x k / a k, funext fun j => ?_⟩
    rw [Pi.smul_apply, smul_eq_mul, div_mul_eq_mul_div, mul_comm, c j, mul_div_cancel_left₀ _ hk]
  refine measure_mono_null line (Measure.addHaar_submodule volume _ fun top => ?_)
  have one := finrank_span_singleton (K := ℝ) ha
  rw [top, finrank_top, Module.finrank_fin_fun] at one
  exact absurd one (by norm_num)

/-- **S3 fails for a smooth, positive density that vanishes at infinity** when its maxima form a sphere: no
countable family of points has basins that cover almost every point. -/
theorem shell_not_covered {I : Type*} [Countable I] (a : I → Space) :
    ¬ ∀ᵐ x : Space, ∃ i, x ∈ basin (gradient shellDensity) (a i) := by
  intro h
  have null : volume (⋃ i, basin (gradient shellDensity) (a i)) = 0 :=
    measure_iUnion_null fun i => shell_basin_null (a i)
  have : ∀ᵐ x : Space, False := by
    filter_upwards [h, measure_eq_zero_iff_ae_notMem.1 null] with x hx no
    exact no (mem_iUnion.2 hx)
  rw [eventually_false_iff_eq_bot, ae_eq_bot] at this
  exact NeZero.ne (volume : Measure Space) this

theorem shell_decay : Tendsto shellDensity (cocompact Space) (𝓝 0) := by
  refine tendsto_exp_neg_of_le shellQ (5 / 4) fun x => ?_
  have := sq_norm_le_sum x
  rw [Fin.sum_univ_three] at this
  unfold shellQ
  nlinarith [sq_nonneg (x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2 - 3 / 2)]

/-- **A state of the J0 selector for which S3 is false**, whatever the nuclear positions. -/
theorem shell_not_partition {m : ℕ} (R : Fin m → Space) :
    ¬ (Select.j0Selector m).Partition (expState shellQ contDiff_shellQ R) := by
  intro h
  have e : Select.j0 (expState shellQ contDiff_shellQ R) = shellDensity := j0_expState _ _ _
  refine shell_not_covered R (h.covers.mono fun x ⟨i, hi⟩ => ⟨i, ?_⟩)
  change x ∈ Select.basinOf (Select.grad (Select.j0 (expState shellQ contDiff_shellQ R))) (R i) at hi
  rwa [basinOf_eq_basin, e] at hi

/-! ### Constant fields -/

theorem basin_zero_flow (a : Space) : basin (fun _ : Space => (0 : Space)) a ⊆ {a} := by
  intro x ⟨γ, hγ, hl⟩
  have const : Traj (fun _ : Space => (0 : Space)) x fun _ => x := ⟨rfl, fun t _ => hasDerivAt_const t x⟩
  have e : γ =ᶠ[atTop] fun _ => x := (eventually_ge_atTop 0).mono fun t ht =>
    Traj.unique (contDiff_const) hγ const ht
  exact tendsto_nhds_unique (tendsto_const_nhds.congr' e.symm) hl

/-- The zero state of the J0 selector has no S3, for any number of nuclei: a constant density has no atoms. -/
theorem zero_not_partition (m : ℕ) : ¬ (Select.j0Selector m).Partition Select.zeroState := by
  intro h
  have V : (Select.j0Selector m).V Select.zeroState = fun _ => 0 := by
    have e : Select.j0 (Select.zeroState (m := m)) = fun _ => 0 := by
      funext x
      simp [Select.j0, Select.sqDensity, Select.zeroState]
    change Select.grad (Select.j0 Select.zeroState) = _
    rw [e]
    funext x k
    change fderiv ℝ (fun _ : Space => (0 : ℝ)) x (Pi.single k 1) = 0
    simp
  have null : volume (⋃ i : Fin m, ({(Select.zeroState (m := m)).nuclei i} : Set Space)) = 0 :=
    measure_iUnion_null fun _ => measure_singleton _
  have : ∀ᵐ x : Space, False := by
    filter_upwards [h.covers, measure_eq_zero_iff_ae_notMem.1 null] with x ⟨i, hi⟩ no
    change x ∈ Select.basinOf ((Select.j0Selector m).V Select.zeroState) (Select.zeroState.nuclei i) at hi
    rw [basinOf_eq_basin, V] at hi
    exact no (mem_iUnion.2 ⟨i, basin_zero_flow _ hi⟩)
  rw [eventually_false_iff_eq_bot, ae_eq_bot] at this
  exact NeZero.ne (volume : Measure Space) this

/-! ### No decay -/

/-- The density `x₀` grows without bound along its gradient: every basin is empty. -/
theorem ramp_basin_empty (a : Space) : basin (gradient fun x : Space => x 0) a = ∅ := by
  have e : gradient (fun x : Space => x 0) = fun _ => Pi.single 0 1 := by
    funext x k
    unfold gradient
    rw [(hasFDerivAt_apply (𝕜 := ℝ) (0 : Fin 3) x).fderiv]
    simp [Pi.single_apply, eq_comm]
  rw [e]
  refine basin_eq_empty continuousAt_const fun h => ?_
  have := congrFun h 0
  simp at this

/-! ### A degenerate critical point that is not a maximum -/

/-- The gradient of `x₀³/3 - (x₁² + x₂²)/2` (`gradient_fold`). -/
def foldFlow (x : Space) : Space :=
  ![x 0 ^ 2, -x 1, -x 2]

theorem gradient_fold : gradient (fun x : Space => x 0 ^ 3 / 3 - (x 1 ^ 2 + x 2 ^ 2) / 2) = foldFlow := by
  funext x k
  have c : ∀ i : Fin 3, HasFDerivAt (fun y : Space => y i) (ContinuousLinearMap.proj (R := ℝ)
      (φ := fun _ : Fin 3 => ℝ) i) x :=
    fun i => (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) i).hasFDerivAt
  have d : HasFDerivAt (fun y : Space => y 0 ^ 3 * (1 / 3) - (y 1 ^ 2 + y 2 ^ 2) * (1 / 2)) _ x :=
    (((c 0).pow 3).mul_const (1 / 3)).sub ((((c 1).pow 2).add ((c 2).pow 2)).mul_const (1 / 2))
  have e : (fun y : Space => y 0 ^ 3 / 3 - (y 1 ^ 2 + y 2 ^ 2) / 2)
      = fun y => y 0 ^ 3 * (1 / 3) - (y 1 ^ 2 + y 2 ^ 2) * (1 / 2) := by
    funext y
    ring
  unfold gradient
  rw [e, d.fderiv]
  fin_cases k <;> simp [foldFlow] <;> ring

/-- Its trajectory from a point with `x₀ ≤ 0`. -/
noncomputable def foldPath (x : Space) (t : ℝ) : Space :=
  ![x 0 / (1 - x 0 * t), x 1 * Real.exp (-t), x 2 * Real.exp (-t)]

/-- The whole half-space `x₀ ≤ 0` flows to the origin. -/
theorem fold_halfspace : {x : Space | x 0 ≤ 0} ⊆ basin foldFlow 0 := by
  intro x (hx : x 0 ≤ 0)
  have den : ∀ t : ℝ, 0 ≤ t → 0 < 1 - x 0 * t := fun t ht => by
    nlinarith [mul_nonpos_of_nonpos_of_nonneg hx ht]
  have ex : ∀ t : ℝ, HasDerivAt (fun τ : ℝ => Real.exp (-τ)) (-Real.exp (-t)) t := fun t =>
    ((hasDerivAt_neg t).exp).congr_deriv (by ring)
  refine ⟨foldPath x, ⟨?_, fun t ht => hasDerivAt_pi.2 fun k => ?_⟩, tendsto_pi_nhds.2 fun k => ?_⟩
  · funext k
    fin_cases k <;> simp [foldPath]
  · fin_cases k
    · have d : HasDerivAt (fun τ => 1 - x 0 * τ) (-x 0) t := by
        exact (((hasDerivAt_id t).const_mul (x 0)).const_sub 1).congr_deriv (by ring)
      have q := (hasDerivAt_const t (x 0)).div d (den t ht).ne'
      refine q.congr_deriv ?_
      change _ = (x 0 / (1 - x 0 * t)) ^ 2
      rw [div_pow]
      ring
    · refine ((ex t).const_mul (x 1)).congr_deriv ?_
      change x 1 * -Real.exp (-t) = -(x 1 * Real.exp (-t))
      ring
    · refine ((ex t).const_mul (x 2)).congr_deriv ?_
      change x 2 * -Real.exp (-t) = -(x 2 * Real.exp (-t))
      ring
  · have e1 : Tendsto (fun t : ℝ => Real.exp (-t)) atTop (𝓝 0) := Real.tendsto_exp_neg_atTop_nhds_zero
    fin_cases k
    · change Tendsto (fun t => x 0 / (1 - x 0 * t)) atTop (𝓝 0)
      rcases hx.eq_or_lt with z | neg
      · simp [z]
      · refine tendsto_const_nhds.div_atTop ?_
        have : Tendsto (fun t => 1 + (-x 0) * t) atTop atTop :=
          tendsto_atTop_add_const_left _ 1 (tendsto_id.const_mul_atTop (neg_pos.2 neg))
        exact this.congr fun t => by ring
    · have := e1.const_mul (x 1)
      rw [mul_zero] at this
      exact this
    · have := e1.const_mul (x 2)
      rw [mul_zero] at this
      exact this

/-- So a degenerate critical point that is not a maximum can have a basin of positive volume. -/
theorem fold_basin_pos : 0 < volume (basin foldFlow 0) := by
  have o : IsOpen {x : Space | x 0 < 0} := isOpen_lt (continuous_apply 0) continuous_const
  have ne : {x : Space | x 0 < 0}.Nonempty := ⟨![-1, 0, 0], by simp⟩
  exact lt_of_lt_of_le (o.measure_pos volume ne) (measure_mono fun x (hx : x 0 < 0) => fold_halfspace hx.le)

/-! ### A cusp -/

/-- The Euclidean distance from the origin. -/
noncomputable def radius (x : Space) : ℝ :=
  √(∑ k, x k ^ 2)

theorem radius_le (x : Space) : radius x ≤ 2 * ‖x‖ := by
  refine (Real.sqrt_le_left (by positivity)).2 ?_
  have := sum_sq_le_norm x
  norm_num at this
  nlinarith [sq_nonneg ‖x‖]

theorem radius_pos {x : Space} (h : x ≠ 0) : 0 < radius x := by
  refine Real.sqrt_pos.2 (lt_of_lt_of_le ?_ (sq_norm_le_sum x))
  exact pow_pos (norm_pos_iff.2 h) 2

theorem continuous_radius : Continuous radius :=
  (continuous_finsetSum _ fun k _ => (continuous_apply k).pow 2).sqrt

/-- **At a cusp the basin of `basinOf` collapses to the point itself.** Let `V 0 = 0` and let `V` point inward
near the origin with radial speed at least `c > 0`. A trajectory from another point would reach the origin in
finite time, where it cannot be differentiable with velocity `V 0 = 0`. -/
theorem cusp_basin (V : Space → Space) (h0 : V 0 = 0) {c δ : ℝ} (hc : 0 < c) (hδ : 0 < δ)
    (inward : ∀ x, x ≠ 0 → radius x < δ → ∑ k, x k * V x k ≤ -(c * radius x)) : basin V 0 = {0} := by
  refine Subset.antisymm (fun x ⟨γ, hγ, hl⟩ => ?_) (singleton_subset_iff.2 ?_)
  swap
  · have stay : Traj V 0 fun _ => 0 := ⟨rfl, fun t _ => by rw [h0]; exact hasDerivAt_const t 0⟩
    exact ⟨_, stay, tendsto_const_nhds⟩
  by_contra hx
  have hx' : x ≠ 0 := hx
  set r : ℝ → ℝ := fun t => radius (γ t) with hr
  have rc : ContinuousOn r (Ici 0) := continuous_radius.comp_continuousOn hγ.continuousOn
  have dr : ∀ t, 0 ≤ t → γ t ≠ 0 → r t < δ → ∃ d ≤ -c, HasDerivAt r d t := by
    intro t ht ne small
    have d := hasDerivAt_pi.1 (hγ.2 t ht)
    have s : HasDerivAt (fun u => ∑ k, γ u k ^ 2) (∑ k, 2 * γ t k * V (γ t) k) t := by
      refine HasDerivAt.fun_sum fun k _ => ((d k).pow 2).congr_deriv ?_
      norm_num
    have pos : 0 < radius (γ t) := radius_pos ne
    have snz : ∑ k, γ t k ^ 2 ≠ 0 := fun z => by
      unfold radius at pos
      rw [z, Real.sqrt_zero] at pos
      exact lt_irrefl _ pos
    refine ⟨_, ?_, s.sqrt snz⟩
    have e : ∑ k, 2 * γ t k * V (γ t) k = 2 * ∑ k, γ t k * V (γ t) k := by
      rw [Finset.mul_sum]
      exact Finset.sum_congr rfl fun k _ => by ring
    change _ / (2 * radius (γ t)) ≤ -c
    rw [e, div_le_iff₀ (by positivity)]
    have := inward _ ne small
    linarith
  have fall : ∀ a b : ℝ, 0 ≤ a → a ≤ b → (∀ t ∈ Ico a b, γ t ≠ 0 ∧ r t < δ) → r b + c * (b - a) ≤ r a := by
    intro a b ha hab good
    have anti : AntitoneOn (fun t => r t + c * t) (Icc a b) := by
      have inner : ∀ t ∈ interior (Icc a b), ∃ d ≤ -c, HasDerivAt r d t := by
        intro t ht
        rw [interior_Icc] at ht
        have g := good t ⟨ht.1.le, ht.2⟩
        exact dr t (ha.trans ht.1.le) g.1 g.2
      have sub : Icc a b ⊆ Ici (0 : ℝ) := fun t ht => le_trans ha ht.1
      have lin : Continuous fun t : ℝ => c * t := continuous_const.mul continuous_id
      refine antitoneOn_of_deriv_nonpos (convex_Icc a b) ((rc.mono sub).add lin.continuousOn)
        (fun t ht => ?_) fun t ht => ?_
      · obtain ⟨d, _, hd⟩ := inner t ht
        exact (hd.add ((hasDerivAt_id t).const_mul c)).differentiableAt.differentiableWithinAt
      · obtain ⟨d, le, hd⟩ := inner t ht
        have e : HasDerivAt (fun u => r u + c * u) (d + c * 1) t := hd.add ((hasDerivAt_id t).const_mul c)
        rw [e.deriv]
        linarith
    have := anti (left_mem_Icc.2 hab) (right_mem_Icc.2 hab) hab
    simp only at this
    linarith
  have rl : Tendsto r atTop (𝓝 0) := by
    have := (continuous_radius.tendsto 0).comp hl
    have z : radius 0 = 0 := by simp [radius]
    rwa [z] at this
  obtain ⟨N0, hN⟩ := eventually_atTop.1 (rl.eventually (gt_mem_nhds hδ))
  set N := max N0 0 with hNdef
  have N0' : 0 ≤ N := le_max_right _ _
  by_cases reach : ∃ t, 0 ≤ t ∧ γ t = 0
  swap
  · push Not at reach
    have rN : 0 ≤ r N := Real.sqrt_nonneg _
    set b := N + r N / c + 1 with hb
    have Nb : N ≤ b := by
      have := div_nonneg rN hc.le
      linarith
    have := fall N b N0' Nb fun t ht => ⟨reach t (N0'.trans ht.1), hN t ((le_max_left _ _).trans ht.1)⟩
    have e : c * (b - N) = r N + c := by
      rw [hb]
      field_simp
      ring
    have rb : 0 ≤ r b := Real.sqrt_nonneg _
    linarith
  · set Z : Set ℝ := Ici 0 ∩ γ ⁻¹' {0} with hZ
    have Zc : IsClosed Z := hγ.continuousOn.preimage_isClosed_of_isClosed isClosed_Ici isClosed_singleton
    have Zne : Z.Nonempty := by
      obtain ⟨t, ht, z⟩ := reach
      exact ⟨t, ht, z⟩
    have Zbd : BddBelow Z := ⟨0, fun t ht => ht.1⟩
    set T := sInf Z with hT
    have TZ : T ∈ Z := Zc.csInf_mem Zne Zbd
    have T0 : 0 ≤ T := TZ.1
    have zT : γ T = 0 := TZ.2
    have Tpos : 0 < T := by
      refine lt_of_le_of_ne T0 fun e => hx' ?_
      rw [← hγ.1, e, zT]
    have rT : r T = 0 := by simp [hr, zT, radius]
    have near : ∀ᶠ t in 𝓝 T, r t < δ := by
      have : ContinuousAt r T := continuous_radius.continuousAt.comp (hγ.2 T T0).continuousAt
      exact this.eventually_lt_const (by rw [rT]; exact hδ)
    have flat : ∀ᶠ t in 𝓝 T, ‖γ t‖ ≤ c / 4 * ‖t - T‖ := by
      have d := hγ.2 T T0
      rw [zT, h0, hasDerivAt_iff_isLittleO] at d
      refine (d.def (show 0 < c / 4 by linarith)).mono fun t ht => ?_
      simpa [zT] using ht
    obtain ⟨η, η0, hη⟩ := Metric.eventually_nhds_iff.1 (near.and flat)
    set h := min (η / 2) T with hh
    have h0' : 0 < h := lt_min (half_pos η0) Tpos
    have hT' : h ≤ T := min_le_right _ _
    have within : ∀ t ∈ Icc (T - h) T, dist t T < η := by
      intro t ht
      rw [Real.dist_eq, abs_of_nonpos (by linarith [ht.2])]
      have : h ≤ η / 2 := min_le_left _ _
      linarith [ht.1]
    have a0 : 0 ≤ T - h := by linarith
    have := fall (T - h) T a0 (by linarith) fun t ht => by
      refine ⟨fun z => ?_, (hη (within t ⟨ht.1, ht.2.le⟩)).1⟩
      have : T ≤ t := csInf_le Zbd ⟨a0.trans ht.1, z⟩
      exact absurd (lt_of_le_of_lt this ht.2) (lt_irrefl _)
    rw [rT, zero_add, sub_sub_cancel] at this
    have small := (hη (within (T - h) ⟨le_rfl, by linarith⟩)).2
    rw [sub_sub_cancel_left, norm_neg, Real.norm_eq_abs, abs_of_pos h0'] at small
    have : r (T - h) ≤ 2 * (c / 4 * h) := (radius_le _).trans (mul_le_mul_of_nonneg_left small zero_le_two)
    nlinarith [mul_pos hc h0']

/-- The density `exp(-2 r)`, the shape of a nuclear cusp. -/
noncomputable def cuspDensity (x : Space) : ℝ :=
  Real.exp (-(2 * radius x))

theorem cusp_gradient_zero : gradient cuspDensity 0 = 0 := by
  have max : IsLocalMax cuspDensity 0 := Eventually.of_forall fun y => by
    refine Real.exp_le_exp.2 (neg_le_neg (mul_le_mul_of_nonneg_left ?_ zero_le_two))
    have : radius 0 = 0 := by simp [radius]
    rw [this]
    exact Real.sqrt_nonneg _
  funext k
  unfold gradient
  rw [max.fderiv_eq_zero]
  rfl

theorem cusp_radial {x : Space} (hx : x ≠ 0) :
    ∑ k, x k * gradient cuspDensity x k = -(2 * radius x * cuspDensity x) := by
  have pos := radius_pos hx
  have snz : ∑ k, x k ^ 2 ≠ 0 := fun z => by
    unfold radius at pos
    rw [z, Real.sqrt_zero] at pos
    exact lt_irrefl _ pos
  have sm : DifferentiableAt ℝ cuspDensity x := by
    have s : DifferentiableAt ℝ (fun y : Space => ∑ k, y k ^ 2) x :=
      DifferentiableAt.fun_sum fun k _ => (differentiableAt_apply k x).pow 2
    exact ((s.sqrt snz).const_mul 2).neg.exp
  rw [← fderiv_apply_eq_sum]
  have line : HasDerivAt (fun t : ℝ => (1 + t) • x) x 0 := by
    simpa using ((hasDerivAt_id (0 : ℝ)).const_add 1).smul_const x
  have at0 : (1 + (0 : ℝ)) • x = x := by rw [add_zero, one_smul]
  have chain : HasDerivAt (fun t : ℝ => cuspDensity ((1 + t) • x)) (fderiv ℝ cuspDensity x x) 0 := by
    have := sm.hasFDerivAt
    rw [← at0] at this
    have := this.comp_hasDerivAt (0 : ℝ) line
    rwa [at0] at this
  have direct : HasDerivAt (fun t : ℝ => cuspDensity ((1 + t) • x)) (-(2 * radius x * cuspDensity x)) 0 := by
    have e : (fun t : ℝ => Real.exp (-(2 * ((1 + t) * radius x)))) =ᶠ[𝓝 0]
        fun t => cuspDensity ((1 + t) • x) := by
      refine Filter.eventually_of_mem (Ioi_mem_nhds (show (-1 : ℝ) < 0 by norm_num)) fun t (ht : -1 < t) => ?_
      have : radius ((1 + t) • x) = (1 + t) * radius x := by
        unfold radius
        simp only [Pi.smul_apply, smul_eq_mul, mul_pow]
        rw [← Finset.mul_sum, Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq (by linarith)]
      simp only [cuspDensity, this]
    have d : HasDerivAt (fun t : ℝ => Real.exp (-(2 * ((1 + t) * radius x))))
        (-(2 * radius x * cuspDensity x)) 0 := by
      have inner : HasDerivAt (fun t : ℝ => -(2 * ((1 + t) * radius x))) (-(2 * radius x)) 0 := by
        have := ((((hasDerivAt_id (0 : ℝ)).const_add 1).mul_const (radius x)).const_mul 2).neg
        refine (this.congr_of_eventuallyEq (Eventually.of_forall fun t => ?_)).congr_deriv ?_
        · simp
        · ring
      refine inner.exp.congr_deriv ?_
      simp only [add_zero, one_mul, cuspDensity]
      ring
    exact d.congr_of_eventuallyEq e.symm
  exact chain.unique direct

/-- **For the cusp density `exp(-2 r)` the basin of the origin, as defined, is the single point.** The density is
not differentiable there; the value `gradient cuspDensity 0 = 0` is the one Mathlib gives a missing derivative
(here it also follows from the maximum). With another value assigned at the origin the statement is not claimed.
This is one model density, not a solution of any equation. -/
theorem cuspDensity_basin : basin (gradient cuspDensity) 0 = {0} := by
  refine cusp_basin _ cusp_gradient_zero (c := 2 * Real.exp (-2)) (by positivity) one_pos fun x hx small => ?_
  rw [cusp_radial hx]
  have : Real.exp (-2) ≤ cuspDensity x := Real.exp_le_exp.2 (by linarith)
  have := mul_le_mul_of_nonneg_left this (mul_nonneg zero_le_two (radius_pos hx).le)
  linarith

end AimProofs.Basins
