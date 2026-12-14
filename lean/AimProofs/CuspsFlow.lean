/- Copyright (C) 2026 Eric Brown -/
/-
Basins and attractors at point singularities of a density, and the partition of space.

The gradient field of the density is not defined at a nucleus, and its trajectories arrive there in finite time, so
the basin of `AimProofs/Selector.lean` collapses to the point. Here the gradient is multiplied by a weight that is
positive away from the singular points and vanishes at them to fourth order. The product is continuously
differentiable on all of space, its basins are ordinary basins, and they consist exactly of the points whose
gradient trajectory arrives (in finite or infinite time) at the point.

This is a new definition beside the approved selector design, not a change of it. Departure from the approved
default (`POSTULATES.md` C4, C5): point singularities are admitted.

Register entries: E3 (non-nuclear attractors are included), F1, F5, F6.
-/
import AimProofs.CuspsClass
import AimProofs.BasinsPartition
import Mathlib.Analysis.Calculus.InverseFunctionTheorem.Deriv
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus

open MeasureTheory Filter Set Metric Matrix
open scoped Topology NNReal
open AimProofs.Core
open AimProofs.Basins

namespace AimProofs.Cusps

variable {n : ℕ} {S : Finset (Pt n)} {β : ℝ} {ρ : Pt n → ℝ}

/-! ### The weight and the regularised field -/

/-- The square of the Euclidean distance. -/
noncomputable def sqDist (p x : Pt n) : ℝ := ∑ k, (x k - p k) ^ 2

theorem sqDist_eq_rad_sq (p x : Pt n) : sqDist p x = rad p x ^ 2 :=
  (Real.sq_sqrt (Finset.sum_nonneg fun _ _ => sq_nonneg _)).symm

/-- The weight `∏ |x - p|⁴` over the singular points. -/
noncomputable def weight (S : Finset (Pt n)) (x : Pt n) : ℝ := ∏ p ∈ S, sqDist p x ^ 2

theorem contDiff_sqDist (p : Pt n) {m : WithTop ℕ∞} : ContDiff ℝ m (sqDist p) :=
  ContDiff.sum fun k _ => ((contDiff_coord k).sub contDiff_const).pow 2

theorem contDiff_weight (S : Finset (Pt n)) {m : WithTop ℕ∞} : ContDiff ℝ m (weight S) :=
  contDiff_prod fun p _ => (contDiff_sqDist p).pow 2

theorem weight_nonneg (S : Finset (Pt n)) (x : Pt n) : 0 ≤ weight S x :=
  Finset.prod_nonneg fun _ _ => sq_nonneg _

theorem weight_pos {x : Pt n} (hx : x ∉ S) : 0 < weight S x := by
  refine Finset.prod_pos fun p hp => pow_pos ?_ 2
  exact sumSq_sub_pos fun h => hx (h ▸ hp)

theorem weight_zero {p : Pt n} (hp : p ∈ S) : weight S p = 0 :=
  Finset.prod_eq_zero hp (by simp [sqDist])

/-- The gradient multiplied by the weight. At a point of `S` its value is zero whatever value Lean gives the
gradient there. -/
noncomputable def regField (S : Finset (Pt n)) (ρ : Pt n → ℝ) : Pt n → Pt n :=
  fun x => weight S x • gradient ρ x

theorem regField_apply (x : Pt n) (k : Fin (n + 1)) : regField S ρ x k = weight S x * pd k ρ x := rfl

theorem regField_zero_of_mem {p : Pt n} (hp : p ∈ S) : regField S ρ p = 0 := by
  simp [regField, weight_zero hp]

theorem regField_zero_of_critical {p : Pt n} (hp : gradient ρ p = 0) : regField S ρ p = 0 := by
  simp [regField, hp]

theorem pd_pow_two {f : Pt n → ℝ} {x : Pt n} (hf : DifferentiableAt ℝ f x) (i : Fin (n + 1)) :
    pd i (fun y => f y ^ 2) x = 2 * f x * pd i f x := by
  have : (fun y => f y ^ 2) = fun y => f y * f y := by
    funext y
    ring
  rw [this, pd_mul hf hf]
  ring

theorem pd_sqDist (p x : Pt n) (i : Fin (n + 1)) : pd i (sqDist p) x = 2 * (x i - p i) := by
  have d : ∀ k : Fin (n + 1), DifferentiableAt ℝ (fun y : Pt n => y k - p k) x := fun k =>
    ((contDiff_coord k (m := 1)).differentiable one_ne_zero x).sub_const _
  have c : ∀ k : Fin (n + 1), pd i (fun y : Pt n => y k - p k) x = if k = i then 1 else 0 := by
    intro k
    rw [← pd_coord_general k i x]
    unfold pd
    rw [fderiv_sub_const]
  unfold sqDist
  rw [pd_sum (f := fun k y => (y k - p k) ^ 2) Finset.univ (fun k _ => (d k).pow 2)]
  have : ∀ k, pd i (fun y : Pt n => (y k - p k) ^ 2) x = if k = i then 2 * (x i - p i) else 0 := by
    intro k
    rw [pd_pow_two (d k), c]
    split_ifs with h
    · rw [h, mul_one]
    · rw [mul_zero]
  simp [this]
where
  pd_coord_general (k i : Fin (n + 1)) (x : Pt n) :
      pd i (fun y : Pt n => y k) x = if k = i then 1 else 0 := by
    unfold pd
    rw [show (fun y : Pt n => y k) = ⇑(ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin (n + 1) => ℝ) k) from rfl,
      ContinuousLinearMap.fderiv]
    simp [Pi.single_apply]

/-- Near a point of `S` the weight is `O(r⁴)` and its derivatives are `O(r³)`. -/
theorem weight_bounds {p : Pt n} (hp : p ∈ S) :
    SingBound {p} (-4) (weight S) ∧ ∀ i, SingBound {p} (-3) (pd i (weight S)) := by
  classical
  set R : Pt n → ℝ := fun x => ∏ q ∈ S.erase p, sqDist q x ^ 2 with hR
  have cR : ContDiff ℝ 1 R := contDiff_prod fun q _ => (contDiff_sqDist q).pow 2
  have e : weight S = fun x => sqDist p x ^ 2 * R x := by
    funext x
    exact (Finset.mul_prod_erase S (fun q => sqDist q x ^ 2) hp).symm
  have power : ∀ k : ℕ, SingBound {p} (-(k : ℝ)) (fun x => rad p x ^ k) := by
    intro k q hq
    rw [Finset.mem_singleton.1 hq]
    refine ⟨1, Eventually.of_forall fun x => ?_⟩
    rw [neg_neg, Real.rpow_natCast, one_mul, Real.norm_of_nonneg (pow_nonneg (rad_nonneg _ _) _)]
  have four : SingBound {p} (-4) (fun x => sqDist p x ^ 2) := by
    refine (by simpa using power 4 : SingBound {p} (-4) (fun x => rad p x ^ 4)).congr fun x _ => ?_
    rw [sqDist_eq_rad_sq]
    ring
  have bR : SingBound {p} 0 R := SingBound.of_continuous fun _ _ => cR.continuous.continuousAt
  refine ⟨?_, fun i => ?_⟩
  · rw [e]
    simpa only [add_zero] using four.mul bR
  have three : SingBound {p} (-3) (fun x => 4 * sqDist p x * (x i - p i)) := by
    have b : SingBound {p} (-3) (fun x => rad p x ^ 3) := by simpa using power 3
    refine b.of_le 4 (by norm_num) fun x _ => ?_
    simp only [Real.norm_eq_abs, abs_mul, sqDist_eq_rad_sq, abs_of_nonneg (pow_nonneg (rad_nonneg p x) 3),
      abs_of_nonneg (sq_nonneg (rad p x)), abs_of_nonneg (by norm_num : (0:ℝ) ≤ 4)]
    have := mul_le_mul_of_nonneg_left (abs_sub_le_rad p x i) (by positivity : (0:ℝ) ≤ 4 * rad p x ^ 2)
    calc 4 * rad p x ^ 2 * |x i - p i| ≤ 4 * rad p x ^ 2 * rad p x := this
      _ = 4 * rad p x ^ 3 := by ring
  have pR : SingBound {p} 0 (pd i R) :=
    SingBound.of_continuous fun _ _ => (contDiff_pd (m := 0) cR (by norm_num) i).continuous.continuousAt
  have t1 : SingBound {p} (-3) (fun x => 4 * sqDist p x * (x i - p i) * R x) := by
    simpa only [add_zero] using three.mul bR
  have t2 : SingBound {p} (-3) (fun x => sqDist p x ^ 2 * pd i R x) := by
    have := four.mul pR
    rw [add_zero] at this
    exact this.weaken (by norm_num)
  refine (t1.add t2).congr fun x _ => ?_
  have d : DifferentiableAt ℝ (sqDist p) x := (contDiff_sqDist p (m := 1)).differentiable one_ne_zero x
  rw [e, pd_mul (d.fun_pow 2) (cR.differentiable one_ne_zero x), pd_pow_two d, pd_sqDist]
  ring

theorem tendsto_zero_of_singBound {E : Type*} [NormedAddCommGroup E] {p : Pt n} {α : ℝ} {f : Pt n → E}
    (h : SingBound {p} α f) (hα : α < 0) : Tendsto f (𝓝[≠] p) (𝓝 0) := by
  obtain ⟨M, hM⟩ := h p (Finset.mem_singleton_self p)
  refine squeeze_zero_norm' hM ?_
  have pos : 0 < -α := neg_pos.2 hα
  have := ((Real.continuous_rpow_const pos.le).tendsto 0).comp (tendsto_rad p)
  rw [Real.zero_rpow pos.ne'] at this
  have := this.const_mul M
  rw [mul_zero] at this
  exact this.mono_left nhdsWithin_le_nhds

theorem SingBound.restrict_point {E : Type*} [Norm E] {p : Pt n} {α : ℝ} {f : Pt n → E} (h : SingBound S α f)
    (hp : p ∈ S) : SingBound {p} α f := fun q hq => by
  rw [Finset.mem_singleton.1 hq]
  exact h p hp

theorem eventually_notMem_nhdsNE (p : Pt n) : ∀ᶠ x in 𝓝[≠] p, x ∉ S := by
  have cl : IsClosed ((S : Set (Pt n)) \ {p}) := (S.finite_toSet.sdiff).isClosed
  have : ∀ᶠ x in 𝓝 p, x ∉ (S : Set (Pt n)) \ {p} := cl.isOpen_compl.mem_nhds (by simp)
  filter_upwards [this.filter_mono nhdsWithin_le_nhds, self_mem_nhdsWithin] with x h1 h2 h3
  exact h1 ⟨h3, h2⟩

/-- A function continuously differentiable away from a point, tending to its value zero fast enough, with all
partial derivatives tending to zero, is differentiable at the point with derivative zero, and its partial
derivatives are continuous there. -/
theorem contDiff_of_flat (S : Finset (Pt n)) (g : Pt n → ℝ) (smooth : ∀ x, x ∉ S → ContDiffAt ℝ 1 g x)
    (zero : ∀ p ∈ S, g p = 0) {γ : ℝ} (hγ : γ < -1) (val : SingBound S γ g)
    (der : ∀ p ∈ S, ∀ i, Tendsto (pd i g) (𝓝[≠] p) (𝓝 0)) : ContDiff ℝ 1 g := by
  have flat : ∀ p ∈ S, HasFDerivAt g (0 : Pt n →L[ℝ] ℝ) p := by
    intro p hp
    rw [hasFDerivAt_iff_isLittleO_nhds_zero]
    simp only [zero p hp, sub_zero, ContinuousLinearMap.zero_apply]
    obtain ⟨M, hM⟩ := val p hp
    set C : ℝ := Real.sqrt (n + 1) with hC
    have radle : ∀ h : Pt n, rad p (p + h) ≤ C * ‖h‖ := by
      intro h
      have : ∑ k, ((p + h) k - p k) ^ 2 ≤ (n + 1) * ‖h‖ ^ 2 := by
        have each : ∀ k, ((p + h) k - p k) ^ 2 ≤ ‖h‖ ^ 2 := by
          intro k
          rw [Pi.add_apply, add_sub_cancel_left, ← sq_abs, ← Real.norm_eq_abs]
          exact pow_le_pow_left₀ (norm_nonneg _) (norm_le_pi_norm h k) 2
        refine (Finset.sum_le_sum fun k _ => each k).trans_eq ?_
        simp
      unfold rad
      refine (Real.sqrt_le_sqrt this).trans_eq ?_
      rw [Real.sqrt_mul (by positivity), Real.sqrt_sq (norm_nonneg _)]
    have shift : Tendsto (fun h : Pt n => p + h) (𝓝[≠] 0) (𝓝[≠] p) := by
      refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
      · have : Tendsto (fun h : Pt n => p + h) (𝓝 0) (𝓝 (p + 0)) := tendsto_const_nhds.add tendsto_id
        rw [add_zero] at this
        exact this.mono_left nhdsWithin_le_nhds
      · filter_upwards [self_mem_nhdsWithin] with h hh
        simpa using hh
    have pos : 0 < -γ - 1 := by linarith
    have small : Tendsto (fun h : Pt n => |M| * (C ^ (-γ) * ‖h‖ ^ (-γ - 1))) (𝓝 0) (𝓝 0) := by
      have := ((Real.continuous_rpow_const pos.le).tendsto 0).comp (tendsto_norm_zero (E := Pt n))
      rw [Real.zero_rpow pos.ne'] at this
      have := (this.const_mul (C ^ (-γ))).const_mul |M|
      simpa only [mul_zero, Function.comp_def] using this
    rw [Asymptotics.isLittleO_iff]
    intro ε hε
    have ev : ∀ᶠ h in 𝓝[≠] (0 : Pt n), ‖g (p + h)‖ ≤ ε * ‖h‖ := by
      filter_upwards [shift.eventually hM, (small.eventually (gt_mem_nhds hε)).filter_mono nhdsWithin_le_nhds,
        self_mem_nhdsWithin] with h b s (ne : h ≠ 0)
      have np : 0 < ‖h‖ := norm_pos_iff.2 ne
      have C0 : 0 ≤ C := Real.sqrt_nonneg _
      refine b.trans ?_
      have pw : rad p (p + h) ^ (-γ) ≤ (C * ‖h‖) ^ (-γ) :=
        Real.rpow_le_rpow (rad_nonneg _ _) (radle h) (by linarith)
      have eq : (C * ‖h‖) ^ (-γ) = C ^ (-γ) * ‖h‖ ^ (-γ - 1) * ‖h‖ := by
        have : ‖h‖ ^ (-γ) = ‖h‖ ^ (-γ - 1) * ‖h‖ := by
          rw [← Real.rpow_add_one np.ne']
          ring_nf
        rw [Real.mul_rpow C0 np.le, this, mul_assoc]
      calc M * rad p (p + h) ^ (-γ) ≤ |M| * rad p (p + h) ^ (-γ) :=
            mul_le_mul_of_nonneg_right (le_abs_self _) (Real.rpow_nonneg (rad_nonneg _ _) _)
        _ ≤ |M| * (C * ‖h‖) ^ (-γ) := mul_le_mul_of_nonneg_left pw (abs_nonneg _)
        _ = |M| * (C ^ (-γ) * ‖h‖ ^ (-γ - 1)) * ‖h‖ := by rw [eq]; ring
        _ ≤ ε * ‖h‖ := mul_le_mul_of_nonneg_right s.le np.le
    rw [eventually_nhdsWithin_iff] at ev
    filter_upwards [ev] with h hh
    by_cases e : h = 0
    · subst e
      simp [zero p hp]
    · exact hh e
  have diff : Differentiable ℝ g := by
    intro x
    by_cases hx : x ∈ S
    · exact (flat x hx).differentiableAt
    · exact (smooth x hx).differentiableAt one_ne_zero
  have partials : ∀ i, Continuous (pd i g) := by
    intro i
    refine continuous_iff_continuousAt.2 fun x => ?_
    by_cases hx : x ∈ S
    · have v : pd i g x = 0 := by
        unfold pd
        rw [(flat x hx).fderiv]
        rfl
      rw [ContinuousAt, v, ← nhdsNE_sup_pure x, tendsto_sup]
      refine ⟨der x hx i, ?_⟩
      rw [tendsto_pure_left]
      intro s hs
      rw [v]
      exact mem_of_mem_nhds hs
    · exact (contDiffAt_pd (m := 0) (smooth x hx) (by norm_num) i).continuousAt
  rw [contDiff_one_iff_fderiv]
  refine ⟨diff, ?_⟩
  have e : fderiv ℝ g = fun x => ∑ i, pd i g x • (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin (n + 1) => ℝ) i) := by
    funext x
    refine ContinuousLinearMap.ext fun v => ?_
    conv_lhs => rw [pi_eq_sum_univ' v]
    simp only [map_sum, map_smul, smul_eq_mul, ContinuousLinearMap.coe_sum', Finset.sum_apply,
      ContinuousLinearMap.coe_smul', Pi.smul_apply, ContinuousLinearMap.proj_apply, pd]
    exact Finset.sum_congr rfl fun i _ => mul_comm _ _
  rw [e]
  exact continuous_finsetSum _ fun i _ => (partials i).smul continuous_const

/-- **The weighted gradient field is continuously differentiable on all of space** for every density of the class
with strength `β < 3`.

Hypotheses: `h` is F1. Register: F1. -/
theorem contDiff_regField (h : Singular S β ρ) (hβ : β < 3) : ContDiff ℝ 1 (regField S ρ) := by
  refine contDiff_pi.2 fun k => ?_
  have e : (fun x => regField S ρ x k) = fun x => weight S x * pd k ρ x := rfl
  rw [e]
  refine contDiff_of_flat S _ (fun x hx => (contDiff_weight S).contDiffAt.mul (h.contDiffAt_grad hx k))
    (fun p hp => by rw [weight_zero hp, zero_mul]) (γ := -4 + β) (by linarith) ?_ (fun p hp i => ?_)
  · intro p hp
    have := (weight_bounds hp).1.mul ((h.grad k).restrict_point hp)
    exact this p (Finset.mem_singleton_self p)
  have a : SingBound {p} (-3 + β) (fun x => pd i (weight S) x * pd k ρ x) :=
    ((weight_bounds hp).2 i).mul ((h.grad k).restrict_point hp)
  have b : SingBound {p} (-3 + β) (fun x => weight S x * pd i (pd k ρ) x) := by
    have := (weight_bounds hp).1.mul ((h.hess i k).restrict_point hp)
    rwa [show (-4 : ℝ) + (β + 1) = -3 + β by ring] at this
  refine (tendsto_zero_of_singBound (a.add b) (by linarith)).congr' ?_
  filter_upwards [eventually_notMem_nhdsNE (S := S) p] with x hx
  exact (pd_mul ((contDiff_weight S (m := 1)).differentiable one_ne_zero x)
    ((h.contDiffAt_grad hx k).differentiableAt one_ne_zero) i).symm

/-! ### Atoms -/

/-- **The atom of a point** (a point of `S`, or a critical point away from `S`): its basin under the weighted
gradient field. `mem_atom_iff_reaches` says what this is in terms of the gradient itself. -/
noncomputable def cuspAtom (S : Finset (Pt n)) (ρ : Pt n → ℝ) (p : Pt n) : Set (Pt n) :=
  basin (regField S ρ) p

/-- `x` reaches `p` along the gradient: there is a trajectory of `x' = ∇ρ(x)` from `x` avoiding `S`, either up to a
finite time at which it tends to `p`, or for all later times, tending to `p`. The value of the gradient on `S` is
never used. -/
def Reaches (S : Finset (Pt n)) (ρ : Pt n → ℝ) (x p : Pt n) : Prop :=
  (∃ T : ℝ, 0 < T ∧ ∃ γ : ℝ → Pt n, γ 0 = x ∧
      (∀ t ∈ Ico 0 T, γ t ∉ S ∧ HasDerivAt γ (gradient ρ (γ t)) t) ∧ Tendsto γ (𝓝[<] T) (𝓝 p)) ∨
    ∃ γ : ℝ → Pt n, γ 0 = x ∧ (∀ t, 0 ≤ t → γ t ∉ S ∧ HasDerivAt γ (gradient ρ (γ t)) t) ∧
      Tendsto γ atTop (𝓝 p)

/-- A trajectory of a continuously differentiable field that starts away from an equilibrium cannot reach it in
bounded time. -/
theorem not_tendsto_equilibrium {V : Pt n → Pt n} (hV : ContDiff ℝ 1 V) {p : Pt n} (hp : V p = 0) {η : ℝ → Pt n}
    {s : ℝ} (s0 : 0 < s) (hη : ∀ t ∈ Ico 0 s, HasDerivAt η (V (η t)) t) (hl : Tendsto η (𝓝[<] s) (𝓝 p))
    (ne : η 0 ≠ p) {R : ℝ} (hR : ∀ t ∈ Ico 0 s, η t ∈ closedBall 0 R) : False := by
  obtain ⟨K, hK⟩ := exists_lipschitzOnWith_ball hV (max R ‖p‖)
  have bound : ∀ t ∈ Ico 0 s, dist (η 0) p ≤ dist (η t) p * Real.exp (K * s) := by
    intro t ht
    have sub : ∀ u ∈ Icc 0 t, u ∈ Ico 0 s := fun u hu => ⟨hu.1, lt_of_le_of_lt hu.2 ht.2⟩
    have := dist_backward (V := V) ht.1 hK (γ := η) (δ := fun _ => p) (fun u hu => hη u (sub u hu))
      (fun u _ => by rw [hp]; exact hasDerivAt_const u p)
      (fun u hu => closedBall_subset_closedBall (le_max_left _ _) (hR u (sub u hu)))
      (fun _ _ => by
        rw [mem_closedBall, dist_zero_right]
        exact le_max_right _ _)
    refine this.trans (mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 ?_) dist_nonneg)
    exact mul_le_mul_of_nonneg_left ht.2.le K.2
  have lim : Tendsto (fun t => dist (η t) p * Real.exp (K * s)) (𝓝[<] s) (𝓝 (dist p p * Real.exp (K * s))) :=
    (hl.dist tendsto_const_nhds).mul_const _
  rw [dist_self, zero_mul] at lim
  have : dist (η 0) p ≤ 0 :=
    ge_of_tendsto lim (by
      filter_upwards [Ioo_mem_nhdsLT s0] with t ht
      exact bound t ⟨ht.1.le, ht.2⟩)
  exact ne (dist_le_zero.1 this)

/-- **Change of time.** For a positive continuous speed on an open interval containing `0`, the primitive has an
inverse with the reciprocal derivative. -/
theorem exists_timeChange {J : Set ℝ} (opn : IsOpen J) (cvx : OrdConnected J) (h0 : (0 : ℝ) ∈ J) {m : ℝ → ℝ}
    (cm : ContinuousOn m J) (pm : ∀ s ∈ J, 0 < m s) :
    ∃ τ σ : ℝ → ℝ, τ 0 = 0 ∧ StrictMonoOn τ J ∧ ContinuousOn τ J ∧ (∀ s ∈ J, σ (τ s) = s) ∧
      ∀ s ∈ J, HasDerivAt σ (m s)⁻¹ (τ s) := by
  classical
  set τ : ℝ → ℝ := fun s => ∫ u in (0 : ℝ)..s, m u with hτ
  have D : ∀ s ∈ J, HasStrictDerivAt τ (m s) s := by
    intro s hs
    have sub : uIcc 0 s ⊆ J := cvx.uIcc_subset h0 hs
    exact intervalIntegral.integral_hasStrictDerivAt_right ((cm.mono sub).intervalIntegrable)
      (cm.stronglyMeasurableAtFilter opn s hs) (cm.continuousAt (opn.mem_nhds hs))
  have cτ : ContinuousOn τ J := fun s hs => (D s hs).hasDerivAt.continuousAt.continuousWithinAt
  have mono : StrictMonoOn τ J := by
    refine strictMonoOn_of_deriv_pos cvx.convex cτ fun s hs => ?_
    rw [opn.interior_eq] at hs
    rw [(D s hs).hasDerivAt.deriv]
    exact pm s hs
  refine ⟨τ, Function.invFunOn τ J, by simp [hτ], mono, cτ, fun s hs => mono.injOn.leftInvOn_invFunOn hs, ?_⟩
  intro s hs
  have ne : m s ≠ 0 := (pm s hs).ne'
  set g := (D s hs).localInverse τ (m s) s ne with hg
  have dg : HasDerivAt g (m s)⁻¹ (τ s) := ((D s hs).to_localInverse ne).hasDerivAt
  refine dg.congr_of_eventuallyEq ?_
  have right : ∀ᶠ y in 𝓝 (τ s), τ (g y) = y := ((D s hs).hasStrictFDerivAt_equiv ne).eventually_right_inverse
  have gs : g (τ s) = s := (((D s hs).hasStrictFDerivAt_equiv ne).eventually_left_inverse).self_of_nhds
  have inJ : ∀ᶠ y in 𝓝 (τ s), g y ∈ J := by
    have := dg.continuousAt.tendsto
    rw [gs] at this
    exact this.eventually (opn.mem_nhds hs)
  filter_upwards [right, inJ] with y a b
  conv_lhs => rw [← a]
  exact mono.injOn.leftInvOn_invFunOn b

/-- A trajectory of the weighted field from outside `S` never meets `S`. -/
theorem traj_notMem (hV : ContDiff ℝ 1 (regField S ρ)) {x : Pt n} (hx : x ∉ S) {η : ℝ → Pt n}
    (hη : Traj (regField S ρ) x η) {t : ℝ} (ht : 0 ≤ t) : η t ∉ S := by
  intro hm
  have z := regField_zero_of_mem (ρ := ρ) hm
  obtain ⟨R, hR⟩ := hη.exists_bound_Icc t
  obtain ⟨K, hK⟩ := exists_lipschitzOnWith_ball hV (max R ‖η t‖)
  have := dist_backward (V := regField S ρ) ht hK (γ := η) (δ := fun _ => η t) (fun u hu => hη.2 u hu.1)
    (fun u _ => by rw [z]; exact hasDerivAt_const u _)
    (fun u hu => closedBall_subset_closedBall (le_max_left _ _) (hR u hu))
    (fun _ _ => by
      rw [mem_closedBall, dist_zero_right]
      exact le_max_right _ _)
  rw [dist_self, zero_mul, hη.1] at this
  have e : x = η t := dist_le_zero.1 this
  exact hx (e ▸ hm)

theorem reaches_of_mem_atom (hV : ContDiff ℝ 1 (regField S ρ)) {x p : Pt n} (hx : x ∉ S)
    (h : x ∈ cuspAtom S ρ p) : Reaches S ρ x p := by
  obtain ⟨η, hη, hl⟩ := h
  set m : ℝ → ℝ := fun s => weight S (η (max s 0)) with hm
  have cη : Continuous fun s => η (max s 0) :=
    hη.continuousOn.comp_continuous (continuous_id.max continuous_const) fun s => le_max_right s 0
  have cm : Continuous m := (contDiff_weight S (m := 0)).continuous.comp cη
  have pm : ∀ s, 0 < m s := fun s => weight_pos (traj_notMem hV hx hη (le_max_right s 0))
  obtain ⟨τ, σ, τ0, mono, cτ, left, deriv⟩ :=
    exists_timeChange isOpen_univ ordConnected_univ (mem_univ 0) cm.continuousOn (fun s _ => pm s)
  have mono' : StrictMono τ := fun a b hab => mono (mem_univ a) (mem_univ b) hab
  have cτ' : Continuous τ := continuousOn_univ.1 cτ
  have σ0 : σ 0 = 0 := by
    have := left 0 (mem_univ 0)
    rwa [τ0] at this
  have onto : ∀ t, 0 ≤ t → (∃ s, t < τ s) → ∃ s, 0 ≤ s ∧ τ s = t := by
    rintro t ht ⟨u, hu⟩
    have u0 : 0 ≤ u := by
      refine le_of_not_gt fun c => ?_
      have := mono' c
      rw [τ0] at this
      linarith
    obtain ⟨s, hs, e⟩ := intermediate_value_Icc u0 cτ'.continuousOn (show t ∈ Icc (τ 0) (τ u) by
      rw [τ0]
      exact ⟨ht, hu.le⟩)
    exact ⟨s, hs.1, e⟩
  have solves : ∀ s, 0 ≤ s → HasDerivAt (fun t => η (σ t)) (gradient ρ (η s)) (τ s) ∧ σ (τ s) = s := by
    intro s hs
    have e := left s (mem_univ s)
    refine ⟨?_, e⟩
    have dη : HasDerivAt η (regField S ρ (η s)) (σ (τ s)) := by
      rw [e]
      exact hη.2 s hs
    have := dη.scomp (τ s) (deriv s (mem_univ s))
    have w : m s = weight S (η s) := by simp only [hm, max_eq_left hs]
    rw [w, regField, inv_smul_smul₀ (weight_pos (traj_notMem hV hx hη hs)).ne'] at this
    exact this
  have piece : ∀ t, 0 ≤ t → (∃ s, t < τ s) →
      η (σ t) ∉ S ∧ HasDerivAt (fun t => η (σ t)) (gradient ρ (η (σ t))) t := by
    intro t ht hu
    obtain ⟨s, s0, rfl⟩ := onto t ht hu
    obtain ⟨d, e⟩ := solves s s0
    rw [e]
    exact ⟨traj_notMem hV hx hη s0, d⟩
  have start : η (σ 0) = x := by rw [σ0, hη.1]
  have past : ∀ M t, τ M < t → (∃ s, t < τ s) → 0 ≤ t → M < σ t := by
    intro M t hM hu ht
    obtain ⟨s, s0, rfl⟩ := onto t ht hu
    rw [left s (mem_univ s)]
    exact mono'.lt_iff_lt.1 hM
  by_cases bdd : BddAbove (range τ)
  · set T := ⨆ s, τ s with hT
    have lt : ∀ s, τ s < T := fun s =>
      lt_of_lt_of_le (mono' (lt_add_one s)) (le_ciSup bdd (s + 1))
    have T0 : 0 < T := τ0 ▸ lt 0
    have below : ∀ t < T, ∃ s, t < τ s := fun t ht => exists_lt_of_lt_ciSup ht
    refine Or.inl ⟨T, T0, fun t => η (σ t), start, fun t ht => piece t ht.1 (below t ht.2), ?_⟩
    refine hl.comp (tendsto_atTop.2 fun M => ?_)
    filter_upwards [Ioo_mem_nhdsLT (max_lt (lt M) T0)] with t ht
    exact (past M t (lt_of_le_of_lt (le_max_left _ _) ht.1) (below t ht.2)
      (le_of_lt (lt_of_le_of_lt (le_max_right _ _) ht.1))).le
  · have above : ∀ t : ℝ, ∃ s, t < τ s := by
      intro t
      obtain ⟨_, ⟨s, rfl⟩, h⟩ := not_bddAbove_iff.1 bdd t
      exact ⟨s, h⟩
    refine Or.inr ⟨fun t => η (σ t), start, fun t ht => piece t ht (above t), ?_⟩
    refine hl.comp (tendsto_atTop.2 fun M => ?_)
    filter_upwards [eventually_gt_atTop (τ M), eventually_ge_atTop (0 : ℝ)] with t h1 h2
    exact (past M t h1 (above t) h2).le

/-- The converse step for either kind of arrival: a gradient trajectory on `J ∩ [0, ∞)` avoiding `S`, tending along
`l` to a zero `p` of the weighted field, gives a trajectory of the weighted field tending to `p`. -/
theorem mem_atom_of_arrival (hV : ContDiff ℝ 1 (regField S ρ)) {x p : Pt n} (hp : regField S ρ p = 0)
    (ne : x ≠ p) {J : Set ℝ} (opn : IsOpen J) (cvx : OrdConnected J) (h0 : (0 : ℝ) ∈ J) {γ : ℝ → Pt n}
    (start : γ 0 = x) (sol : ∀ t ∈ J, 0 ≤ t → γ t ∉ S ∧ HasDerivAt γ (gradient ρ (γ t)) t)
    {l : Filter ℝ} [l.NeBot]
    (exh : ∀ t ∈ J, ∀ F : ℝ → Prop, (∀ᶠ u in l, F u) → ∃ u, t < u ∧ u ∈ J ∧ F u)
    {R : ℝ} (hR : ∀ t ∈ J, 0 ≤ t → γ t ∈ closedBall 0 R)
    (approach : ∀ σ : ℝ → ℝ, (∀ᶠ s in atTop, σ s ∈ J ∧ 0 ≤ σ s) → (∀ t ∈ J, ∀ᶠ s in atTop, t < σ s) →
      Tendsto (fun s => γ (σ s)) atTop (𝓝 p))
    (final : ∀ (τ : ℝ → ℝ) (σ : ℝ → ℝ) (B : ℝ), 0 < B → StrictMonoOn τ J → (∀ s ∈ J, σ (τ s) = s) →
      (∀ y, 0 ≤ y → y < B → ∃ u ∈ J, 0 ≤ u ∧ τ u = y) → (∀ u ∈ J, 0 ≤ u → τ u < B) →
      (∀ t ∈ J, ∀ᶠ y in 𝓝[<] B, t < σ y) → (∀ᶠ y in 𝓝[<] B, σ y ∈ J ∧ 0 ≤ σ y) →
      Tendsto (fun y => γ (σ y)) (𝓝[<] B) (𝓝 p)) :
    x ∈ cuspAtom S ρ p := by
  classical
  set J' : Set ℝ := J
  set m : ℝ → ℝ := fun s => (weight S (γ (max s 0)))⁻¹ with hm
  have maxJ : ∀ s ∈ J, max s 0 ∈ J := by
    intro s hs
    rcases le_total s 0 with c | c
    · rwa [max_eq_right c]
    · rwa [max_eq_left c]
  have pw : ∀ s ∈ J, 0 < weight S (γ (max s 0)) := fun s hs =>
    weight_pos (sol _ (maxJ s hs) (le_max_right s 0)).1
  have cm : ContinuousOn m J := by
    refine ContinuousOn.inv₀ ?_ fun s hs => (pw s hs).ne'
    refine (contDiff_weight S (m := 0)).continuous.comp_continuousOn ?_
    intro s hs
    have d := (sol _ (maxJ s hs) (le_max_right s 0)).2.continuousAt
    exact (d.comp (f := fun u : ℝ => max u 0) (continuous_id.max continuous_const).continuousAt).continuousWithinAt
  obtain ⟨τ, σ, τ0, mono, cτ, left, deriv⟩ :=
    exists_timeChange opn cvx h0 cm (fun s hs => inv_pos.2 (pw s hs))
  have σ0 : σ 0 = 0 := by
    have := left 0 h0
    rwa [τ0] at this
  have nonneg : ∀ u ∈ J, 0 ≤ τ u → 0 ≤ u := by
    intro u hu h
    refine le_of_not_gt fun c => ?_
    have := mono hu h0 c
    rw [τ0] at this
    linarith
  have solves : ∀ u ∈ J, 0 ≤ u → HasDerivAt (fun s => γ (σ s)) (regField S ρ (γ u)) (τ u) ∧ σ (τ u) = u := by
    intro u hu u0
    have e := left u hu
    refine ⟨?_, e⟩
    have dγ : HasDerivAt γ (gradient ρ (γ u)) (σ (τ u)) := by
      rw [e]
      exact (sol u hu u0).2
    have := dγ.scomp (τ u) (deriv u hu)
    have w : (m u)⁻¹ = weight S (γ u) := by simp only [hm, max_eq_left u0, inv_inv]
    rw [w] at this
    exact this
  have onto : ∀ y, 0 ≤ y → (∃ v ∈ J, 0 ≤ v ∧ y < τ v) → ∃ u ∈ J, 0 ≤ u ∧ τ u = y := by
    rintro y hy ⟨v, hv, v0, hlt⟩
    have sub : Icc 0 v ⊆ J := cvx.out h0 hv
    obtain ⟨u, hu, e⟩ := intermediate_value_Icc v0 (cτ.mono sub) (show y ∈ Icc (τ 0) (τ v) by
      rw [τ0]
      exact ⟨hy, hlt.le⟩)
    exact ⟨u, sub hu, hu.1, e⟩
  have piece : ∀ y, 0 ≤ y → (∃ v ∈ J, 0 ≤ v ∧ y < τ v) →
      HasDerivAt (fun s => γ (σ s)) (regField S ρ (γ (σ y))) y ∧ σ y ∈ J ∧ 0 ≤ σ y := by
    intro y hy hv
    obtain ⟨u, hu, u0, rfl⟩ := onto y hy hv
    obtain ⟨d, e⟩ := solves u hu u0
    rw [e]
    exact ⟨d, hu, u0⟩
  have past : ∀ t ∈ J, ∀ y, 0 ≤ y → τ t < y → (∃ v ∈ J, 0 ≤ v ∧ y < τ v) → t < σ y := by
    intro t ht y hy h hv
    obtain ⟨u, hu, u0, rfl⟩ := onto y hy hv
    rw [left u hu]
    exact (mono.lt_iff_lt ht hu).1 h
  have start' : γ (σ 0) = x := by rw [σ0, start]
  -- the new time is unbounded
  have unb : ∀ y : ℝ, ∃ v ∈ J, 0 ≤ v ∧ y < τ v := by
    by_contra c
    push Not at c
    obtain ⟨y0, hy0⟩ := c
    set A : Set ℝ := τ '' (J ∩ Ici 0) with hA
    have neA : A.Nonempty := ⟨τ 0, mem_image_of_mem τ ⟨h0, self_mem_Ici⟩⟩
    have bddA : BddAbove A := ⟨y0, by
      rintro _ ⟨v, hv, rfl⟩
      exact hy0 v hv.1 hv.2⟩
    set B := sSup A with hB
    have ltB : ∀ u ∈ J, 0 ≤ u → τ u < B := by
      intro u hu u0
      obtain ⟨v, huv, hv, _⟩ := exh u hu (fun _ => True) (Eventually.of_forall fun _ => trivial)
      exact lt_of_lt_of_le (mono hu hv huv)
        (le_csSup bddA (mem_image_of_mem τ ⟨hv, u0.trans huv.le⟩))
    have B0 : 0 < B := τ0 ▸ ltB 0 h0 le_rfl
    have below : ∀ y < B, ∃ v ∈ J, 0 ≤ v ∧ y < τ v := by
      intro y hy
      obtain ⟨_, ⟨v, hv, rfl⟩, h⟩ := exists_lt_of_lt_csSup neA hy
      exact ⟨v, hv.1, hv.2, h⟩
    have cofB : ∀ t ∈ J, ∀ᶠ y in 𝓝[<] B, t < σ y := by
      intro t ht
      have mt := maxJ t ht
      filter_upwards [Ioo_mem_nhdsLT (max_lt (ltB _ mt (le_max_right t 0)) B0)] with y hy
      exact lt_of_le_of_lt (le_max_left t 0)
        (past _ mt y (le_of_lt (lt_of_le_of_lt (le_max_right _ _) hy.1)) (lt_of_le_of_lt (le_max_left _ _) hy.1)
          (below y hy.2))
    have inJB : ∀ᶠ y in 𝓝[<] B, σ y ∈ J ∧ 0 ≤ σ y := by
      filter_upwards [Ioo_mem_nhdsLT B0] with y hy
      exact (piece y hy.1.le (below y hy.2)).2
    have lim' := final τ σ B B0 mono left (fun y hy hlt => onto y hy (below y hlt)) ltB cofB inJB
    refine not_tendsto_equilibrium hV hp B0 (η := fun s => γ (σ s))
      (fun y hy => (piece y hy.1 (below y hy.2)).1) lim' (by rw [start']; exact ne) (R := R) fun y hy => ?_
    obtain ⟨_, a, b⟩ := piece y hy.1 (below y hy.2)
    exact hR _ a b
  refine ⟨fun s => γ (σ s), ⟨start', fun y hy => (piece y hy (unb y)).1⟩, approach σ ?_ ?_⟩
  · filter_upwards [eventually_ge_atTop (0 : ℝ)] with y hy
    exact (piece y hy (unb y)).2
  · intro t ht
    have mt := maxJ t ht
    filter_upwards [eventually_gt_atTop (τ (max t 0)), eventually_ge_atTop (0 : ℝ)] with y h1 h2
    exact lt_of_le_of_lt (le_max_left t 0) (past _ mt y h2 h1 (unb y))

theorem mem_atom_of_reaches (hV : ContDiff ℝ 1 (regField S ρ)) {x p : Pt n} (hp : regField S ρ p = 0)
    (h : Reaches S ρ x p) : x ∈ cuspAtom S ρ p := by
  by_cases ne : x = p
  · subst ne
    exact ⟨fun _ => x, ⟨rfl, fun t _ => by rw [hp]; exact hasDerivAt_const t x⟩, tendsto_const_nhds⟩
  rcases h with ⟨T, T0, γ, start, sol, lim⟩ | ⟨γ, start, sol, lim⟩
  · obtain ⟨R, hR⟩ : ∃ R : ℝ, ∀ t ∈ Iio T, 0 ≤ t → γ t ∈ closedBall 0 R := by
      have near : ∀ᶠ t in 𝓝[<] T, γ t ∈ closedBall p 1 := lim.eventually (closedBall_mem_nhds p one_pos)
      obtain ⟨c, hc, sub⟩ := (mem_nhdsLT_iff_exists_Ioo_subset' T0).1 near
      set c' := max c 0 with hc'
      have c'T : c' < T := max_lt hc T0
      have cont : ContinuousOn γ (Icc 0 c') := fun t ht =>
        (sol t ⟨ht.1, lt_of_le_of_lt ht.2 c'T⟩).2.continuousAt.continuousWithinAt
      obtain ⟨R, hR⟩ := (isCompact_Icc.image_of_continuousOn cont).isBounded.subset_closedBall 0
      refine ⟨max R (‖p‖ + 1), fun t ht t0 => ?_⟩
      rcases le_or_gt t c' with h | h
      · exact closedBall_subset_closedBall (le_max_left _ _) (hR (mem_image_of_mem _ ⟨t0, h⟩))
      · refine closedBall_subset_closedBall (le_max_right _ _) ?_
        have : γ t ∈ closedBall p 1 := sub ⟨lt_of_le_of_lt (le_max_left _ _) h, ht⟩
        rw [mem_closedBall] at this ⊢
        have tri := dist_triangle (γ t) p 0
        rw [dist_zero_right p] at tri
        linarith
    refine mem_atom_of_arrival hV hp ne isOpen_Iio ordConnected_Iio T0 start
      (fun t ht t0 => sol t ⟨t0, ht⟩) (l := 𝓝[<] T) ?_ hR ?_ ?_
    · intro t ht F hF
      obtain ⟨u, hu, h⟩ := (hF.and (Ioo_mem_nhdsLT (show t < T from ht))).exists.imp fun u h => And.symm h
      exact ⟨u, hu.1, hu.2, h⟩
    · intro σ inJ cof
      refine lim.comp (tendsto_nhdsWithin_iff.2 ⟨?_, inJ.mono fun s h => h.1⟩)
      refine tendsto_order.2 ⟨fun a ha => cof a ha, fun a ha => inJ.mono fun s h => lt_trans h.1 ha⟩
    · intro τ σ B _ _ _ _ _ cofB inJB
      refine lim.comp (tendsto_nhdsWithin_iff.2 ⟨?_, inJB.mono fun s h => h.1⟩)
      refine tendsto_order.2 ⟨fun a ha => cofB a ha, fun a ha => inJB.mono fun s h => lt_trans h.1 ha⟩
  · obtain ⟨R, hR⟩ : ∃ R : ℝ, ∀ t, 0 ≤ t → γ t ∈ closedBall 0 R := by
      have near : ∀ᶠ t in atTop, γ t ∈ closedBall p 1 := lim.eventually (closedBall_mem_nhds p one_pos)
      obtain ⟨c, hc⟩ := eventually_atTop.1 near
      have cont : ContinuousOn γ (Icc 0 c) := fun t ht => (sol t ht.1).2.continuousAt.continuousWithinAt
      obtain ⟨R, hR⟩ := (isCompact_Icc.image_of_continuousOn cont).isBounded.subset_closedBall 0
      refine ⟨max R (‖p‖ + 1), fun t t0 => ?_⟩
      rcases le_or_gt t c with h | h
      · exact closedBall_subset_closedBall (le_max_left _ _) (hR (mem_image_of_mem _ ⟨t0, h⟩))
      · refine closedBall_subset_closedBall (le_max_right _ _) ?_
        have := hc t h.le
        rw [mem_closedBall] at this ⊢
        have tri := dist_triangle (γ t) p 0
        rw [dist_zero_right p] at tri
        linarith
    refine mem_atom_of_arrival hV hp ne isOpen_univ ordConnected_univ (mem_univ 0) start
      (fun t _ t0 => sol t t0) (l := atTop) ?_
      (fun t _ t0 => hR t t0) ?_ ?_
    · intro t _ F hF
      obtain ⟨u, hu, h⟩ := (hF.and (eventually_gt_atTop t)).exists.imp fun u h => And.symm h
      exact ⟨u, hu, mem_univ u, h⟩
    · intro σ _ cof
      exact lim.comp (tendsto_atTop.2 fun a => (cof a (mem_univ a)).mono fun s h => h.le)
    · intro τ σ B _ _ _ _ _ cofB _
      exact lim.comp (tendsto_atTop.2 fun a => (cofB a (mem_univ a)).mono fun s h => h.le)

/-- **What the atom is.** For a density of the class with `β < 3`, a point `p` of `S` or a critical point, and a
starting point outside `S`: `x` is in the atom of `p` exactly when its gradient trajectory reaches `p`, in finite or
infinite time.

Hypotheses: `h` is F1; `hp` restricts `p`. Register: C4, E3, F1. -/
theorem mem_atom_iff_reaches (h : Singular S β ρ) (hβ : β < 3) {x p : Pt n} (hx : x ∉ S)
    (hp : p ∈ S ∨ gradient ρ p = 0) : x ∈ cuspAtom S ρ p ↔ Reaches S ρ x p := by
  have cV := contDiff_regField h hβ
  have z : regField S ρ p = 0 := hp.elim regField_zero_of_mem regField_zero_of_critical
  exact ⟨reaches_of_mem_atom cV hx, mem_atom_of_reaches cV z⟩

/-- A point of `S` belongs to its own atom. -/
theorem self_mem_atom {p : Pt n} (hp : p ∈ S) : p ∈ cuspAtom S ρ p :=
  ⟨fun _ => p, ⟨rfl, fun t _ => by rw [regField_zero_of_mem hp]; exact hasDerivAt_const t p⟩, tendsto_const_nhds⟩

/-! ### Convergence and the partition of space -/

theorem hasDerivAt_density (h : Singular S β ρ) (W : Pt n → Pt n) {γ : ℝ → Pt n} {t : ℝ} (out : γ t ∉ S)
    (d : HasDerivAt γ (W (γ t)) t) :
    HasDerivAt (fun s => ρ (γ s)) (∑ k, W (γ t) k * pd k ρ (γ t)) t := by
  have e : ∑ k, W (γ t) k * pd k ρ (γ t) = fderiv ℝ ρ (γ t) (W (γ t)) :=
    (fderiv_apply_eq_sum ρ (γ t) (W (γ t))).symm
  rw [e]
  exact (((h.smooth _ out).differentiableAt two_ne_zero).hasFDerivAt).comp_hasDerivAt t d

/-- A point near which a quantity that does not decrease along a bounded trajectory increases at a positive rate is
not a cluster point of the trajectory. -/
theorem not_mapClusterPt_of_increase {W : Pt n → Pt n} (cW : Continuous W) {γ : ℝ → Pt n}
    (hγ : ∀ t, 0 ≤ t → HasDerivAt γ (W (γ t)) t) {R : ℝ} (hR : ∀ t, 0 ≤ t → γ t ∈ closedBall 0 R)
    (L D : Pt n → ℝ) (dL : ∀ t, 0 ≤ t → HasDerivAt (fun s => L (γ s)) (D (γ t)) t)
    (D0 : ∀ t, 0 ≤ t → 0 ≤ D (γ t)) {q : Pt n} (cL : ContinuousAt L q) (cD : ContinuousAt D q) (Dq : 0 < D q) :
    ¬ MapClusterPt q atTop γ := by
  intro hq
  have mono : MonotoneOn (fun t => L (γ t)) (Ici 0) :=
    monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ici 0) (f' := fun t => D (γ t))
      (fun t ht => (dL t ht).continuousAt.continuousWithinAt)
      (fun t ht => (dL t (interior_subset ht : t ∈ Ici (0 : ℝ))).hasDerivWithinAt)
      (fun t ht => D0 t (interior_subset ht : t ∈ Ici (0 : ℝ)))
  set f : ℝ → ℝ := fun t => L (γ (max t 0)) with hf
  have fm : Monotone f := fun a b hab => mono (le_max_right a 0) (le_max_right b 0) (max_le_max hab le_rfl)
  have bdd : BddAbove (range f) := by
    refine ⟨L q + 1, ?_⟩
    rintro _ ⟨t, rfl⟩
    have near : ∀ᶠ y in 𝓝 q, L y < L q + 1 := cL.eventually_lt_const (lt_add_one _)
    obtain ⟨s, s1, s2⟩ := ((hq.frequently near).and_eventually (eventually_ge_atTop (max t 0))).exists
    have s0 : 0 ≤ s := (le_max_right _ _).trans s2
    exact (mono (le_max_right t 0) s0 ((max_le_max le_rfl le_rfl).trans s2)).trans s1.le
  have lim := tendsto_atTop_ciSup fm bdd
  have lim' : Tendsto (fun t => L (γ t)) atTop (𝓝 (⨆ t, f t)) :=
    lim.congr' ((eventually_ge_atTop 0).mono fun t ht => by simp only [hf, max_eq_left ht])
  set c := D q / 2 with hc
  have c0 : 0 < c := half_pos Dq
  have near : ∀ᶠ y in 𝓝 q, c < D y := cD.eventually_const_lt (half_lt_self Dq)
  obtain ⟨r, hr, sub⟩ := Metric.eventually_nhds_iff.1 near
  obtain ⟨M, hM⟩ := (isCompact_closedBall (0 : Pt n) R).exists_bound_of_continuousOn cW.continuousOn
  have M0 : 0 ≤ M := (norm_nonneg _).trans (hM _ (hR 0 le_rfl))
  set τ := r / (2 * (M + 1)) with hτ
  have τ0 : 0 < τ := div_pos hr (by positivity)
  have move : ∀ t, 0 ≤ t → ∀ s ∈ Icc t (t + τ), dist (γ s) (γ t) ≤ r / 2 := by
    intro t ht s hs
    have := norm_image_sub_le_of_norm_deriv_le_segment' (f := γ) (f' := fun u => W (γ u)) (a := t)
      (b := t + τ) (C := M) (fun u hu => (hγ u (ht.trans hu.1)).hasDerivWithinAt)
      (fun u hu => hM _ (hR u (ht.trans hu.1))) s hs
    rw [dist_eq_norm]
    refine this.trans ?_
    have : M * (s - t) ≤ (M + 1) * τ :=
      mul_le_mul (by linarith) (by linarith [hs.2]) (sub_nonneg.2 hs.1) (by linarith)
    refine this.trans (le_of_eq ?_)
    rw [hτ]
    field_simp
  have gain : ∀ t, 0 ≤ t → dist (γ t) q < r / 2 → c * τ ≤ L (γ (t + τ)) - L (γ t) := by
    intro t ht close
    have D' : ∀ s, 0 ≤ s → HasDerivAt (fun u => L (γ u) - c * u) (D (γ s) - c) s := fun s hs =>
      ((dL s hs).sub ((hasDerivAt_id s).const_mul c)).congr_deriv (by rw [mul_one])
    have m : MonotoneOn (fun u => L (γ u) - c * u) (Icc t (t + τ)) := by
      refine monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc _ _) (f' := fun s => D (γ s) - c)
        (fun s hs => (D' s (ht.trans hs.1)).continuousAt.continuousWithinAt)
        (fun s hs => (D' s (ht.trans (interior_subset hs : s ∈ Icc t (t + τ)).1)).hasDerivWithinAt) fun s hs => ?_
      have hs' : s ∈ Icc t (t + τ) := interior_subset hs
      have inball : dist (γ s) q < r := by
        linarith [dist_triangle (γ s) (γ t) q, move t ht s hs']
      linarith [sub inball]
    have := m (left_mem_Icc.2 (by linarith)) (right_mem_Icc.2 (by linarith)) (by linarith)
    simp only at this
    linarith
  have diff : Tendsto (fun t => L (γ (t + τ)) - L (γ t)) atTop (𝓝 0) := by
    have := (lim'.comp (tendsto_atTop_add_const_right _ τ tendsto_id)).sub lim'
    rw [sub_self] at this
    exact this
  have often := hq.frequently (ball_mem_nhds q (half_pos hr))
  obtain ⟨t, t1, t2, t3⟩ := (often.and_eventually
    ((diff.eventually (gt_mem_nhds (mul_pos c0 τ0))).and (eventually_ge_atTop 0))).exists
  exact absurd (lt_of_le_of_lt (gain t t3 t1) t2) (lt_irrefl _)

/-- The critical points away from `S` at which the density is positive. -/
def critAway (S : Finset (Pt n)) (ρ : Pt n → ℝ) : Set (Pt n) :=
  {p | p ∉ S ∧ gradient ρ p = 0 ∧ 0 < ρ p}

/-- Those without a direction of positive curvature. -/
def peaksAway (S : Finset (Pt n)) (ρ : Pt n → ℝ) : Set (Pt n) :=
  {p | p ∈ critAway S ρ ∧ ¬ ∃ v, 0 < v ⬝ᵥ hessian ρ p *ᵥ v}

theorem contDiffAt_gradient_away (h : Singular S β ρ) {x : Pt n} (hx : x ∉ S) :
    ContDiffAt ℝ 1 (gradient ρ) x :=
  contDiffAt_pi.2 fun i => h.contDiffAt_grad hx i

theorem hessian_isSymm_away (h : Singular S β ρ) {p : Pt n} (hp : p ∉ S) : (hessian ρ p).IsSymm := by
  have g : DifferentiableAt ℝ (gradient ρ) p := (contDiffAt_gradient_away h hp).differentiableAt one_ne_zero
  have e : ∀ i k, hessian ρ p i k = pd k (pd i ρ) p := by
    intro i k
    have c : fderiv ℝ (fun y => gradient ρ y i) p = (ContinuousLinearMap.proj i).comp (fderiv ℝ (gradient ρ) p) :=
      ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin (n + 1) => ℝ) i).hasFDerivAt.comp p g.hasFDerivAt).fderiv
    change _ = fderiv ℝ (fun y => gradient ρ y i) p (Pi.single k 1)
    rw [c]
    rfl
  refine Matrix.IsSymm.ext fun i k => ?_
  rw [e, e, pd_comm (h.smooth p hp)]

theorem hasUnstable_regField (h : Singular S β ρ) {p : Pt n} (hp : p ∉ S) (crit : gradient ρ p = 0)
    (up : ∃ v, 0 < v ⬝ᵥ hessian ρ p *ᵥ v) : HasUnstableDirection (regField S ρ) p := by
  have g : DifferentiableAt ℝ (gradient ρ) p := (contDiffAt_gradient_away h hp).differentiableAt one_ne_zero
  have w : DifferentiableAt ℝ (weight S) p := (contDiff_weight S (m := 1)).differentiable one_ne_zero p
  refine ⟨weight S p • hessian ρ p, (hessian_isSymm_away h hp).smul _, fun v => ?_, ?_⟩
  · have d := (w.hasFDerivAt.smul g.hasFDerivAt).fderiv
    change fderiv ℝ (fun y => weight S y • gradient ρ y) p v = _
    rw [show (fun y => weight S y • gradient ρ y) = weight S • gradient ρ from rfl, d, crit]
    rw [Matrix.smul_mulVec, ← fderiv_gradient]
    simp
  · obtain ⟨v, hv⟩ := up
    refine ⟨v, ?_⟩
    rw [Matrix.smul_mulVec, dotProduct_smul, smul_eq_mul]
    exact mul_pos (weight_pos hp) hv

/-- **Existence and convergence.** For a density of the class (`β < 3`) vanishing at infinity with countably many
critical points away from `S`, every point outside `S` of positive density lies in the atom of a point of `S` or of
a critical point. No continuity of `ρ` at `S` and no sign of the singularity is assumed. -/
theorem exists_atom (h : Singular S β ρ) (hβ : β < 3) (dec : Tendsto ρ (cocompact (Pt n)) (𝓝 0))
    (count : (critAway S ρ).Countable) {x : Pt n} (hx : x ∉ S) (pos : 0 < ρ x) :
    ∃ p, (p ∈ S ∨ p ∈ critAway S ρ) ∧ x ∈ cuspAtom S ρ p := by
  have cV := contDiff_regField h hβ
  obtain ⟨C, hC, sub⟩ := mem_cocompact.1 (dec.eventually (gt_mem_nhds pos))
  obtain ⟨R, hR⟩ := hC.isBounded.subset_closedBall 0
  have level : ∀ y, ρ x ≤ ρ y → y ∈ closedBall (0 : Pt n) (max R 0) := by
    intro y hy
    refine closedBall_subset_closedBall (le_max_left _ _) (hR ?_)
    by_contra c
    exact absurd (lt_of_lt_of_le (show ρ y < ρ x from sub c) hy) (lt_irrefl _)
  have R0 : (0 : ℝ) ≤ max R 0 := le_max_right _ _
  let χ : ContDiffBump (0 : Pt n) := ⟨max R 0 + 1, max R 0 + 2, by linarith, by linarith⟩
  set W : Pt n → Pt n := fun y => χ y • regField S ρ y with hW
  have cW : ContDiff ℝ 1 W := χ.contDiff.smul cV
  have sW : HasCompactSupport W := χ.hasCompactSupport.smul_right
  obtain ⟨γ, hγ⟩ := exists_traj_of_compactSupport cW sW x
  have out : ∀ t, 0 ≤ t → γ t ∉ S := by
    intro t ht hm
    have z : W (γ t) = 0 := by simp only [hW, regField_zero_of_mem hm, smul_zero]
    obtain ⟨R', hR'⟩ := hγ.exists_bound_Icc t
    obtain ⟨K, hK⟩ := exists_lipschitzOnWith_ball cW (max R' ‖γ t‖)
    have := dist_backward (V := W) ht hK (γ := γ) (δ := fun _ => γ t) (fun u hu => hγ.2 u hu.1)
      (fun u _ => by rw [z]; exact hasDerivAt_const u _)
      (fun u hu => closedBall_subset_closedBall (le_max_left _ _) (hR' u hu))
      (fun _ _ => by
        rw [mem_closedBall, dist_zero_right]
        exact le_max_right _ _)
    rw [dist_self, zero_mul, hγ.1] at this
    exact hx ((dist_le_zero.1 this : x = γ t) ▸ hm)
  have DW : ∀ t, 0 ≤ t → HasDerivAt (fun s => ρ (γ s)) (∑ k, W (γ t) k * pd k ρ (γ t)) t :=
    fun t ht => hasDerivAt_density h W (out t ht) (hγ.2 t ht)
  have nonneg : ∀ y, 0 ≤ ∑ k, W y k * pd k ρ y := by
    intro y
    refine Finset.sum_nonneg fun k _ => ?_
    have : W y k * pd k ρ y = χ y * weight S y * (pd k ρ y * pd k ρ y) := by
      simp only [hW, Pi.smul_apply, smul_eq_mul, regField_apply]
      ring
    rw [this]
    exact mul_nonneg (mul_nonneg χ.nonneg (weight_nonneg _ _)) (mul_self_nonneg _)
  have mono : MonotoneOn (fun t => ρ (γ t)) (Ici 0) :=
    monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ici 0) (f' := fun t => ∑ k, W (γ t) k * pd k ρ (γ t))
      (fun t ht => (DW t ht).continuousAt.continuousWithinAt)
      (fun t ht => (DW t (interior_subset ht : t ∈ Ici (0 : ℝ))).hasDerivWithinAt) fun t _ => nonneg _
  have up : ∀ t, 0 ≤ t → ρ x ≤ ρ (γ t) := by
    intro t ht
    have : ρ (γ 0) ≤ ρ (γ t) := mono self_mem_Ici ht ht
    rwa [hγ.1] at this
  have stay : ∀ t, 0 ≤ t → γ t ∈ closedBall (0 : Pt n) (max R 0) := fun t ht => level _ (up t ht)
  have one : ∀ y ∈ closedBall (0 : Pt n) (max R 0), χ y = 1 := fun y hy =>
    χ.one_of_mem_closedBall (closedBall_subset_closedBall (le_add_of_nonneg_right zero_le_one) hy)
  have tr : Traj (regField S ρ) x γ := by
    refine ⟨hγ.1, fun t ht => ?_⟩
    have := hγ.2 t ht
    simp only [hW, one _ (stay t ht), one_smul] at this
    exact this
  have cluster : ∀ q, MapClusterPt q atTop γ → q ∈ S ∨ q ∈ critAway S ρ := by
    intro q hq
    by_cases qS : q ∈ S
    · exact Or.inl qS
    have cρ : ContinuousAt ρ q := (h.smooth q qS).continuousAt
    have above : ρ x ≤ ρ q := by
      refine le_of_not_gt fun c => ?_
      obtain ⟨t, t1, t2⟩ := ((hq.frequently (cρ.eventually_lt_const c)).and_eventually (eventually_ge_atTop 0)).exists
      exact absurd (lt_of_le_of_lt (up t t2) t1) (lt_irrefl _)
    refine Or.inr ⟨qS, ?_, pos.trans_le above⟩
    by_contra ne
    set D : Pt n → ℝ := fun y => ∑ k, regField S ρ y k * pd k ρ y with hD
    have cD : ContinuousAt D q := tendsto_finsetSum _ fun k _ =>
      ((continuous_apply k).continuousAt.comp cV.continuous.continuousAt).tendsto.mul
        (h.contDiffAt_grad qS k).continuousAt
    have Dpos : 0 < D q := by
      obtain ⟨k, hk⟩ : ∃ k, pd k ρ q ≠ 0 := by
        by_contra c
        push Not at c
        exact ne (funext c)
      have term : ∀ j, regField S ρ q j * pd j ρ q = weight S q * (pd j ρ q * pd j ρ q) := fun j => by
        rw [regField_apply]
        ring
      simp only [hD, term]
      refine Finset.sum_pos' (fun j _ => mul_nonneg (weight_nonneg _ _) (mul_self_nonneg _))
        ⟨k, Finset.mem_univ _, mul_pos (weight_pos qS) (mul_self_pos.2 hk)⟩
    refine not_mapClusterPt_of_increase cV.continuous tr.2 stay ρ D
      (fun t ht => hasDerivAt_density h _ (out t ht) (tr.2 t ht)) (fun t _ => ?_) cρ cD Dpos hq
    refine Finset.sum_nonneg fun k _ => ?_
    have : regField S ρ (γ t) k * pd k ρ (γ t) = weight S (γ t) * (pd k ρ (γ t) * pd k ρ (γ t)) := by
      rw [regField_apply]
      ring
    rw [this]
    exact mul_nonneg (weight_nonneg _ _) (mul_self_nonneg _)
  have countable : {q | MapClusterPt q atTop γ}.Countable :=
    (S.finite_toSet.countable.union count).mono fun q hq => cluster q hq
  obtain ⟨p, cp, lim⟩ := tendsto_of_countable_cluster tr.continuousOn stay countable
  exact ⟨p, cluster p cp, γ, tr, lim⟩

/-- **Partition of space into atoms for densities with point singularities.** For a density of the class with
`β < 3`, positive almost everywhere, vanishing at infinity, with countably many critical points away from `S`,
almost every point lies in the atom of a point of `S` or of a critical point without a direction of positive
curvature.

Hypotheses: `h` is F1; `count` is assumed (register F6; that nondegeneracy implies it is not proved for this class).
Register: C4, E3, F1, F6. -/
theorem ae_atom (h : Singular S β ρ) (hβ : β < 3) (pos : ∀ᵐ x : Pt n, 0 < ρ x)
    (dec : Tendsto ρ (cocompact (Pt n)) (𝓝 0)) (count : (critAway S ρ).Countable) :
    ∀ᵐ x : Pt n, ∃ p, (p ∈ S ∨ p ∈ peaksAway S ρ) ∧ x ∈ cuspAtom S ρ p := by
  have cV := contDiff_regField h hβ
  have null := volume_stable_zero cV {p | p ∈ critAway S ρ ∧ ∃ v, 0 < v ⬝ᵥ hessian ρ p *ᵥ v}
    fun p hp => hasUnstable_regField h hp.1.1 hp.1.2.1 hp.2
  filter_upwards [pos, ae_notMem S, measure_eq_zero_iff_ae_notMem.1 null] with x hx out good
  obtain ⟨p, cp, mem⟩ := exists_atom h hβ dec count out hx
  rcases cp with cp | cp
  · exact ⟨p, Or.inl cp, mem⟩
  · exact ⟨p, Or.inr ⟨cp, fun up => good ⟨p, ⟨cp, up⟩, mem⟩⟩, mem⟩

/-- With the attracting points listed without repetition, the atoms are Borel, disjoint and cover almost every
point (property S3 for the weighted field).

Hypotheses: as in `ae_atom`; `ha`, `all` list the attractors. Register: C4, E3, F1, F6. -/
theorem atom_partition {I : Type*} (h : Singular S β ρ) (hβ : β < 3) (pos : ∀ᵐ x : Pt n, 0 < ρ x)
    (dec : Tendsto ρ (cocompact (Pt n)) (𝓝 0)) (count : (critAway S ρ).Countable) {a : I → Pt n}
    (ha : Function.Injective a) (all : ∀ p, p ∈ S ∨ p ∈ peaksAway S ρ → p ∈ range a) :
    BasinPartition (regField S ρ) a := by
  refine basinPartition_of_covers (contDiff_regField h hβ) ha ((ae_atom h hβ pos dec count).mono ?_)
  rintro x ⟨p, hp, mem⟩
  obtain ⟨i, rfl⟩ := all p hp
  exact ⟨i, mem⟩

/-- Additivity over finitely many atoms of a partition. -/
theorem integral_eq_sum_atoms {I : Type*} [Fintype I] {V : Pt n → Pt n} {a : I → Pt n} (hP : BasinPartition V a)
    {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] (f : Pt n → E) (hf : Integrable f) :
    ∫ x, f x = ∑ i, ∫ x in basin V (a i), f x := by
  have cover : (⋃ i, basin V (a i)) =ᵐ[volume] (univ : Set (Pt n)) := by
    refine ae_eq_univ.2 ?_
    have := hP.covers
    rw [ae_iff] at this
    refine measure_mono_null ?_ this
    intro x hx
    simpa using hx
  rw [← setIntegral_univ, ← setIntegral_congr_set cover,
    integral_iUnion_ae (fun i => (hP.measurable i).nullMeasurableSet)
      (fun i j hij => (hP.disjoint hij).aedisjoint) hf.integrableOn, tsum_fintype]

/-- With a single singular point and no critical point elsewhere, its atom contains every point of positive
density. -/
theorem atom_of_unimodal {p : Pt n} (h : Singular {p} β ρ) (hβ : β < 3) (dec : Tendsto ρ (cocompact (Pt n)) (𝓝 0))
    (nocrit : ∀ x, x ≠ p → gradient ρ x ≠ 0) {x : Pt n} (pos : 0 < ρ x) : x ∈ cuspAtom {p} ρ p := by
  by_cases hx : x = p
  · rw [hx]
    exact self_mem_atom (Finset.mem_singleton_self p)
  have e : critAway {p} ρ = ∅ := by
    refine eq_empty_of_forall_notMem fun q hq => nocrit q ?_ hq.2.1
    exact fun c => hq.1 (Finset.mem_singleton.2 c)
  obtain ⟨q, hq, mem⟩ := exists_atom h hβ dec (by rw [e]; exact countable_empty)
    (fun c => hx (Finset.mem_singleton.1 c)) pos
  rcases hq with hq | hq
  · rwa [Finset.mem_singleton.1 hq] at mem
  · rw [e] at hq
    exact absurd hq (notMem_empty q)

/-! ### When a point of `S` attracts: the dominant cusp -/

/-- The singularity dominates at `p`: near `p` the radial derivative of the density is below a negative constant. -/
def DominantCusp (ρ : Pt n → ℝ) (p : Pt n) (c : ℝ) : Prop :=
  0 < c ∧ ∀ᶠ x in 𝓝[≠] p, ∑ k, pd k ρ x * (x k - p k) ≤ -c * rad p x

/-- **A dominant cusp attracts a neighbourhood, in finite time.** There is `δ > 0` such that every point within `δ`
of `p`, other than `p`, has a gradient trajectory that arrives at `p` at a time `T ≤ |x - p| / c`; hence the atom of
`p` contains that ball.

Hypotheses: `h` is F1; `dom` is the cusp condition in inequality form. Register: C4, F1. -/
theorem dominant_cusp_attracts (h : Singular S β ρ) (hβ : β < 3) {p : Pt n} (hp : p ∈ S) {c : ℝ}
    (dom : DominantCusp ρ p c) :
    ∃ δ > 0, ∀ x, x ≠ p → rad p x < δ → x ∈ cuspAtom S ρ p ∧
      ∃ T, 0 < T ∧ T ≤ rad p x / c ∧ ∃ γ : ℝ → Pt n, γ 0 = x ∧
        (∀ t ∈ Ico 0 T, γ t ∉ S ∧ HasDerivAt γ (gradient ρ (γ t)) t) ∧ Tendsto γ (𝓝[<] T) (𝓝 p) := by
  have cV := contDiff_regField h hβ
  have c0 := dom.1
  obtain ⟨δ0, δ00, good⟩ : ∃ δ > 0, ∀ x, x ≠ p → rad p x < δ →
      x ∉ S ∧ ∑ k, pd k ρ x * (x k - p k) ≤ -c * rad p x := by
    have both := dom.2.and (eventually_notMem_nhdsNE (S := S) p)
    rw [eventually_nhdsWithin_iff] at both
    obtain ⟨d, d0, hd⟩ := Metric.eventually_nhds_iff.1 both
    refine ⟨d, d0, fun x ne hx => ?_⟩
    have : dist x p < d := by
      refine lt_of_le_of_lt ((dist_pi_le_iff (rad_nonneg p x)).2 fun k => ?_) hx
      rw [Real.dist_eq]
      exact abs_sub_le_rad p x k
    exact ⟨(hd this ne).2, (hd this ne).1⟩
  set C : ℝ := Real.sqrt (n + 1) with hC
  have C1 : 1 ≤ C := by
    rw [hC, Real.one_le_sqrt]
    have : (0 : ℝ) ≤ n := Nat.cast_nonneg n
    linarith
  have C0 : 0 < C := lt_of_lt_of_le one_pos C1
  have radsup : ∀ x : Pt n, rad p x ≤ C * dist x p := by
    intro x
    have : ∑ k, (x k - p k) ^ 2 ≤ (n + 1) * dist x p ^ 2 := by
      have each : ∀ k, (x k - p k) ^ 2 ≤ dist x p ^ 2 := by
        intro k
        rw [← sq_abs, ← Real.dist_eq]
        exact pow_le_pow_left₀ dist_nonneg (dist_le_pi_dist x p k) 2
      refine (Finset.sum_le_sum fun k _ => each k).trans_eq ?_
      simp
    unfold rad
    refine (Real.sqrt_le_sqrt this).trans_eq ?_
    rw [Real.sqrt_mul (by positivity), Real.sqrt_sq dist_nonneg]
  set a : ℝ := δ0 / (4 * C) with ha
  have a0 : 0 < a := div_pos δ00 (by positivity)
  have aδ : C * (2 * a) < δ0 := by
    have : C * (2 * a) = δ0 / 2 := by
      rw [ha]
      field_simp
      ring
    rw [this]
    exact half_lt_self δ00
  have adle : a < δ0 := by
    refine lt_of_le_of_lt ?_ aδ
    nlinarith
  refine ⟨a, a0, fun x ne hx => ?_⟩
  have xS : x ∉ S := (good x ne (hx.trans adle)).1
  let χ : ContDiffBump p := ⟨a, 2 * a, a0, by linarith⟩
  set W : Pt n → Pt n := fun y => χ y • regField S ρ y with hW
  have cW : ContDiff ℝ 1 W := χ.contDiff.smul cV
  have sW : HasCompactSupport W := χ.hasCompactSupport.smul_right
  obtain ⟨γ, hγ⟩ := exists_traj_of_compactSupport cW sW x
  set L : Pt n → ℝ := fun y => -sqDist p y with hL
  set D : Pt n → ℝ := fun y => -(2 * χ y * weight S y * ∑ k, pd k ρ y * (y k - p k)) with hD
  have dL : ∀ t, 0 ≤ t → HasDerivAt (fun s => L (γ s)) (D (γ t)) t := by
    intro t ht
    have d : DifferentiableAt ℝ (sqDist p) (γ t) := (contDiff_sqDist p (m := 1)).differentiable one_ne_zero _
    have e : fderiv ℝ (sqDist p) (γ t) (W (γ t)) = ∑ k, W (γ t) k * pd k (sqDist p) (γ t) :=
      fderiv_apply_eq_sum (sqDist p) (γ t) (W (γ t))
    have := (d.hasFDerivAt.comp_hasDerivAt t (hγ.2 t ht)).neg
    refine this.congr_deriv ?_
    rw [e]
    simp only [hD, pd_sqDist, hW, Pi.smul_apply, smul_eq_mul, regField_apply, Finset.mul_sum]
    rw [neg_inj]
    exact Finset.sum_congr rfl fun k _ => by ring
  have D0 : ∀ y, 0 ≤ D y := by
    intro y
    by_cases z : χ y = 0
    · simp [hD, z]
    by_cases e : y = p
    · simp [hD, e]
    have inb : y ∈ Function.support χ := z
    rw [χ.support_eq, mem_ball] at inb
    have near : rad p y < δ0 :=
      lt_of_le_of_lt (radsup y) (lt_of_le_of_lt (mul_le_mul_of_nonneg_left inb.le C0.le) aδ)
    have s := (good y e near).2
    have s' : ∑ k, pd k ρ y * (y k - p k) ≤ 0 :=
      s.trans (mul_nonpos_of_nonpos_of_nonneg (by linarith) (rad_nonneg _ _))
    simp only [hD]
    exact neg_nonneg.2 (mul_nonpos_of_nonneg_of_nonpos
      (mul_nonneg (mul_nonneg zero_le_two χ.nonneg) (weight_nonneg _ _)) s')
  have mono : MonotoneOn (fun t => L (γ t)) (Ici 0) :=
    monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ici 0) (f' := fun t => D (γ t))
      (fun t ht => (dL t ht).continuousAt.continuousWithinAt)
      (fun t ht => (dL t (interior_subset ht : t ∈ Ici (0 : ℝ))).hasDerivWithinAt) fun t _ => D0 _
  have shrink : ∀ t, 0 ≤ t → rad p (γ t) ≤ rad p x := by
    intro t ht
    have : L (γ 0) ≤ L (γ t) := mono self_mem_Ici ht ht
    rw [hγ.1] at this
    simp only [hL, neg_le_neg_iff] at this
    exact Real.sqrt_le_sqrt this
  have inball : ∀ t, 0 ≤ t → dist (γ t) p ≤ rad p x := by
    intro t ht
    refine ((dist_pi_le_iff (rad_nonneg p x)).2 fun k => ?_)
    rw [Real.dist_eq]
    exact (abs_sub_le_rad p (γ t) k).trans (shrink t ht)
  have one : ∀ t, 0 ≤ t → χ (γ t) = 1 := fun t ht =>
    χ.one_of_mem_closedBall (mem_closedBall.2 ((inball t ht).trans hx.le))
  have tr : Traj (regField S ρ) x γ := by
    refine ⟨hγ.1, fun t ht => ?_⟩
    have := hγ.2 t ht
    simp only [hW, one t ht, one_smul] at this
    exact this
  have bdd : ∀ t, 0 ≤ t → γ t ∈ closedBall (0 : Pt n) (rad p x + ‖p‖) := by
    intro t ht
    rw [mem_closedBall]
    have tri := dist_triangle (γ t) p 0
    rw [dist_zero_right p] at tri
    linarith [inball t ht]
  have cluster : ∀ q, MapClusterPt q atTop γ → q = p := by
    intro q hq
    by_contra qp
    have qr : rad p q ≤ rad p x := by
      have cl : IsClosed {y : Pt n | rad p y ≤ rad p x} := isClosed_le (continuous_rad p) continuous_const
      exact cl.mem_of_mapClusterPt hq ((eventually_ge_atTop 0).mono shrink)
    have qδ : rad p q < δ0 := lt_of_le_of_lt qr (hx.trans adle)
    have qS := (good q qp qδ).1
    have qa : dist q p < a := by
      refine lt_of_le_of_lt ((dist_pi_le_iff (rad_nonneg p x)).2 fun k => ?_) hx
      rw [Real.dist_eq]
      exact (abs_sub_le_rad p q k).trans qr
    have χ1 : ∀ᶠ y in 𝓝 q, χ y = 1 := by
      have : ∀ᶠ y in 𝓝 q, dist y p < a := (continuous_id.dist continuous_const).continuousAt.eventually_lt_const qa
      exact this.mono fun y hy => χ.one_of_mem_closedBall (mem_closedBall.2 hy.le)
    have cD : ContinuousAt D q := by
      refine ((((tendsto_const_nhds.mul χ.continuous.continuousAt).mul
        (contDiff_weight S (m := 0)).continuous.continuousAt).mul (tendsto_finsetSum _ fun k _ =>
        (h.contDiffAt_grad qS k).continuousAt.tendsto.mul
          ((continuous_apply k).continuousAt.sub continuousAt_const)))).neg
    have Dq : 0 < D q := by
      simp only [hD, χ1.self_of_nhds, mul_one]
      have s := (good q qp qδ).2
      have : ∑ k, pd k ρ q * (q k - p k) < 0 :=
        lt_of_le_of_lt s (mul_neg_of_neg_of_pos (by linarith) (rad_pos qp))
      exact neg_pos.2 (mul_neg_of_pos_of_neg (mul_pos two_pos (weight_pos qS)) this)
    exact not_mapClusterPt_of_increase cV.continuous tr.2 bdd L D dL (fun t _ => D0 _)
      (contDiff_sqDist p (m := 0)).continuous.neg.continuousAt cD Dq hq
  obtain ⟨q, cq, lim⟩ := tendsto_of_countable_cluster tr.continuousOn bdd
    ((countable_singleton p).mono fun q hq => cluster q hq)
  rw [cluster q cq] at lim
  have mem : x ∈ cuspAtom S ρ p := ⟨γ, tr, lim⟩
  refine ⟨mem, ?_⟩
  -- the arrival time of every gradient trajectory from `x` is at most `rad p x / c`
  have r0 : 0 < rad p x := rad_pos ne
  have timely : ∀ (η : ℝ → Pt n), η 0 = x → ∀ t, 0 ≤ t →
      (∀ s ∈ Icc 0 t, η s ∉ S ∧ HasDerivAt η (gradient ρ (η s)) s) → rad p (η t) ≤ rad p x - c * t := by
    intro η e0 t ht sol
    have np : ∀ s ∈ Icc 0 t, η s ≠ p := fun s hs e => (sol s hs).1 (e ▸ hp)
    have dQ : ∀ s ∈ Icc 0 t, HasDerivAt (fun u => sqDist p (η u))
        (2 * ∑ k, pd k ρ (η s) * (η s k - p k)) s := by
      intro s hs
      have d : DifferentiableAt ℝ (sqDist p) (η s) := (contDiff_sqDist p (m := 1)).differentiable one_ne_zero _
      have e : fderiv ℝ (sqDist p) (η s) (gradient ρ (η s))
          = ∑ k, gradient ρ (η s) k * pd k (sqDist p) (η s) :=
        fderiv_apply_eq_sum (sqDist p) (η s) (gradient ρ (η s))
      refine (d.hasFDerivAt.comp_hasDerivAt s (sol s hs).2).congr_deriv ?_
      rw [e, Finset.mul_sum]
      exact Finset.sum_congr rfl fun k _ => by
        rw [pd_sqDist, show gradient ρ (η s) k = pd k ρ (η s) from rfl]
        ring
    have Q0 : sqDist p x < δ0 ^ 2 := by
      rw [sqDist_eq_rad_sq]
      exact pow_lt_pow_left₀ (hx.trans adle) (rad_nonneg _ _) two_ne_zero
    have Qpos : 0 < sqDist p x := sumSq_sub_pos ne
    have below : ∀ s ∈ Icc 0 t, sqDist p (η s) ≤ sqDist p x := by
      intro s hs
      refine image_le_of_deriv_right_lt_deriv_boundary' (f := fun u => sqDist p (η u))
        (f' := fun u => 2 * ∑ k, pd k ρ (η u) * (η u k - p k)) (a := 0) (b := t)
        (fun u hu => (dQ u hu).continuousAt.continuousWithinAt)
        (fun u hu => (dQ u (Ico_subset_Icc_self hu)).hasDerivWithinAt)
        (B := fun _ => sqDist p x) (B' := fun _ => 0) (by rw [e0]) continuousOn_const
        (fun u _ => hasDerivWithinAt_const _ _ _) (fun u hu eq => ?_) hs
      have un := np u (Ico_subset_Icc_self hu)
      have ur : rad p (η u) < δ0 := by
        have : rad p (η u) = rad p x := by
          unfold rad
          exact congrArg Real.sqrt eq
        rw [this]
        exact hx.trans adle
      have s' := (good _ un ur).2
      have : ∑ k, pd k ρ (η u) * (η u k - p k) < 0 :=
        lt_of_le_of_lt s' (mul_neg_of_neg_of_pos (by linarith) (rad_pos un))
      linarith
    have dr : ∀ s ∈ Icc 0 t, HasDerivAt (fun u => rad p (η u) + c * u)
        (2 * (∑ k, pd k ρ (η s) * (η s k - p k)) / (2 * rad p (η s)) + c) s := by
      intro s hs
      have pos : 0 < sqDist p (η s) := sumSq_sub_pos (np s hs)
      have a := (dQ s hs).sqrt pos.ne'
      have b := (hasDerivAt_id s).const_mul c
      rw [mul_one] at b
      exact a.add b
    have anti : AntitoneOn (fun u => rad p (η u) + c * u) (Icc 0 t) := by
      refine antitoneOn_of_hasDerivWithinAt_nonpos (convex_Icc 0 t)
        (f' := fun s => 2 * (∑ k, pd k ρ (η s) * (η s k - p k)) / (2 * rad p (η s)) + c)
        (fun s hs => (dr s hs).continuousAt.continuousWithinAt)
        (fun s hs => (dr s (interior_subset hs)).hasDerivWithinAt) fun s hs => ?_
      have hs' : s ∈ Icc 0 t := interior_subset hs
      have rp := rad_pos (np s hs')
      have rle : rad p (η s) ≤ rad p x := Real.sqrt_le_sqrt (below s hs')
      have s' := (good _ (np s hs') (lt_of_le_of_lt rle (hx.trans adle))).2
      rw [mul_div_mul_left _ _ two_ne_zero]
      have : (∑ k, pd k ρ (η s) * (η s k - p k)) / rad p (η s) ≤ -c := by
        rw [div_le_iff₀ rp]
        exact s'
      linarith
    have := anti (left_mem_Icc.2 ht) (right_mem_Icc.2 ht) ht
    simp only [e0, mul_zero, add_zero] at this
    linarith
  have never : ∀ (η : ℝ → Pt n), η 0 = x →
      (∀ s ∈ Icc 0 (rad p x / c), η s ∉ S ∧ HasDerivAt η (gradient ρ (η s)) s) → False := by
    intro η e0 sol
    have t0 : 0 ≤ rad p x / c := div_nonneg r0.le c0.le
    have := timely η e0 _ t0 sol
    rw [mul_div_cancel₀ _ c0.ne', sub_self] at this
    have e : η (rad p x / c) = p := by
      by_contra q
      exact absurd (rad_pos q) (not_lt.2 this)
    exact (sol _ (right_mem_Icc.2 t0)).1 (by rw [e]; exact hp)
  rcases reaches_of_mem_atom cV xS mem with ⟨T, T0, η, e0, sol, l⟩ | ⟨η, e0, sol, _⟩
  · refine ⟨T, T0, ?_, η, e0, sol, l⟩
    refine le_of_not_gt fun big => never η e0 fun s hs => sol s ⟨hs.1, lt_of_le_of_lt hs.2 big⟩
  · exact (never η e0 fun s hs => sol s hs.1).elim

/-- The atom of a dominant cusp has positive volume. -/
theorem volume_atom_pos (h : Singular S β ρ) (hβ : β < 3) {p : Pt n} (hp : p ∈ S) {c : ℝ}
    (dom : DominantCusp ρ p c) : 0 < volume (cuspAtom S ρ p) := by
  obtain ⟨δ, δ0, hδ⟩ := dominant_cusp_attracts h hβ hp dom
  have sub : {x : Pt n | rad p x < δ} ⊆ cuspAtom S ρ p := by
    intro x hx
    by_cases e : x = p
    · rw [e]
      exact self_mem_atom hp
    · exact (hδ x e hx).1
  refine lt_of_lt_of_le ?_ (measure_mono sub)
  refine IsOpen.measure_pos volume (isOpen_lt (continuous_rad p) continuous_const) ⟨p, ?_⟩
  change rad p p < δ
  rwa [rad_self]

end AimProofs.Cusps
