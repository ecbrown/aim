/- Copyright (C) 2026 Eric Brown -/
/-
Facts about forward trajectories of a once continuously differentiable flow, used for property S3 of
`POSTULATES.md` section S: limits are equilibria, trajectories depend on their end points in a Lipschitz way on
bounded time intervals, basins of distinct points are disjoint, and every basin is a Borel set.
-/
import Mathlib.Analysis.ODE.Gronwall
import Mathlib.Analysis.ODE.ExistUnique
import Mathlib.Analysis.Calculus.ContDiff.RCLike
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.Calculus.UniformLimitsDeriv
import Mathlib.MeasureTheory.Constructions.BorelSpace.Basic
import AimProofs.Selector

open Filter Set Metric
open scoped Topology NNReal

namespace AimProofs.Basins

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- `γ` is a trajectory of `x' = V x` that starts at `x` and is defined for all later times. -/
def Traj (V : E → E) (x : E) (γ : ℝ → E) : Prop :=
  γ 0 = x ∧ ∀ t, 0 ≤ t → HasDerivAt γ (V (γ t)) t

/-- The basin of `a`: starting points of trajectories that tend to `a`. -/
def basin (V : E → E) (a : E) : Set E :=
  {x | ∃ γ, Traj V x γ ∧ Tendsto γ atTop (𝓝 a)}

/-- In space this is the basin of `AimProofs.Selector`. -/
theorem basinOf_eq_basin (V : Select.Space → Select.Space) (a : Select.Space) :
    Select.basinOf V a = basin V a := by
  ext x
  exact ⟨fun ⟨γ, h0, hd, hl⟩ => ⟨γ, ⟨h0, hd⟩, hl⟩, fun ⟨γ, h, hl⟩ => ⟨γ, h.1, h.2, hl⟩⟩

theorem Traj.continuousOn {V : E → E} {x : E} {γ : ℝ → E} (h : Traj V x γ) : ContinuousOn γ (Ici 0) :=
  fun t ht => (h.2 t ht).continuousAt.continuousWithinAt

/-- A later piece of a trajectory is a trajectory. -/
theorem Traj.shift {V : E → E} {x : E} {γ : ℝ → E} (h : Traj V x γ) {τ : ℝ} (hτ : 0 ≤ τ) :
    Traj V (γ τ) fun t => γ (t + τ) :=
  ⟨by simp, fun t ht => HasDerivAt.comp_add_const t τ (h.2 (t + τ) (add_nonneg ht hτ))⟩

/-- **A limit of a trajectory is an equilibrium.** -/
theorem eq_zero_of_tendsto {V : E → E} {x a : E} {γ : ℝ → E} (h : Traj V x γ) (hV : ContinuousAt V a)
    (hl : Tendsto γ atTop (𝓝 a)) : V a = 0 := by
  have step : Tendsto (fun t => γ (t + 1) - γ t - V a) atTop (𝓝 0) := by
    rw [Metric.tendsto_atTop]
    intro ε hε
    have hv : Tendsto (fun t => V (γ t)) atTop (𝓝 (V a)) := hV.tendsto.comp hl
    obtain ⟨N, hN⟩ := Metric.tendsto_atTop.1 hv (ε / 2) (half_pos hε)
    refine ⟨max N 0, fun t ht => ?_⟩
    have t0 : 0 ≤ t := (le_max_right _ _).trans ht
    have bound := (convex_Icc t (t + 1)).norm_image_sub_le_of_norm_hasDerivWithin_le
      (f := fun s => γ s - s • V a) (f' := fun s => V (γ s) - V a) (C := ε / 2) (x := t) (y := t + 1)
      (fun s hs => by
        have d := (h.2 s (t0.trans hs.1)).sub ((hasDerivAt_id s).smul_const (V a))
        rw [one_smul] at d
        exact d.hasDerivWithinAt)
      (fun s hs => by
        rw [← dist_eq_norm]
        exact (hN s ((le_max_left _ _).trans (ht.trans hs.1))).le)
      (left_mem_Icc.2 (by linarith)) (right_mem_Icc.2 (by linarith))
    have e : γ (t + 1) - (t + 1) • V a - (γ t - t • V a) = γ (t + 1) - γ t - V a := by
      rw [add_smul, one_smul]
      abel
    rw [e, add_sub_cancel_left, norm_one, mul_one] at bound
    rw [dist_zero_right]
    exact lt_of_le_of_lt bound (half_lt_self hε)
  have zero : Tendsto (fun t => γ (t + 1) - γ t - V a) atTop (𝓝 (a - a - V a)) :=
    ((hl.comp (tendsto_atTop_add_const_right _ 1 tendsto_id)).sub hl).sub_const _
  have := tendsto_nhds_unique zero step
  rwa [sub_self, zero_sub, neg_eq_zero] at this

/-- A point at which the flow does not vanish has an empty basin. -/
theorem basin_eq_empty {V : E → E} {a : E} (hV : ContinuousAt V a) (ha : V a ≠ 0) : basin V a = ∅ :=
  eq_empty_of_forall_notMem fun _ ⟨_, h, hl⟩ => ha (eq_zero_of_tendsto h hV hl)

section FiniteDim

variable [FiniteDimensional ℝ E]

/-- A once continuously differentiable flow is Lipschitz on every closed ball about the origin. -/
theorem exists_lipschitzOnWith_ball {V : E → E} (hV : ContDiff ℝ 1 V) (R : ℝ) :
    ∃ K : ℝ≥0, LipschitzOnWith K V (closedBall 0 R) :=
  hV.contDiffOn.exists_lipschitzOnWith one_ne_zero (convex_closedBall 0 R) (isCompact_closedBall 0 R)

/-- Two trajectory pieces in a ball where the flow is `K`-Lipschitz separate at most exponentially. -/
theorem dist_forward {V : E → E} {R T : ℝ} {K : ℝ≥0} (hK : LipschitzOnWith K V (closedBall 0 R))
    {γ δ : ℝ → E} (hγ : ∀ t ∈ Icc 0 T, HasDerivAt γ (V (γ t)) t)
    (hδ : ∀ t ∈ Icc 0 T, HasDerivAt δ (V (δ t)) t) (bγ : ∀ t ∈ Icc 0 T, γ t ∈ closedBall 0 R)
    (bδ : ∀ t ∈ Icc 0 T, δ t ∈ closedBall 0 R) :
    ∀ t ∈ Icc 0 T, dist (γ t) (δ t) ≤ dist (γ 0) (δ 0) * Real.exp (K * t) := by
  intro t ht
  have := dist_le_of_trajectories_ODE_of_mem (v := fun _ => V) (s := fun _ => closedBall (0 : E) R) (K := K)
    (f := γ) (g := δ) (a := 0) (b := T) (δ := dist (γ 0) (δ 0)) (fun _ _ => hK)
    (fun s hs => (hγ s hs).continuousAt.continuousWithinAt)
    (fun s hs => (hγ s (Ico_subset_Icc_self hs)).hasDerivWithinAt) (fun s hs => bγ s (Ico_subset_Icc_self hs))
    (fun s hs => (hδ s hs).continuousAt.continuousWithinAt)
    (fun s hs => (hδ s (Ico_subset_Icc_self hs)).hasDerivWithinAt) (fun s hs => bδ s (Ico_subset_Icc_self hs))
    le_rfl t ht
  rwa [sub_zero] at this

/-- The same backwards: the starting points are controlled by the end points. -/
theorem dist_backward {V : E → E} {R T : ℝ} (hT : 0 ≤ T) {K : ℝ≥0} (hK : LipschitzOnWith K V (closedBall 0 R))
    {γ δ : ℝ → E} (hγ : ∀ t ∈ Icc 0 T, HasDerivAt γ (V (γ t)) t)
    (hδ : ∀ t ∈ Icc 0 T, HasDerivAt δ (V (δ t)) t) (bγ : ∀ t ∈ Icc 0 T, γ t ∈ closedBall 0 R)
    (bδ : ∀ t ∈ Icc 0 T, δ t ∈ closedBall 0 R) :
    dist (γ 0) (δ 0) ≤ dist (γ T) (δ T) * Real.exp (K * T) := by
  have mem : ∀ s ∈ Icc 0 T, T - s ∈ Icc 0 T := fun s hs => ⟨by linarith [hs.2], by linarith [hs.1]⟩
  have rev : ∀ β : ℝ → E, (∀ t ∈ Icc 0 T, HasDerivAt β (V (β t)) t) →
      ∀ s ∈ Icc 0 T, HasDerivAt (fun s => β (T - s)) (-V (β (T - s))) s := fun β hβ s hs =>
    HasDerivAt.comp_const_sub T s (hβ (T - s) (mem s hs))
  have hK' : LipschitzOnWith K (fun y => -V y) (closedBall 0 R) :=
    LipschitzOnWith.of_dist_le_mul fun a ha b hb => by
      rw [dist_neg_neg]
      exact hK.dist_le_mul a ha b hb
  have := dist_forward (V := fun y => -V y) hK' (rev γ hγ) (rev δ hδ) (fun s hs => bγ _ (mem s hs))
    (fun s hs => bδ _ (mem s hs)) T (right_mem_Icc.2 hT)
  simpa using this

/-- A trajectory is bounded on every bounded time interval. -/
theorem Traj.exists_bound_Icc {V : E → E} {x : E} {γ : ℝ → E} (h : Traj V x γ) (T : ℝ) :
    ∃ R : ℝ, ∀ t ∈ Icc 0 T, γ t ∈ closedBall 0 R := by
  have c : ContinuousOn γ (Icc 0 T) := h.continuousOn.mono Icc_subset_Ici_self
  obtain ⟨R, hR⟩ := (isCompact_Icc.image_of_continuousOn c).isBounded.subset_closedBall 0
  exact ⟨R, fun t ht => hR (mem_image_of_mem _ ht)⟩

/-- **Uniqueness**: two trajectories from the same point agree at all later times. -/
theorem Traj.unique {V : E → E} (hV : ContDiff ℝ 1 V) {x : E} {γ δ : ℝ → E} (hγ : Traj V x γ) (hδ : Traj V x δ) :
    EqOn γ δ (Ici 0) := by
  intro T hT
  obtain ⟨R, hR⟩ := hγ.exists_bound_Icc T
  obtain ⟨S, hS⟩ := hδ.exists_bound_Icc T
  obtain ⟨K, hK⟩ := exists_lipschitzOnWith_ball hV (max R S)
  have := dist_forward hK (fun t ht => hγ.2 t ht.1) (fun t ht => hδ.2 t ht.1)
    (fun t ht => closedBall_subset_closedBall (le_max_left R S) (hR t ht))
    (fun t ht => closedBall_subset_closedBall (le_max_right R S) (hS t ht)) T (right_mem_Icc.2 hT)
  rw [hγ.1, hδ.1, dist_self, zero_mul] at this
  exact dist_le_zero.1 this

/-- **Basins of distinct points are disjoint.** -/
theorem basin_disjoint {V : E → E} (hV : ContDiff ℝ 1 V) {a b : E} (hab : a ≠ b) :
    Disjoint (basin V a) (basin V b) := by
  refine disjoint_left.2 fun x ⟨γ, hγ, la⟩ ⟨δ, hδ, lb⟩ => hab ?_
  have e : γ =ᶠ[atTop] δ := (eventually_ge_atTop 0).mono fun t ht => Traj.unique hV hγ hδ ht
  exact tendsto_nhds_unique (la.congr' e) lb

/-- A solution through `x` on a short interval around time zero. -/
theorem exists_local {V : E → E} (hV : ContDiff ℝ 1 V) (x : E) :
    ∃ ε > 0, ∃ β : ℝ → E, β 0 = x ∧ ∀ t ∈ Ioo (-ε) ε, HasDerivAt β (V (β t)) t := by
  have := FiniteDimensional.completeSpace ℝ E
  obtain ⟨β, h0, ε, hε, hd⟩ :=
    ContDiffAt.exists_forall_mem_closedBall_exists_eq_forall_mem_Ioo_hasDerivAt₀ (x₀ := x) (f := V) hV.contDiffAt 0
  rw [zero_sub, zero_add] at hd
  exact ⟨ε, hε, β, h0, hd⟩

/-- **A closedness property of trajectories**: the starting points of trajectories that stay, at every time
`t ≥ 0`, in a given closed set `C t` inside a fixed ball form a closed set. -/
theorem isClosed_confined {V : E → E} (hV : ContDiff ℝ 1 V) (R : ℝ) (C : ℝ → Set E)
    (hC : ∀ t, 0 ≤ t → IsClosed (C t)) (hR : ∀ t, 0 ≤ t → C t ⊆ closedBall 0 R) :
    IsClosed {x | ∃ γ, Traj V x γ ∧ ∀ t, 0 ≤ t → γ t ∈ C t} := by
  have := FiniteDimensional.completeSpace ℝ E
  refine isClosed_of_closure_subset fun x hx => ?_
  obtain ⟨u, hu, lu⟩ := mem_closure_iff_seq_limit.1 hx
  choose g hg hc using hu
  have bg : ∀ n t, 0 ≤ t → g n t ∈ closedBall (0 : E) R := fun n t ht => hR t ht (hc n t ht)
  obtain ⟨K, hK⟩ := exists_lipschitzOnWith_ball hV R
  have sep : ∀ n m t, 0 ≤ t → dist (g n t) (g m t) ≤ dist (u n) (u m) * Real.exp (K * t) := by
    intro n m t ht
    have := dist_forward hK (T := t) (fun s hs => (hg n).2 s hs.1) (fun s hs => (hg m).2 s hs.1)
      (fun s hs => bg n s hs.1) (fun s hs => bg m s hs.1) t (right_mem_Icc.2 ht)
    rwa [(hg n).1, (hg m).1] at this
  have cau : ∀ t, 0 ≤ t → CauchySeq fun n => g n t := by
    intro t ht
    rw [Metric.cauchySeq_iff]
    intro ε hε
    obtain ⟨N, hN⟩ := Metric.cauchySeq_iff.1 lu.cauchySeq (ε / Real.exp (K * t)) (div_pos hε (Real.exp_pos _))
    refine ⟨N, fun n hn m hm => lt_of_le_of_lt (sep n m t ht) ?_⟩
    exact (lt_div_iff₀ (Real.exp_pos _)).1 (hN n hn m hm)
  have ex : ∀ t, ∃ y, 0 ≤ t → Tendsto (fun n => g n t) atTop (𝓝 y) := by
    intro t
    by_cases ht : 0 ≤ t
    · obtain ⟨y, hy⟩ := cauchySeq_tendsto_of_complete (cau t ht)
      exact ⟨y, fun _ => hy⟩
    · exact ⟨0, fun h => absurd h ht⟩
  choose L hL using ex
  have mem : ∀ t, 0 ≤ t → L t ∈ C t := fun t ht =>
    (hC t ht).mem_of_tendsto (hL t ht) (Eventually.of_forall fun n => hc n t ht)
  have L0 : L 0 = x :=
    tendsto_nhds_unique (hL 0 le_rfl) (lu.congr fun n => ((hg n).1).symm)
  have unif : ∀ T, TendstoUniformlyOn (fun n t => g n t) L atTop (Icc 0 T) := by
    intro T
    rw [Metric.tendstoUniformlyOn_iff]
    intro ε hε
    have z : Tendsto (fun n => dist x (u n) * Real.exp (K * T)) atTop (𝓝 0) := by
      have := (tendsto_const_nhds (x := x)).dist lu
      rw [dist_self] at this
      simpa using this.mul_const (Real.exp (K * T))
    refine (z.eventually (gt_mem_nhds hε)).mono fun n hn t ht => ?_
    refine lt_of_le_of_lt ?_ hn
    have : ∀ᶠ m in atTop, dist (g m t) (g n t) ≤ dist (u m) (u n) * Real.exp (K * T) :=
      Eventually.of_forall fun m => (sep m n t ht.1).trans
        (mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 (mul_le_mul_of_nonneg_left ht.2 K.2)) dist_nonneg)
    exact le_of_tendsto_of_tendsto ((hL t ht.1).dist (tendsto_const_nhds (x := g n t)))
      ((lu.dist (tendsto_const_nhds (x := u n))).mul_const _) this
  have deriv : ∀ t, 0 < t → HasDerivAt L (V (L t)) t := by
    intro t ht
    have sub : Ioo (0 : ℝ) (t + 1) ⊆ Icc 0 (t + 1) := Ioo_subset_Icc_self
    have du : TendstoUniformlyOn (fun n s => V (g n s)) (fun s => V (L s)) atTop (Ioo 0 (t + 1)) := by
      rw [Metric.tendstoUniformlyOn_iff]
      intro ε hε
      have K1 : (0 : ℝ) < K + 1 := by positivity
      refine (Metric.tendstoUniformlyOn_iff.1 (unif (t + 1)) (ε / (K + 1)) (div_pos hε K1)).mono fun n hn s hs => ?_
      have s0 : 0 ≤ s := hs.1.le
      refine lt_of_le_of_lt (hK.dist_le_mul _ (hR s s0 (mem s s0)) _ (bg n s s0)) ?_
      have := (lt_div_iff₀ K1).1 (hn s (sub hs))
      nlinarith [dist_nonneg (x := L s) (y := g n s)]
    refine hasDerivAt_of_tendstoUniformlyOn isOpen_Ioo du
      (Eventually.of_forall fun n s hs => (hg n).2 s hs.1.le) (fun s hs => hL s hs.1.le) ⟨ht, by linarith⟩
  obtain ⟨ε, hε, β, β0, hβ⟩ := exists_local hV x
  have agree : ∀ t ∈ Ico (0 : ℝ) ε, L t = β t := by
    intro t ht
    have inside : ∀ s ∈ Icc (0 : ℝ) t, s ∈ Ioo (-ε) ε := fun s hs =>
      ⟨lt_of_lt_of_le (neg_lt_zero.2 hε) hs.1, lt_of_le_of_lt hs.2 ht.2⟩
    obtain ⟨S, hS⟩ := (isCompact_Icc.image_of_continuousOn
      (fun s hs => (hβ s (inside s hs)).continuousAt.continuousWithinAt :
        ContinuousOn β (Icc 0 t))).isBounded.subset_closedBall 0
    obtain ⟨K', hK'⟩ := exists_lipschitzOnWith_ball hV (max R S)
    have close : ∀ n, dist (g n t) (β t) ≤ dist (u n) x * Real.exp (K' * t) := by
      intro n
      have := dist_forward hK' (T := t) (fun s hs => (hg n).2 s hs.1) (fun s hs => hβ s (inside s hs))
        (fun s hs => closedBall_subset_closedBall (le_max_left R S) (bg n s hs.1))
        (fun s hs => closedBall_subset_closedBall (le_max_right R S) (hS (mem_image_of_mem _ hs)))
        t (right_mem_Icc.2 ht.1)
      rwa [(hg n).1, β0] at this
    have z : Tendsto (fun n => dist (u n) x * Real.exp (K' * t)) atTop (𝓝 0) := by
      have := lu.dist (tendsto_const_nhds (x := x))
      rw [dist_self] at this
      simpa using this.mul_const (Real.exp (K' * t))
    have : Tendsto (fun n => g n t) atTop (𝓝 (β t)) :=
      tendsto_iff_dist_tendsto_zero.2 (squeeze_zero (fun _ => dist_nonneg) close z)
    exact tendsto_nhds_unique (hL t ht.1) this
  classical
  refine ⟨fun t => if 0 ≤ t then L t else β t, ⟨by simp [L0], fun t ht => ?_⟩, fun t ht => by simpa [ht] using mem t ht⟩
  rcases ht.eq_or_lt with rfl | pos
  · have e : (fun t => if 0 ≤ t then L t else β t) =ᶠ[𝓝 0] β := by
      refine Filter.eventually_of_mem (Ioo_mem_nhds (neg_lt_zero.2 hε) hε) fun s hs => ?_
      change (if 0 ≤ s then L s else β s) = β s
      by_cases h : 0 ≤ s
      · rw [if_pos h]
        exact agree s ⟨h, hs.2⟩
      · rw [if_neg h]
    have d := hβ 0 ⟨neg_lt_zero.2 hε, hε⟩
    simp only [le_refl, ite_true]
    rw [L0, ← β0]
    exact d.congr_of_eventuallyEq e
  · have e : (fun t => if 0 ≤ t then L t else β t) =ᶠ[𝓝 t] L :=
      Filter.eventually_of_mem (Ioi_mem_nhds pos) fun s (hs : 0 < s) => if_pos hs.le
    simp only [pos.le, ite_true]
    exact (deriv t pos).congr_of_eventuallyEq e

/-- A trajectory with a limit is bounded for all later times. -/
theorem Traj.exists_bound_of_tendsto {V : E → E} {x a : E} {γ : ℝ → E} (h : Traj V x γ)
    (hl : Tendsto γ atTop (𝓝 a)) : ∃ R : ℕ, ∀ t, 0 ≤ t → γ t ∈ closedBall 0 (R : ℝ) := by
  obtain ⟨N, hN⟩ := eventually_atTop.1 (hl.eventually (closedBall_mem_nhds a one_pos))
  obtain ⟨S, hS⟩ := h.exists_bound_Icc N
  obtain ⟨R, hR⟩ := exists_nat_ge (max S (‖a‖ + 1))
  refine ⟨R, fun t ht => closedBall_subset_closedBall hR ?_⟩
  rcases le_total t N with c | c
  · exact closedBall_subset_closedBall (le_max_left _ _) (hS t ⟨ht, c⟩)
  · refine closedBall_subset_closedBall (le_max_right _ _) ?_
    have := hN t c
    rw [mem_closedBall]
    refine (dist_triangle _ a _).trans ?_
    rw [dist_zero_right a]
    linarith

/-- **Every basin of a once continuously differentiable flow is a Borel set.** -/
theorem measurableSet_basin [MeasurableSpace E] [BorelSpace E] {V : E → E} (hV : ContDiff ℝ 1 V) (a : E) :
    MeasurableSet (basin V a) := by
  set S : ℕ → ℕ → ℕ → Set E := fun R k N => {x | ∃ γ, Traj V x γ ∧ ∀ t, 0 ≤ t →
    γ t ∈ closedBall 0 (R : ℝ) ∩ {y | (N : ℝ) ≤ t → dist y a ≤ 1 / (k + 1)}} with hS
  have closed : ∀ R k N, IsClosed (S R k N) := by
    intro R k N
    refine isClosed_confined hV R _ (fun t _ => isClosed_closedBall.inter ?_) (fun t _ => inter_subset_left)
    by_cases h : (N : ℝ) ≤ t
    · simp only [h, true_implies]
      exact isClosed_le (continuous_id.dist continuous_const) continuous_const
    · simp [h]
  have eq : basin V a = ⋃ R, ⋂ k, ⋃ N, S R k N := by
    ext x
    simp only [mem_iUnion, mem_iInter]
    constructor
    · rintro ⟨γ, h, hl⟩
      obtain ⟨R, hR⟩ := h.exists_bound_of_tendsto hl
      refine ⟨R, fun k => ?_⟩
      have : ∀ᶠ t in atTop, dist (γ t) a ≤ 1 / (k + 1) :=
        hl.eventually (closedBall_mem_nhds a (by positivity))
      obtain ⟨M, hM⟩ := eventually_atTop.1 this
      obtain ⟨N, hN⟩ := exists_nat_ge M
      exact ⟨N, γ, h, fun t ht => ⟨hR t ht, fun c => hM t (hN.trans c)⟩⟩
    · rintro ⟨R, h⟩
      obtain ⟨N0, γ, hγ, _⟩ := h 0
      refine ⟨γ, hγ, Metric.tendsto_atTop.2 fun ε hε => ?_⟩
      obtain ⟨k, hk⟩ := exists_nat_one_div_lt hε
      obtain ⟨N, δ, hδ, hb⟩ := h k
      refine ⟨N, fun t ht => ?_⟩
      have t0 : 0 ≤ t := (Nat.cast_nonneg N).trans ht
      rw [Traj.unique hV hγ hδ t0]
      exact lt_of_le_of_lt ((hb t t0).2 ht) hk
  rw [eq]
  exact MeasurableSet.iUnion fun R => MeasurableSet.iInter fun k => MeasurableSet.iUnion fun N =>
    (closed R k N).measurableSet

end FiniteDim

end AimProofs.Basins
