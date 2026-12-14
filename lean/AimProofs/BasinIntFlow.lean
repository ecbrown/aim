/- Copyright (C) 2026 Eric Brown -/
/-
A once continuously differentiable, bounded, Lipschitz field on coordinate space has a flow for all positive and
negative times, and the flow distorts volume by at most `exp (n K |t|)`. No derivative of the flow with respect
to its starting point is used anywhere.
-/
import Mathlib.MeasureTheory.Measure.Hausdorff
import AimProofs.BasinsPartition

open MeasureTheory Filter Set Metric
open scoped Topology NNReal ENNReal
open AimProofs.Basins

namespace AimProofs.BasinInt

variable {n : ℕ}

/-- The conditions on the field: once continuously differentiable, bounded, and Lipschitz on all of space. -/
structure Tame (V : (Fin n → ℝ) → (Fin n → ℝ)) : Prop where
  smooth : ContDiff ℝ 1 V
  bounded : ∃ M : ℝ, ∀ x, ‖V x‖ ≤ M
  lipschitz : ∃ K : ℝ≥0, LipschitzWith K V

/-- `γ` solves `x' = V x` at all times, past and future. -/
def Sol (V : (Fin n → ℝ) → (Fin n → ℝ)) (γ : ℝ → (Fin n → ℝ)) : Prop :=
  ∀ t, HasDerivAt γ (V (γ t)) t

/-- A region that no solution enters or leaves. -/
def Invariant (V : (Fin n → ℝ) → (Fin n → ℝ)) (Ω : Set (Fin n → ℝ)) : Prop :=
  ∀ γ, Sol V γ → γ 0 ∈ Ω → ∀ t, γ t ∈ Ω

variable {V : (Fin n → ℝ) → (Fin n → ℝ)}

theorem exists_sol (h : Tame V) (x : Fin n → ℝ) : ∃ γ, γ 0 = x ∧ Sol V γ := by
  obtain ⟨M, hM⟩ := h.bounded
  obtain ⟨K, hK⟩ := h.lipschitz
  have M0 : 0 ≤ M := (norm_nonneg _).trans (hM x)
  have sol : ∀ N : ℕ, ∃ α : ℝ → (Fin n → ℝ), α 0 = x ∧
      ∀ t ∈ Ioo (-(N + 1 : ℝ)) (N + 1), HasDerivAt α (V (α t)) t := by
    intro N
    have N0 : (0 : ℝ) ≤ N := Nat.cast_nonneg N
    set t₀ : Icc (-(N + 1 : ℝ)) (N + 1) := ⟨0, by constructor <;> linarith⟩ with ht₀
    set a : ℝ≥0 := ⟨M * (N + 1), mul_nonneg M0 (by linarith)⟩ with ha
    have pl : IsPicardLindelof (fun _ => V) t₀ x a 0 ⟨M, M0⟩ K :=
      { lipschitzOnWith := fun _ _ => hK.lipschitzOnWith
        continuousOn := fun _ _ => continuousOn_const
        norm_le := fun _ _ y _ => hM y
        mul_max_le := by
          change M * max ((N : ℝ) + 1 - 0) (0 - (-(N + 1 : ℝ))) ≤ M * (N + 1) - 0
          rw [sub_zero, sub_zero, zero_sub, neg_neg, max_self] }
    obtain ⟨α, h0, hd⟩ := pl.exists_eq_forall_mem_Icc_hasDerivWithinAt₀
    exact ⟨α, h0, fun t ht => (hd t (Ioo_subset_Icc_self ht)).hasDerivAt (Icc_mem_nhds ht.1 ht.2)⟩
  choose α α0 αd using sol
  have agree : ∀ N M : ℕ, N ≤ M → EqOn (α N) (α M) (Ioo (-(N + 1 : ℝ)) (N + 1)) := by
    intro N M hNM
    have c : (N : ℝ) ≤ M := Nat.cast_le.2 hNM
    have N0 : (0 : ℝ) ≤ N := Nat.cast_nonneg N
    refine ODE_solution_unique_of_mem_Ioo (v := fun _ => V) (s := fun _ => univ) (K := K) (t₀ := 0)
      (fun _ _ => hK.lipschitzOnWith) ⟨by linarith, by linarith⟩ (fun t ht => ⟨αd N t ht, mem_univ _⟩)
      (fun t ht => ⟨αd M t ⟨by linarith [ht.1], by linarith [ht.2]⟩, mem_univ _⟩) (by rw [α0, α0])
  set γ : ℝ → (Fin n → ℝ) := fun t => α ⌈|t|⌉₊ t with hγ
  have mem : ∀ t : ℝ, t ∈ Ioo (-((⌈|t|⌉₊ : ℝ) + 1)) ((⌈|t|⌉₊ : ℝ) + 1) := by
    intro t
    have up : |t| < (⌈|t|⌉₊ : ℝ) + 1 := lt_of_le_of_lt (Nat.le_ceil _) (lt_add_one _)
    exact abs_lt.1 up
  have eq : ∀ N : ℕ, ∀ t ∈ Ioo (-(N + 1 : ℝ)) (N + 1), γ t = α N t := by
    intro N t ht
    rcases le_total ⌈|t|⌉₊ N with c | c
    · exact agree _ _ c (mem t)
    · exact (agree _ _ c ht).symm
  refine ⟨γ, ?_, fun t => ?_⟩
  · change α ⌈|(0 : ℝ)|⌉₊ 0 = x
    exact α0 _
  · have e : γ =ᶠ[𝓝 t] α ⌈|t|⌉₊ :=
      Filter.eventually_of_mem (Ioo_mem_nhds (mem t).1 (mem t).2) fun s hs => eq _ s hs
    have := (αd _ t (mem t)).congr_of_eventuallyEq e
    rwa [← eq _ t (mem t)] at this

/-- The flow: the solution from `x`, at time `t`. It is meaningful for a `Tame` field. -/
noncomputable def flow (h : Tame V) (t : ℝ) (x : Fin n → ℝ) : Fin n → ℝ :=
  Classical.choose (exists_sol h x) t

theorem flow_zero (h : Tame V) (x : Fin n → ℝ) : flow h 0 x = x :=
  (Classical.choose_spec (exists_sol h x)).1

theorem sol_flow (h : Tame V) (x : Fin n → ℝ) : Sol V fun t => flow h t x :=
  (Classical.choose_spec (exists_sol h x)).2

theorem Sol.eq_flow (h : Tame V) {γ : ℝ → (Fin n → ℝ)} (hγ : Sol V γ) : γ = fun t => flow h t (γ 0) := by
  obtain ⟨K, hK⟩ := h.lipschitz
  exact ODE_solution_unique_univ (v := fun _ => V) (s := fun _ => univ) (t₀ := 0)
    (fun _ => hK.lipschitzOnWith) (fun t => ⟨hγ t, mem_univ _⟩) (fun t => ⟨sol_flow h _ t, mem_univ _⟩)
    (flow_zero h _).symm

theorem Sol.shift {γ : ℝ → (Fin n → ℝ)} (hγ : Sol V γ) (τ : ℝ) : Sol V fun t => γ (t + τ) :=
  fun t => HasDerivAt.comp_add_const t τ (hγ (t + τ))

theorem flow_add (h : Tame V) (s t : ℝ) (x : Fin n → ℝ) : flow h s (flow h t x) = flow h (s + t) x := by
  have e := Sol.eq_flow h ((sol_flow h x).shift t)
  simp only [zero_add] at e
  exact (congrFun e s).symm

theorem flow_neg_flow (h : Tame V) (t : ℝ) (x : Fin n → ℝ) : flow h (-t) (flow h t x) = x := by
  rw [flow_add, neg_add_cancel, flow_zero]

theorem flow_flow_neg (h : Tame V) (t : ℝ) (x : Fin n → ℝ) : flow h t (flow h (-t) x) = x := by
  rw [flow_add, add_neg_cancel, flow_zero]

theorem Invariant.flow_mem_iff (h : Tame V) {Ω : Set (Fin n → ℝ)} (hΩ : Invariant V Ω) (t : ℝ) (x : Fin n → ℝ) :
    flow h t x ∈ Ω ↔ x ∈ Ω := by
  have go : ∀ y, y ∈ Ω → ∀ s, flow h s y ∈ Ω := fun y hy s =>
    hΩ _ (sol_flow h y) (by rwa [flow_zero]) s
  refine ⟨fun m => ?_, fun m => go x m t⟩
  have := go _ m (-t)
  rwa [flow_neg_flow] at this

theorem invariant_univ : Invariant V univ :=
  fun _ _ _ _ => mem_univ _

/-- The flow moves a point no further than the bound of the field times the elapsed time. -/
theorem norm_flow_sub_le (h : Tame V) {M : ℝ} (hM : ∀ x, ‖V x‖ ≤ M) (s t : ℝ) (x : Fin n → ℝ) :
    ‖flow h t x - flow h s x‖ ≤ M * ‖t - s‖ :=
  convex_univ.norm_image_sub_le_of_norm_hasDerivWithin_le (f := fun r => flow h r x)
    (f' := fun r => V (flow h r x)) (fun r _ => (sol_flow h x r).hasDerivWithinAt) (fun _ _ => hM _)
    (mem_univ s) (mem_univ t)

theorem dist_flow_le_of_nonneg (h : Tame V) {K : ℝ≥0} (hK : LipschitzWith K V) {t : ℝ} (ht : 0 ≤ t)
    (x y : Fin n → ℝ) : dist (flow h t x) (flow h t y) ≤ dist x y * Real.exp (K * t) := by
  have := dist_le_of_trajectories_ODE (v := fun _ => V) (K := K) (f := fun r => flow h r x)
    (g := fun r => flow h r y) (a := 0) (b := t) (δ := dist x y) (fun _ => hK)
    (fun r _ => (sol_flow h x r).continuousAt.continuousWithinAt)
    (fun r _ => (sol_flow h x r).hasDerivWithinAt)
    (fun r _ => (sol_flow h y r).continuousAt.continuousWithinAt)
    (fun r _ => (sol_flow h y r).hasDerivWithinAt) (by simp only [flow_zero, le_refl]) t (right_mem_Icc.2 ht)
  simpa using this

theorem tame_neg (h : Tame V) : Tame fun x => -V x := by
  obtain ⟨M, hM⟩ := h.bounded
  obtain ⟨K, hK⟩ := h.lipschitz
  exact ⟨h.smooth.neg, ⟨M, fun x => by rw [norm_neg]; exact hM x⟩, K,
    LipschitzWith.of_dist_le_mul fun a b => by rw [dist_neg_neg]; exact hK.dist_le_mul a b⟩

theorem flow_neg_field (h : Tame V) (t : ℝ) (x : Fin n → ℝ) : flow (tame_neg h) t x = flow h (-t) x := by
  have s : Sol (fun y => -V y) fun r => flow h (-r) x := fun r => by
    have := (sol_flow h x (-r)).scomp r (hasDerivAt_neg r)
    simpa [Function.comp_def] using this
  have e := Sol.eq_flow (tame_neg h) s
  simp only [neg_zero, flow_zero] at e
  exact (congrFun e t).symm

/-- The flow at time `t` is Lipschitz with constant `exp (K |t|)`. -/
theorem lipschitzWith_flow (h : Tame V) {K : ℝ≥0} (hK : LipschitzWith K V) (t : ℝ) :
    LipschitzWith (Real.toNNReal (Real.exp (K * |t|))) (flow h t) := by
  refine LipschitzWith.of_dist_le_mul fun x y => ?_
  rw [Real.coe_toNNReal _ (Real.exp_pos _).le, mul_comm]
  rcases le_total 0 t with ht | ht
  · rw [abs_of_nonneg ht]
    exact dist_flow_le_of_nonneg h hK ht x y
  · have hK' : LipschitzWith K fun x => -V x :=
      LipschitzWith.of_dist_le_mul fun a b => by rw [dist_neg_neg]; exact hK.dist_le_mul a b
    have := dist_flow_le_of_nonneg (tame_neg h) hK' (neg_nonneg.2 ht) x y
    rw [flow_neg_field, flow_neg_field, neg_neg] at this
    rwa [abs_of_nonpos ht]

/-- The flow is continuous in time and starting point together. -/
theorem continuous_flow (h : Tame V) : Continuous fun p : ℝ × (Fin n → ℝ) => flow h p.1 p.2 := by
  obtain ⟨M, hM⟩ := h.bounded
  obtain ⟨K, hK⟩ := h.lipschitz
  refine continuous_iff_continuousAt.2 fun p => ?_
  rw [ContinuousAt, tendsto_iff_dist_tendsto_zero]
  have bound : ∀ q : ℝ × (Fin n → ℝ), dist (flow h q.1 q.2) (flow h p.1 p.2)
      ≤ dist q.2 p.2 * Real.exp (K * |q.1|) + M * ‖q.1 - p.1‖ := by
    intro q
    refine (dist_triangle _ (flow h q.1 p.2) _).trans (add_le_add ?_ ?_)
    · have := (lipschitzWith_flow h hK q.1).dist_le_mul q.2 p.2
      rwa [Real.coe_toNNReal _ (Real.exp_pos _).le, mul_comm] at this
    · rw [dist_eq_norm]
      exact norm_flow_sub_le h hM p.1 q.1 p.2
  refine squeeze_zero (fun _ => dist_nonneg) bound ?_
  have c : Continuous fun q : ℝ × (Fin n → ℝ) =>
      dist q.2 p.2 * Real.exp (K * |q.1|) + M * ‖q.1 - p.1‖ := by fun_prop
  simpa using c.tendsto p

theorem continuous_flow_right (h : Tame V) (t : ℝ) : Continuous (flow h t) :=
  (continuous_flow h).comp (continuous_const.prodMk continuous_id)

/-! ### Volume -/

/-- The volume distortion bound `exp (n K |t|)`. -/
noncomputable def dist_const (n : ℕ) (K : ℝ≥0) (t : ℝ) : ℝ :=
  Real.exp (K * |t|) ^ n

theorem one_le_dist_const (n : ℕ) (K : ℝ≥0) (t : ℝ) : 1 ≤ dist_const n K t :=
  one_le_pow₀ (Real.one_le_exp (mul_nonneg K.coe_nonneg (abs_nonneg t)))

theorem map_flow_le (h : Tame V) {K : ℝ≥0} (hK : LipschitzWith K V) (t : ℝ) :
    Measure.map (flow h t) volume ≤ ENNReal.ofReal (dist_const n K t) • volume := by
  refine Measure.le_iff.2 fun A hA => ?_
  rw [Measure.map_apply (continuous_flow_right h t).measurable hA, _root_.smul_apply, smul_eq_mul]
  have e : flow h t ⁻¹' A = flow h (-t) '' A := by
    ext x
    constructor
    · exact fun m => ⟨_, m, flow_neg_flow h t x⟩
    · rintro ⟨y, hy, rfl⟩
      rw [mem_preimage, flow_flow_neg]
      exact hy
  have l := (lipschitzWith_flow h hK (-t)).hausdorffMeasure_image_le (d := (Fintype.card (Fin n) : ℝ))
    (Nat.cast_nonneg _) A
  rw [hausdorffMeasure_pi_real, abs_neg, ENNReal.rpow_natCast, Fintype.card_fin] at l
  rw [e]
  refine l.trans_eq ?_
  rw [dist_const, ENNReal.ofReal_pow (Real.exp_pos _).le]
  rfl

theorem integrable_comp_flow (h : Tame V) {F : Type*} [NormedAddCommGroup F] {f : (Fin n → ℝ) → F}
    (hf : Integrable f) (t : ℝ) : Integrable fun x => f (flow h t x) := by
  obtain ⟨K, hK⟩ := h.lipschitz
  have i : Integrable f (Measure.map (flow h t) volume) :=
    (hf.smul_measure ENNReal.ofReal_ne_top).mono_measure (map_flow_le h hK t)
  exact i.comp_measurable (continuous_flow_right h t).measurable

theorem integral_comp_flow_le (h : Tame V) {K : ℝ≥0} (hK : LipschitzWith K V) {f : (Fin n → ℝ) → ℝ}
    (hf : Integrable f) (f0 : ∀ x, 0 ≤ f x) (t : ℝ) :
    ∫ x, f (flow h t x) ≤ dist_const n K t * ∫ x, f x := by
  have m := (continuous_flow_right h t).measurable
  have i : Integrable f (ENNReal.ofReal (dist_const n K t) • volume) := hf.smul_measure ENNReal.ofReal_ne_top
  rw [← integral_map m.aemeasurable (i.mono_measure (map_flow_le h hK t)).aestronglyMeasurable]
  refine (integral_mono_measure (map_flow_le h hK t) (Eventually.of_forall f0) i).trans_eq ?_
  rw [integral_smul_measure, ENNReal.toReal_ofReal (zero_le_one.trans (one_le_dist_const n K t)), smul_eq_mul]

/-- **Distortion**: composing with the flow changes the integral of an integrable function by at most
`(exp (n K |t|) - 1)` times the integral of its absolute value. -/
theorem abs_integral_comp_flow_sub_le (h : Tame V) {K : ℝ≥0} (hK : LipschitzWith K V) {f : (Fin n → ℝ) → ℝ}
    (hf : Integrable f) (t : ℝ) :
    |(∫ x, f (flow h t x)) - ∫ x, f x| ≤ (dist_const n K t - 1) * ∫ x, ‖f x‖ := by
  have c1 := one_le_dist_const n K t
  have pos : ∀ g : (Fin n → ℝ) → ℝ, Integrable g → (∀ x, 0 ≤ g x) →
      |(∫ x, g (flow h t x)) - ∫ x, g x| ≤ (dist_const n K t - 1) * ∫ x, g x := by
    intro g hg g0
    have a := integral_comp_flow_le h hK hg g0 t
    have b := integral_comp_flow_le h hK (integrable_comp_flow h hg t) (fun _ => g0 _) (-t)
    simp only [flow_flow_neg] at b
    have e : dist_const n K (-t) = dist_const n K t := by rw [dist_const, dist_const, abs_neg]
    rw [e] at b
    have J : 0 ≤ ∫ x, g (flow h t x) := integral_nonneg fun _ => g0 _
    have I : 0 ≤ ∫ x, g x := integral_nonneg g0
    rw [abs_le]
    constructor
    · rcases le_total (∫ x, g (flow h t x)) (∫ x, g x) with c | c
      · nlinarith [mul_le_mul_of_nonneg_left c (sub_nonneg.2 c1)]
      · nlinarith [mul_nonneg (sub_nonneg.2 c1) I]
    · linarith
  have p : Integrable fun x => max (f x) 0 := hf.pos_part
  have q : Integrable fun x => max (-f x) 0 := hf.neg.pos_part
  have split : ∀ y, f y = max (f y) 0 - max (-f y) 0 := fun y => (max_zero_sub_max_neg_zero_eq_self _).symm
  have nrm : ∀ y, ‖f y‖ = max (f y) 0 + max (-f y) 0 := fun y => by
    rw [Real.norm_eq_abs]
    exact (max_zero_add_max_neg_zero_eq_abs_self _).symm
  have I1 : ∫ x, f x = (∫ x, max (f x) 0) - ∫ x, max (-f x) 0 := by
    rw [← integral_sub p q]
    exact integral_congr_ae (Eventually.of_forall fun x => split x)
  have I2 : ∫ x, f (flow h t x) = (∫ x, max (f (flow h t x)) 0) - ∫ x, max (-f (flow h t x)) 0 := by
    rw [← integral_sub (integrable_comp_flow h p t) (integrable_comp_flow h q t)]
    exact integral_congr_ae (Eventually.of_forall fun x => split _)
  have I3 : ∫ x, ‖f x‖ = (∫ x, max (f x) 0) + ∫ x, max (-f x) 0 := by
    rw [← integral_add p q]
    exact integral_congr_ae (Eventually.of_forall fun x => nrm x)
  rw [I1, I2, I3, mul_add]
  have a := pos _ p fun _ => le_max_right _ _
  have b := pos _ q fun _ => le_max_right _ _
  refine le_trans ?_ (add_le_add a b)
  refine le_trans (le_of_eq ?_) (abs_sub _ _)
  congr 1
  ring

theorem integral_norm_comp_flow_le (h : Tame V) {K : ℝ≥0} (hK : LipschitzWith K V) {f : (Fin n → ℝ) → ℝ}
    (hf : Integrable f) (t : ℝ) : ∫ x, ‖f (flow h t x)‖ ≤ dist_const n K t * ∫ x, ‖f x‖ :=
  integral_comp_flow_le h hK hf.norm (fun _ => norm_nonneg _) t

end AimProofs.BasinInt
