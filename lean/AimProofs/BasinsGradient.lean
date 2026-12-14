/- Copyright (C) 2026 Eric Brown -/
/-
Gradient flows of a density: the density does not decrease along a trajectory; a bounded trajectory converges to a
critical point when the critical points it can reach are countable; for a positive density that vanishes at
infinity every point with positive density has a trajectory for all later times.
-/
import Mathlib.Analysis.Calculus.BumpFunction.FiniteDimension
import Mathlib.Analysis.Calculus.ContDiff.FiniteDimension
import Mathlib.Analysis.Calculus.FDeriv.Symmetric
import Mathlib.Analysis.Real.Cardinality
import Mathlib.Topology.Order.IntermediateValue
import AimProofs.BasinsSaddle

open MeasureTheory Filter Set Metric Matrix
open scoped Topology NNReal

namespace AimProofs.Basins

variable {n : ℕ}

/-- The gradient in coordinates. -/
noncomputable def gradient (ρ : (Fin n → ℝ) → ℝ) : (Fin n → ℝ) → (Fin n → ℝ) :=
  fun x k => fderiv ℝ ρ x (Pi.single k 1)

theorem contDiff_gradient {ρ : (Fin n → ℝ) → ℝ} (h : ContDiff ℝ 2 ρ) : ContDiff ℝ 1 (gradient ρ) :=
  contDiff_pi.2 fun _ => (h.fderiv_right (m := 1) (by norm_num)).clm_apply contDiff_const

theorem fderiv_apply_eq_sum (ρ : (Fin n → ℝ) → ℝ) (x v : Fin n → ℝ) :
    fderiv ℝ ρ x v = ∑ k, v k * gradient ρ x k := by
  conv_lhs => rw [pi_eq_sum_univ' v]
  simp only [map_sum, map_smul, smul_eq_mul, gradient]

/-- The Hessian matrix. -/
noncomputable def hessian (ρ : (Fin n → ℝ) → ℝ) (p : Fin n → ℝ) : Matrix (Fin n) (Fin n) ℝ :=
  Matrix.of fun i k => fderiv ℝ (gradient ρ) p (Pi.single k 1) i

theorem fderiv_gradient {ρ : (Fin n → ℝ) → ℝ} (p v : Fin n → ℝ) :
    fderiv ℝ (gradient ρ) p v = hessian ρ p *ᵥ v := by
  conv_lhs => rw [pi_eq_sum_univ' v]
  funext i
  simp only [map_sum, map_smul, Finset.sum_apply, Pi.smul_apply, smul_eq_mul, mulVec, dotProduct, hessian,
    of_apply]
  exact Finset.sum_congr rfl fun k _ => mul_comm _ _

theorem hessian_isSymm {ρ : (Fin n → ℝ) → ℝ} (h : ContDiff ℝ 2 ρ) (p : Fin n → ℝ) : (hessian ρ p).IsSymm := by
  have d : DifferentiableAt ℝ (fderiv ℝ ρ) p :=
    ((h.fderiv_right (m := 1) (by norm_num)).differentiable one_ne_zero) p
  have e : ∀ i k, hessian ρ p i k = fderiv ℝ (fderiv ℝ ρ) p (Pi.single k 1) (Pi.single i 1) := by
    intro i k
    have g : DifferentiableAt ℝ (gradient ρ) p := (contDiff_gradient h).differentiable one_ne_zero p
    have c : fderiv ℝ (fun y => gradient ρ y i) p = (ContinuousLinearMap.proj i).comp (fderiv ℝ (gradient ρ) p) :=
      ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin n => ℝ) i).hasFDerivAt.comp p g.hasFDerivAt).fderiv
    have c' : fderiv ℝ (fun y => gradient ρ y i) p (Pi.single k 1) = hessian ρ p i k := by
      rw [c]
      rfl
    rw [← c']
    change fderiv ℝ (fun y => fderiv ℝ ρ y (Pi.single i 1)) p (Pi.single k 1) = _
    rw [fderiv_clm_apply d (differentiableAt_const _)]
    simp
  have sym := (h.contDiffAt (x := p)).isSymmSndFDerivAt (by simp)
  refine Matrix.IsSymm.ext fun i k => ?_
  rw [e, e]
  exact sym _ _

/-- For a gradient flow, a direction of positive curvature is an unstable direction. -/
theorem hasUnstable_gradient {ρ : (Fin n → ℝ) → ℝ} (h : ContDiff ℝ 2 ρ) {p : Fin n → ℝ}
    (hp : ∃ v, 0 < v ⬝ᵥ hessian ρ p *ᵥ v) : HasUnstableDirection (gradient ρ) p :=
  ⟨hessian ρ p, hessian_isSymm h p, fderiv_gradient p, hp⟩

theorem hasDerivAt_along {ρ : (Fin n → ℝ) → ℝ} (h : ContDiff ℝ 2 ρ) {γ : ℝ → (Fin n → ℝ)} {t : ℝ}
    {v : Fin n → ℝ} (d : HasDerivAt γ v t) :
    HasDerivAt (fun s => ρ (γ s)) (∑ k, v k * gradient ρ (γ t) k) t := by
  rw [← fderiv_apply_eq_sum]
  exact ((h.differentiable two_ne_zero _).hasFDerivAt).comp_hasDerivAt t d

/-- **The density does not decrease along a trajectory of its gradient.** -/
theorem monotoneOn_density {ρ : (Fin n → ℝ) → ℝ} (h : ContDiff ℝ 2 ρ) {x : Fin n → ℝ} {γ : ℝ → (Fin n → ℝ)}
    (hγ : Traj (gradient ρ) x γ) : MonotoneOn (fun t => ρ (γ t)) (Ici 0) := by
  have D : ∀ t, 0 ≤ t → HasDerivAt (fun s => ρ (γ s)) (∑ k, gradient ρ (γ t) k * gradient ρ (γ t) k) t :=
    fun t ht => hasDerivAt_along h (hγ.2 t ht)
  refine monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ici 0)
    (f' := fun t => ∑ k, gradient ρ (γ t) k * gradient ρ (γ t) k)
    (fun t ht => (D t ht).continuousAt.continuousWithinAt)
    (fun t ht => (D t (interior_subset ht : t ∈ Ici (0 : ℝ))).hasDerivWithinAt)
    fun t _ => Finset.sum_nonneg fun _ _ => mul_self_nonneg _

/-- Along a trajectory to `a` the density stays below its value at `a`. -/
theorem density_le_of_tendsto {ρ : (Fin n → ℝ) → ℝ} (h : ContDiff ℝ 2 ρ) {x a : Fin n → ℝ}
    {γ : ℝ → (Fin n → ℝ)} (hγ : Traj (gradient ρ) x γ) (hl : Tendsto γ atTop (𝓝 a)) : ρ x ≤ ρ a := by
  refine ge_of_tendsto ((h.continuous.tendsto a).comp hl) ((eventually_ge_atTop 0).mono fun t ht => ?_)
  have := monotoneOn_density h hγ self_mem_Ici ht ht
  have e : ρ (γ 0) ≤ ρ (γ t) := this
  rwa [hγ.1] at e

/-- **Every cluster point of a bounded gradient trajectory is critical.** -/
theorem gradient_eq_zero_of_mapClusterPt {ρ : (Fin n → ℝ) → ℝ} (h : ContDiff ℝ 2 ρ) {x p : Fin n → ℝ}
    {γ : ℝ → (Fin n → ℝ)} (hγ : Traj (gradient ρ) x γ) {R : ℝ} (hR : ∀ t, 0 ≤ t → γ t ∈ closedBall 0 R)
    (hp : MapClusterPt p atTop γ) : gradient ρ p = 0 ∧ ρ x ≤ ρ p := by
  set V := gradient ρ with hV
  have cV : Continuous V := (contDiff_gradient h).continuous
  have mono := monotoneOn_density h hγ
  -- the density along the trajectory converges
  set f : ℝ → ℝ := fun t => ρ (γ (max t 0)) with hf
  have fm : Monotone f := fun a b hab =>
    mono (le_max_right a 0) (le_max_right b 0) (max_le_max hab le_rfl)
  obtain ⟨B, hB⟩ := ((isCompact_closedBall (0 : Fin n → ℝ) R).image h.continuous).bddAbove
  have bdd : BddAbove (range f) := ⟨B, by
    rintro _ ⟨t, rfl⟩
    exact hB (mem_image_of_mem ρ (hR _ (le_max_right t 0)))⟩
  have lim := tendsto_atTop_ciSup fm bdd
  set l := ⨆ t, f t with hl
  have ev : f =ᶠ[atTop] fun t => ρ (γ t) :=
    (eventually_ge_atTop 0).mono fun t ht => by simp only [hf, max_eq_left ht]
  have lim' : Tendsto (fun t => ρ (γ t)) atTop (𝓝 l) := lim.congr' ev
  have below : ρ x ≤ ρ p := by
    refine le_of_not_gt fun c => ?_
    have o : ∀ᶠ y in 𝓝 p, ρ y < ρ x := h.continuous.continuousAt.eventually_lt_const c
    obtain ⟨t, t1, t2⟩ := ((hp.frequently o).and_eventually (eventually_ge_atTop 0)).exists
    have : ρ (γ 0) ≤ ρ (γ t) := mono self_mem_Ici t2 t2
    rw [hγ.1] at this
    exact absurd (lt_of_le_of_lt this t1) (lt_irrefl _)
  refine ⟨?_, below⟩
  by_contra ne
  have : ∃ k, V p k ≠ 0 := by
    by_contra c
    push Not at c
    exact ne (funext c)
  obtain ⟨k, hk⟩ := this
  set c := V p k ^ 2 / 2 with hc
  have c0 : 0 < c := by positivity
  have near : ∀ᶠ y in 𝓝 p, c < V y k ^ 2 :=
    (((continuous_apply k).comp cV).pow 2).continuousAt.eventually_const_lt (by
      change c < V p k ^ 2
      rw [hc]
      exact half_lt_self (by positivity))
  obtain ⟨r, hr, sub⟩ := Metric.eventually_nhds_iff.1 near
  obtain ⟨M, hM⟩ := (isCompact_closedBall (0 : Fin n → ℝ) R).exists_bound_of_continuousOn cV.continuousOn
  have M0 : 0 ≤ M := (norm_nonneg _).trans (hM _ (hR 0 le_rfl))
  set τ := r / (2 * (M + 1)) with hτ
  have τ0 : 0 < τ := div_pos hr (by positivity)
  have move : ∀ t, 0 ≤ t → ∀ s ∈ Icc t (t + τ), dist (γ s) (γ t) ≤ r / 2 := by
    intro t ht s hs
    have := norm_image_sub_le_of_norm_deriv_le_segment' (f := γ) (f' := fun u => V (γ u)) (a := t)
      (b := t + τ) (C := M) (fun u hu => (hγ.2 u (ht.trans hu.1)).hasDerivWithinAt)
      (fun u hu => hM _ (hR u (ht.trans hu.1))) s hs
    rw [dist_eq_norm]
    refine this.trans ?_
    have : M * (s - t) ≤ (M + 1) * τ :=
      mul_le_mul (by linarith) (by linarith [hs.2]) (sub_nonneg.2 hs.1) (by linarith)
    refine this.trans (le_of_eq ?_)
    rw [hτ]
    field_simp
  have gain : ∀ t, 0 ≤ t → dist (γ t) p < r / 2 → c * τ ≤ ρ (γ (t + τ)) - ρ (γ t) := by
    intro t ht close
    have D : ∀ s, 0 ≤ s → HasDerivAt (fun u => ρ (γ u) - c * u) ((∑ i, V (γ s) i * V (γ s) i) - c) s := by
      intro s hs
      exact ((hasDerivAt_along h (hγ.2 s hs)).sub ((hasDerivAt_id s).const_mul c)).congr_deriv
        (by rw [mul_one])
    have m : MonotoneOn (fun u => ρ (γ u) - c * u) (Icc t (t + τ)) := by
      refine monotoneOn_of_hasDerivWithinAt_nonneg (convex_Icc _ _)
        (f' := fun s => (∑ i, V (γ s) i * V (γ s) i) - c)
        (fun s hs => (D s (ht.trans hs.1)).continuousAt.continuousWithinAt)
        (fun s hs => (D s (ht.trans (interior_subset hs : s ∈ Icc t (t + τ)).1)).hasDerivWithinAt) fun s hs => ?_
      have hs' : s ∈ Icc t (t + τ) := interior_subset hs
      have inball : dist (γ s) p < r := by
        linarith [dist_triangle (γ s) (γ t) p, move t ht s hs']
      have one : V (γ s) k * V (γ s) k ≤ ∑ i, V (γ s) i * V (γ s) i :=
        Finset.single_le_sum (f := fun i => V (γ s) i * V (γ s) i) (fun _ _ => mul_self_nonneg _)
          (Finset.mem_univ k)
      have := sub inball
      rw [sq] at this
      linarith
    have := m (left_mem_Icc.2 (by linarith)) (right_mem_Icc.2 (by linarith)) (by linarith)
    simp only at this
    linarith
  have diff : Tendsto (fun t => ρ (γ (t + τ)) - ρ (γ t)) atTop (𝓝 0) := by
    have := (lim'.comp (tendsto_atTop_add_const_right _ τ tendsto_id)).sub lim'
    rw [sub_self] at this
    exact this
  have often := hp.frequently (ball_mem_nhds p (half_pos hr))
  obtain ⟨t, t1, t2, t3⟩ := (often.and_eventually
    ((diff.eventually (gt_mem_nhds (mul_pos c0 τ0))).and (eventually_ge_atTop 0))).exists
  exact absurd (lt_of_le_of_lt (gain t t3 t1) t2) (lt_irrefl _)

/-- A bounded continuous path whose cluster points form a countable set converges. -/
theorem tendsto_of_countable_cluster {γ : ℝ → (Fin n → ℝ)} (hc : ContinuousOn γ (Ici 0)) {R : ℝ}
    (hR : ∀ t, 0 ≤ t → γ t ∈ closedBall 0 R) (count : {p | MapClusterPt p atTop γ}.Countable) :
    ∃ p, MapClusterPt p atTop γ ∧ Tendsto γ atTop (𝓝 p) := by
  have inR : ∀ᶠ t in atTop, γ t ∈ closedBall (0 : Fin n → ℝ) R := (eventually_ge_atTop 0).mono hR
  obtain ⟨p, _, hp⟩ := (isCompact_closedBall (0 : Fin n → ℝ) R).exists_mapClusterPt (le_principal_iff.2 inR)
  refine ⟨p, hp, ?_⟩
  by_contra no
  rw [Metric.tendsto_nhds] at no
  push Not at no
  obtain ⟨ε, hε, far⟩ := no
  have sphere_hit : Ioo 0 ε ⊆ (fun q => dist q p) '' {q | MapClusterPt q atTop γ} := by
    intro r hr
    have hit : ∃ᶠ t in atTop, γ t ∈ sphere p r ∩ closedBall 0 R := by
      rw [frequently_atTop]
      intro T
      have nearp := (hp.frequently (ball_mem_nhds p hr.1))
      obtain ⟨s, s1, s2⟩ := (nearp.and_eventually (eventually_ge_atTop (max T 0))).exists
      obtain ⟨u, u1, u2⟩ := (far.and_eventually (eventually_ge_atTop s)).exists
      have s0 : 0 ≤ s := (le_max_right _ _).trans s2
      have within : Icc s u ⊆ Ici (0 : ℝ) := fun t ht => le_trans s0 ht.1
      have cont : ContinuousOn (fun t => dist (γ t) p) (Icc s u) := Continuous.comp_continuousOn (continuous_id.dist continuous_const) (hc.mono within)
      have mem : r ∈ Icc (dist (γ s) p) (dist (γ u) p) := ⟨(mem_ball.1 s1).le, hr.2.le.trans u1⟩
      obtain ⟨t, ht, e⟩ := intermediate_value_Icc u2 cont mem
      exact ⟨t, (le_max_left _ _).trans (s2.trans ht.1), mem_sphere.2 e, hR t (s0.trans ht.1)⟩
    have comp : IsCompact (sphere p r ∩ closedBall (0 : Fin n → ℝ) R) :=
      (isCompact_sphere p r).inter_right isClosed_closedBall
    obtain ⟨q, hq, cq⟩ := comp.exists_mapClusterPt_of_frequently hit
    exact ⟨q, cq, mem_sphere.1 hq.1⟩
  exact Cardinal.Real.Ioo_countable_iff.not.2 (not_le.2 hε) ((count.image _).mono sphere_hit)

/-- **Convergence**: a bounded trajectory of the gradient converges to a critical point, provided the critical
points with density at least that of the starting point are countable. -/
theorem tendsto_critical_of_bounded {ρ : (Fin n → ℝ) → ℝ} (h : ContDiff ℝ 2 ρ) {x : Fin n → ℝ}
    {γ : ℝ → (Fin n → ℝ)} (hγ : Traj (gradient ρ) x γ) {R : ℝ} (hR : ∀ t, 0 ≤ t → γ t ∈ closedBall 0 R)
    (count : {p | gradient ρ p = 0 ∧ ρ x ≤ ρ p}.Countable) :
    ∃ p, gradient ρ p = 0 ∧ ρ x ≤ ρ p ∧ Tendsto γ atTop (𝓝 p) := by
  obtain ⟨p, cp, hl⟩ := tendsto_of_countable_cluster hγ.continuousOn hR
    (count.mono fun q hq => gradient_eq_zero_of_mapClusterPt h hγ hR hq)
  obtain ⟨a, b⟩ := gradient_eq_zero_of_mapClusterPt h hγ hR cp
  exact ⟨p, a, b, hl⟩

/-- A once differentiable flow with compact support has a trajectory from every point. -/
theorem exists_traj_of_compactSupport {W : (Fin n → ℝ) → (Fin n → ℝ)} (hW : ContDiff ℝ 1 W)
    (hs : HasCompactSupport W) (x : Fin n → ℝ) : ∃ γ, Traj W x γ := by
  obtain ⟨K, hK⟩ := hW.lipschitzWith_of_hasCompactSupport hs one_ne_zero
  obtain ⟨M, hM⟩ := hs.exists_bound_of_continuous hW.continuous
  have M0 : 0 ≤ M := (norm_nonneg _).trans (hM x)
  have sol : ∀ N : ℕ, ∃ α : ℝ → (Fin n → ℝ), α 0 = x ∧
      ∀ t ∈ Ioo (-1 : ℝ) (N + 1), HasDerivAt α (W (α t)) t := by
    intro N
    have N0 : (0 : ℝ) ≤ N := Nat.cast_nonneg N
    set t₀ : Icc (-1 : ℝ) (N + 1) := ⟨0, by constructor <;> linarith⟩ with ht₀
    set a : ℝ≥0 := ⟨M * (N + 1), mul_nonneg M0 (by linarith)⟩ with ha
    have pl : IsPicardLindelof (fun _ => W) t₀ x a 0 ⟨M, M0⟩ K :=
      { lipschitzOnWith := fun _ _ => hK.lipschitzOnWith
        continuousOn := fun _ _ => continuousOn_const
        norm_le := fun _ _ y _ => hM y
        mul_max_le := by
          change M * max ((N : ℝ) + 1 - 0) (0 - (-1)) ≤ M * (N + 1) - 0
          rw [sub_zero, sub_zero, zero_sub, neg_neg, max_eq_left (by linarith)] }
    obtain ⟨α, h0, hd⟩ := pl.exists_eq_forall_mem_Icc_hasDerivWithinAt₀
    exact ⟨α, h0, fun t ht => (hd t (Ioo_subset_Icc_self ht)).hasDerivAt (Icc_mem_nhds ht.1 ht.2)⟩
  choose α α0 αd using sol
  have agree : ∀ N M : ℕ, N ≤ M → EqOn (α N) (α M) (Ioo (-1 : ℝ) (N + 1)) := by
    intro N M hNM
    have c : (N : ℝ) ≤ M := Nat.cast_le.2 hNM
    have N0 : (0 : ℝ) ≤ N := Nat.cast_nonneg N
    refine ODE_solution_unique_of_mem_Ioo (v := fun _ => W) (s := fun _ => univ) (K := K) (t₀ := 0)
      (fun _ _ => hK.lipschitzOnWith) ⟨by linarith, by linarith⟩ (fun t ht => ⟨αd N t ht, mem_univ _⟩)
      (fun t ht => ⟨αd M t ⟨ht.1, by linarith [ht.2]⟩, mem_univ _⟩) (by rw [α0, α0])
  set γ : ℝ → (Fin n → ℝ) := fun t => α ⌈t⌉₊ t with hγ
  have eq : ∀ N : ℕ, ∀ t ∈ Ioo (-1 : ℝ) (N + 1), γ t = α N t := by
    intro N t ht
    have up : t < (⌈t⌉₊ : ℝ) + 1 := lt_of_le_of_lt (Nat.le_ceil t) (lt_add_one _)
    rcases le_total ⌈t⌉₊ N with c | c
    · exact agree _ _ c ⟨ht.1, up⟩
    · exact (agree _ _ c ht).symm
  refine ⟨γ, ?_, fun t ht => ?_⟩
  · change α ⌈(0 : ℝ)⌉₊ 0 = x
    exact α0 _
  · have mem : t ∈ Ioo (-1 : ℝ) ((⌈t⌉₊ : ℝ) + 1) :=
      ⟨by linarith, lt_of_le_of_lt (Nat.le_ceil t) (lt_add_one _)⟩
    have e : γ =ᶠ[𝓝 t] α ⌈t⌉₊ := Filter.eventually_of_mem (Ioo_mem_nhds mem.1 mem.2) fun s hs => eq _ s hs
    have := (αd _ t mem).congr_of_eventuallyEq e
    rwa [← eq _ t mem] at this

/-- **Global existence uphill**: if the density vanishes at infinity, every point with positive density has a
trajectory of the gradient for all later times, and it stays in a bounded set. -/
theorem exists_traj_of_pos {ρ : (Fin n → ℝ) → ℝ} (h : ContDiff ℝ 2 ρ)
    (dec : Tendsto ρ (cocompact (Fin n → ℝ)) (𝓝 0)) {x : Fin n → ℝ} (hx : 0 < ρ x) :
    ∃ γ, Traj (gradient ρ) x γ ∧ ∃ R : ℝ, ∀ t, 0 ≤ t → γ t ∈ closedBall 0 R := by
  obtain ⟨C, hC, sub⟩ := mem_cocompact.1 (dec.eventually (gt_mem_nhds hx))
  obtain ⟨R, hR⟩ := hC.isBounded.subset_closedBall 0
  have level : ∀ y, ρ x ≤ ρ y → y ∈ closedBall (0 : Fin n → ℝ) (max R 0) := by
    intro y hy
    refine closedBall_subset_closedBall (le_max_left _ _) (hR ?_)
    by_contra c
    exact absurd (lt_of_lt_of_le (show ρ y < ρ x from sub c) hy) (lt_irrefl _)
  have R0 : (0 : ℝ) ≤ max R 0 := le_max_right _ _
  let χ : ContDiffBump (0 : Fin n → ℝ) := ⟨max R 0 + 1, max R 0 + 2, by linarith, by linarith⟩
  set W : (Fin n → ℝ) → (Fin n → ℝ) := fun y => χ y • gradient ρ y with hW
  have cW : ContDiff ℝ 1 W := χ.contDiff.smul (contDiff_gradient h)
  have sW : HasCompactSupport W := χ.hasCompactSupport.smul_right
  obtain ⟨γ, h0, hd⟩ := exists_traj_of_compactSupport cW sW x
  have mono : MonotoneOn (fun t => ρ (γ t)) (Ici 0) := by
    have D : ∀ t, 0 ≤ t → HasDerivAt (fun s => ρ (γ s)) (∑ k, W (γ t) k * gradient ρ (γ t) k) t :=
      fun t ht => hasDerivAt_along h (hd t ht)
    refine monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ici 0)
      (f' := fun t => ∑ k, W (γ t) k * gradient ρ (γ t) k)
      (fun t ht => (D t ht).continuousAt.continuousWithinAt)
      (fun t ht => (D t (interior_subset ht : t ∈ Ici (0 : ℝ))).hasDerivWithinAt)
      fun t _ => Finset.sum_nonneg fun k _ => ?_
    simp only [hW, Pi.smul_apply, smul_eq_mul, mul_assoc]
    exact mul_nonneg χ.nonneg (mul_self_nonneg _)
  have stay : ∀ t, 0 ≤ t → γ t ∈ closedBall (0 : Fin n → ℝ) (max R 0) := by
    intro t ht
    refine level _ ?_
    have : ρ (γ 0) ≤ ρ (γ t) := mono self_mem_Ici ht ht
    rwa [h0] at this
  refine ⟨γ, ⟨h0, fun t ht => ?_⟩, max R 0, stay⟩
  have one : χ (γ t) = 1 :=
    χ.one_of_mem_closedBall (closedBall_subset_closedBall (le_add_of_nonneg_right zero_le_one) (stay t ht))
  have := hd t ht
  simp only [hW, one, one_smul] at this
  exact this

end AimProofs.Basins
