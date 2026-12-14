/- Copyright (C) 2026 Eric Brown -/
/-
Derivatives, in time, of integrals along the flow of a bounded Lipschitz field.

* `hasDerivAt_integral_comp_flow`: for every integrable `f`, differentiable or not,
  `d/dt ∫ f(φ_t x) = -∫ f div V` at `t = 0`.
* `isLittleO_invariant`: on a region that no solution enters or leaves, a once differentiable `θ` with `θ` and
  `∇θ·V` integrable there satisfies `θ ∘ φ_t - θ - t ∇θ·V = o(t)` in the mean.
-/
import Mathlib.Analysis.Normed.Lp.SmoothApprox
import Mathlib.Analysis.Calculus.LineDeriv.IntegrationByParts
import Mathlib.Analysis.Calculus.ParametricIntegral
import Mathlib.Analysis.Complex.Exponential
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.MeasureTheory.Integral.Prod
import AimProofs.BasinIntFlow

open MeasureTheory Filter Set Metric Asymptotics
open scoped Topology NNReal ENNReal
open AimProofs.Basins

namespace AimProofs.BasinInt

variable {n : ℕ} {V : (Fin n → ℝ) → (Fin n → ℝ)}

/-- The divergence in Cartesian coordinates. -/
noncomputable def divg (w : (Fin n → ℝ) → (Fin n → ℝ)) (x : Fin n → ℝ) : ℝ :=
  ∑ i, fderiv ℝ w x (Pi.single i 1) i

theorem continuous_divg {w : (Fin n → ℝ) → (Fin n → ℝ)} (hw : ContDiff ℝ 1 w) : Continuous (divg w) :=
  continuous_finsetSum _ fun i _ =>
    (continuous_apply i).comp ((hw.continuous_fderiv one_ne_zero).clm_apply continuous_const)

theorem abs_divg_le {K : ℝ≥0} (hK : LipschitzWith K V) (x : Fin n → ℝ) : |divg V x| ≤ n * K := by
  refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
  have : ∀ i : Fin n, |fderiv ℝ V x (Pi.single i 1) i| ≤ K := by
    intro i
    rw [← Real.norm_eq_abs]
    refine (norm_le_pi_norm _ i).trans (((fderiv ℝ V x).le_opNorm _).trans ?_)
    have one : ‖(Pi.single i 1 : Fin n → ℝ)‖ = 1 := by rw [Pi.norm_single, norm_one]
    rw [one, mul_one]
    exact norm_fderiv_le_of_lipschitz ℝ hK
  refine (Finset.sum_le_sum fun i _ => this i).trans_eq ?_
  rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]

theorem divg_smul {g : (Fin n → ℝ) → ℝ} {w : (Fin n → ℝ) → (Fin n → ℝ)} {x : Fin n → ℝ}
    (hg : DifferentiableAt ℝ g x) (hw : DifferentiableAt ℝ w x) :
    divg (fun y => g y • w y) x = fderiv ℝ g x (w x) + g x * divg w x := by
  have e : fderiv ℝ g x (w x) = ∑ i, w x i * fderiv ℝ g x (Pi.single i 1) := by
    conv_lhs => rw [pi_eq_sum_univ' (w x)]
    simp only [map_sum, map_smul, smul_eq_mul]
  unfold divg
  rw [e, Finset.mul_sum, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [fderiv_fun_smul hg hw]
  simp only [_root_.add_apply, _root_.smul_apply,
    ContinuousLinearMap.smulRight_apply, Pi.add_apply, Pi.smul_apply, smul_eq_mul]
  ring

/-! ### Approximation and continuity in the mean -/

theorem exists_smooth_approx {f : (Fin n → ℝ) → ℝ} (hf : Integrable f) {ε : ℝ} (ε0 : 0 < ε) :
    ∃ g : (Fin n → ℝ) → ℝ, HasCompactSupport g ∧ ContDiff ℝ 1 g ∧ ∫ x, ‖f x - g x‖ ≤ ε := by
  obtain ⟨g, sg, cg, close⟩ := MemLp.exist_eLpNorm_sub_le (p := 1) (μ := volume) (by simp) le_rfl
    (memLp_one_iff_integrable.2 hf) ε0
  have c1 : ContDiff ℝ 1 g := cg.of_le (by exact_mod_cast le_top)
  have ig : Integrable g := c1.continuous.integrable_of_hasCompactSupport sg
  refine ⟨g, sg, c1, ?_⟩
  have d : Integrable fun x => f x - g x := hf.sub ig
  rw [integral_norm_eq_lintegral_eNorm d.aestronglyMeasurable]
  refine ENNReal.toReal_le_of_le_ofReal ε0.le ?_
  rw [← eLpNorm_one_eq_lintegral_eNorm d.aestronglyMeasurable]
  exact close

/-- A compactly supported smooth function changes along the flow by at most a multiple of `|t|`, inside one
fixed ball. -/
theorem exists_flow_bound (h : Tame V) {g : (Fin n → ℝ) → ℝ} (sg : HasCompactSupport g) (cg : ContDiff ℝ 1 g) :
    ∃ C R : ℝ, 0 ≤ C ∧ ∀ s t : ℝ, |s| ≤ 1 → |t| ≤ 1 → ∀ x,
      ‖g (flow h t x) - g (flow h s x)‖ ≤ (closedBall (0 : Fin n → ℝ) R).indicator (fun _ => C * |t - s|) x := by
  obtain ⟨M, hM⟩ := h.bounded
  have M0 : 0 ≤ M := (norm_nonneg _).trans (hM 0)
  obtain ⟨L, hL⟩ := cg.lipschitzWith_of_hasCompactSupport sg one_ne_zero
  obtain ⟨R, hR⟩ := sg.isCompact.isBounded.subset_closedBall 0
  refine ⟨L * M, R + M, mul_nonneg L.coe_nonneg M0, fun s t hs ht x => ?_⟩
  by_cases hx : x ∈ closedBall (0 : Fin n → ℝ) (R + M)
  · rw [indicator_of_mem hx, ← dist_eq_norm]
    refine (hL.dist_le_mul _ _).trans ?_
    rw [dist_eq_norm, mul_assoc, ← Real.norm_eq_abs]
    exact mul_le_mul_of_nonneg_left (norm_flow_sub_le h hM s t x) L.coe_nonneg
  · rw [indicator_of_notMem hx]
    have zero : ∀ r : ℝ, |r| ≤ 1 → g (flow h r x) = 0 := by
      intro r hr
      refine image_eq_zero_of_notMem_tsupport fun m => hx ?_
      have a := mem_closedBall_zero_iff.1 (hR m)
      have b := norm_flow_sub_le h hM r 0 x
      rw [flow_zero, zero_sub, norm_neg, Real.norm_eq_abs] at b
      rw [mem_closedBall_zero_iff]
      have := norm_le_norm_add_norm_sub (flow h r x) x
      rw [norm_sub_rev] at b
      nlinarith [mul_le_mul_of_nonneg_left hr M0]
    rw [zero s hs, zero t ht, sub_zero, norm_zero]

/-- **Continuity in the mean**: for integrable `f`, `∫ |f ∘ φ_t - f| → 0`. -/
theorem tendsto_integral_norm_comp_flow_sub (h : Tame V) {f : (Fin n → ℝ) → ℝ} (hf : Integrable f) :
    Tendsto (fun t => ∫ x, ‖f (flow h t x) - f x‖) (𝓝 0) (𝓝 0) := by
  obtain ⟨K, hK⟩ := h.lipschitz
  rw [Metric.tendsto_nhds]
  intro ε ε0
  set B := dist_const n K 1 with hB
  have B1 : 1 ≤ B := one_le_dist_const n K 1
  obtain ⟨g, sg, cg, close⟩ := exists_smooth_approx hf (ε := ε / (2 * (B + 1))) (by positivity)
  have ig : Integrable g := cg.continuous.integrable_of_hasCompactSupport sg
  have ir : Integrable fun x => f x - g x := hf.sub ig
  obtain ⟨C, R, C0, bound⟩ := exists_flow_bound h sg cg
  set A := ∫ x, (closedBall (0 : Fin n → ℝ) R).indicator (fun _ => C) x with hA
  have A0 : 0 ≤ A := integral_nonneg fun x => indicator_nonneg (fun _ _ => C0) x
  have δ0 : 0 < min 1 (ε / (2 * (A + 1))) := lt_min one_pos (by positivity)
  filter_upwards [Metric.ball_mem_nhds (0 : ℝ) δ0] with t ht
  rw [mem_ball_zero_iff, Real.norm_eq_abs] at ht
  have t1 : |t| ≤ 1 := (ht.trans_le (min_le_left _ _)).le
  have mid : ∫ x, ‖g (flow h t x) - g x‖ ≤ |t| * A := by
    have ii : Integrable fun x => (closedBall (0 : Fin n → ℝ) R).indicator (fun _ => C) x :=
      (integrable_indicator_iff measurableSet_closedBall).2
        (integrableOn_const (measure_closedBall_lt_top.ne))
    rw [hA, ← integral_const_mul]
    refine integral_mono ((integrable_comp_flow h ig t).sub ig).norm (ii.const_mul _) fun x => ?_
    have := bound 0 t (by simp) t1 x
    rw [flow_zero, sub_zero] at this
    refine this.trans_eq ?_
    by_cases hx : x ∈ closedBall (0 : Fin n → ℝ) R
    · rw [indicator_of_mem hx, indicator_of_mem hx, mul_comm]
    · rw [indicator_of_notMem hx, indicator_of_notMem hx, mul_zero]
  have first : ∫ x, ‖f (flow h t x) - g (flow h t x)‖ ≤ B * ∫ x, ‖f x - g x‖ := by
    refine (integral_norm_comp_flow_le h hK ir t).trans
      (mul_le_mul_of_nonneg_right ?_ (integral_nonneg fun _ => norm_nonneg _))
    refine pow_le_pow_left₀ (Real.exp_pos _).le (Real.exp_le_exp.2 ?_) _
    rw [abs_one]
    exact mul_le_mul_of_nonneg_left t1 K.coe_nonneg
  have i1 : Integrable fun x => ‖f (flow h t x) - g (flow h t x)‖ := (integrable_comp_flow h ir t).norm
  have i2 : Integrable fun x => ‖g (flow h t x) - g x‖ := ((integrable_comp_flow h ig t).sub ig).norm
  have i3 : Integrable fun x => ‖f x - g x‖ := ir.norm
  have total : ∫ x, ‖f (flow h t x) - f x‖ ≤ (B + 1) * (∫ x, ‖f x - g x‖) + |t| * A := by
    have : ∫ x, ‖f (flow h t x) - f x‖ ≤ ∫ x, (‖f (flow h t x) - g (flow h t x)‖
        + ‖g (flow h t x) - g x‖ + ‖f x - g x‖) := by
      refine integral_mono ((integrable_comp_flow h hf t).sub hf).norm ((i1.add i2).add i3) fun x => ?_
      have e : f (flow h t x) - f x
          = (f (flow h t x) - g (flow h t x)) + (g (flow h t x) - g x) - (f x - g x) := by ring
      change ‖f (flow h t x) - f x‖ ≤ _
      rw [e]
      exact (norm_sub_le _ _).trans (add_le_add (norm_add_le _ _) le_rfl)
    rw [integral_add (f := fun x => ‖f (flow h t x) - g (flow h t x)‖ + ‖g (flow h t x) - g x‖) (i1.add i2) i3,
      integral_add i1 i2] at this
    linarith
  rw [dist_zero_right, Real.norm_of_nonneg (integral_nonneg fun _ => norm_nonneg _)]
  refine total.trans_lt ?_
  have a : (B + 1) * (∫ x, ‖f x - g x‖) ≤ ε / 2 := by
    refine (mul_le_mul_of_nonneg_left close (by linarith)).trans_eq ?_
    field_simp
  have b : |t| * A < ε / 2 := by
    have c := (lt_min_iff.1 ht).2
    have : |t| * (A + 1) < ε / 2 := by
      refine (mul_lt_mul_of_pos_right c (by linarith)).trans_eq ?_
      field_simp
    exact lt_of_le_of_lt (mul_le_mul_of_nonneg_left (by linarith) (abs_nonneg t)) this
  linarith

/-! ### The derivative of the integral of a rough function -/

theorem integral_fderiv_apply (h : Tame V) {g : (Fin n → ℝ) → ℝ} (sg : HasCompactSupport g)
    (cg : ContDiff ℝ 1 g) : ∫ x, fderiv ℝ g x (V x) = -∫ x, g x * divg V x := by
  have cV := h.smooth
  have cVi : ∀ i, ContDiff ℝ 1 fun x => V x i := fun i => contDiff_pi.1 cV i
  have cdg : ∀ i : Fin n, Continuous fun x => fderiv ℝ g x (Pi.single i 1) := fun i =>
    (cg.continuous_fderiv one_ne_zero).clm_apply continuous_const
  have cdV : ∀ i : Fin n, Continuous fun x => fderiv ℝ (fun y => V y i) x (Pi.single i 1) := fun i =>
    ((cVi i).continuous_fderiv one_ne_zero).clm_apply continuous_const
  have sdg : ∀ i : Fin n, HasCompactSupport fun x => fderiv ℝ g x (Pi.single i 1) := fun i =>
    sg.fderiv_apply ℝ _
  have i1 : ∀ i : Fin n, Integrable fun x => V x i * fderiv ℝ g x (Pi.single i 1) := fun i =>
    ((cVi i).continuous.mul (cdg i)).integrable_of_hasCompactSupport (sdg i).mul_left
  have i2 : ∀ i : Fin n, Integrable fun x => fderiv ℝ (fun y => V y i) x (Pi.single i 1) * g x := fun i =>
    ((cdV i).mul cg.continuous).integrable_of_hasCompactSupport sg.mul_left
  have i3 : ∀ i : Fin n, Integrable fun x => V x i * g x := fun i =>
    ((cVi i).continuous.mul cg.continuous).integrable_of_hasCompactSupport sg.mul_left
  have comp : ∀ (i : Fin n) x, fderiv ℝ V x (Pi.single i 1) i = fderiv ℝ (fun y => V y i) x (Pi.single i 1) := by
    intro i x
    have : fderiv ℝ (fun y => V y i) x = (ContinuousLinearMap.proj i).comp (fderiv ℝ V x) :=
      ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin n => ℝ) i).hasFDerivAt.comp x
        (cV.differentiable one_ne_zero x).hasFDerivAt).fderiv
    rw [this]
    rfl
  have part : ∀ i : Fin n, ∫ x, V x i * fderiv ℝ g x (Pi.single i 1)
      = -∫ x, fderiv ℝ (fun y => V y i) x (Pi.single i 1) * g x := fun i =>
    integral_mul_fderiv_eq_neg_fderiv_mul_of_integrable (f := fun x => V x i) (g := g) (v := Pi.single i 1)
      (i2 i) (i1 i) (i3 i) (fun x _ => (cVi i).differentiable one_ne_zero x)
      (fun x _ => cg.differentiable one_ne_zero x)
  have l : (fun x => fderiv ℝ g x (V x)) = fun x => ∑ i, V x i * fderiv ℝ g x (Pi.single i 1) := by
    funext x
    conv_lhs => rw [pi_eq_sum_univ' (V x)]
    simp only [map_sum, map_smul, smul_eq_mul]
  have r : (fun x => g x * divg V x) = fun x => ∑ i, fderiv ℝ (fun y => V y i) x (Pi.single i 1) * g x := by
    funext x
    unfold divg
    rw [Finset.mul_sum]
    exact Finset.sum_congr rfl fun i _ => by rw [comp, mul_comm]
  rw [l, r, integral_finsetSum _ fun i _ => i1 i, integral_finsetSum _ fun i _ => i2 i,
    ← Finset.sum_neg_distrib]
  exact Finset.sum_congr rfl fun i _ => part i

theorem hasDerivAt_integral_comp_flow_smooth (h : Tame V) {g : (Fin n → ℝ) → ℝ} (sg : HasCompactSupport g)
    (cg : ContDiff ℝ 1 g) : HasDerivAt (fun t => ∫ x, g (flow h t x)) (-∫ x, g x * divg V x) 0 := by
  rw [← integral_fderiv_apply h sg cg]
  obtain ⟨C, R, C0, bound⟩ := exists_flow_bound h sg cg
  have ig : Integrable g := cg.continuous.integrable_of_hasCompactSupport sg
  have cd : Continuous fun x => fderiv ℝ g x (V x) :=
    (cg.continuous_fderiv one_ne_zero).clm_apply h.smooth.continuous
  have ii : Integrable fun x => (closedBall (0 : Fin n → ℝ) R).indicator (fun _ => C) x :=
    (integrable_indicator_iff measurableSet_closedBall).2 (integrableOn_const (measure_closedBall_lt_top.ne))
  refine (hasDerivAt_integral_of_dominated_loc_of_lip (F := fun t x => g (flow h t x))
    (F' := fun x => fderiv ℝ g x (V x)) (x₀ := (0 : ℝ))
    (bound := fun x => (closedBall (0 : Fin n → ℝ) R).indicator (fun _ => C) x)
    (Metric.ball_mem_nhds (0 : ℝ) one_pos)
    (Eventually.of_forall fun t => (integrable_comp_flow h ig t).aestronglyMeasurable)
    (integrable_comp_flow h ig 0) cd.aestronglyMeasurable ?_ ii ?_).2
  · refine Eventually.of_forall fun x => LipschitzOnWith.of_dist_le_mul fun s hs t ht => ?_
    rw [mem_ball_zero_iff, Real.norm_eq_abs] at hs ht
    rw [dist_eq_norm, Real.dist_eq, Real.coe_nnabs]
    refine (bound t s ht.le hs.le x).trans_eq ?_
    by_cases hx : x ∈ closedBall (0 : Fin n → ℝ) R
    · rw [indicator_of_mem hx, indicator_of_mem hx, abs_of_nonneg C0]
    · rw [indicator_of_notMem hx, indicator_of_notMem hx, abs_zero, zero_mul]
  · refine Eventually.of_forall fun x => ?_
    have d : HasDerivAt (fun t => g (flow h t x)) (fderiv ℝ g (flow h 0 x) (V (flow h 0 x))) 0 :=
      (cg.differentiable one_ne_zero (flow h 0 x)).hasFDerivAt.comp_hasDerivAt (0 : ℝ) (sol_flow h x 0)
    rwa [flow_zero] at d

theorem dist_const_sub_one_le {K : ℝ≥0} {t : ℝ} (ht : (n : ℝ) * (K * |t|) ≤ 1) :
    dist_const n K t - 1 ≤ 2 * (n * K) * |t| := by
  have e : dist_const n K t = Real.exp (n * (K * |t|)) := by rw [dist_const, ← Real.exp_nat_mul]
  have a : 0 ≤ (n : ℝ) * (K * |t|) := mul_nonneg (Nat.cast_nonneg n) (mul_nonneg K.coe_nonneg (abs_nonneg t))
  have := Real.abs_exp_sub_one_le (x := n * (K * |t|)) (by rwa [abs_of_nonneg a])
  rw [abs_of_nonneg a] at this
  rw [e]
  refine (le_abs_self _).trans (this.trans_eq ?_)
  ring

/-- **Transport of a rough function.** For every integrable `f`, differentiable or not, the integral of
`f ∘ φ_t` is differentiable at `t = 0`, with derivative `-∫ f div V`. -/
theorem hasDerivAt_integral_comp_flow (h : Tame V) {f : (Fin n → ℝ) → ℝ} (hf : Integrable f) :
    HasDerivAt (fun t => ∫ x, f (flow h t x)) (-∫ x, f x * divg V x) 0 := by
  obtain ⟨K, hK⟩ := h.lipschitz
  rw [hasDerivAt_iff_isLittleO_nhds_zero, isLittleO_iff]
  intro c c0
  set D : ℝ := n * K with hD
  have D0 : 0 ≤ D := mul_nonneg (Nat.cast_nonneg n) K.coe_nonneg
  set δ := c / (2 * (2 * D + D + 1)) with hδ
  have δ0 : 0 < δ := by positivity
  obtain ⟨g, sg, cg, close⟩ := exists_smooth_approx hf δ0
  have ig : Integrable g := cg.continuous.integrable_of_hasCompactSupport sg
  have ir : Integrable fun x => f x - g x := hf.sub ig
  have sm := (hasDerivAt_iff_isLittleO_nhds_zero.1 (hasDerivAt_integral_comp_flow_smooth h sg cg)).def
    (half_pos c0)
  have bdd : ∀ u : (Fin n → ℝ) → ℝ, Integrable u → Integrable fun x => u x * divg V x := fun u hu =>
    hu.mul_bdd (c := D) (continuous_divg h.smooth).aestronglyMeasurable
      (Eventually.of_forall fun x => by rw [Real.norm_eq_abs]; exact abs_divg_le hK x)
  have diff : |(∫ x, g x * divg V x) - ∫ x, f x * divg V x| ≤ D * δ := by
    rw [← integral_sub (bdd g ig) (bdd f hf), ← Real.norm_eq_abs]
    refine (norm_integral_le_of_norm_le (ir.norm.const_mul D) (Eventually.of_forall fun x => ?_)).trans ?_
    · rw [← sub_mul, norm_mul, norm_sub_rev, mul_comm D]
      exact mul_le_mul_of_nonneg_left (by rw [Real.norm_eq_abs]; exact abs_divg_le hK x) (norm_nonneg _)
    · rw [integral_const_mul]
      exact mul_le_mul_of_nonneg_left close D0
  have small : ∀ᶠ t : ℝ in 𝓝 0, (n : ℝ) * (K * |t|) ≤ 1 := by
    have : Tendsto (fun t : ℝ => (n : ℝ) * (K * |t|)) (𝓝 0) (𝓝 ((n : ℝ) * (K * |(0 : ℝ)|))) :=
      (by fun_prop : Continuous fun t : ℝ => (n : ℝ) * (K * |t|)).tendsto 0
    rw [abs_zero, mul_zero, mul_zero] at this
    exact this.eventually (ge_mem_nhds one_pos)
  filter_upwards [sm, small] with t ht st
  simp only [zero_add, flow_zero, smul_eq_mul] at ht ⊢
  have dis : |(∫ x, f (flow h t x) - g (flow h t x)) - ∫ x, f x - g x| ≤ 2 * D * |t| * δ := by
    refine (abs_integral_comp_flow_sub_le h hK ir t).trans ?_
    exact mul_le_mul (dist_const_sub_one_le st) close (integral_nonneg fun _ => norm_nonneg _)
      (mul_nonneg (mul_nonneg zero_le_two D0) (abs_nonneg t))
  rw [integral_sub (integrable_comp_flow h hf t) (integrable_comp_flow h ig t), integral_sub hf ig] at dis
  rw [Real.norm_eq_abs] at ht ⊢
  have e : (∫ x, f (flow h t x)) - (∫ x, f x) - t * -∫ x, f x * divg V x
      = ((∫ x, f (flow h t x)) - (∫ x, g (flow h t x)) - ((∫ x, f x) - ∫ x, g x))
        + ((∫ x, g (flow h t x)) - (∫ x, g x) - t * -∫ x, g x * divg V x)
        - t * ((∫ x, g x * divg V x) - ∫ x, f x * divg V x) := by ring
  rw [e]
  have third : |t * ((∫ x, g x * divg V x) - ∫ x, f x * divg V x)| ≤ |t| * (D * δ) := by
    rw [abs_mul]
    exact mul_le_mul_of_nonneg_left diff (abs_nonneg t)
  refine (abs_sub _ _).trans ((add_le_add ((abs_add_le _ _).trans (add_le_add dis ht)) third).trans ?_)
  have key : (2 * D + D) * δ ≤ c / 2 := by
    have : (2 * D + D + 1) * δ = c / 2 := by
      rw [hδ]
      field_simp
    linarith [δ0.le]
  rw [Real.norm_eq_abs]
  nlinarith [mul_le_mul_of_nonneg_left key (abs_nonneg t)]

/-! ### Differentiable functions on an invariant region -/

theorem measurable_indicator_comp_flow (h : Tame V) {u : (Fin n → ℝ) → ℝ} (hu : Measurable u) :
    Measurable fun p : ℝ × (Fin n → ℝ) => u (flow h p.1 p.2) :=
  hu.comp (continuous_flow h).measurable

/-- **Along the flow, in the mean.** On a region that no solution enters or leaves, if `θ` is once continuously
differentiable and `θ`, `∇θ·V` are integrable on the region, then
`∫_Ω |θ(φ_t x) - θ x - t ∇θ·V x| = o(t)`. -/
theorem isLittleO_invariant (h : Tame V) {Ω : Set (Fin n → ℝ)} (mΩ : MeasurableSet Ω) (inv : Invariant V Ω)
    {θ : (Fin n → ℝ) → ℝ} (cθ : ContDiff ℝ 1 θ) (iθ : IntegrableOn θ Ω)
    (iH : IntegrableOn (fun x => fderiv ℝ θ x (V x)) Ω) :
    (fun t => ∫ x in Ω, ‖θ (flow h t x) - θ x - t * fderiv ℝ θ x (V x)‖) =o[𝓝 0] fun t => t := by
  set H : (Fin n → ℝ) → ℝ := Ω.indicator fun x => fderiv ℝ θ x (V x) with hH
  have iHH : Integrable H := (integrable_indicator_iff mΩ).2 iH
  have cH : Continuous fun x => fderiv ℝ θ x (V x) :=
    (cθ.continuous_fderiv one_ne_zero).clm_apply h.smooth.continuous
  have mH : Measurable H := cH.measurable.indicator mΩ
  rw [isLittleO_iff]
  intro c c0
  have mean := (tendsto_integral_norm_comp_flow_sub h iHH).eventually (ge_mem_nhds c0)
  obtain ⟨r, r0, hr⟩ := Metric.eventually_nhds_iff.1 mean
  filter_upwards [Metric.ball_mem_nhds (0 : ℝ) r0] with t ht
  rw [mem_ball_zero_iff] at ht
  have near : ∀ s ∈ uIoc 0 t, ∫ x, ‖H (flow h s x) - H x‖ ≤ c := by
    intro s hs
    refine hr ?_
    rw [dist_zero_right]
    refine lt_of_le_of_lt ?_ ht
    have := abs_sub_left_of_mem_uIcc (uIoc_subset_uIcc hs)
    simpa [Real.norm_eq_abs] using this
  -- the integrability on time and space together
  have joint : Integrable (fun p : ℝ × (Fin n → ℝ) => H (flow h p.1 p.2) - H p.2)
      ((volume.restrict (uIoc 0 t)).prod volume) := by
    have : IsFiniteMeasure (volume.restrict (uIoc (0 : ℝ) t)) :=
      ⟨by rw [Measure.restrict_apply_univ]; exact measure_Ioc_lt_top⟩
    have m : AEStronglyMeasurable (fun p : ℝ × (Fin n → ℝ) => H (flow h p.1 p.2) - H p.2)
        ((volume.restrict (uIoc 0 t)).prod volume) :=
      ((measurable_indicator_comp_flow h mH).sub (mH.comp measurable_snd)).aestronglyMeasurable
    refine (integrable_prod_iff m).2 ⟨Eventually.of_forall fun s => (integrable_comp_flow h iHH s).sub iHH, ?_⟩
    refine Integrable.of_bound m.norm.integral_prod_right' c ?_
    filter_upwards [ae_restrict_mem measurableSet_uIoc] with s hs
    rw [Real.norm_of_nonneg (integral_nonneg fun _ => norm_nonneg _)]
    exact near s hs
  -- the fundamental theorem of calculus along each solution
  have ftc : ∀ x ∈ Ω, θ (flow h t x) - θ x - t * fderiv ℝ θ x (V x)
      = ∫ s in (0 : ℝ)..t, (H (flow h s x) - H x) := by
    intro x hx
    have cont : Continuous fun s => fderiv ℝ θ (flow h s x) (V (flow h s x)) :=
      cH.comp ((continuous_flow h).comp (continuous_id.prodMk continuous_const))
    have d : ∀ s, HasDerivAt (fun s => θ (flow h s x)) (fderiv ℝ θ (flow h s x) (V (flow h s x))) s :=
      fun s => (cθ.differentiable one_ne_zero _).hasFDerivAt.comp_hasDerivAt s (sol_flow h x s)
    have e := intervalIntegral.integral_eq_sub_of_hasDerivAt (a := 0) (b := t) (fun s _ => d s)
      (cont.intervalIntegrable _ _)
    have inside : ∀ s, H (flow h s x) = fderiv ℝ θ (flow h s x) (V (flow h s x)) := fun s =>
      indicator_of_mem ((inv.flow_mem_iff h s x).2 hx) _
    have outside : H x = fderiv ℝ θ x (V x) := indicator_of_mem hx _
    rw [flow_zero] at e
    simp only [inside, outside]
    rw [intervalIntegral.integral_sub (cont.intervalIntegrable _ _) intervalIntegrable_const, e,
      intervalIntegral.integral_const, sub_zero, smul_eq_mul]
  have swapped : Integrable (fun x => ∫ s in uIoc 0 t, ‖H (flow h s x) - H x‖) :=
    joint.norm.integral_prod_right
  have iθt : IntegrableOn (fun x => θ (flow h t x)) Ω := by
    have i : Integrable (Ω.indicator θ) := (integrable_indicator_iff mΩ).2 iθ
    refine (integrable_comp_flow h i t).integrableOn.congr_fun (fun x hx => ?_) mΩ
    exact indicator_of_mem ((inv.flow_mem_iff h t x).2 hx) _
  have lhs : IntegrableOn (fun x => ‖θ (flow h t x) - θ x - t * fderiv ℝ θ x (V x)‖) Ω :=
    ((iθt.sub iθ).sub (iH.const_mul t)).norm
  have bound : ∫ x in Ω, ‖θ (flow h t x) - θ x - t * fderiv ℝ θ x (V x)‖
      ≤ ∫ x, ∫ s in uIoc 0 t, ‖H (flow h s x) - H x‖ := by
    refine (setIntegral_mono_on lhs swapped.integrableOn mΩ fun x hx => ?_).trans
      (setIntegral_le_integral swapped (Eventually.of_forall fun x => integral_nonneg fun _ => norm_nonneg _))
    rw [ftc x hx]
    exact intervalIntegral.norm_integral_le_integral_norm_uIoc
  have last : ∫ x, ∫ s in uIoc 0 t, ‖H (flow h s x) - H x‖ ≤ c * ‖t‖ := by
    rw [← integral_integral_swap (f := fun s x => ‖H (flow h s x) - H x‖) joint.norm]
    refine (setIntegral_mono_on joint.norm.integral_prod_left
      (integrableOn_const (measure_Ioc_lt_top.ne)) measurableSet_uIoc near).trans_eq ?_
    rw [setIntegral_const, smul_eq_mul, mul_comm, uIoc, Real.volume_real_Ioc_of_le min_le_max,
      max_sub_min_eq_abs, sub_zero, Real.norm_eq_abs]
  rw [Real.norm_of_nonneg (integral_nonneg fun _ => norm_nonneg _)]
  exact bound.trans last

end AimProofs.BasinInt
