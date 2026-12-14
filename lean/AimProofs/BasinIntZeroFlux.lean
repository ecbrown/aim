/- Copyright (C) 2026 Eric Brown -/
/-
Regions that no solution of `x' = V x` enters or leaves, and in particular basins: `∫_Ω div (g V) = 0` with no
surface, no divergence theorem and no regularity of the boundary. For `V = ∇ρ` this is the condition of zero flux
through the boundary of an atom, tested against `g`; `g = 1` gives `∫_Ω ∇²ρ = 0`.
-/
import Mathlib.Analysis.Calculus.BumpFunction.FiniteDimension
import Mathlib.Analysis.Distribution.SchwartzSpace.Basic
import Mathlib.Analysis.Distribution.SchwartzSpace.Deriv
import AimProofs.BasinIntTransport
import AimProofs.BoxFlux

open MeasureTheory Filter Set Metric Asymptotics
open scoped Topology NNReal ENNReal
open AimProofs.Basins

namespace AimProofs.BasinInt

variable {n : ℕ} {V : (Fin n → ℝ) → (Fin n → ℝ)}

/-- The version for `θ` and `∇θ·V` integrable on the region: `∫_Ω (∇θ·V + θ div V) = 0`. -/
theorem setIntegral_divg_smul_of_integrable (h : Tame V) {Ω : Set (Fin n → ℝ)} (mΩ : MeasurableSet Ω)
    (inv : Invariant V Ω) {θ : (Fin n → ℝ) → ℝ} (cθ : ContDiff ℝ 1 θ) (iθ : IntegrableOn θ Ω)
    (iH : IntegrableOn (fun x => fderiv ℝ θ x (V x)) Ω) : ∫ x in Ω, divg (fun y => θ y • V y) x = 0 := by
  obtain ⟨K, hK⟩ := h.lipschitz
  set f := Ω.indicator θ with hf
  have fi : Integrable f := (integrable_indicator_iff mΩ).2 iθ
  have rough := hasDerivAt_integral_comp_flow h fi
  have moved : ∀ t, ∫ x, f (flow h t x) = ∫ x in Ω, θ (flow h t x) := by
    intro t
    rw [← integral_indicator mΩ]
    refine integral_congr_ae (Eventually.of_forall fun x => ?_)
    dsimp only
    by_cases hx : x ∈ Ω
    · rw [indicator_of_mem hx, hf, indicator_of_mem ((inv.flow_mem_iff h t x).2 hx)]
    · rw [indicator_of_notMem hx, hf, indicator_of_notMem (mt (inv.flow_mem_iff h t x).1 hx)]
  have iθt : ∀ t, IntegrableOn (fun x => θ (flow h t x)) Ω := by
    intro t
    refine (integrable_comp_flow h fi t).integrableOn.congr_fun (fun x hx => ?_) mΩ
    exact indicator_of_mem ((inv.flow_mem_iff h t x).2 hx) _
  have smooth : HasDerivAt (fun t => ∫ x in Ω, θ (flow h t x)) (∫ x in Ω, fderiv ℝ θ x (V x)) 0 := by
    rw [hasDerivAt_iff_isLittleO_nhds_zero]
    refine IsBigO.trans_isLittleO ?_ (isLittleO_invariant h mΩ inv cθ iθ iH)
    refine IsBigO.of_bound 1 (Eventually.of_forall fun t => ?_)
    rw [one_mul, Real.norm_of_nonneg (integral_nonneg fun _ => norm_nonneg _)]
    refine le_trans (le_of_eq ?_) (norm_integral_le_integral_norm _)
    congr 1
    simp only [zero_add, flow_zero, smul_eq_mul]
    rw [integral_sub (by exact (iθt t).sub iθ) (iH.const_mul t), integral_sub (iθt t) iθ, integral_const_mul]
  simp only [moved] at rough
  have e := smooth.unique rough
  have ib : IntegrableOn (fun x => θ x * divg V x) Ω :=
    iθ.mul_bdd (c := n * K) (continuous_divg h.smooth).aestronglyMeasurable
      (Eventually.of_forall fun x => by rw [Real.norm_eq_abs]; exact abs_divg_le hK x)
  have back : ∫ x, f x * divg V x = ∫ x in Ω, θ x * divg V x := by
    rw [← integral_indicator mΩ]
    refine integral_congr_ae (Eventually.of_forall fun x => ?_)
    dsimp only
    by_cases hx : x ∈ Ω
    · rw [indicator_of_mem hx, hf, indicator_of_mem hx]
    · rw [indicator_of_notMem hx, hf, indicator_of_notMem hx, zero_mul]
  rw [back] at e
  have split : ∫ x in Ω, divg (fun y => θ y • V y) x
      = (∫ x in Ω, fderiv ℝ θ x (V x)) + ∫ x in Ω, θ x * divg V x := by
    rw [← integral_add iH ib]
    exact integral_congr_ae (Eventually.of_forall fun x =>
      divg_smul (cθ.differentiable one_ne_zero x) (h.smooth.differentiable one_ne_zero x))
  rw [split, e, neg_add_cancel]

/-- **Zero flux in the weak sense.** Let `V` be once continuously differentiable, bounded and Lipschitz, `Ω` a
measurable region that no solution of `x' = V x` enters or leaves, and `g` once continuously differentiable. If
`div (g V)` is integrable on `Ω` and `‖g V‖ / (1 + ‖x‖)` is integrable on `Ω`, then `∫_Ω div (g V) = 0`. -/
theorem setIntegral_divg_smul_eq_zero (h : Tame V) {Ω : Set (Fin n → ℝ)} (mΩ : MeasurableSet Ω)
    (inv : Invariant V Ω) {g : (Fin n → ℝ) → ℝ} (cg : ContDiff ℝ 1 g)
    (iF : IntegrableOn (fun x => ‖g x • V x‖ / (1 + ‖x‖)) Ω)
    (idiv : IntegrableOn (divg fun y => g y • V y) Ω) : ∫ x in Ω, divg (fun y => g y • V y) x = 0 := by
  let χ : ContDiffBump (0 : Fin n → ℝ) := ⟨1, 2, one_pos, one_lt_two⟩
  have cχ : ContDiff ℝ 1 χ := χ.contDiff
  obtain ⟨C, hC⟩ := (cχ.continuous_fderiv one_ne_zero).bounded_above_of_compact_support
    (χ.hasCompactSupport.fderiv ℝ)
  have C0 : 0 ≤ C := (norm_nonneg _).trans (hC 0)
  set r : ℕ → ℝ := fun k => (k : ℝ) + 1 with hr
  have r1 : ∀ k, 1 ≤ r k := fun k => by
    have : (0 : ℝ) ≤ k := Nat.cast_nonneg k
    simp only [hr]
    linarith
  have r0 : ∀ k, 0 < r k := fun k => lt_of_lt_of_le one_pos (r1 k)
  set cut : ℕ → (Fin n → ℝ) → ℝ := fun k x => χ ((r k)⁻¹ • x) with hcut
  have ccut : ∀ k, ContDiff ℝ 1 (cut k) := fun k => cχ.comp (contDiff_id.const_smul _)
  have scut : ∀ k, HasCompactSupport (cut k) := fun k =>
    χ.hasCompactSupport.comp_smul (inv_ne_zero (r0 k).ne')
  have dcut : ∀ k x, fderiv ℝ (cut k) x = (r k)⁻¹ • fderiv ℝ χ ((r k)⁻¹ • x) := fun k x =>
    fderiv_comp_smul (f := χ) (r k)⁻¹
  -- eventually the cut-off equals one near any given point
  have one_near : ∀ k x, ‖x‖ < r k → cut k =ᶠ[𝓝 x] fun _ => 1 := by
    intro k x hx
    refine Filter.eventually_of_mem ((isOpen_lt continuous_norm continuous_const).mem_nhds (show x ∈ {y : Fin n → ℝ | ‖y‖ < r k} from hx)) fun y hy => ?_
    refine χ.one_of_mem_closedBall ?_
    rw [mem_closedBall_zero_iff, norm_smul, Real.norm_of_nonneg (inv_nonneg.2 (r0 k).le)]
    change (r k)⁻¹ * ‖y‖ ≤ 1
    rw [inv_mul_le_iff₀ (r0 k), mul_one]
    exact (show ‖y‖ < r k from hy).le
  have zero_far : ∀ k x, 2 * r k < ‖x‖ → cut k =ᶠ[𝓝 x] fun _ => 0 := by
    intro k x hx
    refine Filter.eventually_of_mem ((isOpen_lt continuous_const continuous_norm).mem_nhds (show x ∈ {y : Fin n → ℝ | 2 * r k < ‖y‖} from hx)) fun y hy => ?_
    have out : (r k)⁻¹ • y ∉ Function.support χ := by
      rw [χ.support_eq, mem_ball_zero_iff, norm_smul, Real.norm_of_nonneg (inv_nonneg.2 (r0 k).le), not_lt]
      change 2 ≤ (r k)⁻¹ * ‖y‖
      rw [le_inv_mul_iff₀ (r0 k), mul_comm]
      exact (show 2 * r k < ‖y‖ from hy).le
    exact Function.notMem_support.1 out
  have grad_bound : ∀ k x, ‖fderiv ℝ (cut k) x (g x • V x)‖ ≤ 3 * C * (‖g x • V x‖ / (1 + ‖x‖)) := by
    intro k x
    have q : 0 ≤ ‖g x • V x‖ / (1 + ‖x‖) := div_nonneg (norm_nonneg _) (by positivity)
    rcases le_or_gt ‖x‖ (2 * r k) with c | c
    · refine ((fderiv ℝ (cut k) x).le_opNorm _).trans ?_
      have a : ‖fderiv ℝ (cut k) x‖ ≤ (r k)⁻¹ * C := by
        rw [dcut, norm_smul, Real.norm_of_nonneg (inv_nonneg.2 (r0 k).le)]
        exact mul_le_mul_of_nonneg_left (hC _) (inv_nonneg.2 (r0 k).le)
      have b : (r k)⁻¹ * (1 + ‖x‖) ≤ 3 := by
        rw [inv_mul_le_iff₀ (r0 k)]
        linarith [r1 k]
      refine (mul_le_mul_of_nonneg_right a (norm_nonneg _)).trans ?_
      have p : 0 < 1 + ‖x‖ := by positivity
      have e : ‖g x • V x‖ = (1 + ‖x‖) * (‖g x • V x‖ / (1 + ‖x‖)) := by field_simp
      conv_lhs => rw [e]
      have := mul_le_mul_of_nonneg_right b (mul_nonneg C0 q)
      linarith
    · rw [(zero_far k x c).fderiv_eq, fderiv_const_apply, _root_.zero_apply, norm_zero]
      exact mul_nonneg (mul_nonneg (by norm_num) C0) q
  have cgV : ContDiff ℝ 1 fun y => g y • V y := cg.smul h.smooth
  have expand : ∀ k x, divg (fun y => (cut k y * g y) • V y) x
      = fderiv ℝ (cut k) x (g x • V x) + cut k x * divg (fun y => g y • V y) x := by
    intro k x
    have e : (fun y => (cut k y * g y) • V y) = fun y => cut k y • (g y • V y) := by
      funext y
      rw [mul_smul]
    rw [e, divg_smul ((ccut k).differentiable one_ne_zero x) (cgV.differentiable one_ne_zero x)]
  have each : ∀ k, ∫ x in Ω, divg (fun y => (cut k y * g y) • V y) x = 0 := by
    intro k
    have c : ContDiff ℝ 1 fun y => cut k y * g y := (ccut k).mul cg
    have s : HasCompactSupport fun y => cut k y * g y := (scut k).mul_right
    refine setIntegral_divg_smul_of_integrable h mΩ inv c
      (c.continuous.integrable_of_hasCompactSupport s).integrableOn ?_
    refine (Continuous.integrable_of_hasCompactSupport
      ((c.continuous_fderiv one_ne_zero).clm_apply h.smooth.continuous) ?_).integrableOn
    refine (s.fderiv ℝ).mono' fun x hx => subset_tsupport _ fun e => hx ?_
    change fderiv ℝ (fun y => cut k y * g y) x (V x) = 0
    rw [e, _root_.zero_apply]
  have lim : Tendsto (fun k => ∫ x in Ω, divg (fun y => (cut k y * g y) • V y) x) atTop
      (𝓝 (∫ x in Ω, divg (fun y => g y • V y) x)) := by
    refine tendsto_integral_of_dominated_convergence
      (fun x => 3 * C * (‖g x • V x‖ / (1 + ‖x‖)) + ‖divg (fun y => g y • V y) x‖) ?_
      (Integrable.add (iF.const_mul (3 * C)) idiv.norm) ?_ ?_
    · exact fun k => (continuous_divg (((ccut k).mul cg).smul h.smooth)).aestronglyMeasurable
    · refine fun k => Eventually.of_forall fun x => ?_
      rw [expand]
      refine (norm_add_le _ _).trans (add_le_add (grad_bound k x) ?_)
      rw [norm_mul, Real.norm_of_nonneg χ.nonneg]
      exact mul_le_of_le_one_left (norm_nonneg _) χ.le_one
    · refine Eventually.of_forall fun x => tendsto_const_nhds.congr' ?_
      obtain ⟨N, hN⟩ := exists_nat_gt ‖x‖
      filter_upwards [eventually_ge_atTop N] with k hk
      have : ‖x‖ < r k := by
        have : (N : ℝ) ≤ k := Nat.cast_le.2 hk
        simp only [hr]
        linarith
      have near := one_near k x this
      rw [expand, near.fderiv_eq, fderiv_const_apply, _root_.zero_apply, zero_add, near.self_of_nhds,
        one_mul]
  simp only [each] at lim
  exact (tendsto_nhds_unique tendsto_const_nhds lim).symm

/-! ### Basins -/

/-- A basin is a region that no solution enters or leaves. -/
theorem invariant_basin (h : Tame V) (a : Fin n → ℝ) : Invariant V (basin V a) := by
  intro γ hγ ⟨δ, hδ, lim⟩ τ
  have fwd : Traj V (γ 0) γ := ⟨rfl, fun t _ => hγ t⟩
  have e : EqOn δ γ (Ici 0) := Traj.unique h.smooth hδ fwd
  have l : Tendsto γ atTop (𝓝 a) := lim.congr' ((eventually_ge_atTop 0).mono fun t ht => e ht)
  exact ⟨fun t => γ (t + τ), ⟨by simp, fun t _ => hγ.shift τ t⟩,
    l.comp (tendsto_atTop_add_const_right _ τ tendsto_id)⟩

theorem Invariant.compl {Ω : Set (Fin n → ℝ)} (h : Tame V) (i : Invariant V Ω) : Invariant V Ωᶜ :=
  fun γ hγ h0 t m => h0 (by
    have := (i.flow_mem_iff h t (γ 0)).1
    rw [congrFun (Sol.eq_flow h hγ) t] at m
    exact this m)

theorem invariant_iUnion {I : Sort*} {Ω : I → Set (Fin n → ℝ)} (i : ∀ k, Invariant V (Ω k)) :
    Invariant V (⋃ k, Ω k) := by
  intro γ hγ h0 t
  obtain ⟨k, hk⟩ := mem_iUnion.1 h0
  exact mem_iUnion.2 ⟨k, i k γ hγ hk t⟩

/-- **`∫ div (g V) = 0` on every basin.** -/
theorem basin_integral_divg_smul (h : Tame V) (a : Fin n → ℝ) {g : (Fin n → ℝ) → ℝ} (cg : ContDiff ℝ 1 g)
    (iF : IntegrableOn (fun x => ‖g x • V x‖ / (1 + ‖x‖)) (basin V a))
    (idiv : IntegrableOn (divg fun y => g y • V y) (basin V a)) :
    ∫ x in basin V a, divg (fun y => g y • V y) x = 0 :=
  setIntegral_divg_smul_eq_zero h (measurableSet_basin h.smooth a) (invariant_basin h a) cg iF idiv

theorem integrableOn_weight {w : (Fin n → ℝ) → (Fin n → ℝ)} {Ω : Set (Fin n → ℝ)} (i : IntegrableOn w Ω) :
    IntegrableOn (fun x => ‖w x‖ / (1 + ‖x‖)) Ω := by
  refine Integrable.mono' i.norm ?_ (Eventually.of_forall fun x => ?_)
  · exact (i.aestronglyMeasurable.norm.aemeasurable.div
      (continuous_const.add continuous_norm).aemeasurable).aestronglyMeasurable
  · rw [Real.norm_of_nonneg (div_nonneg (norm_nonneg _) (by positivity))]
    exact div_le_self (norm_nonneg _) (le_add_of_nonneg_right (norm_nonneg x))

/-! ### The density -/

/-- The Laplacian: the divergence of the gradient. -/
noncomputable def laplacian (ρ : (Fin n → ℝ) → ℝ) : (Fin n → ℝ) → ℝ :=
  divg (gradient ρ)

theorem laplacian_eq_lap (ρ : (Fin (n + 1) → ℝ) → ℝ) (h : ContDiff ℝ 2 ρ) : laplacian ρ = lap ρ := by
  funext x
  change ∑ i, fderiv ℝ (gradient ρ) x (Pi.single i 1) i = ∑ i, partialD i (partialD i ρ) x
  refine Finset.sum_congr rfl fun i _ => ?_
  have hd : ∀ k, DifferentiableAt ℝ (partialD k ρ) x := fun k => (contDiff_partialD h k).differentiable one_ne_zero x
  have : fderiv ℝ (gradient ρ) x = ContinuousLinearMap.pi fun k => fderiv ℝ (partialD k ρ) x :=
    (hasFDerivAt_pi.2 fun k => (hd k).hasFDerivAt).fderiv
  rw [this]
  rfl

/-- **The Laplacian of the density integrates to zero over a region that the gradient flow preserves.** -/
theorem setIntegral_laplacian_eq_zero {ρ : (Fin n → ℝ) → ℝ} (h : Tame (gradient ρ)) {Ω : Set (Fin n → ℝ)}
    (mΩ : MeasurableSet Ω) (inv : Invariant (gradient ρ) Ω)
    (ig : IntegrableOn (fun x => ‖gradient ρ x‖ / (1 + ‖x‖)) Ω) (il : IntegrableOn (laplacian ρ) Ω) :
    ∫ x in Ω, laplacian ρ x = 0 := by
  have e : (fun y => (1 : ℝ) • gradient ρ y) = gradient ρ := funext fun y => one_smul ℝ _
  have := setIntegral_divg_smul_eq_zero h mΩ inv (g := fun _ => 1) contDiff_const (by simpa using ig)
    (by rw [e]; exact il)
  rwa [e] at this

/-- **`∫_Ω ∇²ρ = 0` on an atomic basin.** -/
theorem basin_integral_laplacian {ρ : (Fin n → ℝ) → ℝ} (h : Tame (gradient ρ)) (a : Fin n → ℝ)
    (ig : IntegrableOn (fun x => ‖gradient ρ x‖ / (1 + ‖x‖)) (basin (gradient ρ) a))
    (il : IntegrableOn (laplacian ρ) (basin (gradient ρ) a)) :
    ∫ x in basin (gradient ρ) a, laplacian ρ x = 0 :=
  setIntegral_laplacian_eq_zero h (measurableSet_basin h.smooth a) (invariant_basin h a) ig il

/-! ### Schwartz densities -/

theorem schwartz_gradient_apply (ρ : SchwartzMap (Fin n → ℝ) ℝ) (x : Fin n → ℝ) (i : Fin n) :
    gradient ρ x i = LineDeriv.lineDerivOp (Pi.single i 1 : Fin n → ℝ) ρ x := by
  rw [SchwartzMap.lineDerivOp_apply_eq_fderiv]
  rfl

theorem schwartz_gradient (ρ : SchwartzMap (Fin n → ℝ) ℝ) :
    Tame (gradient ρ) ∧ Integrable (gradient ρ) ∧ Integrable (laplacian ρ) := by
  set d : Fin n → SchwartzMap (Fin n → ℝ) ℝ := fun i => LineDeriv.lineDerivOp (Pi.single i 1 : Fin n → ℝ) ρ with hd
  have e : gradient ρ = fun x i => d i x := by
    funext x i
    exact schwartz_gradient_apply ρ x i
  have smooth : ContDiff ℝ 1 (gradient ρ) := by
    rw [e]
    exact contDiff_pi.2 fun i => (d i).smooth 1
  have bdd : ∀ f : SchwartzMap (Fin n → ℝ) ℝ, ∃ C, 0 ≤ C ∧ ∀ x, ‖f x‖ ≤ C := fun f =>
    ⟨SchwartzMap.seminorm ℝ 0 0 f, apply_nonneg _ _, fun x => f.norm_le_seminorm ℝ x⟩
  have M : ∃ M : ℝ, ∀ x, ‖gradient ρ x‖ ≤ M := by
    choose C C0 hC using fun i => bdd (d i)
    refine ⟨∑ i, C i, fun x => (pi_norm_le_iff_of_nonneg (Finset.sum_nonneg fun i _ => C0 i)).2 fun i => ?_⟩
    rw [e]
    exact (hC i x).trans (Finset.single_le_sum (fun j _ => C0 j) (Finset.mem_univ i))
  set dd : Fin n → Fin n → SchwartzMap (Fin n → ℝ) ℝ :=
    fun i k => LineDeriv.lineDerivOp (Pi.single k 1 : Fin n → ℝ) (d i) with hdd
  have second : ∀ x i k, fderiv ℝ (gradient ρ) x (Pi.single k 1) i = dd i k x := by
    intro x i k
    have : fderiv ℝ (gradient ρ) x = ContinuousLinearMap.pi fun i => fderiv ℝ (d i) x := by
      rw [e]
      exact (hasFDerivAt_pi.2 fun i => (d i).differentiableAt.hasFDerivAt).fderiv
    rw [this, hdd]
    simp only [SchwartzMap.lineDerivOp_apply_eq_fderiv, ContinuousLinearMap.pi_apply]
  have lip : ∃ K : ℝ≥0, LipschitzWith K (gradient ρ) := by
    have bdd' : ∀ f : SchwartzMap (Fin n → ℝ) ((Fin n → ℝ) →L[ℝ] ℝ), ∃ C, 0 ≤ C ∧ ∀ x, ‖f x‖ ≤ C := fun f =>
      ⟨SchwartzMap.seminorm ℝ 0 0 f, apply_nonneg _ _, fun x => f.norm_le_seminorm ℝ x⟩
    choose C C0 hC using fun i => bdd' (SchwartzMap.fderivCLM ℝ (Fin n → ℝ) ℝ (d i))
    refine ⟨(∑ i, C i).toNNReal, lipschitzWith_of_nnNorm_fderiv_le (smooth.differentiable one_ne_zero) fun x => ?_⟩
    have S : 0 ≤ ∑ i, C i := Finset.sum_nonneg fun i _ => C0 i
    rw [← NNReal.coe_le_coe, coe_nnNorm, Real.coe_toNNReal _ S]
    refine ContinuousLinearMap.opNorm_le_bound _ S fun v => ?_
    refine (pi_norm_le_iff_of_nonneg (mul_nonneg S (norm_nonneg v))).2 fun i => ?_
    have : fderiv ℝ (gradient ρ) x v i = fderiv ℝ (d i) x v := by
      have : fderiv ℝ (gradient ρ) x = ContinuousLinearMap.pi fun i => fderiv ℝ (d i) x := by
        rw [e]
        exact (hasFDerivAt_pi.2 fun i => (d i).differentiableAt.hasFDerivAt).fderiv
      rw [this]
      rfl
    rw [this]
    refine ((fderiv ℝ (d i) x).le_opNorm v).trans (mul_le_mul_of_nonneg_right ?_ (norm_nonneg v))
    have b := hC i x
    rw [SchwartzMap.fderivCLM_apply] at b
    exact b.trans (Finset.single_le_sum (fun j _ => C0 j) (Finset.mem_univ i))
  refine ⟨⟨smooth, M, lip⟩, ?_, ?_⟩
  · have : gradient ρ = fun x => ∑ i, d i x • (Pi.single i 1 : Fin n → ℝ) := by
      rw [e]
      funext x
      exact pi_eq_sum_univ' fun i => d i x
    rw [this]
    exact integrable_finsetSum _ fun i _ => (d i).integrable.smul_const _
  · have : laplacian ρ = fun x => ∑ i, dd i i x := by
      funext x
      change ∑ i, fderiv ℝ (gradient ρ) x (Pi.single i 1) i = _
      exact Finset.sum_congr rfl fun i _ => second x i i
    rw [this]
    exact integrable_finsetSum _ fun i _ => (dd i i).integrable

/-- **Every basin of every Schwartz density** (smooth, with all derivatives rapidly decreasing) has
`∫ ∇²ρ = 0`. No further hypothesis. -/
theorem schwartz_basin_integral_laplacian (ρ : SchwartzMap (Fin n → ℝ) ℝ) (a : Fin n → ℝ) :
    ∫ x in basin (gradient ρ) a, laplacian ρ x = 0 := by
  obtain ⟨t, ig, il⟩ := schwartz_gradient ρ
  exact basin_integral_laplacian t a (integrableOn_weight ig.integrableOn) il.integrableOn

/-! ### Additivity -/

/-- **Additivity** over countably many basins that cover space up to measure zero. -/
theorem hasSum_basin_integral {I : Type*} [Countable I] {a : I → (Fin n → ℝ)} (P : BasinPartition V a)
    {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {f : (Fin n → ℝ) → E} (hf : Integrable f) :
    HasSum (fun i => ∫ x in basin V (a i), f x) (∫ x, f x) := by
  have cover : (⋃ i, basin V (a i)) =ᵐ[volume] (univ : Set (Fin n → ℝ)) := by
    refine ae_eq_univ.2 ?_
    have := P.covers
    rw [ae_iff] at this
    refine measure_mono_null ?_ this
    intro x hx
    simpa using hx
  have := hasSum_integral_iUnion_ae (fun i => (P.measurable i).nullMeasurableSet)
    (fun i j hij => (P.disjoint hij).aedisjoint) hf.integrableOn (μ := volume)
  rwa [setIntegral_congr_set cover, setIntegral_univ] at this

end AimProofs.BasinInt
