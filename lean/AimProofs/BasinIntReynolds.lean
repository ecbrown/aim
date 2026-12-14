/- Copyright (C) 2026 Eric Brown -/
/-
Reynolds transport for a region carried by a given flow. The region is any measurable set: no surface, no
regularity of its boundary. The flow is that of a bounded Lipschitz field which does not depend on time, and the
derivative is at time zero.
-/
import AimProofs.BasinIntZeroFlux

open MeasureTheory Filter Set Metric Asymptotics
open scoped Topology NNReal ENNReal
open AimProofs.Basins

namespace AimProofs.BasinInt

variable {n : ℕ} {V : (Fin n → ℝ) → (Fin n → ℝ)}

theorem image_flow_eq_preimage (h : Tame V) (t : ℝ) (Ω : Set (Fin n → ℝ)) : flow h t '' Ω = flow h (-t) ⁻¹' Ω := by
  ext x
  constructor
  · rintro ⟨y, hy, rfl⟩
    rw [mem_preimage, flow_neg_flow]
    exact hy
  · exact fun m => ⟨_, m, flow_flow_neg h t x⟩

theorem measurableSet_image_flow (h : Tame V) (t : ℝ) {Ω : Set (Fin n → ℝ)} (mΩ : MeasurableSet Ω) :
    MeasurableSet (flow h t '' Ω) := by
  rw [image_flow_eq_preimage]
  exact (continuous_flow_right h _).measurable mΩ

theorem integral_image_flow (h : Tame V) (t : ℝ) {Ω : Set (Fin n → ℝ)} (mΩ : MeasurableSet Ω)
    (u : (Fin n → ℝ) → ℝ) :
    ∫ x in flow h t '' Ω, u x = ∫ x, Ω.indicator (fun _ => (1 : ℝ)) (flow h (-t) x) * u x := by
  rw [← integral_indicator (measurableSet_image_flow h t mΩ), image_flow_eq_preimage]
  refine integral_congr_ae (Eventually.of_forall fun x => ?_)
  dsimp only
  by_cases m : flow h (-t) x ∈ Ω
  · rw [indicator_of_mem (show x ∈ flow h (-t) ⁻¹' Ω from m), indicator_of_mem m, one_mul]
  · rw [indicator_of_notMem (show x ∉ flow h (-t) ⁻¹' Ω from m), indicator_of_notMem m, zero_mul]

theorem integrable_carried (h : Tame V) (t : ℝ) {Ω : Set (Fin n → ℝ)} (mΩ : MeasurableSet Ω)
    {u : (Fin n → ℝ) → ℝ} (iu : Integrable u) :
    Integrable fun x => Ω.indicator (fun _ => (1 : ℝ)) (flow h t x) * u x := by
  refine iu.bdd_mul (c := 1) ?_ (Eventually.of_forall fun x => ?_)
  · exact ((measurable_const.indicator mΩ).comp (continuous_flow_right h t).measurable).aestronglyMeasurable
  · refine (norm_indicator_le_norm_self _ _).trans ?_
    rw [norm_one]

theorem norm_carried_le (h : Tame V) (t : ℝ) (Ω : Set (Fin n → ℝ)) (x : Fin n → ℝ) (r : ℝ) :
    ‖Ω.indicator (fun _ => (1 : ℝ)) (flow h t x) * r‖ ≤ ‖r‖ := by
  rw [norm_mul]
  refine mul_le_of_le_one_left (norm_nonneg _) ((norm_indicator_le_norm_self _ _).trans ?_)
  rw [norm_one]

/-- The integral of a fixed integrable function over the carried region is continuous at time zero. -/
theorem tendsto_integral_image_flow (h : Tame V) {Ω : Set (Fin n → ℝ)} (mΩ : MeasurableSet Ω)
    {u : (Fin n → ℝ) → ℝ} (iu : Integrable u) :
    Tendsto (fun t => ∫ x in flow h t '' Ω, u x) (𝓝 0) (𝓝 (∫ x in Ω, u x)) := by
  set f := Ω.indicator u with hf
  have fi : Integrable f := (integrable_indicator_iff mΩ).2 iu.integrableOn
  have neg : Tendsto (fun t : ℝ => -t) (𝓝 0) (𝓝 0) := by simpa using (continuous_neg.tendsto (0 : ℝ))
  have first : Tendsto (fun t => ∫ x, f (flow h (-t) x)) (𝓝 0) (𝓝 (∫ x in Ω, u x)) := by
    have c := ((hasDerivAt_integral_comp_flow h fi).continuousAt).tendsto.comp neg
    simp only [flow_zero] at c
    rwa [hf, integral_indicator mΩ] at c
  have second : Tendsto (fun t => ∫ x, Ω.indicator (fun _ => (1 : ℝ)) (flow h (-t) x) * (u x - u (flow h (-t) x)))
      (𝓝 0) (𝓝 0) := by
    refine squeeze_zero_norm (fun t => ?_) ((tendsto_integral_norm_comp_flow_sub h iu).comp neg)
    refine norm_integral_le_of_norm_le ((integrable_comp_flow h iu _).sub iu).norm (Eventually.of_forall fun x => ?_)
    refine (norm_carried_le h _ Ω x _).trans_eq ?_
    rw [norm_sub_rev]
  have := first.add second
  rw [add_zero] at this
  refine this.congr fun t => ?_
  have e : ∀ x, f (flow h (-t) x) = Ω.indicator (fun _ => (1 : ℝ)) (flow h (-t) x) * u (flow h (-t) x) := by
    intro x
    by_cases m : flow h (-t) x ∈ Ω
    · rw [hf, indicator_of_mem m, indicator_of_mem m, one_mul]
    · rw [hf, indicator_of_notMem m, indicator_of_notMem m, zero_mul]
  have i1 : Integrable fun x => Ω.indicator (fun _ => (1 : ℝ)) (flow h (-t) x) * u (flow h (-t) x) :=
    (integrable_comp_flow h fi (-t)).congr (Eventually.of_forall e)
  have i2 : Integrable fun x => Ω.indicator (fun _ => (1 : ℝ)) (flow h (-t) x) * (u x - u (flow h (-t) x)) :=
    ((integrable_carried h _ mΩ iu).sub i1).congr (Eventually.of_forall fun x => (mul_sub _ _ _).symm)
  rw [integral_image_flow h t mΩ, integral_congr_ae (Eventually.of_forall e), ← integral_add i1 i2]
  exact integral_congr_ae (Eventually.of_forall fun x => by ring)

/-- **Reynolds transport, volume form.** `Ω` any measurable set, `θ` once continuously differentiable with `θ`
and `∇θ·V` integrable. Then `d/dt ∫_{φ_t Ω} θ = ∫_Ω div (θ V)` at `t = 0`. -/
theorem hasDerivAt_integral_image_flow (h : Tame V) {Ω : Set (Fin n → ℝ)} (mΩ : MeasurableSet Ω)
    {θ : (Fin n → ℝ) → ℝ} (cθ : ContDiff ℝ 1 θ) (iθ : Integrable θ)
    (iH : Integrable fun x => fderiv ℝ θ x (V x)) :
    HasDerivAt (fun t => ∫ x in flow h t '' Ω, θ x) (∫ x in Ω, divg (fun y => θ y • V y) x) 0 := by
  obtain ⟨K, hK⟩ := h.lipschitz
  set f := Ω.indicator θ with hf
  have fi : Integrable f := (integrable_indicator_iff mΩ).2 iθ.integrableOn
  set χ : ℝ → (Fin n → ℝ) → ℝ := fun t x => Ω.indicator (fun _ => (1 : ℝ)) (flow h (-t) x) with hχ
  have e : ∀ t x, f (flow h (-t) x) = χ t x * θ (flow h (-t) x) := by
    intro t x
    by_cases m : flow h (-t) x ∈ Ω
    · rw [hf, hχ, indicator_of_mem m]
      dsimp only
      rw [indicator_of_mem m, one_mul]
    · rw [hf, hχ, indicator_of_notMem m]
      dsimp only
      rw [indicator_of_notMem m, zero_mul]
  have i1 : ∀ t, Integrable fun x => χ t x * θ (flow h (-t) x) := fun t =>
    (integrable_comp_flow h fi (-t)).congr (Eventually.of_forall (e t))
  have i0 : ∀ t, Integrable fun x => χ t x * θ x := fun t => integrable_carried h _ mΩ iθ
  have iG : ∀ t, Integrable fun x => χ t x * (θ x - θ (flow h (-t) x)) := fun t =>
    ((i0 t).sub (i1 t)).congr (Eventually.of_forall fun x => (mul_sub _ _ _).symm)
  have neg : Tendsto (fun t : ℝ => -t) (𝓝 0) (𝓝 0) := by simpa using (continuous_neg.tendsto (0 : ℝ))
  -- the part that comes from moving the whole integrand
  have A : HasDerivAt (fun t => ∫ x, f (flow h (-t) x)) (∫ x in Ω, θ x * divg V x) 0 := by
    have r : HasDerivAt (fun t => ∫ x, f (flow h t x)) (-∫ x, f x * divg V x) (-0) := by
      rw [neg_zero]
      exact hasDerivAt_integral_comp_flow h fi
    refine (r.comp (0 : ℝ) (hasDerivAt_neg 0)).congr_deriv ?_
    rw [mul_neg, mul_one, neg_neg, ← integral_indicator mΩ]
    refine integral_congr_ae (Eventually.of_forall fun x => ?_)
    dsimp only
    by_cases m : x ∈ Ω
    · rw [hf, indicator_of_mem m, indicator_of_mem m]
    · rw [hf, indicator_of_notMem m, indicator_of_notMem m, zero_mul]
  -- the part that comes from putting the integrand back
  have G : HasDerivAt (fun t => ∫ x, χ t x * (θ x - θ (flow h (-t) x))) (∫ x in Ω, fderiv ℝ θ x (V x)) 0 := by
    rw [hasDerivAt_iff_isLittleO_nhds_zero]
    have small : (fun t => ∫ x, χ t x * (θ x - θ (flow h (-t) x) - t * fderiv ℝ θ x (V x))) =o[𝓝 0] fun t => t := by
      have o := (isLittleO_invariant h (Ω := univ) MeasurableSet.univ invariant_univ cθ iθ.integrableOn
        iH.integrableOn).comp_tendsto neg
      refine IsBigO.trans_isLittleO (IsBigO.of_bound 1 (Eventually.of_forall fun t => ?_))
        (isLittleO_neg_right.1 o)
      simp only [Function.comp_apply, setIntegral_univ, one_mul]
      rw [Real.norm_of_nonneg (integral_nonneg fun _ => norm_nonneg _)]
      have ii : Integrable fun x => θ (flow h (-t) x) - θ x - -t * fderiv ℝ θ x (V x) :=
        ((integrable_comp_flow h iθ _).sub iθ).sub (iH.const_mul _)
      refine norm_integral_le_of_norm_le ii.norm (Eventually.of_forall fun x => ?_)
      refine (norm_carried_le h _ Ω x _).trans_eq ?_
      rw [← norm_neg]
      congr 1
      ring
    have lim : (fun t => t * ((∫ x, χ t x * fderiv ℝ θ x (V x)) - ∫ x in Ω, fderiv ℝ θ x (V x)))
        =o[𝓝 0] fun t => t := by
      have l := tendsto_integral_image_flow h mΩ iH
      have z : (fun t => (∫ x, χ t x * fderiv ℝ θ x (V x)) - ∫ x in Ω, fderiv ℝ θ x (V x))
          =o[𝓝 0] fun _ => (1 : ℝ) := by
        rw [isLittleO_one_iff]
        have := l.sub_const (∫ x in Ω, fderiv ℝ θ x (V x))
        rw [sub_self] at this
        exact this.congr fun t => by rw [integral_image_flow h t mΩ]
      simpa using (isBigO_refl (fun t : ℝ => t) (𝓝 0)).mul_isLittleO z
    refine (small.add lim).congr_left fun t => ?_
    have z : ∫ x, χ 0 x * (θ x - θ (flow h (-0) x)) = 0 := by
      simp only [neg_zero, flow_zero, sub_self, mul_zero, integral_zero]
    rw [zero_add, z, sub_zero, smul_eq_mul]
    have iJ : Integrable fun x => χ t x * fderiv ℝ θ x (V x) := integrable_carried h _ mΩ iH
    have split : ∫ x, χ t x * (θ x - θ (flow h (-t) x) - t * fderiv ℝ θ x (V x))
        = (∫ x, χ t x * (θ x - θ (flow h (-t) x))) - t * ∫ x, χ t x * fderiv ℝ θ x (V x) := by
      rw [← integral_const_mul, ← integral_sub (iG t) (iJ.const_mul t)]
      exact integral_congr_ae (Eventually.of_forall fun x => by ring)
    rw [split]
    ring
  have whole : (fun t => ∫ x in flow h t '' Ω, θ x)
      = fun t => (∫ x, f (flow h (-t) x)) + ∫ x, χ t x * (θ x - θ (flow h (-t) x)) := by
    funext t
    rw [integral_image_flow h t mΩ, integral_congr_ae (Eventually.of_forall (e t)), ← integral_add (i1 t) (iG t)]
    exact integral_congr_ae (Eventually.of_forall fun x => by simp only [hχ]; ring)
  rw [whole]
  refine (A.add G).congr_deriv ?_
  have ib : IntegrableOn (fun x => θ x * divg V x) Ω :=
    (iθ.mul_bdd (c := n * K) (continuous_divg h.smooth).aestronglyMeasurable
      (Eventually.of_forall fun x => by rw [Real.norm_eq_abs]; exact abs_divg_le hK x)).integrableOn
  rw [add_comm, ← integral_add iH.integrableOn ib]
  exact integral_congr_ae (Eventually.of_forall fun x =>
    (divg_smul (cθ.differentiable one_ne_zero x) (h.smooth.differentiable one_ne_zero x)).symm)

/-- **Reynolds transport with a time dependent integrand.** `θ t` has the time derivative `θ'` at zero in the
mean. -/
theorem hasDerivAt_integral_image_flow_time (h : Tame V) {Ω : Set (Fin n → ℝ)} (mΩ : MeasurableSet Ω)
    {θ : ℝ → (Fin n → ℝ) → ℝ} {θ' : (Fin n → ℝ) → ℝ} (cθ : ContDiff ℝ 1 (θ 0)) (iθ : ∀ t, Integrable (θ t))
    (iθ' : Integrable θ') (iH : Integrable fun x => fderiv ℝ (θ 0) x (V x))
    (mean : (fun t => ∫ x, ‖θ t x - θ 0 x - t * θ' x‖) =o[𝓝 0] fun t => t) :
    HasDerivAt (fun t => ∫ x in flow h t '' Ω, θ t x)
      ((∫ x in Ω, θ' x) + ∫ x in Ω, divg (fun y => θ 0 y • V y) x) 0 := by
  have rest : HasDerivAt (fun t => ∫ x in flow h t '' Ω, (θ t x - θ 0 x)) (∫ x in Ω, θ' x) 0 := by
    rw [hasDerivAt_iff_isLittleO_nhds_zero]
    have a : (fun t => ∫ x in flow h t '' Ω, (θ t x - θ 0 x - t * θ' x)) =o[𝓝 0] fun t => t := by
      refine IsBigO.trans_isLittleO (IsBigO.of_bound 1 (Eventually.of_forall fun t => ?_)) mean
      rw [one_mul, Real.norm_of_nonneg (integral_nonneg fun _ => norm_nonneg _)]
      have ii : Integrable fun x => θ t x - θ 0 x - t * θ' x := ((iθ t).sub (iθ 0)).sub (iθ'.const_mul t)
      exact (norm_integral_le_integral_norm _).trans
        (setIntegral_le_integral ii.norm (Eventually.of_forall fun _ => norm_nonneg _))
    have b : (fun t => t * ((∫ x in flow h t '' Ω, θ' x) - ∫ x in Ω, θ' x)) =o[𝓝 0] fun t => t := by
      have z : (fun t => (∫ x in flow h t '' Ω, θ' x) - ∫ x in Ω, θ' x) =o[𝓝 0] fun _ => (1 : ℝ) := by
        rw [isLittleO_one_iff]
        have := (tendsto_integral_image_flow h mΩ iθ').sub_const (∫ x in Ω, θ' x)
        rwa [sub_self] at this
      simpa using (isBigO_refl (fun t : ℝ => t) (𝓝 0)).mul_isLittleO z
    refine (a.add b).congr_left fun t => ?_
    simp only [zero_add, sub_self, integral_zero, sub_zero, smul_eq_mul]
    rw [integral_sub (by exact (((iθ t).sub (iθ 0)).integrableOn)) (iθ'.const_mul t).integrableOn,
      integral_const_mul]
    ring
  have base := hasDerivAt_integral_image_flow h mΩ cθ (iθ 0) iH
  refine (rest.add base).congr_of_eventuallyEq (Eventually.of_forall fun t => ?_)
  rw [Pi.add_apply, integral_sub (iθ t).integrableOn (iθ 0).integrableOn, sub_add_cancel]

/-! ### Basins of a moving density: translation -/

theorem tame_const (c : Fin n → ℝ) : Tame fun _ : Fin n → ℝ => c :=
  ⟨contDiff_const, ⟨‖c‖, fun _ => le_rfl⟩, 0, LipschitzWith.const c⟩

theorem flow_const (c : Fin n → ℝ) (t : ℝ) (x : Fin n → ℝ) : flow (tame_const c) t x = x + t • c := by
  have s : Sol (fun _ : Fin n → ℝ => c) fun r => x + r • c := fun r => by
    simpa using ((hasDerivAt_id r).smul_const c).const_add x
  have e := Sol.eq_flow (tame_const c) s
  simp only [zero_smul, add_zero] at e
  exact (congrFun e t).symm

theorem gradient_translate (ρ : (Fin n → ℝ) → ℝ) (c x : Fin n → ℝ) :
    Basins.gradient (fun y => ρ (y - c)) x = Basins.gradient ρ (x - c) := by
  funext i
  unfold Basins.gradient
  rw [fderiv_comp_sub]

theorem basin_translate (ρ : (Fin n → ℝ) → ℝ) (c a : Fin n → ℝ) :
    basin (Basins.gradient fun y => ρ (y - c)) (a + c) = (fun x => x + c) '' basin (Basins.gradient ρ) a := by
  ext x
  constructor
  · rintro ⟨γ, ⟨h0, hd⟩, lim⟩
    refine ⟨x - c, ⟨fun t => γ t - c, ⟨by dsimp only; rw [h0], fun t ht => ?_⟩, ?_⟩, sub_add_cancel _ _⟩
    · have := (hd t ht).sub_const c
      rwa [gradient_translate] at this
    · simpa using lim.sub_const c
  · rintro ⟨y, ⟨γ, ⟨h0, hd⟩, lim⟩, rfl⟩
    refine ⟨fun t => γ t + c, ⟨by dsimp only; rw [h0], fun t ht => ?_⟩, lim.add_const c⟩
    have := (hd t ht).add_const c
    rwa [gradient_translate, add_sub_cancel_right]

/-- **A basin that moves.** For the rigidly translating density `ρ (x - t c)`, the content of `θ` in the basin of
the translated point `a + t c` changes at the rate `∫_basin div (θ c)`. -/
theorem hasDerivAt_translating_basin {ρ : (Fin n → ℝ) → ℝ} (h : ContDiff ℝ 1 (Basins.gradient ρ)) (a c : Fin n → ℝ)
    {θ : (Fin n → ℝ) → ℝ} (cθ : ContDiff ℝ 1 θ) (iθ : Integrable θ) (iH : Integrable fun x => fderiv ℝ θ x c) :
    HasDerivAt (fun t : ℝ => ∫ x in basin (Basins.gradient fun y => ρ (y - t • c)) (a + t • c), θ x)
      (∫ x in basin (Basins.gradient ρ) a, divg (fun y => θ y • c) x) 0 := by
  have := hasDerivAt_integral_image_flow (tame_const c) (measurableSet_basin h a) cθ iθ iH
  refine this.congr_of_eventuallyEq (Eventually.of_forall fun t => ?_)
  dsimp only
  rw [basin_translate]
  simp only [flow_const]

end AimProofs.BasinInt
