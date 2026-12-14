/- Copyright (C) 2026 Eric Brown -/
/-
Integrating out coordinates. `q : Q` are the coordinates that are kept (time and the position of one particle),
`y : Y` the coordinates that are integrated over (all other particles). A balance law in `Q × Y` becomes a balance
law in `Q`. The regularity needed is stated as one condition, `DomC1`: once continuously differentiable, with the
field and its derivative bounded near each `q` by one integrable function of `y`.
-/
import Mathlib.Analysis.Calculus.ParametricIntegral
import Mathlib.Analysis.Calculus.LineDeriv.IntegrationByParts
import Mathlib.Analysis.Calculus.ContDiff.Basic
import Mathlib.MeasureTheory.Measure.Haar.OfBasis
import Mathlib.MeasureTheory.Integral.DominatedConvergence

open MeasureTheory Filter
open scoped Topology

namespace AimProofs.ManyBody

variable {Q Y : Type*} [NormedAddCommGroup Q] [NormedSpace ℝ Q] [FiniteDimensional ℝ Q]
  [NormedAddCommGroup Y] [NormedSpace ℝ Y] [FiniteDimensional ℝ Y] [MeasurableSpace Y] [BorelSpace Y]

/-- Derivative of a field along the direction `v`. -/
noncomputable def D {P F : Type*} [NormedAddCommGroup P] [NormedSpace ℝ P] [NormedAddCommGroup F] [NormedSpace ℝ F]
    (v : P) (f : P → F) (p : P) : F :=
  fderiv ℝ f p v

/-- `f` is once continuously differentiable on `Q × Y`, and near every `q` the field and its derivative are bounded
by one integrable function of `y`. -/
structure DomC1 (μ : Measure Y) (f : Q × Y → ℝ) : Prop where
  contDiff : ContDiff ℝ 1 f
  dom : ∀ q : Q, ∃ U ∈ 𝓝 q, ∃ g : Y → ℝ, Integrable g μ ∧ ∀ q' ∈ U, ∀ y, ‖f (q', y)‖ ≤ g y ∧ ‖fderiv ℝ f (q', y)‖ ≤ g y

/-- The field with the coordinates `y` integrated out. -/
noncomputable def marg (μ : Measure Y) (f : Q × Y → ℝ) (q : Q) : ℝ :=
  ∫ y, f (q, y) ∂μ

variable {μ : Measure Y} {f : Q × Y → ℝ}

theorem DomC1.integrable (hf : DomC1 μ f) (q : Q) : Integrable (fun y => f (q, y)) μ := by
  obtain ⟨U, hU, g, hg, h⟩ := hf.dom q
  exact hg.mono' (hf.contDiff.continuous.comp (Continuous.prodMk_right q)).aestronglyMeasurable
    (Eventually.of_forall fun y => (h q (mem_of_mem_nhds hU) y).1)

theorem DomC1.continuous_fderiv_slice (hf : DomC1 μ f) (q : Q) : Continuous (fun y : Y => fderiv ℝ f (q, y)) :=
  (hf.contDiff.continuous_fderiv one_ne_zero).comp (Continuous.prodMk_right q)

theorem DomC1.integrable_fderiv (hf : DomC1 μ f) (q : Q) : Integrable (fun y => fderiv ℝ f (q, y)) μ := by
  obtain ⟨U, hU, g, hg, h⟩ := hf.dom q
  exact hg.mono' (hf.continuous_fderiv_slice q).aestronglyMeasurable
    (Eventually.of_forall fun y => (h q (mem_of_mem_nhds hU) y).2)

theorem DomC1.integrable_D (hf : DomC1 μ f) (q : Q) (v : Q × Y) : Integrable (fun y => D v f (q, y)) μ :=
  (hf.integrable_fderiv q).apply_continuousLinearMap v

/-- Differentiation under the integral over the removed coordinates. -/
theorem DomC1.hasFDerivAt_marg (hf : DomC1 μ f) (q : Q) :
    HasFDerivAt (marg μ f) (∫ y, (fderiv ℝ f (q, y)).comp (ContinuousLinearMap.inl ℝ Q Y) ∂μ) q := by
  obtain ⟨U, hU, g, hg, h⟩ := hf.dom q
  refine hasFDerivAt_integral_of_dominated_of_fderiv_le (μ := μ) (F := fun q' y => f (q', y))
    (F' := fun q' y => (fderiv ℝ f (q', y)).comp (ContinuousLinearMap.inl ℝ Q Y)) (x₀ := q)
    (bound := fun y => g y * ‖ContinuousLinearMap.inl ℝ Q Y‖) hU
    (Eventually.of_forall fun q' => (hf.contDiff.continuous.comp (Continuous.prodMk_right q')).aestronglyMeasurable)
    (hf.integrable q) ((hf.continuous_fderiv_slice q).clm_comp continuous_const).aestronglyMeasurable
    (Eventually.of_forall fun y q' hq' => ?_) (hg.mul_const _)
    (Eventually.of_forall fun y q' _ => ?_)
  · exact (ContinuousLinearMap.opNorm_comp_le _ _).trans
      (mul_le_mul_of_nonneg_right (h q' hq' y).2 (norm_nonneg _))
  · exact ((hf.contDiff.differentiable one_ne_zero) (q', y)).hasFDerivAt.comp q' (hasFDerivAt_prodMk_left q' y)

theorem DomC1.integrable_comp_inl (hf : DomC1 μ f) (q : Q) :
    Integrable (fun y => (fderiv ℝ f (q, y)).comp (ContinuousLinearMap.inl ℝ Q Y)) μ :=
  ((ContinuousLinearMap.compL ℝ Q (Q × Y) ℝ).flip (ContinuousLinearMap.inl ℝ Q Y)).integrable_comp
    (hf.integrable_fderiv q)

/-- A derivative along a kept direction passes under the integral. -/
theorem DomC1.D_marg (hf : DomC1 μ f) (v : Q) (q : Q) : D v (marg μ f) q = ∫ y, D (v, 0) f (q, y) ∂μ := by
  unfold D
  rw [(hf.hasFDerivAt_marg q).fderiv, ContinuousLinearMap.integral_apply (hf.integrable_comp_inl q)]
  rfl

/-- The marginal of a dominated field is once continuously differentiable. -/
theorem DomC1.contDiff_marg (hf : DomC1 μ f) : ContDiff ℝ 1 (marg μ f) := by
  rw [contDiff_one_iff_fderiv]
  refine ⟨fun q => (hf.hasFDerivAt_marg q).differentiableAt, ?_⟩
  have e : fderiv ℝ (marg μ f) = fun q => ∫ y, (fderiv ℝ f (q, y)).comp (ContinuousLinearMap.inl ℝ Q Y) ∂μ :=
    funext fun q => (hf.hasFDerivAt_marg q).fderiv
  rw [e, continuous_iff_continuousAt]
  intro q
  obtain ⟨U, hU, g, hg, h⟩ := hf.dom q
  refine continuousAt_of_dominated (bound := fun y => g y * ‖ContinuousLinearMap.inl ℝ Q Y‖)
    (Eventually.of_forall fun q' => ((hf.continuous_fderiv_slice q').clm_comp continuous_const).aestronglyMeasurable)
    ?_ (hg.mul_const _) (Eventually.of_forall fun y => ?_)
  · filter_upwards [hU] with q' hq'
    exact Eventually.of_forall fun y => (ContinuousLinearMap.opNorm_comp_le _ _).trans
      (mul_le_mul_of_nonneg_right (h q' hq' y).2 (norm_nonneg _))
  · exact (((hf.contDiff.continuous_fderiv one_ne_zero).comp (Continuous.prodMk_left y)).clm_comp
      continuous_const).continuousAt

variable [μ.IsAddHaarMeasure]

/-- The integral over all the removed coordinates of a derivative along one of them vanishes. -/
theorem DomC1.integral_D_removed (hf : DomC1 μ f) (q : Q) (w : Y) : ∫ y, D (0, w) f (q, y) ∂μ = 0 := by
  have hd : ∀ y, HasFDerivAt (fun y => f (q, y)) ((fderiv ℝ f (q, y)).comp (ContinuousLinearMap.inr ℝ Q Y)) y :=
    fun y => ((hf.contDiff.differentiable one_ne_zero) (q, y)).hasFDerivAt.comp y (hasFDerivAt_prodMk_right q y)
  have h := integral_bilinear_hasFDerivAt_right_eq_neg_left_of_integrable (μ := μ)
    (f := fun _ : Y => (1 : ℝ)) (f' := fun _ => (0 : Y →L[ℝ] ℝ)) (g := fun y => f (q, y))
    (g' := fun y => (fderiv ℝ f (q, y)).comp (ContinuousLinearMap.inr ℝ Q Y)) (v := w)
    (B := ContinuousLinearMap.mul ℝ ℝ)
    (by simp) (by simpa [D] using hf.integrable_D q (0, w)) (by simpa using hf.integrable q)
    (fun y _ => hasFDerivAt_const _ _) (fun y _ => hd y)
  simpa [D] using h

/-- **A balance law survives integrating coordinates out.** If `∑ᵢ ∂_{vᵢ} bᵢ + ∑ₗ ∂_{wₗ} cₗ = s` on `Q × Y`, with
`vᵢ` kept directions and `wₗ` removed ones, then the marginals satisfy `∑ᵢ ∂_{vᵢ} Bᵢ = ∫ s dy`; the fluxes along
removed directions integrate to zero. -/
theorem marginal_law {ι κ : Type*} [Fintype ι] [Fintype κ] (v : ι → Q) (w : κ → Y) (b : ι → Q × Y → ℝ)
    (c : κ → Q × Y → ℝ) (s : Q × Y → ℝ) (hb : ∀ i, DomC1 μ (b i)) (hc : ∀ l, DomC1 μ (c l))
    (h : ∀ p, ∑ i, D (v i, 0) (b i) p + ∑ l, D (0, w l) (c l) p = s p) (q : Q) :
    ∑ i, D (v i) (marg μ (b i)) q = ∫ y, s (q, y) ∂μ := by
  have e : (fun y => s (q, y)) = fun y => ∑ i, D (v i, 0) (b i) (q, y) + ∑ l, D (0, w l) (c l) (q, y) :=
    funext fun y => (h (q, y)).symm
  have ib : Integrable (fun y => ∑ i, D (v i, 0) (b i) (q, y)) μ :=
    integrable_finsetSum _ fun i _ => (hb i).integrable_D q _
  have ic : Integrable (fun y => ∑ l, D (0, w l) (c l) (q, y)) μ :=
    integrable_finsetSum _ fun l _ => (hc l).integrable_D q _
  rw [e, integral_add ib ic, integral_finsetSum _ fun i _ => (hb i).integrable_D q _,
    integral_finsetSum _ fun l _ => (hc l).integrable_D q _]
  simp only [fun i => (hb i).D_marg (v i) q, fun l => (hc l).integral_D_removed q (w l), Finset.sum_const_zero,
    add_zero]

end AimProofs.ManyBody
