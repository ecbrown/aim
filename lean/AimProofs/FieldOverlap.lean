/-
Copyright (C) 2026 Eric C. Brown
SPDX-License-Identifier: MIT

`∫ ⟪E x s, E y s⟫ ds = 4 π / |x - y|` for `x ≠ y`, with absolute integrability.
-/
import AimProofs.FieldKernel
import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals

namespace AimProofs

open Real MeasureTheory Set Filter
open scoped ENNReal RealInnerProductSpace Topology

lemma ae_ne_point (x : R3) : ∀ᵐ s : R3, s ≠ x := by
  rw [ae_iff]
  simp

lemma sqrt_scale {t d : ℝ} (ht : 0 < t) (hd : 0 < d) :
    √(π / (t ^ 2 / (1 + t ^ 2) * d ^ 2)) = √π * √(1 + t ^ 2) / (t * d) := by
  have h : π / (t ^ 2 / (1 + t ^ 2) * d ^ 2) = π * (1 + t ^ 2) / (t * d) ^ 2 := by field_simp
  rw [h, sqrt_div (by positivity), sqrt_mul pi_pos.le, sqrt_sq (by positivity)]

lemma sqrt_width {u t : ℝ} (hu : 0 < u) :
    √(π / (u ^ 2 * (1 + t ^ 2))) = √π / (u * √(1 + t ^ 2)) := by
  rw [sqrt_div pi_pos.le, sqrt_mul (by positivity), sqrt_sq hu.le]

/-- **The absolute overlap**: `∫ ds / (|s - x|^2 |s - y|^2) = π^3 / |x - y|`. -/
theorem lintegral_abs_overlap {x y : R3} (h : x ≠ y) :
    ∫⁻ s : R3, ENNReal.ofReal ((‖s - x‖ ^ 2)⁻¹ * (‖s - y‖ ^ 2)⁻¹) = ENNReal.ofReal (π ^ 3 / ‖x - y‖) := by
  have hd : 0 < ‖x - y‖ := norm_pos_iff.2 (sub_ne_zero.2 h)
  have e : ∀ᵐ s : R3, ENNReal.ofReal ((‖s - x‖ ^ 2)⁻¹ * (‖s - y‖ ^ 2)⁻¹)
      = ∫⁻ w, ENNReal.ofReal (4 * w.1 ^ 3 * w.2 * gg x y w s) ∂quad := by
    filter_upwards [ae_ne_point x, ae_ne_point y] with s h1 h2
    exact (lintegral_quad_abs (norm_pos_iff.2 (sub_ne_zero.2 h1)) (norm_pos_iff.2 (sub_ne_zero.2 h2))).symm
  rw [lintegral_congr_ae e, lintegral_lintegral_swap (by fun_prop)]
  unfold quad
  have hm : Measurable fun w : ℝ × ℝ => ∫⁻ s : R3, ENNReal.ofReal (4 * w.1 ^ 3 * w.2 * gg x y w s) :=
    Measurable.lintegral_prod_right' (f := fun z : (ℝ × ℝ) × R3 => ENNReal.ofReal (4 * z.1.1 ^ 3 * z.1.2 * gg x y z.1 z.2))
      (by unfold gg; fun_prop)
  rw [lintegral_prod_symm _ hm.aemeasurable]
  have inner : ∀ t ∈ Ioi (0 : ℝ), ∫⁻ u in Ioi (0 : ℝ), ∫⁻ s : R3,
      ENNReal.ofReal (4 * u ^ 3 * t * gg x y (u, t) s)
        = ENNReal.ofReal (2 * π ^ 2 / ‖x - y‖ * (1 + t ^ 2)⁻¹) := by
    intro t ht
    have ht : 0 < t := ht
    have hb : 0 < t ^ 2 / (1 + t ^ 2) * ‖x - y‖ ^ 2 := by positivity
    have hs : 0 < √(1 + t ^ 2) := sqrt_pos.2 (by positivity)
    have hπ : 0 < √π := sqrt_pos.2 pi_pos
    have hs2 : √(1 + t ^ 2) ^ 2 = 1 + t ^ 2 := sq_sqrt (by positivity)
    have hπ2 : √π ^ 2 = π := sq_sqrt pi_pos.le
    have space : ∀ u ∈ Ioi (0 : ℝ), ∫⁻ s : R3, ENNReal.ofReal (4 * u ^ 3 * t * gg x y (u, t) s)
        = ENNReal.ofReal (4 * π * √π * t / ((1 + t ^ 2) * √(1 + t ^ 2))
          * exp (-(t ^ 2 / (1 + t ^ 2) * ‖x - y‖ ^ 2) * u ^ 2)) := by
      intro u hu
      have hu : 0 < u := hu
      rw [← ofReal_integral_eq_lintegral_ofReal ((integrable_gg x y hu).const_mul _)
        (Eventually.of_forall fun s => by have := gg_pos x y (u, t) s; simp only [Pi.zero_apply]; positivity),
        integral_const_mul, integral_gg x y hu, sqrt_width hu]
      congr 1
      rw [show -(u ^ 2 * (t ^ 2 / (1 + t ^ 2)) * ‖x - y‖ ^ 2) = -(t ^ 2 / (1 + t ^ 2) * ‖x - y‖ ^ 2) * u ^ 2 by ring]
      field_simp
    rw [setLIntegral_congr_fun measurableSet_Ioi space, ← ofReal_integral_eq_lintegral_ofReal, integral_const_mul,
      integral_gauss0, sqrt_scale ht hd]
    · congr 1
      field_simp
      rw [hπ2]
      ring
    · exact ((integrable_exp_neg_mul_sq hb).const_mul _).integrableOn
    · exact Eventually.of_forall fun u => by simp only [Pi.zero_apply]; positivity
  rw [setLIntegral_congr_fun measurableSet_Ioi inner, ← ofReal_integral_eq_lintegral_ofReal, integral_const_mul,
    integral_Ioi_inv_one_add_sq, arctan_zero]
  · congr 1
    ring
  · exact (integrable_inv_one_add_sq.const_mul _).integrableOn
  · exact Eventually.of_forall fun u => by simp only [Pi.zero_apply]; positivity

lemma abs_inner_E_le (x y s : R3) : ‖⟪E x s, E y s⟫‖ ≤ (‖s - x‖ ^ 2)⁻¹ * (‖s - y‖ ^ 2)⁻¹ := by
  rw [← norm_E x s, ← norm_E y s]
  exact norm_inner_le_norm _ _

lemma lintegral_overlap_le {x y : R3} (h : x ≠ y) :
    ∫⁻ s : R3, ‖⟪E x s, E y s⟫‖ₑ ≤ ENNReal.ofReal (π ^ 3 / ‖x - y‖) := by
  rw [← lintegral_abs_overlap h]
  refine lintegral_mono fun s => ?_
  rw [← ofReal_norm]
  exact ENNReal.ofReal_le_ofReal (abs_inner_E_le x y s)

lemma integrable_overlap {x y : R3} (h : x ≠ y) : Integrable fun s : R3 => ⟪E x s, E y s⟫ :=
  ⟨by unfold E; exact Measurable.aestronglyMeasurable (by fun_prop),
    (lintegral_overlap_le h).trans_lt ENNReal.ofReal_lt_top⟩

lemma integral_ratio : IntegrableOn (fun t : ℝ => t / (1 + t ^ 2) ^ 2) (Ioi 0) ∧
    ∫ t in Ioi (0 : ℝ), t / (1 + t ^ 2) ^ 2 = 1 / 2 := by
  have hder : ∀ t ∈ Ici (0 : ℝ), HasDerivAt (fun t : ℝ => -(1 / 2) * (1 + t ^ 2)⁻¹) (t / (1 + t ^ 2) ^ 2) t := by
    intro t _
    have h1 : HasDerivAt (fun t : ℝ => 1 + t ^ 2) (2 * t) t := by simpa using (hasDerivAt_pow 2 t).const_add 1
    have := (h1.inv (by positivity)).const_mul (-(1 / 2) : ℝ)
    convert this using 1
    field_simp
  have hlim : Tendsto (fun t : ℝ => -(1 / 2) * (1 + t ^ 2)⁻¹) atTop (𝓝 0) := by
    have h2 : Tendsto (fun t : ℝ => 1 + t ^ 2) atTop atTop :=
      tendsto_atTop_add_const_left _ _ (tendsto_pow_atTop two_ne_zero)
    simpa using h2.inv_tendsto_atTop.const_mul (-(1 / 2) : ℝ)
  have hpos : ∀ t ∈ Ioi (0 : ℝ), 0 ≤ t / (1 + t ^ 2) ^ 2 := fun t ht => by
    have ht : 0 < t := ht
    positivity
  exact ⟨integrableOn_Ioi_deriv_of_nonneg' hder hpos hlim, by
    rw [integral_Ioi_of_hasDerivAt_of_nonneg' hder hpos hlim]; norm_num⟩

/-- The integrand of the signed representation, on space times scales. -/
noncomputable def Φ (x y : R3) (z : R3 × (ℝ × ℝ)) : ℝ := ⟪z.1 - x, z.1 - y⟫ * (wt z.2 * gg x y z.2 z.1)

lemma measurable_Φ (x y : R3) : Measurable (Φ x y) := by unfold Φ; fun_prop

lemma lintegral_Φ {x y s : R3} (h1 : s ≠ x) (h2 : s ≠ y) :
    ∫⁻ w, ENNReal.ofReal (wt w * gg x y w s) ∂quad = ENNReal.ofReal ((‖s - x‖ ^ 3)⁻¹ * (‖s - y‖ ^ 3)⁻¹) :=
  lintegral_quad_cube (norm_pos_iff.2 (sub_ne_zero.2 h1)) (norm_pos_iff.2 (sub_ne_zero.2 h2))

lemma wt_gg_nonneg (x y s : R3) : ∀ᵐ w ∂quad, 0 ≤ wt w * gg x y w s := by
  filter_upwards [quad_pos] with w hw
  have := gg_pos x y w s
  have h1 := hw.1
  unfold wt
  positivity

lemma integral_Φ_scales {x y s : R3} (h1 : s ≠ x) (h2 : s ≠ y) :
    ∫ w, Φ x y (s, w) ∂quad = ⟪E x s, E y s⟫ := by
  change ∫ w, ⟪s - x, s - y⟫ * (wt w * gg x y w s) ∂quad = _
  rw [integral_const_mul, integral_eq_lintegral_of_nonneg_ae (wt_gg_nonneg x y s)
    (Measurable.aestronglyMeasurable (by unfold gg; fun_prop)), lintegral_Φ h1 h2,
    ENNReal.toReal_ofReal (by positivity), inner_E]
  ring

lemma integrable_Φ {x y : R3} (h : x ≠ y) : Integrable (Φ x y) (volume.prod quad) := by
  refine ⟨(measurable_Φ x y).aestronglyMeasurable, ?_⟩
  unfold HasFiniteIntegral
  rw [lintegral_prod _ (measurable_Φ x y).eNorm.aemeasurable]
  have e : ∀ᵐ s : R3, ∫⁻ w, ‖Φ x y (s, w)‖ₑ ∂quad = ‖⟪E x s, E y s⟫‖ₑ := by
    filter_upwards [ae_ne_point x, ae_ne_point y] with s h1 h2
    have e1 : ∀ᵐ w ∂quad, ‖Φ x y (s, w)‖ₑ = ‖⟪s - x, s - y⟫‖ₑ * ENNReal.ofReal (wt w * gg x y w s) := by
      filter_upwards [wt_gg_nonneg x y s] with w hw
      unfold Φ
      rw [eNorm_mul, ← ofReal_norm (wt w * _), norm_of_nonneg hw]
    rw [lintegral_congr_ae e1, lintegral_const_mul _ (by unfold gg; fun_prop), lintegral_Φ h1 h2, inner_E, eNorm_mul,
      ← ofReal_norm ((‖s - x‖ ^ 3)⁻¹ * _), norm_of_nonneg (by positivity), mul_comm]
  rw [lintegral_congr_ae e]
  exact (lintegral_overlap_le h).trans_lt ENNReal.ofReal_lt_top

/-- **The overlap of the fields of two unit point charges**: `∫ ⟪E x s, E y s⟫ ds = 4 π / |x - y|`. -/
theorem integral_overlap {x y : R3} (h : x ≠ y) : ∫ s : R3, ⟪E x s, E y s⟫ = 4 * π / ‖x - y‖ := by
  have hd : 0 < ‖x - y‖ := norm_pos_iff.2 (sub_ne_zero.2 h)
  have e : ∀ᵐ s : R3, ⟪E x s, E y s⟫ = ∫ w, Φ x y (s, w) ∂quad := by
    filter_upwards [ae_ne_point x, ae_ne_point y] with s h1 h2 using (integral_Φ_scales h1 h2).symm
  have hI := integrable_Φ h
  rw [integral_congr_ae e, integral_integral_swap (f := fun s w => Φ x y (s, w)) hI]
  have hq : Integrable (fun w => ∫ s, Φ x y (s, w)) quad := hI.integral_prod_right
  unfold quad at hq ⊢
  rw [integral_prod_symm _ hq]
  have inner : ∀ t ∈ Ioi (0 : ℝ), ∫ u in Ioi (0 : ℝ), ∫ s : R3, Φ x y (s, (u, t))
      = 8 * π / ‖x - y‖ * (t / (1 + t ^ 2) ^ 2) := by
    intro t ht
    have ht : 0 < t := ht
    have hb : 0 < t ^ 2 / (1 + t ^ 2) * ‖x - y‖ ^ 2 := by positivity
    have hs : 0 < √(1 + t ^ 2) := sqrt_pos.2 (by positivity)
    have hπ : 0 < √π := sqrt_pos.2 pi_pos
    have hπ2 : √π ^ 2 = π := sq_sqrt pi_pos.le
    set b := t ^ 2 / (1 + t ^ 2) * ‖x - y‖ ^ 2 with hbdef
    have space : ∀ u ∈ Ioi (0 : ℝ), ∫ s : R3, Φ x y (s, (u, t))
        = 16 * √π * t ^ 2 / ((1 + t ^ 2) ^ 2 * √(1 + t ^ 2)) * (3 / 2) * exp (-b * u ^ 2)
          - 16 * √π * t ^ 2 / ((1 + t ^ 2) ^ 2 * √(1 + t ^ 2)) * b * (u ^ 2 * exp (-b * u ^ 2)) := by
      intro u hu
      have hu : 0 < u := hu
      have e2 : ∀ s : R3, Φ x y (s, (u, t)) = wt (u, t) * (⟪s - x, s - y⟫ * gg x y (u, t) s) := by
        intro s; unfold Φ; ring
      simp only [e2]
      rw [integral_const_mul, integral_inner_gg x y hu, sqrt_width hu,
        show -(u ^ 2 * (t ^ 2 / (1 + t ^ 2)) * ‖x - y‖ ^ 2) = -b * u ^ 2 by rw [hbdef]; ring]
      unfold wt
      rw [hbdef]
      field_simp
    rw [setIntegral_congr_fun measurableSet_Ioi space, integral_sub, integral_const_mul, integral_const_mul,
      integral_gauss0, integral_gauss2 hb, hbdef, sqrt_scale ht hd]
    · field_simp
      rw [hπ2]
      ring
    · exact ((integrable_exp_neg_mul_sq hb).const_mul _).integrableOn
    · exact (integrableOn_pow_gauss hb 2).const_mul _
  rw [setIntegral_congr_fun measurableSet_Ioi inner, integral_const_mul, integral_ratio.2]
  ring

end AimProofs
