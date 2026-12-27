/-
Copyright (C) 2026 Eric C. Brown
SPDX-License-Identifier: MIT

The overlap of the electric fields of two unit point charges: with `E x s = (s - x) / |s - x|^3`,

    ∫ ⟪E x s, E y s⟫ ds = 4 π / |x - y|        (x ≠ y),

and the integrand is absolutely integrable (`∫ 1 / (|s - x|^2 |s - y|^2) ds < ∞`). Both are obtained from Gaussian
representations of the inverse powers and Tonelli's and Fubini's theorems. No surface term and no regularity of any
region is used.
-/
import AimProofs.GaussMoments

namespace AimProofs

open Real MeasureTheory Set
open scoped ENNReal RealInnerProductSpace

/-- The electric field at `s` of a unit positive point charge at `x` (Gaussian units, atomic units of length). -/
noncomputable def E (x s : R3) : R3 := (‖s - x‖ ^ 3)⁻¹ • (s - x)

@[fun_prop] lemma measurable_E : Measurable fun z : R3 × R3 => E z.1 z.2 := by unfold E; fun_prop

lemma norm_E (x s : R3) : ‖E x s‖ = (‖s - x‖ ^ 2)⁻¹ := by
  unfold E
  rw [norm_smul, norm_inv, norm_pow, norm_norm]
  rcases eq_or_ne (‖s - x‖) 0 with h | h
  · simp [h]
  · field_simp

lemma inner_E (x y s : R3) : ⟪E x s, E y s⟫ = ((‖s - x‖ ^ 3)⁻¹ * (‖s - y‖ ^ 3)⁻¹) * ⟪s - x, s - y⟫ := by
  unfold E
  rw [real_inner_smul_left, real_inner_smul_right]
  ring

/-- The half line, twice: scale `u` and ratio of scales `t`. -/
noncomputable def quad : Measure (ℝ × ℝ) := (volume.restrict (Ioi 0)).prod (volume.restrict (Ioi 0))

instance : SFinite quad := by unfold quad; infer_instance

/-- The product of two Gaussians of exponents `u^2` and `(u t)^2` about `x` and `y`. -/
noncomputable def gg (x y : R3) (w : ℝ × ℝ) (s : R3) : ℝ :=
  exp (-w.1 ^ 2 * ‖s - x‖ ^ 2) * exp (-(w.1 * w.2) ^ 2 * ‖s - y‖ ^ 2)

@[fun_prop] lemma measurable_gg (x y : R3) : Measurable fun z : R3 × (ℝ × ℝ) => gg x y z.2 z.1 := by
  unfold gg; fun_prop

lemma gg_pos (x y : R3) (w : ℝ × ℝ) (s : R3) : 0 < gg x y w s := by unfold gg; positivity

lemma quad_pos : ∀ᵐ w ∂quad, 0 < w.1 ∧ 0 < w.2 := by
  unfold quad
  rw [Measure.prod_restrict]
  filter_upwards [ae_restrict_mem (measurableSet_Ioi.prod measurableSet_Ioi)] with w hw using hw

/-- The absolute representation: `1/(r^2 R^2)`. -/
lemma lintegral_quad_abs {r R : ℝ} (hr : 0 < r) (hR : 0 < R) :
    ∫⁻ w, ENNReal.ofReal (4 * w.1 ^ 3 * w.2 * (exp (-w.1 ^ 2 * r ^ 2) * exp (-(w.1 * w.2) ^ 2 * R ^ 2))) ∂quad
      = ENNReal.ofReal ((r ^ 2)⁻¹ * (R ^ 2)⁻¹) := by
  unfold quad
  rw [lintegral_prod _ (by fun_prop)]
  have inner : ∀ u ∈ Ioi (0 : ℝ), ∫⁻ t in Ioi (0 : ℝ),
      ENNReal.ofReal (4 * u ^ 3 * t * (exp (-u ^ 2 * r ^ 2) * exp (-(u * t) ^ 2 * R ^ 2)))
        = ENNReal.ofReal (2 / R ^ 2 * (u * exp (-r ^ 2 * u ^ 2))) := by
    intro u hu
    have hu : 0 < u := hu
    have hb : 0 < u ^ 2 * R ^ 2 := by positivity
    have e : ∀ t : ℝ, 4 * u ^ 3 * t * (exp (-u ^ 2 * r ^ 2) * exp (-(u * t) ^ 2 * R ^ 2))
        = 4 * u ^ 3 * exp (-r ^ 2 * u ^ 2) * (t * exp (-(u ^ 2 * R ^ 2) * t ^ 2)) := by
      intro t
      rw [show -u ^ 2 * r ^ 2 = -r ^ 2 * u ^ 2 by ring, show -(u * t) ^ 2 * R ^ 2 = -(u ^ 2 * R ^ 2) * t ^ 2 by ring]
      ring
    simp only [e]
    rw [← ofReal_integral_eq_lintegral_ofReal, integral_const_mul, integral_gauss1 hb]
    · congr 1
      field_simp
      ring
    · have := integrableOn_pow_gauss hb 1
      simp only [pow_one] at this
      exact this.const_mul _
    · filter_upwards [ae_restrict_mem measurableSet_Ioi] with t ht
      have ht : 0 < t := ht
      simp only [Pi.zero_apply]
      positivity
  rw [setLIntegral_congr_fun measurableSet_Ioi inner, ← ofReal_integral_eq_lintegral_ofReal, integral_const_mul,
    integral_gauss1 (by positivity : 0 < r ^ 2)]
  · congr 1
    field_simp
  · have := integrableOn_pow_gauss (by positivity : 0 < r ^ 2) 1
    simp only [pow_one] at this
    exact this.const_mul _
  · filter_upwards [ae_restrict_mem measurableSet_Ioi] with u hu
    have hu : 0 < u := hu
    simp only [Pi.zero_apply]
    positivity

/-- The weight of the signed representation. -/
noncomputable def wt (w : ℝ × ℝ) : ℝ := 16 / π * w.1 ^ 5 * w.2 ^ 2

@[fun_prop] lemma measurable_wt : Measurable wt := by unfold wt; fun_prop

/-- The signed representation: `1/(r^3 R^3)`. -/
lemma lintegral_quad_cube {r R : ℝ} (hr : 0 < r) (hR : 0 < R) :
    ∫⁻ w, ENNReal.ofReal (wt w * (exp (-w.1 ^ 2 * r ^ 2) * exp (-(w.1 * w.2) ^ 2 * R ^ 2))) ∂quad
      = ENNReal.ofReal ((r ^ 3)⁻¹ * (R ^ 3)⁻¹) := by
  unfold quad wt
  rw [lintegral_prod _ (by fun_prop)]
  have inner : ∀ u ∈ Ioi (0 : ℝ), ∫⁻ t in Ioi (0 : ℝ),
      ENNReal.ofReal (16 / π * u ^ 5 * t ^ 2 * (exp (-u ^ 2 * r ^ 2) * exp (-(u * t) ^ 2 * R ^ 2)))
        = ENNReal.ofReal (4 / √π / R ^ 3 * (u ^ 2 * exp (-r ^ 2 * u ^ 2))) := by
    intro u hu
    have hu : 0 < u := hu
    have hb : 0 < u ^ 2 * R ^ 2 := by positivity
    have e : ∀ t : ℝ, 16 / π * u ^ 5 * t ^ 2 * (exp (-u ^ 2 * r ^ 2) * exp (-(u * t) ^ 2 * R ^ 2))
        = 16 / π * u ^ 5 * exp (-r ^ 2 * u ^ 2) * (t ^ 2 * exp (-(u ^ 2 * R ^ 2) * t ^ 2)) := by
      intro t
      rw [show -u ^ 2 * r ^ 2 = -r ^ 2 * u ^ 2 by ring, show -(u * t) ^ 2 * R ^ 2 = -(u ^ 2 * R ^ 2) * t ^ 2 by ring]
      ring
    simp only [e]
    rw [← ofReal_integral_eq_lintegral_ofReal, integral_const_mul, integral_gauss2 hb]
    · congr 1
      have h1 : √(π / (u ^ 2 * R ^ 2)) = √π / (u * R) := by
        rw [sqrt_div pi_pos.le, ← mul_pow, sqrt_sq (by positivity)]
      have h2 : π = √π ^ 2 := (sq_sqrt pi_pos.le).symm
      have h3 : 0 < √π := sqrt_pos.2 pi_pos
      rw [h1]
      nth_rewrite 1 [h2]
      field_simp
      ring
    · exact (integrableOn_pow_gauss hb 2).const_mul _
    · filter_upwards [ae_restrict_mem measurableSet_Ioi] with t ht
      have ht : 0 < t := ht
      simp only [Pi.zero_apply]
      positivity
  rw [setLIntegral_congr_fun measurableSet_Ioi inner, ← ofReal_integral_eq_lintegral_ofReal, integral_const_mul,
    integral_gauss2 (by positivity : 0 < r ^ 2)]
  · congr 1
    have h3 : 0 < √π := sqrt_pos.2 pi_pos
    rw [sqrt_div pi_pos.le, sqrt_sq hr.le]
    field_simp
  · exact (integrableOn_pow_gauss (by positivity : 0 < r ^ 2) 2).const_mul _
  · filter_upwards [ae_restrict_mem measurableSet_Ioi] with u hu
    have hu : 0 < u := hu
    simp only [Pi.zero_apply]
    positivity

/-! ### The integral over space for fixed scales -/

/-- Completing the square, about the centre `c = x + (t^2 / (1 + t^2)) (y - x)`. -/
lemma gg_shift (x y : R3) (u t : ℝ) (s : R3) :
    gg x y (u, t) (s + (x + (t ^ 2 / (1 + t ^ 2)) • (y - x)))
      = exp (-(u ^ 2 * (t ^ 2 / (1 + t ^ 2)) * ‖x - y‖ ^ 2)) * exp (-(u ^ 2 * (1 + t ^ 2)) * ‖s‖ ^ 2) := by
  unfold gg
  rw [← exp_add, ← exp_add]
  congr 1
  have ht : 1 + t ^ 2 ≠ 0 := by positivity
  set m := t ^ 2 / (1 + t ^ 2) with hm
  have e1 : s + (x + m • (y - x)) - x = s + m • (y - x) := by abel
  have e2 : s + (x + m • (y - x)) - y = s - (1 - m) • (y - x) := by
    rw [sub_smul, one_smul]; abel
  rw [e1, e2, norm_add_sq_real, norm_sub_sq_real, norm_smul, norm_smul, real_inner_smul_right, real_inner_smul_right,
    mul_pow, mul_pow, mul_pow, norm_eq_abs, norm_eq_abs, sq_abs, sq_abs, norm_sub_rev x y]
  have h1 : 1 - m = 1 / (1 + t ^ 2) := by rw [hm]; field_simp; ring
  rw [h1, hm]
  field_simp
  ring

lemma inner_shift (x y : R3) (m : ℝ) (s : R3) :
    ⟪s + (x + m • (y - x)) - x, s + (x + m • (y - x)) - y⟫
      = ‖s‖ ^ 2 + (2 * m - 1) * ⟪s, y - x⟫ - m * (1 - m) * ‖x - y‖ ^ 2 := by
  have e1 : s + (x + m • (y - x)) - x = s + m • (y - x) := by abel
  have e2 : s + (x + m • (y - x)) - y = s - (1 - m) • (y - x) := by
    rw [sub_smul, one_smul]; abel
  rw [e1, e2, inner_sub_right, inner_add_left, inner_add_left, real_inner_smul_right, real_inner_smul_left,
    real_inner_smul_right, real_inner_smul_left, real_inner_self_eq_norm_sq, real_inner_self_eq_norm_sq,
    real_inner_comm s (y - x), norm_sub_rev x y]
  ring

lemma integral_gg (x y : R3) {u t : ℝ} (hu : 0 < u) :
    ∫ s, gg x y (u, t) s = exp (-(u ^ 2 * (t ^ 2 / (1 + t ^ 2)) * ‖x - y‖ ^ 2))
      * (π / (u ^ 2 * (1 + t ^ 2)) * √(π / (u ^ 2 * (1 + t ^ 2)))) := by
  rw [← integral_add_right_eq_self (fun s => gg x y (u, t) s) (x + (t ^ 2 / (1 + t ^ 2)) • (y - x))]
  simp only [gg_shift]
  rw [integral_const_mul, integral_gauss_space (by positivity)]

lemma integrable_gg (x y : R3) {u t : ℝ} (hu : 0 < u) : Integrable (gg x y (u, t)) := by
  refine Integrable.of_integral_ne_zero ?_
  rw [integral_gg x y hu]
  positivity

lemma integral_inner_gg (x y : R3) {u t : ℝ} (hu : 0 < u) :
    ∫ s, ⟪s - x, s - y⟫ * gg x y (u, t) s
      = exp (-(u ^ 2 * (t ^ 2 / (1 + t ^ 2)) * ‖x - y‖ ^ 2))
        * (π / (u ^ 2 * (1 + t ^ 2)) * √(π / (u ^ 2 * (1 + t ^ 2))))
        * (3 / (2 * (u ^ 2 * (1 + t ^ 2))) - t ^ 2 / (1 + t ^ 2) ^ 2 * ‖x - y‖ ^ 2) := by
  have hp : 0 < u ^ 2 * (1 + t ^ 2) := by positivity
  rw [← integral_add_right_eq_self (fun s => ⟪s - x, s - y⟫ * gg x y (u, t) s)
    (x + (t ^ 2 / (1 + t ^ 2)) • (y - x))]
  simp only [gg_shift, inner_shift]
  set m := t ^ 2 / (1 + t ^ 2) with hm
  set C := exp (-(u ^ 2 * m * ‖x - y‖ ^ 2))
  have e : ∀ s : R3, (‖s‖ ^ 2 + (2 * m - 1) * ⟪s, y - x⟫ - m * (1 - m) * ‖x - y‖ ^ 2)
      * (C * exp (-(u ^ 2 * (1 + t ^ 2)) * ‖s‖ ^ 2))
      = C * (‖s‖ ^ 2 * exp (-(u ^ 2 * (1 + t ^ 2)) * ‖s‖ ^ 2))
        + C * (2 * m - 1) * (⟪s, y - x⟫ * exp (-(u ^ 2 * (1 + t ^ 2)) * ‖s‖ ^ 2))
        - C * (m * (1 - m) * ‖x - y‖ ^ 2) * exp (-(u ^ 2 * (1 + t ^ 2)) * ‖s‖ ^ 2) := by intro s; ring
  simp only [e]
  have i1 := (integrable_sq_gauss_space hp).const_mul C
  have i2 := (integrable_inner_gauss_space hp (y - x)).const_mul (C * (2 * m - 1))
  have i3 := (integrable_gauss_space hp).const_mul (C * (m * (1 - m) * ‖x - y‖ ^ 2))
  have i12 : Integrable fun s : R3 => C * (‖s‖ ^ 2 * exp (-(u ^ 2 * (1 + t ^ 2)) * ‖s‖ ^ 2))
      + C * (2 * m - 1) * (⟪s, y - x⟫ * exp (-(u ^ 2 * (1 + t ^ 2)) * ‖s‖ ^ 2)) := i1.add i2
  rw [integral_sub i12 i3, integral_add i1 i2,
    integral_const_mul, integral_const_mul, integral_const_mul, integral_sq_gauss_space hp, integral_inner_gauss_space,
    integral_gauss_space hp]
  have h1 : m * (1 - m) = t ^ 2 / (1 + t ^ 2) ^ 2 := by rw [hm]; field_simp; ring
  rw [h1]
  ring

end AimProofs
