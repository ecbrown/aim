/-
Copyright (C) 2026 Eric C. Brown
SPDX-License-Identifier: MIT

Gaussian moments on the half line and in space, used by `FieldKernel.lean`.
-/
import Mathlib.Analysis.SpecialFunctions.Gaussian.FourierTransform
import Mathlib.Analysis.SpecialFunctions.Gamma.Basic
import Mathlib.MeasureTheory.Constructions.HaarToSphere
import Mathlib.MeasureTheory.Integral.Gamma
import Mathlib.MeasureTheory.Integral.Prod

namespace AimProofs

open Real MeasureTheory Set
open scoped RealInnerProductSpace

/-- Three-dimensional space. -/
abbrev R3 := EuclideanSpace ℝ (Fin 3)

lemma integrableOn_pow_gauss {b : ℝ} (hb : 0 < b) (n : ℕ) :
    IntegrableOn (fun x : ℝ => x ^ n * exp (-b * x ^ 2)) (Ioi 0) := by
  have h := integrableOn_rpow_mul_exp_neg_mul_sq hb (s := (n : ℝ)) (by
    have : (0 : ℝ) ≤ n := Nat.cast_nonneg n
    linarith)
  simpa only [rpow_natCast] using h

lemma integral_pow_gauss {b : ℝ} (hb : 0 < b) (n : ℕ) :
    ∫ x in Ioi (0 : ℝ), x ^ n * exp (-b * x ^ 2)
      = b ^ (-((n : ℝ) + 1) / 2) * (1 / 2) * Gamma (((n : ℝ) + 1) / 2) := by
  have hn : (0 : ℝ) ≤ n := Nat.cast_nonneg n
  have h := integral_rpow_mul_exp_neg_mul_rpow (p := 2) (q := (n : ℝ)) (b := b) (by norm_num) (by linarith) hb
  rw [← h]
  refine setIntegral_congr_fun measurableSet_Ioi fun x _ => ?_
  simp only [rpow_natCast]
  norm_num

/-- Two more powers multiply a moment by `(n + 1) / (2 b)`. -/
lemma integral_pow_gauss_add_two {b : ℝ} (hb : 0 < b) (n : ℕ) :
    ∫ x in Ioi (0 : ℝ), x ^ (n + 2) * exp (-b * x ^ 2)
      = ((n : ℝ) + 1) / (2 * b) * ∫ x in Ioi (0 : ℝ), x ^ n * exp (-b * x ^ 2) := by
  have hn : (0 : ℝ) ≤ n := Nat.cast_nonneg n
  rw [integral_pow_gauss hb, integral_pow_gauss hb]
  have e1 : (((n + 2 : ℕ) : ℝ) + 1) / 2 = ((n : ℝ) + 1) / 2 + 1 := by push_cast; ring
  have e2 : -(((n + 2 : ℕ) : ℝ) + 1) / 2 = -((n : ℝ) + 1) / 2 - 1 := by push_cast; ring
  rw [e1, e2, Gamma_add_one (by positivity), rpow_sub_one hb.ne']
  field_simp

lemma integral_gauss0 (b : ℝ) : ∫ x in Ioi (0 : ℝ), exp (-b * x ^ 2) = √(π / b) / 2 :=
  integral_gaussian_Ioi b

lemma integral_gauss1 {b : ℝ} (hb : 0 < b) : ∫ x in Ioi (0 : ℝ), x * exp (-b * x ^ 2) = 1 / (2 * b) := by
  have h := integral_pow_gauss hb 1
  simp only [pow_one, Nat.cast_one] at h
  rw [h]
  norm_num [rpow_neg_one, Gamma_one]

lemma integral_gauss2 {b : ℝ} (hb : 0 < b) :
    ∫ x in Ioi (0 : ℝ), x ^ 2 * exp (-b * x ^ 2) = √(π / b) / (4 * b) := by
  have h := integral_pow_gauss_add_two hb 0
  simp only [zero_add, pow_zero, one_mul, Nat.cast_zero, integral_gauss0] at h
  rw [h]
  field_simp
  ring

/-! ### Gaussians in space -/

lemma integral_gauss_space {p : ℝ} (hp : 0 < p) :
    ∫ s : R3, exp (-p * ‖s‖ ^ 2) = π / p * √(π / p) := by
  rw [GaussianFourier.integral_rexp_neg_mul_sq_norm hp]
  have h : 0 < π / p := by positivity
  have e : ((Module.finrank ℝ R3 : ℕ) : ℝ) / 2 = 1 + 1 / 2 := by simp; norm_num
  rw [e, rpow_add h, rpow_one, sqrt_eq_rpow]

lemma integrable_gauss_space {p : ℝ} (hp : 0 < p) : Integrable fun s : R3 => exp (-p * ‖s‖ ^ 2) := by
  refine Integrable.of_integral_ne_zero ?_
  rw [integral_gauss_space hp]
  positivity

lemma integrable_sq_gauss_space {p : ℝ} (hp : 0 < p) :
    Integrable fun s : R3 => ‖s‖ ^ 2 * exp (-p * ‖s‖ ^ 2) := by
  rw [integrable_fun_norm_addHaar (volume : Measure R3) (f := fun y : ℝ => y ^ 2 * exp (-p * y ^ 2))]
  refine (integrableOn_pow_gauss hp 4).congr_fun (fun y _ => ?_) measurableSet_Ioi
  simp
  ring

lemma integral_sq_gauss_space {p : ℝ} (hp : 0 < p) :
    ∫ s : R3, ‖s‖ ^ 2 * exp (-p * ‖s‖ ^ 2) = 3 / (2 * p) * (π / p * √(π / p)) := by
  rw [← integral_gauss_space hp,
    integral_fun_norm_addHaar (volume : Measure R3) (fun y : ℝ => y ^ 2 * exp (-p * y ^ 2)),
    integral_fun_norm_addHaar (volume : Measure R3) (fun y : ℝ => exp (-p * y ^ 2))]
  have h := integral_pow_gauss_add_two hp 2
  have e : ∫ y in Ioi (0 : ℝ), y ^ (Module.finrank ℝ R3 - 1) • (y ^ 2 * exp (-p * y ^ 2))
      = ∫ y in Ioi (0 : ℝ), y ^ (2 + 2) * exp (-p * y ^ 2) := by
    refine setIntegral_congr_fun measurableSet_Ioi fun y _ => ?_
    simp
    ring
  have e' : ∫ y in Ioi (0 : ℝ), y ^ (Module.finrank ℝ R3 - 1) • exp (-p * y ^ 2)
      = ∫ y in Ioi (0 : ℝ), y ^ 2 * exp (-p * y ^ 2) := by
    refine setIntegral_congr_fun measurableSet_Ioi fun y _ => ?_
    simp
  rw [e, e', h]
  simp only [nsmul_eq_mul, smul_eq_mul]
  push_cast
  ring

/-- The first moment of a centred Gaussian vanishes. -/
lemma integral_inner_gauss_space (p : ℝ) (w : R3) : ∫ s : R3, ⟪s, w⟫ * exp (-p * ‖s‖ ^ 2) = 0 := by
  have h := integral_neg_eq_self (fun s : R3 => ⟪s, w⟫ * exp (-p * ‖s‖ ^ 2)) volume
  simp only [inner_neg_left, norm_neg, neg_mul, integral_neg] at h
  simp only [neg_mul]
  linarith

lemma integrable_inner_gauss_space {p : ℝ} (hp : 0 < p) (w : R3) :
    Integrable fun s : R3 => ⟪s, w⟫ * exp (-p * ‖s‖ ^ 2) := by
  refine (((integrable_sq_gauss_space hp).add ((integrable_gauss_space hp).const_mul (‖w‖ ^ 2)))).mono'
    (by fun_prop) (Filter.Eventually.of_forall fun s => ?_)
  rw [norm_mul, norm_of_nonneg (exp_pos _).le, Pi.add_apply, ← add_mul]
  refine mul_le_mul_of_nonneg_right ?_ (exp_pos _).le
  have h1 := norm_inner_le_norm (𝕜 := ℝ) s w
  nlinarith [sq_nonneg (‖s‖ - ‖w‖), sq_nonneg ‖s‖, sq_nonneg ‖w‖]

end AimProofs
