/- Copyright (C) 2026 Eric Brown -/
import AimProofs.IntegralsBoys
import AimProofs.IntegralsGaussian
import Mathlib.Analysis.SpecialFunctions.Gaussian.FourierTransform
import Mathlib.MeasureTheory.Function.Jacobian
import Mathlib.MeasureTheory.Measure.Haar.InnerProductSpace
import Mathlib.MeasureTheory.Measure.Prod

/-! Coulomb integrals over spherical Gaussians reduced to the Boys function. -/

namespace AimProofs.Integrals

open Real MeasureTheory Set
open scoped ENNReal

/-- Three-dimensional space. -/
abbrev R3 := EuclideanSpace ℝ (Fin 3)

/-- `1/r` as an integral of Gaussians. -/
theorem inv_eq_integral_gauss {r : ℝ} (hr : 0 < r) :
    ∫ u in Ioi (0 : ℝ), 2 / √π * exp (-(r ^ 2) * u ^ 2) = r⁻¹ := by
  rw [integral_const_mul, integral_gaussian_Ioi, sqrt_div pi_pos.le, sqrt_sq hr.le]
  have := (sqrt_pos.2 pi_pos).ne'
  field_simp

lemma lintegral_inv_dist {x y : R3} (h : x ≠ y) :
    ∫⁻ u in Ioi (0 : ℝ), ENNReal.ofReal (2 / √π * exp (-u ^ 2 * ‖x - y‖ ^ 2))
      = ENNReal.ofReal ‖x - y‖⁻¹ := by
  have hr : 0 < ‖x - y‖ := norm_pos_iff.2 (sub_ne_zero.2 h)
  have e : ∀ u : ℝ, 2 / √π * exp (-u ^ 2 * ‖x - y‖ ^ 2) = 2 / √π * exp (-(‖x - y‖ ^ 2) * u ^ 2) := by
    intro u; ring_nf
  simp_rw [e]
  rw [← ofReal_integral_eq_lintegral_ofReal, inv_eq_integral_gauss hr]
  · exact ((integrable_exp_neg_mul_sq (pow_pos hr 2)).const_mul _).integrableOn
  · exact Filter.Eventually.of_forall fun u => by positivity

lemma integrable_gauss_norm {b : ℝ} (hb : 0 < b) (P : R3) :
    Integrable fun r : R3 => exp (-b * ‖r - P‖ ^ 2) := by
  have h : Integrable fun r : R3 => exp (-b * ‖r‖ ^ 2) := by
    refine Integrable.of_integral_ne_zero ?_
    rw [GaussianFourier.integral_rexp_neg_mul_sq_norm hb]
    positivity
  exact h.comp_sub_right P

lemma lintegral_gauss_norm {b : ℝ} (hb : 0 < b) (P : R3) :
    ∫⁻ r : R3, ENNReal.ofReal (exp (-b * ‖r - P‖ ^ 2)) = ENNReal.ofReal ((π / b) ^ ((3 : ℝ) / 2)) := by
  rw [← ofReal_integral_eq_lintegral_ofReal (integrable_gauss_norm hb P)
    (Filter.Eventually.of_forall fun _ => (exp_pos _).le),
    integral_sub_right_eq_self (fun r : R3 => exp (-b * ‖r‖ ^ 2)) P,
    GaussianFourier.integral_rexp_neg_mul_sq_norm hb]
  simp

/-- The integral of a product of two spherical Gaussians. -/
lemma lintegral_gauss_gauss {α β : ℝ} (hα : 0 < α) (hβ : 0 ≤ β) (A B : R3) :
    ∫⁻ r : R3, ENNReal.ofReal (exp (-α * ‖r - A‖ ^ 2) * exp (-β * ‖r - B‖ ^ 2))
      = ENNReal.ofReal ((π / (α + β)) ^ ((3 : ℝ) / 2) * exp (-(α * β / (α + β)) * ‖A - B‖ ^ 2)) := by
  have h : 0 < α + β := by linarith
  simp_rw [gaussian_product h.ne', ENNReal.ofReal_mul (exp_pos _).le]
  rw [lintegral_const_mul _ (by fun_prop), lintegral_gauss_norm h, mul_comm,
    ENNReal.ofReal_mul (by positivity)]

/-- The substitution `s = c u / √(a + b u²)` in `∫ exp(-T s²) ds`. -/
lemma lintegral_subst {a b c T : ℝ} (ha : 0 < a) (hb : 0 ≤ b) (hc : 0 < c) (S : Set ℝ) (hS : MeasurableSet S)
    (hpos : S ⊆ Ioi 0) (himg : (fun u => c * u / √(a + b * u ^ 2)) '' S = Ioo 0 1) :
    ∫⁻ u in S, ENNReal.ofReal (c * a / ((a + b * u ^ 2) * √(a + b * u ^ 2))
        * exp (-T * (c * u / √(a + b * u ^ 2)) ^ 2))
      = ENNReal.ofReal (boys 0 T) := by
  have hd : ∀ u : ℝ, HasDerivAt (fun u => c * u / √(a + b * u ^ 2))
      (c * a / ((a + b * u ^ 2) * √(a + b * u ^ 2))) u := by
    intro u
    have hq : 0 < a + b * u ^ 2 := by positivity
    have hs := sqrt_pos.2 hq
    have h := ((hasDerivAt_id u).const_mul c).div
      ((((hasDerivAt_pow 2 u).const_mul b).const_add a).sqrt hq.ne') hs.ne'
    refine h.congr_deriv ?_
    have e := sq_sqrt hq.le
    simp only [id]
    field_simp
    rw [e]
    push_cast
    ring
  have hinj : InjOn (fun u => c * u / √(a + b * u ^ 2)) S := by
    refine (StrictMono.injective (strictMono_of_deriv_pos fun u => ?_)).injOn
    rw [(hd u).deriv]
    have hq : 0 < a + b * u ^ 2 := by positivity
    have hs := sqrt_pos.2 hq
    positivity
  have key := lintegral_image_eq_lintegral_abs_deriv_mul hS (fun u _ => (hd u).hasDerivWithinAt) hinj
    (fun s => ENNReal.ofReal (exp (-T * s ^ 2)))
  rw [himg] at key
  have lhs : ∫⁻ s in Ioo (0 : ℝ) 1, ENNReal.ofReal (exp (-T * s ^ 2)) = ENNReal.ofReal (boys 0 T) := by
    rw [boys, intervalIntegral.integral_of_le zero_le_one, integral_Ioc_eq_integral_Ioo,
      ofReal_integral_eq_lintegral_ofReal]
    · simp
    · have : IntegrableOn (fun t : ℝ => t ^ (2 * 0) * exp (-T * t ^ 2)) (Icc 0 1) :=
        (by fun_prop : Continuous fun t : ℝ => t ^ (2 * 0) * exp (-T * t ^ 2)).integrableOn_Icc
      exact this.mono_set Ioo_subset_Icc_self
    · exact Filter.Eventually.of_forall fun t => by
          simp only [mul_zero, pow_zero, one_mul, Pi.zero_apply]
          exact (exp_pos _).le
  rw [← lhs, key]
  refine setLIntegral_congr_fun hS fun u _ => ?_
  have hq : 0 < a + b * u ^ 2 := by positivity
  have hs := sqrt_pos.2 hq
  have hj : 0 ≤ c * a / ((a + b * u ^ 2) * √(a + b * u ^ 2)) := by positivity
  simp only [abs_of_nonneg hj, ENNReal.ofReal_mul hj]

lemma image_subst_Ioi {p : ℝ} (hp : 0 < p) :
    (fun u => 1 * u / √(p + 1 * u ^ 2)) '' Ioi 0 = Ioo 0 1 := by
  ext s
  simp only [one_mul, mem_image, mem_Ioi, mem_Ioo]
  constructor
  · rintro ⟨u, hu, rfl⟩
    have hq : 0 < p + u ^ 2 := by positivity
    refine ⟨div_pos hu (sqrt_pos.2 hq), ?_⟩
    rw [div_lt_one (sqrt_pos.2 hq), lt_sqrt hu.le]
    linarith
  · rintro ⟨h0, h1⟩
    have h2 : 0 < 1 - s ^ 2 := by nlinarith
    have hp' := sqrt_pos.2 hp
    have h2' := sqrt_pos.2 h2
    refine ⟨√p * s / √(1 - s ^ 2), by positivity, ?_⟩
    have e : p + (√p * s / √(1 - s ^ 2)) ^ 2 = p / (1 - s ^ 2) := by
      rw [div_pow, mul_pow, sq_sqrt hp.le, sq_sqrt h2.le]
      field_simp
      ring
    rw [e, sqrt_div hp.le]
    field_simp

lemma image_subst_Ioo {p q : ℝ} (hp : 0 < p) (hq : 0 < q) :
    (fun t => √(p + q) * t / √(q + p * t ^ 2)) '' Ioo 0 1 = Ioo 0 1 := by
  have hpq : 0 < p + q := by linarith
  have c := sqrt_pos.2 hpq
  ext s
  simp only [mem_image, mem_Ioo]
  constructor
  · rintro ⟨t, ⟨h0, h1⟩, rfl⟩
    have h : 0 < q + p * t ^ 2 := by positivity
    have h' := sqrt_pos.2 h
    refine ⟨by positivity, ?_⟩
    rw [div_lt_one h', lt_sqrt (by positivity), mul_pow, sq_sqrt hpq.le]
    have : t ^ 2 < 1 := by nlinarith
    nlinarith
  · rintro ⟨h0, h1⟩
    have hs : s ^ 2 < 1 := by nlinarith
    have h2 : 0 < p + q - p * s ^ 2 := by nlinarith
    have h2' := sqrt_pos.2 h2
    have q' := sqrt_pos.2 hq
    refine ⟨√q * s / √(p + q - p * s ^ 2), ⟨by positivity, ?_⟩, ?_⟩
    · rw [div_lt_one h2', lt_sqrt (by positivity), mul_pow, sq_sqrt hq.le]
      nlinarith
    · have e : q + p * (√q * s / √(p + q - p * s ^ 2)) ^ 2 = q * (p + q) / (p + q - p * s ^ 2) := by
        rw [div_pow, mul_pow, sq_sqrt hq.le, sq_sqrt h2.le]
        field_simp
        ring
      rw [e, sqrt_div (by positivity), sqrt_mul hq.le]
      field_simp

lemma rpow_three_halves {x : ℝ} (hx : 0 < x) : x ^ ((3 : ℝ) / 2) = x * √x := by
  rw [show (3 : ℝ) / 2 = 1 + 1 / 2 by norm_num, rpow_add hx, rpow_one, sqrt_eq_rpow]

/-- Potential of a spherical Gaussian charge, as a non-negative integral. -/
theorem lintegral_gauss_coulomb {p : ℝ} (hp : 0 < p) (P C : R3) :
    ∫⁻ r : R3, ENNReal.ofReal (exp (-p * ‖r - P‖ ^ 2)) * ENNReal.ofReal ‖r - C‖⁻¹
      = ENNReal.ofReal (2 * π / p * boys 0 (p * ‖P - C‖ ^ 2)) := by
  have step1 : ∫⁻ r : R3, ENNReal.ofReal (exp (-p * ‖r - P‖ ^ 2)) * ENNReal.ofReal ‖r - C‖⁻¹
      = ∫⁻ r : R3, ∫⁻ u in Ioi (0 : ℝ), ENNReal.ofReal (2 / √π)
          * ENNReal.ofReal (exp (-p * ‖r - P‖ ^ 2) * exp (-u ^ 2 * ‖r - C‖ ^ 2)) := by
    refine lintegral_congr_ae ?_
    filter_upwards [Measure.ae_ne volume C] with r hr
    rw [← lintegral_inv_dist hr, ← lintegral_const_mul _ (by fun_prop)]
    refine lintegral_congr fun u => ?_
    rw [← ENNReal.ofReal_mul (exp_pos _).le, ← ENNReal.ofReal_mul (by positivity)]
    congr 1
    ring
  have step2 : ∀ u ∈ Ioi (0 : ℝ), ∫⁻ r : R3, ENNReal.ofReal (2 / √π)
        * ENNReal.ofReal (exp (-p * ‖r - P‖ ^ 2) * exp (-u ^ 2 * ‖r - C‖ ^ 2))
      = ENNReal.ofReal (2 * π / p) * ENNReal.ofReal (1 * p / ((p + 1 * u ^ 2) * √(p + 1 * u ^ 2))
          * exp (-(p * ‖P - C‖ ^ 2) * (1 * u / √(p + 1 * u ^ 2)) ^ 2)) := by
    intro u _
    have hq : 0 < p + u ^ 2 := by positivity
    rw [lintegral_const_mul _ (by fun_prop), lintegral_gauss_gauss hp (sq_nonneg u),
      ← ENNReal.ofReal_mul (by positivity), ← ENNReal.ofReal_mul (by positivity)]
    congr 1
    simp only [one_mul]
    rw [rpow_three_halves (div_pos pi_pos hq), sqrt_div pi_pos.le, div_pow, sq_sqrt hq.le]
    have h1 := (sqrt_pos.2 hq).ne'
    have h2 := (sqrt_pos.2 pi_pos).ne'
    rw [show -(p * u ^ 2 / (p + u ^ 2)) * ‖P - C‖ ^ 2 = -(p * ‖P - C‖ ^ 2) * (u ^ 2 / (p + u ^ 2)) by ring]
    field_simp
  rw [step1, lintegral_lintegral_swap (by fun_prop), setLIntegral_congr_fun measurableSet_Ioi step2,
    lintegral_const_mul _ (by fun_prop),
    lintegral_subst hp zero_le_one one_pos (Ioi 0) measurableSet_Ioi subset_rfl (image_subst_Ioi hp),
    ← ENNReal.ofReal_mul (by positivity)]

/-- `∫ exp(-p |r-P|²) / |r-C| d³r = (2π/p) F_0(p |P-C|²)`. -/
theorem nuclear_attraction_s {p : ℝ} (hp : 0 < p) (P C : R3) :
    ∫ r : R3, exp (-p * ‖r - P‖ ^ 2) * ‖r - C‖⁻¹ = 2 * π / p * boys 0 (p * ‖P - C‖ ^ 2) := by
  rw [integral_eq_lintegral_of_nonneg_ae (Filter.Eventually.of_forall fun r => by positivity)
    (by fun_prop : Measurable fun r : R3 => exp (-p * ‖r - P‖ ^ 2) * ‖r - C‖⁻¹).aestronglyMeasurable]
  simp_rw [ENNReal.ofReal_mul (exp_pos _).le]
  rw [lintegral_gauss_coulomb hp, ENNReal.toReal_ofReal]
  exact mul_nonneg (by positivity) (boys_nonneg _ _)

/-- Interaction of two spherical Gaussian charges, as a non-negative integral over pairs of points. -/
theorem lintegral_gauss_gauss_coulomb {p q : ℝ} (hp : 0 < p) (hq : 0 < q) (P Q : R3) :
    ∫⁻ z : R3 × R3, ENNReal.ofReal (exp (-p * ‖z.1 - P‖ ^ 2)) * ENNReal.ofReal (exp (-q * ‖z.2 - Q‖ ^ 2))
        * ENNReal.ofReal ‖z.1 - z.2‖⁻¹
      = ENNReal.ofReal (2 * π ^ 2 * √π / (p * q * √(p + q))
          * boys 0 (p * q / (p + q) * ‖P - Q‖ ^ 2)) := by
  have hpq : 0 < p + q := by linarith
  have step1 : ∫⁻ z : R3 × R3, ENNReal.ofReal (exp (-p * ‖z.1 - P‖ ^ 2))
        * ENNReal.ofReal (exp (-q * ‖z.2 - Q‖ ^ 2)) * ENNReal.ofReal ‖z.1 - z.2‖⁻¹
      = ∫⁻ y : R3, ENNReal.ofReal (2 * π / p) * ∫⁻ t in Ioo (0 : ℝ) 1,
          ENNReal.ofReal (exp (-q * ‖y - Q‖ ^ 2) * exp (-(p * t ^ 2) * ‖y - P‖ ^ 2)) := by
    rw [Measure.volume_eq_prod, lintegral_prod_symm _ (by fun_prop)]
    refine lintegral_congr fun y => ?_
    have e : ∀ x : R3, ENNReal.ofReal (exp (-p * ‖x - P‖ ^ 2)) * ENNReal.ofReal (exp (-q * ‖y - Q‖ ^ 2))
          * ENNReal.ofReal ‖x - y‖⁻¹
        = ENNReal.ofReal (exp (-q * ‖y - Q‖ ^ 2))
          * (ENNReal.ofReal (exp (-p * ‖x - P‖ ^ 2)) * ENNReal.ofReal ‖x - y‖⁻¹) := fun x => by ring
    simp_rw [e]
    rw [lintegral_const_mul _ (by fun_prop), lintegral_gauss_coulomb hp, ENNReal.ofReal_mul (by positivity),
      mul_left_comm]
    congr 1
    have b : ENNReal.ofReal (boys 0 (p * ‖P - y‖ ^ 2))
        = ∫⁻ t in Ioo (0 : ℝ) 1, ENNReal.ofReal (exp (-(p * t ^ 2) * ‖y - P‖ ^ 2)) := by
      rw [boys, intervalIntegral.integral_of_le zero_le_one, integral_Ioc_eq_integral_Ioo,
        ofReal_integral_eq_lintegral_ofReal]
      · refine lintegral_congr fun t => ?_
        rw [norm_sub_rev]
        simp only [mul_zero, pow_zero, one_mul]
        ring_nf
      · exact ((by fun_prop : Continuous fun t : ℝ => t ^ (2 * 0) * exp (-(p * ‖P - y‖ ^ 2) * t ^ 2)
          ).integrableOn_Icc (a := 0) (b := 1)).mono_set Ioo_subset_Icc_self
      · exact Filter.Eventually.of_forall fun t => by
          simp only [mul_zero, pow_zero, one_mul, Pi.zero_apply]
          exact (exp_pos _).le
    rw [b, ← lintegral_const_mul _ (by fun_prop)]
    exact lintegral_congr fun t => (ENNReal.ofReal_mul (exp_pos _).le).symm
  have step2 : ∀ t ∈ Ioo (0 : ℝ) 1, ∫⁻ y : R3,
        ENNReal.ofReal (exp (-q * ‖y - Q‖ ^ 2) * exp (-(p * t ^ 2) * ‖y - P‖ ^ 2))
      = ENNReal.ofReal (π * √π / (q * √(p + q)))
        * ENNReal.ofReal (√(p + q) * q / ((q + p * t ^ 2) * √(q + p * t ^ 2))
          * exp (-(p * q / (p + q) * ‖P - Q‖ ^ 2) * (√(p + q) * t / √(q + p * t ^ 2)) ^ 2)) := by
    intro t _
    have h : 0 < q + p * t ^ 2 := by positivity
    rw [lintegral_gauss_gauss hq (by positivity : 0 ≤ p * t ^ 2), ← ENNReal.ofReal_mul (by positivity)]
    congr 1
    rw [rpow_three_halves (div_pos pi_pos h), sqrt_div pi_pos.le, div_pow, mul_pow, sq_sqrt h.le,
      sq_sqrt hpq.le, norm_sub_rev P Q]
    have h1 := (sqrt_pos.2 h).ne'
    have h2 := (sqrt_pos.2 hpq).ne'
    rw [show -(q * (p * t ^ 2) / (q + p * t ^ 2)) * ‖Q - P‖ ^ 2
        = -(p * q / (p + q) * ‖Q - P‖ ^ 2) * ((p + q) * t ^ 2 / (q + p * t ^ 2)) by field_simp]
    field_simp
  rw [step1, lintegral_const_mul' _ _ ENNReal.ofReal_ne_top,
    lintegral_lintegral_swap (by fun_prop), setLIntegral_congr_fun measurableSet_Ioo step2,
    lintegral_const_mul _ (by fun_prop),
    lintegral_subst hq hp.le (sqrt_pos.2 hpq) (Ioo 0 1) measurableSet_Ioo Ioo_subset_Ioi_self
      (image_subst_Ioo hp hq),
    ← ENNReal.ofReal_mul (by positivity), ← ENNReal.ofReal_mul (by positivity)]
  congr 1
  have h2 := (sqrt_pos.2 hpq).ne'
  field_simp

/-- The two-electron integral over four s-type primitives, after the product theorem has combined each pair. -/
theorem eri_ssss {p q : ℝ} (hp : 0 < p) (hq : 0 < q) (P Q : R3) :
    ∫ z : R3 × R3, exp (-p * ‖z.1 - P‖ ^ 2) * exp (-q * ‖z.2 - Q‖ ^ 2) * ‖z.1 - z.2‖⁻¹
      = 2 * π ^ 2 * √π / (p * q * √(p + q)) * boys 0 (p * q / (p + q) * ‖P - Q‖ ^ 2) := by
  rw [integral_eq_lintegral_of_nonneg_ae (Filter.Eventually.of_forall fun z => by positivity)
    (by fun_prop : Measurable fun z : R3 × R3 =>
      exp (-p * ‖z.1 - P‖ ^ 2) * exp (-q * ‖z.2 - Q‖ ^ 2) * ‖z.1 - z.2‖⁻¹).aestronglyMeasurable]
  have e : ∀ z : R3 × R3, ENNReal.ofReal (exp (-p * ‖z.1 - P‖ ^ 2) * exp (-q * ‖z.2 - Q‖ ^ 2) * ‖z.1 - z.2‖⁻¹)
      = ENNReal.ofReal (exp (-p * ‖z.1 - P‖ ^ 2)) * ENNReal.ofReal (exp (-q * ‖z.2 - Q‖ ^ 2))
        * ENNReal.ofReal ‖z.1 - z.2‖⁻¹ := fun z => by
    rw [ENNReal.ofReal_mul (by positivity), ENNReal.ofReal_mul (exp_pos _).le]
  simp_rw [e]
  rw [lintegral_gauss_gauss_coulomb hp hq, ENNReal.toReal_ofReal]
  exact mul_nonneg (by positivity) (boys_nonneg _ _)

end AimProofs.Integrals
