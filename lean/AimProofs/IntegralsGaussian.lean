/- Copyright (C) 2026 Eric Brown -/
import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Analysis.SpecialFunctions.Gaussian.GaussianIntegral
import Mathlib.MeasureTheory.Integral.IntegralEqImproper
import Mathlib.MeasureTheory.Integral.Pi
import Mathlib.Data.Nat.Factorial.DoubleFactorial
import Mathlib.Algebra.Polynomial.Derivative
import Mathlib.Analysis.Calculus.Deriv.Polynomial

/-! Gaussian product theorem, integrals of a polynomial times a Gaussian, moments and normalisation. -/

namespace AimProofs.Integrals

open Real MeasureTheory Polynomial
open scoped Nat RealInnerProductSpace

/-- The Gaussian product theorem in any real inner product space. -/
theorem gaussian_product {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]
    {α β : ℝ} (h : α + β ≠ 0) (A B r : V) :
    exp (-α * ‖r - A‖ ^ 2) * exp (-β * ‖r - B‖ ^ 2)
      = exp (-(α * β / (α + β)) * ‖A - B‖ ^ 2)
        * exp (-(α + β) * ‖r - (α + β)⁻¹ • (α • A + β • B)‖ ^ 2) := by
  rw [← exp_add, ← exp_add]
  congr 1
  have e : r - (α + β)⁻¹ • (α • A + β • B)
      = (α + β)⁻¹ • (α • (r - A) + β • (r - B)) := by
    rw [eq_inv_smul_iff₀ h, smul_sub, smul_inv_smul₀ h]
    module
  have e2 : A - B = (r - B) - (r - A) := by abel
  rw [e, e2]
  generalize r - A = a
  generalize r - B = b
  rw [norm_smul, mul_pow, Real.norm_eq_abs, sq_abs, norm_add_sq_real, norm_sub_sq_real,
    norm_smul, norm_smul, mul_pow, mul_pow, Real.norm_eq_abs, Real.norm_eq_abs, sq_abs, sq_abs,
    real_inner_smul_left, real_inner_smul_right, real_inner_comm a b]
  field_simp
  ring

/-- The one-dimensional form with the quantities as the integral code forms them. -/
theorem gaussian_product_1d {α β : ℝ} (h : α + β ≠ 0) (A B x : ℝ) :
    exp (-α * (x - A) ^ 2) * exp (-β * (x - B) ^ 2)
      = exp (-(α * β / (α + β)) * (A - B) ^ 2)
        * exp (-(α + β) * (x - (α * A + β * B) / (α + β)) ^ 2) := by
  have := gaussian_product (V := ℝ) h A B x
  simpa [Real.norm_eq_abs, sq_abs, div_eq_inv_mul] using this

/-- A polynomial times a Gaussian is integrable. -/
theorem integrable_poly_gauss {p : ℝ} (hp : 0 < p) (q : ℝ[X]) :
    Integrable fun y : ℝ => aeval y q * exp (-p * y ^ 2) := by
  simp only [coe_aeval_eq_eval]
  induction q using Polynomial.induction_on' with
  | add a b ha hb =>
    simp only [eval_add, add_mul]
    exact ha.add hb
  | monomial n a =>
    have h := integrable_rpow_mul_exp_neg_mul_sq hp (s := n)
      (lt_of_lt_of_le (by norm_num) (Nat.cast_nonneg n))
    simp only [rpow_natCast] at h
    simpa [mul_assoc] using h.const_mul a

lemma hasDerivAt_poly_gauss (p : ℝ) (q : ℝ[X]) (y : ℝ) :
    HasDerivAt (fun y => aeval y q * exp (-p * y ^ 2))
      (aeval y (derivative q - C (2 * p) * X * q) * exp (-p * y ^ 2)) y := by
  simp only [coe_aeval_eq_eval]
  have h := (q.hasDerivAt y).mul (((hasDerivAt_pow 2 y).const_mul (-p)).exp)
  refine h.congr_deriv ?_
  simp only [eval_sub, eval_mul, eval_C, eval_X]
  push_cast
  ring

/-- The integral of the derivative of a polynomial times a Gaussian vanishes. -/
theorem integral_deriv_poly_gauss {p : ℝ} (hp : 0 < p) (q : ℝ[X]) :
    ∫ y : ℝ, aeval y (derivative q - C (2 * p) * X * q) * exp (-p * y ^ 2) = 0 :=
  integral_eq_zero_of_hasDerivAt_of_integrable (hasDerivAt_poly_gauss p q)
    (integrable_poly_gauss hp _) (integrable_poly_gauss hp q)

/-- The `n`-th moment of `exp(-a x²)`. -/
noncomputable def moment (a : ℝ) (n : ℕ) : ℝ := ∫ x : ℝ, x ^ n * exp (-a * x ^ 2)

lemma integrable_moment {a : ℝ} (ha : 0 < a) (n : ℕ) :
    Integrable fun x : ℝ => x ^ n * exp (-a * x ^ 2) := by
  simpa using integrable_poly_gauss ha (X ^ n)

theorem moment_zero (a : ℝ) : moment a 0 = √(π / a) := by
  simpa [moment] using integral_gaussian a

theorem moment_one {a : ℝ} (ha : 0 < a) : moment a 1 = 0 := by
  have h := integral_deriv_poly_gauss ha 1
  have e : ∀ y : ℝ, aeval y (derivative (1 : ℝ[X]) - C (2 * a) * X * 1) * exp (-a * y ^ 2)
      = -(2 * a) * (y ^ 1 * exp (-a * y ^ 2)) := by
    intro y
    simp only [coe_aeval_eq_eval]
    simp
    ring
  simp_rw [e] at h
  rw [integral_const_mul] at h
  exact (mul_eq_zero.1 h).resolve_left (neg_ne_zero.2 (by positivity))

theorem moment_add_two {a : ℝ} (ha : 0 < a) (n : ℕ) :
    moment a (n + 2) = (n + 1) / (2 * a) * moment a n := by
  have h := integral_deriv_poly_gauss ha (X ^ (n + 1))
  have e : ∀ y : ℝ, aeval y (derivative (X ^ (n + 1) : ℝ[X]) - C (2 * a) * X * X ^ (n + 1))
        * exp (-a * y ^ 2)
      = (n + 1) * (y ^ n * exp (-a * y ^ 2)) - 2 * a * (y ^ (n + 2) * exp (-a * y ^ 2)) := by
    intro y
    simp only [coe_aeval_eq_eval]
    rw [derivative_X_pow]
    simp
    ring
  simp_rw [e] at h
  rw [integral_sub ((integrable_moment ha n).const_mul _) ((integrable_moment ha (n + 2)).const_mul _),
    integral_const_mul, integral_const_mul, ← moment, ← moment, sub_eq_zero] at h
  rw [div_mul_eq_mul_div, eq_div_iff (by positivity)]
  linarith

theorem moment_odd {a : ℝ} (ha : 0 < a) (n : ℕ) : moment a (2 * n + 1) = 0 := by
  induction n with
  | zero => exact moment_one ha
  | succ n ih =>
    rw [show 2 * (n + 1) + 1 = 2 * n + 1 + 2 by ring, moment_add_two ha, ih, mul_zero]

theorem moment_even {a : ℝ} (ha : 0 < a) (n : ℕ) :
    moment a (2 * n) = ((2 * n - 1)‼ : ℝ) / (2 * a) ^ n * √(π / a) := by
  induction n with
  | zero => simp [moment_zero]
  | succ n ih =>
    have e : ((2 * (n + 1) - 1)‼ : ℝ) = (2 * n + 1) * ((2 * n - 1)‼ : ℝ) := by
      cases n with
      | zero => simp
      | succ m =>
        rw [show 2 * (m + 1 + 1) - 1 = (2 * m + 1) + 2 by omega,
          show 2 * (m + 1) - 1 = 2 * m + 1 by omega, Nat.doubleFactorial_add_two]
        push_cast
        ring
    rw [show 2 * (n + 1) = 2 * n + 2 by ring, moment_add_two ha, ih,
      show 2 * n + 2 = 2 * (n + 1) by ring, e, pow_succ]
    push_cast
    field_simp

/-- Integral of a monomial times an isotropic Gaussian in three dimensions: it factorises. -/
theorem integral_monomial_gauss_3d (a : ℝ) (n : Fin 3 → ℕ) :
    ∫ v : Fin 3 → ℝ, ∏ i, (v i) ^ (n i) * exp (-a * (v i) ^ 2) = ∏ i, moment a (n i) :=
  integral_fintype_prod_volume_eq_prod (fun i (x : ℝ) => x ^ (n i) * exp (-a * x ^ 2))

/-- The normalisation constant of the primitive Cartesian Gaussian `x^lx y^ly z^lz exp(-α r²)`. -/
noncomputable def cartNorm (α : ℝ) (l : Fin 3 → ℕ) : ℝ :=
  (2 * α / π) ^ ((3 : ℝ) / 4) * √((4 * α) ^ (∑ i, l i) / ∏ i, ((2 * l i - 1)‼ : ℝ))

/-- The code's two factors, a shell radial constant with `(2L-1)!!` of the total `L` and a per-component constant,
multiply to `cartNorm`. -/
theorem cartNorm_code {α : ℝ} (hα : 0 < α) (l : Fin 3 → ℕ) {dfL : ℝ} (hdf : 0 < dfL) :
    (2 * α / π) ^ ((3 : ℝ) / 4) * √((4 * α) ^ (∑ i, l i) / dfL)
        * √(dfL / ∏ i, ((2 * l i - 1)‼ : ℝ)) = cartNorm α l := by
  have h4 : 0 ≤ (4 * α) ^ (∑ i, l i) / dfL := by positivity
  rw [cartNorm, mul_assoc, ← sqrt_mul h4]
  congr 2
  field_simp

lemma prod_df_pos (l : Fin 3 → ℕ) : 0 < ∏ i, ((2 * l i - 1)‼ : ℝ) :=
  Finset.prod_pos fun i _ => by exact_mod_cast Nat.doubleFactorial_pos _

lemma rpow_three_quarters_sq {α : ℝ} (hα : 0 < α) :
    ((2 * α / π) ^ ((3 : ℝ) / 4)) ^ 2 * √(π / (2 * α)) ^ 3 = 1 := by
  have h : 0 < 2 * α / π := by positivity
  rw [show π / (2 * α) = (2 * α / π)⁻¹ by rw [inv_div], sqrt_eq_rpow, inv_rpow h.le, inv_pow,
    ← rpow_natCast ((2 * α / π) ^ ((3 : ℝ) / 4)), ← rpow_natCast ((2 * α / π) ^ ((1 : ℝ) / 2)),
    ← rpow_mul h.le, ← rpow_mul h.le]
  norm_num
  exact mul_inv_cancel₀ (rpow_pos_of_pos h _).ne'

/-- The primitive Cartesian Gaussian with constant `cartNorm` has unit self-overlap. -/
theorem cartesian_gaussian_normalised {α : ℝ} (hα : 0 < α) (l : Fin 3 → ℕ) :
    ∫ v : Fin 3 → ℝ, (cartNorm α l * ∏ i, (v i) ^ (l i) * exp (-α * (v i) ^ 2)) ^ 2 = 1 := by
  have e : ∀ v : Fin 3 → ℝ, (cartNorm α l * ∏ i, (v i) ^ (l i) * exp (-α * (v i) ^ 2)) ^ 2
      = cartNorm α l ^ 2 * ∏ i, (v i) ^ (2 * l i) * exp (-(2 * α) * (v i) ^ 2) := by
    intro v
    rw [mul_pow, ← Finset.prod_pow]
    congr 1
    refine Finset.prod_congr rfl fun i _ => ?_
    rw [mul_pow, ← pow_mul, mul_comm (l i) 2, sq (exp _), ← exp_add]
    ring_nf
  simp_rw [e]
  rw [integral_const_mul, integral_monomial_gauss_3d]
  have h2 : (0 : ℝ) < 2 * α := by positivity
  simp_rw [moment_even h2]
  rw [Finset.prod_mul_distrib, Finset.prod_div_distrib, Finset.prod_pow_eq_pow_sum,
    Finset.prod_const, Finset.card_univ, Fintype.card_fin, show 2 * (2 * α) = 4 * α by ring]
  have hP := prod_df_pos l
  rw [cartNorm, mul_pow, sq_sqrt (by positivity)]
  have h4 : (4 * α) ^ (∑ i, l i) ≠ 0 := by positivity
  have := rpow_three_quarters_sq hα
  field_simp
  linear_combination this

/-- Overlap of two centred monomial Gaussians of exponent `α` with the shell constant `(2α/π)^{3/4} √((4α)^L/D)`:
when the total degrees are both `L` it is the double-factorial sum used to normalise solid harmonics. -/
theorem shell_primitive_overlap {α D : ℝ} (hα : 0 < α) (hD : 0 < D) {L : ℕ} (a b : Fin 3 → ℕ)
    (ha : ∑ i, a i = L) (hb : ∑ i, b i = L) (s : Fin 3 → ℕ) (hs : ∀ i, a i + b i = 2 * s i) :
    ((2 * α / π) ^ ((3 : ℝ) / 4) * √((4 * α) ^ L / D)) ^ 2
        * ∫ v : Fin 3 → ℝ, ∏ i, (v i) ^ (a i + b i) * exp (-(2 * α) * (v i) ^ 2)
      = (∏ i, ((2 * s i - 1)‼ : ℝ)) / D := by
  have h2 : (0 : ℝ) < 2 * α := by positivity
  have hsum : ∑ i, s i = L := by
    have : ∑ i, (a i + b i) = ∑ i, 2 * s i := Finset.sum_congr rfl fun i _ => hs i
    rw [Finset.sum_add_distrib, ← Finset.mul_sum, ha, hb] at this
    omega
  rw [integral_monomial_gauss_3d]
  simp_rw [hs, moment_even h2]
  rw [Finset.prod_mul_distrib, Finset.prod_div_distrib, Finset.prod_pow_eq_pow_sum,
    Finset.prod_const, Finset.card_univ, Fintype.card_fin, show 2 * (2 * α) = 4 * α by ring,
    hsum, mul_pow, sq_sqrt (by positivity)]
  have h4 : (4 * α) ^ L ≠ 0 := by positivity
  have := rpow_three_quarters_sq hα
  field_simp
  linear_combination this

/-- A product with an odd total power in some direction integrates to zero. -/
theorem integral_monomial_gauss_3d_odd {a : ℝ} (ha : 0 < a) (n : Fin 3 → ℕ) {i : Fin 3} (hi : Odd (n i)) :
    ∫ v : Fin 3 → ℝ, ∏ i, (v i) ^ (n i) * exp (-a * (v i) ^ 2) = 0 := by
  rw [integral_monomial_gauss_3d]
  refine Finset.prod_eq_zero (Finset.mem_univ i) ?_
  obtain ⟨k, hk⟩ := hi
  rw [hk, moment_odd ha]

end AimProofs.Integrals
