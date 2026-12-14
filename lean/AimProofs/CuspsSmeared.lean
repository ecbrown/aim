/- Copyright (C) 2026 Eric Brown -/
/-
Two potentials that meet the hypotheses of `Regularity`: the Gaussian nucleus in three dimensions, whose inverse
transform is the potential of `Nucleus`; and, in one dimension, a potential with an explicit nonzero state,
so that the hypotheses have a nontrivial solution.

The one-dimensional example is a mathematical potential, not a nucleus. No eigenstate of the Gaussian nucleus is
constructed.

Register entries: C4, C5, C6, F1, F3.
-/
import AimProofs.CuspsRegularity

open Complex MeasureTheory Filter Set Real
open scoped Topology
open AimProofs.Core

namespace AimProofs.Cusps

/-! ### The Gaussian nucleus -/

/-- The Fourier transform of the potential energy of a Gaussian nucleus of charge `Z` and exponent `a²`:
`-Z exp(-π²|ξ|²/a²) / (π |ξ|²)`. -/
noncomputable def nucleusHat (Z a : ℝ) (ξ : Pt 2) : ℂ :=
  ((-(Z / π) * (Real.exp (-(π ^ 2 / a ^ 2) * freq2 ξ) / freq2 ξ) : ℝ) : ℂ)

theorem freq2_nonneg {n : ℕ} (ξ : Pt n) : 0 ≤ freq2 ξ := Finset.sum_nonneg fun _ _ => sq_nonneg _

theorem freq2_pos {n : ℕ} {ξ : Pt n} (h : ξ ≠ 0) : 0 < freq2 ξ :=
  lt_of_lt_of_le (pow_pos (norm_pos_iff.2 h) 2) (sq_norm_le_freq2 ξ)

theorem measurable_freq2 {n : ℕ} : Measurable (freq2 : Pt n → ℝ) := by
  unfold freq2
  fun_prop

theorem integrable_exp_freq2 {c : ℝ} (hc : 0 < c) : Integrable (fun ξ : Pt 2 => Real.exp (-c * freq2 ξ)) := by
  have e : (fun ξ : Pt 2 => Real.exp (-c * freq2 ξ)) = fun ξ => ∏ k, Real.exp (-c * ξ k ^ 2) := by
    funext ξ
    rw [freq2, Finset.mul_sum, Real.exp_sum]
  rw [e]
  exact Integrable.fintype_prod (f := fun _ t => Real.exp (-c * t ^ 2)) fun _ => integrable_exp_neg_mul_sq hc

theorem pow_mul_exp_le {c : ℝ} (hc : 0 < c) (k : ℕ) {t : ℝ} (ht : 0 ≤ t) :
    t ^ k * Real.exp (-c * t ^ 2) ≤ k.factorial * Real.exp (1 / (4 * (c / 2))) * Real.exp (-(c / 2) * t ^ 2) := by
  have a : t ^ k ≤ k.factorial * Real.exp t := by
    have := Real.pow_div_factorial_le_exp t ht k
    rw [div_le_iff₀ (by positivity)] at this
    linarith
  have b : t - c / 2 * t ^ 2 ≤ 1 / (4 * (c / 2)) := by
    rw [le_div_iff₀ (by positivity)]
    nlinarith [sq_nonneg (c * t - 1)]
  calc t ^ k * Real.exp (-c * t ^ 2) ≤ k.factorial * Real.exp t * Real.exp (-c * t ^ 2) :=
        mul_le_mul_of_nonneg_right a (Real.exp_pos _).le
    _ = k.factorial * Real.exp (t - c / 2 * t ^ 2) * Real.exp (-(c / 2) * t ^ 2) := by
        rw [mul_assoc, mul_assoc, ← Real.exp_add, ← Real.exp_add]
        ring_nf
    _ ≤ _ := by
        refine mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 b) ?_) (Real.exp_pos _).le
        positivity

theorem freq2_eq_rad_sq (ξ : Pt 2) : freq2 ξ = rad 0 ξ ^ 2 := by
  rw [← sqDist_eq_rad_sq]
  simp [freq2, sqDist]

/-- **The Gaussian nucleus has moments of every order.** -/
theorem moments_nucleusHat (Z : ℝ) {a : ℝ} (ha : 0 < a) (K : ℕ) : Moments K (nucleusHat Z a) := by
  intro k _
  set c : ℝ := π ^ 2 / a ^ 2 with hc
  have c0 : 0 < c := by positivity
  have meas : AEStronglyMeasurable (fun ξ : Pt 2 => ‖ξ‖ ^ k * ‖nucleusHat Z a ξ‖) volume := by
    refine ((continuous_norm.pow k).measurable.mul (Measurable.norm ?_)).aestronglyMeasurable
    exact continuous_ofReal.measurable.comp (measurable_const.mul
      (((measurable_const.mul measurable_freq2).exp).div measurable_freq2))
  have val : ∀ ξ : Pt 2, ‖ξ‖ ^ k * ‖nucleusHat Z a ξ‖
      = |Z / π| * (‖ξ‖ ^ k * Real.exp (-c * freq2 ξ) / freq2 ξ) := by
    intro ξ
    unfold nucleusHat
    rw [Complex.norm_real, norm_mul, norm_neg, Real.norm_eq_abs,
      Real.norm_of_nonneg (div_nonneg (Real.exp_pos _).le (freq2_nonneg ξ)), hc]
    ring
  set B : Set (Pt 2) := Icc (fun _ => -1) (fun _ => 1) with hB
  have near : IntegrableOn (fun ξ : Pt 2 => ‖ξ‖ ^ k * ‖nucleusHat Z a ξ‖) B := by
    have r2 : IntegrableOn (fun ξ : Pt 2 => rad 0 ξ ^ (-2 : ℝ)) B :=
      integrableOn_rad_rpow 0 zero_le_two (by norm_num) _ _
    refine (r2.const_mul |Z / π|).mono' meas.restrict ?_
    filter_upwards [ae_restrict_mem measurableSet_Icc] with ξ hξ
    have le1 : ‖ξ‖ ≤ 1 := by
      refine (pi_norm_le_iff_of_nonneg zero_le_one).2 fun i => ?_
      rw [Real.norm_eq_abs, abs_le]
      exact ⟨hξ.1 i, hξ.2 i⟩
    rw [Real.norm_of_nonneg (by positivity), val, Real.rpow_neg (rad_nonneg _ _), Real.rpow_two,
      ← freq2_eq_rad_sq, ← one_div]
    refine mul_le_mul_of_nonneg_left (div_le_div_of_nonneg_right ?_ (freq2_nonneg ξ)) (abs_nonneg _)
    refine mul_le_one₀ (pow_le_one₀ (norm_nonneg _) le1) (Real.exp_pos _).le ?_
    rw [Real.exp_le_one_iff]
    exact mul_nonpos_of_nonpos_of_nonneg (by linarith) (freq2_nonneg ξ)
  have far : IntegrableOn (fun ξ : Pt 2 => ‖ξ‖ ^ k * ‖nucleusHat Z a ξ‖) Bᶜ := by
    set M : ℝ := k.factorial * Real.exp (1 / (4 * (c / 2 / 2))) with hM
    have g : Integrable (fun ξ : Pt 2 => |Z / π| * (M * Real.exp (-(c / 2 / 2 / 3) * freq2 ξ))) :=
      ((integrable_exp_freq2 (by positivity)).const_mul M).const_mul _
    refine g.integrableOn.mono' meas.restrict ?_
    filter_upwards [ae_restrict_mem measurableSet_Icc.compl] with ξ hξ
    have ge1 : 1 ≤ ‖ξ‖ := by
      refine le_of_not_gt fun lt => hξ ?_
      have : ∀ i, |ξ i| ≤ 1 := fun i => by
        rw [← Real.norm_eq_abs]
        exact (norm_le_pi_norm ξ i).trans lt.le
      exact ⟨fun i => (abs_le.1 (this i)).1, fun i => (abs_le.1 (this i)).2⟩
    have f1 : 1 ≤ freq2 ξ := (one_le_pow₀ ge1).trans (sq_norm_le_freq2 ξ)
    have le3 : freq2 ξ ≤ 3 * ‖ξ‖ ^ 2 := by
      have : ∀ i, ξ i ^ 2 ≤ ‖ξ‖ ^ 2 := fun i => by
        rw [← sq_abs, ← Real.norm_eq_abs]
        exact pow_le_pow_left₀ (norm_nonneg _) (norm_le_pi_norm ξ i) 2
      refine (Finset.sum_le_sum fun i _ => this i).trans_eq ?_
      simp
    rw [Real.norm_of_nonneg (by positivity), val]
    refine mul_le_mul_of_nonneg_left ?_ (abs_nonneg _)
    refine (div_le_self (by positivity) f1).trans ?_
    have e1 : Real.exp (-c * freq2 ξ) ≤ Real.exp (-(c / 2) * ‖ξ‖ ^ 2) * 1 := by
      rw [mul_one, Real.exp_le_exp]
      have := mul_le_mul_of_nonneg_left (sq_norm_le_freq2 ξ) c0.le
      nlinarith [mul_nonneg c0.le (sq_nonneg ‖ξ‖)]
    rw [mul_one] at e1
    refine (mul_le_mul_of_nonneg_left e1 (by positivity)).trans ?_
    refine (pow_mul_exp_le (half_pos c0) k (norm_nonneg ξ)).trans ?_
    refine mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 ?_) (by positivity)
    have := mul_le_mul_of_nonneg_left le3 (show 0 ≤ c / 2 / 2 / 3 by positivity)
    nlinarith
  have := near.union far
  rwa [union_compl_self, integrableOn_univ] at this

theorem integrable_nucleusHat (Z : ℝ) {a : ℝ} (ha : 0 < a) : Integrable (nucleusHat Z a) := by
  have meas : AEStronglyMeasurable (nucleusHat Z a) volume :=
    (continuous_ofReal.measurable.comp (measurable_const.mul
      (((measurable_const.mul measurable_freq2).exp).div measurable_freq2))).aestronglyMeasurable
  exact (integrable_norm_iff meas).1 (moments_nucleusHat Z ha 0).norm_integrable

/-- The one-dimensional Gaussian transform used for each coordinate. -/
theorem integral_gauss_phase {t : ℝ} (ht : 0 < t) (y : ℝ) :
    ∫ s : ℝ, Complex.exp (((2 * π * (s * y) : ℝ) : ℂ) * I) * ((Real.exp (-(π ^ 2 * t) * s ^ 2) : ℝ) : ℂ)
      = (((Real.sqrt (π * t))⁻¹ * Real.exp (-y ^ 2 / t) : ℝ) : ℂ) := by
  have b : 0 < (((π ^ 2 * t : ℝ)) : ℂ).re := by
    rw [ofReal_re]
    positivity
  have h := fourierIntegral_gaussian b (((2 * π * y : ℝ)) : ℂ)
  have lhs : ∀ s : ℝ, Complex.exp (((2 * π * (s * y) : ℝ) : ℂ) * I) * ((Real.exp (-(π ^ 2 * t) * s ^ 2) : ℝ) : ℂ)
      = Complex.exp (I * ((2 * π * y : ℝ) : ℂ) * (s : ℂ)) * Complex.exp (-((π ^ 2 * t : ℝ) : ℂ) * (s : ℂ) ^ 2) := by
    intro s
    rw [Complex.ofReal_exp]
    congr 2
    · push_cast
      ring
    · push_cast
      ring
  simp only [lhs]
  rw [h]
  have base : (π : ℂ) / ((π ^ 2 * t : ℝ) : ℂ) = (((π * t)⁻¹ : ℝ) : ℂ) := by
    have : (π : ℂ) ≠ 0 := ofReal_ne_zero.2 pi_pos.ne'
    have : (t : ℂ) ≠ 0 := ofReal_ne_zero.2 ht.ne'
    push_cast
    field_simp
  have root : ((π : ℂ) / ((π ^ 2 * t : ℝ) : ℂ)) ^ (1 / 2 : ℂ) = (((Real.sqrt (π * t))⁻¹ : ℝ) : ℂ) := by
    rw [base, ← Real.sqrt_inv, Real.sqrt_eq_rpow, Complex.ofReal_cpow (by positivity)]
    congr 1
    push_cast
    ring
  have ex : -(((2 * π * y : ℝ)) : ℂ) ^ 2 / (4 * ((π ^ 2 * t : ℝ) : ℂ)) = ((-y ^ 2 / t : ℝ) : ℂ) := by
    have : (π : ℂ) ≠ 0 := ofReal_ne_zero.2 pi_pos.ne'
    have : (t : ℂ) ≠ 0 := ofReal_ne_zero.2 ht.ne'
    push_cast
    field_simp
    ring
  rw [root, ex, ← Complex.ofReal_exp, ← ofReal_mul]

theorem integral_phase_exp_freq2 {t : ℝ} (ht : 0 < t) (x : Pt 2) :
    ∫ ξ : Pt 2, phase x ξ * ((Real.exp (-(π ^ 2 * t) * freq2 ξ) : ℝ) : ℂ)
      = (((Real.sqrt (π * t))⁻¹ ^ 3 * Real.exp (-freq2 x / t) : ℝ) : ℂ) := by
  have e : ∀ ξ : Pt 2, phase x ξ * ((Real.exp (-(π ^ 2 * t) * freq2 ξ) : ℝ) : ℂ)
      = ∏ k, (Complex.exp (((2 * π * (ξ k * x k) : ℝ) : ℂ) * I)
          * ((Real.exp (-(π ^ 2 * t) * ξ k ^ 2) : ℝ) : ℂ)) := by
    intro ξ
    rw [Finset.prod_mul_distrib, ← Complex.exp_sum, ← ofReal_prod, ← Real.exp_sum, phase, freq2]
    congr 2
    · rw [Finset.mul_sum, ofReal_sum, Finset.sum_mul]
    · rw [Finset.mul_sum]
  simp only [e]
  rw [integral_fintype_prod_volume_eq_prod
    (f := fun k (s : ℝ) => Complex.exp (((2 * π * (s * x k) : ℝ) : ℂ) * I)
      * ((Real.exp (-(π ^ 2 * t) * s ^ 2) : ℝ) : ℂ))]
  simp only [integral_gauss_phase ht]
  rw [← ofReal_prod, Finset.prod_mul_distrib, Finset.prod_const, Finset.card_univ, Fintype.card_fin,
    ← Real.exp_sum, freq2]
  congr 4
  rw [neg_div, Finset.sum_div, ← Finset.sum_neg_distrib]
  exact Finset.sum_congr rfl fun k _ => by ring

theorem inv_sqrt_cube_eq {t : ℝ} (ht : 0 < t) : (Real.sqrt (π * t))⁻¹ ^ 3 = (π * Real.sqrt π)⁻¹ * t ^ (-(3 / 2) : ℝ) := by
  have s : Real.sqrt π ^ 2 = π := Real.sq_sqrt pi_pos.le
  have u : Real.sqrt t ^ 2 = t := Real.sq_sqrt ht.le
  have p : t ^ (-(3 / 2) : ℝ) = (Real.sqrt t ^ 3)⁻¹ := by
    rw [Real.sqrt_eq_rpow, ← Real.rpow_natCast (t ^ (1 / 2 : ℝ)) 3, ← Real.rpow_mul ht.le, ← Real.rpow_neg ht.le]
    norm_num
  rw [p, Real.sqrt_mul pi_pos.le, inv_pow, mul_pow, ← mul_inv, pow_succ (Real.sqrt π) 2, s]

theorem integrableOn_inv_sqrt_cube {b : ℝ} (hb : 0 < b) :
    IntegrableOn (fun t : ℝ => (Real.sqrt (π * t))⁻¹ ^ 3) (Ioi b) := by
  have h : IntegrableOn (fun t : ℝ => (π * Real.sqrt π)⁻¹ * t ^ (-(3 / 2) : ℝ)) (Ioi b) :=
    (integrableOn_Ioi_rpow_of_lt (by norm_num) hb).const_mul _
  exact h.congr_fun (fun t ht => (inv_sqrt_cube_eq (hb.trans ht)).symm) measurableSet_Ioi

/-- **The inverse transform of `nucleusHat` is the finite-nucleus potential** of `Nucleus`, centred at the origin. -/
theorem invF_nucleusHat (Z : ℝ) {a : ℝ} (ha : 0 < a) (x : Pt 2) :
    invF (nucleusHat Z a) x = (nucleusPot 0 Z a x : ℂ) := by
  set b : ℝ := (a ^ 2)⁻¹ with hb
  have b0 : 0 < b := by positivity
  set G : Pt 2 → ℝ → ℂ := fun ξ t => phase x ξ * ((Real.exp (-(π ^ 2 * t) * freq2 ξ) : ℝ) : ℂ) with hG
  have radial : ∀ q : ℝ, 0 < q → IntegrableOn (fun t => Real.exp (-(π ^ 2 * t) * q)) (Ioi b) ∧
      ∫ t in Ioi b, Real.exp (-(π ^ 2 * t) * q) = Real.exp (-(π ^ 2 / a ^ 2) * q) / (π ^ 2 * q) := by
    intro q hq
    have e : (fun t => Real.exp (-(π ^ 2 * t) * q)) = fun t => Real.exp (-(π ^ 2 * q) * t) := by
      funext t
      ring_nf
    have neg : -(π ^ 2 * q) < 0 := neg_neg_of_pos (by positivity)
    rw [e]
    refine ⟨integrableOn_exp_mul_Ioi neg b, ?_⟩
    rw [integral_exp_mul_Ioi neg b, neg_div_neg_eq]
    congr 2
    rw [hb]
    ring
  have hat : ∀ᵐ ξ : Pt 2, phase x ξ * nucleusHat Z a ξ = ∫ t in Ioi b, ((-(Z * π) : ℝ) : ℂ) * G ξ t := by
    have ne : ∀ᵐ ξ : Pt 2, ξ ≠ 0 := measure_eq_zero_iff_ae_notMem.1 (measure_singleton 0)
    filter_upwards [ne] with ξ h
    have q := freq2_pos h
    rw [integral_const_mul]
    simp only [hG]
    rw [integral_const_mul, integral_complex_ofReal, (radial _ q).2]
    unfold nucleusHat
    have : π ≠ 0 := pi_pos.ne'
    have : freq2 ξ ≠ 0 := q.ne'
    rw [mul_left_comm, ← ofReal_mul]
    congr 2
    field_simp
  have meas : AEStronglyMeasurable (Function.uncurry G) (volume.prod (volume.restrict (Ioi b))) := by
    refine (Measurable.mul ((continuous_phase x).measurable.comp measurable_fst) ?_).aestronglyMeasurable
    exact continuous_ofReal.measurable.comp
      ((((measurable_const.mul measurable_snd).neg).mul (measurable_freq2.comp measurable_fst)).exp)
  have normG : ∀ ξ t, ‖G ξ t‖ = Real.exp (-(π ^ 2 * t) * freq2 ξ) := by
    intro ξ t
    simp only [hG]
    rw [norm_mul, norm_phase, one_mul, Complex.norm_real, Real.norm_of_nonneg (Real.exp_pos _).le]
  have prod : Integrable (Function.uncurry G) (volume.prod (volume.restrict (Ioi b))) := by
    refine (integrable_prod_iff' meas).2 ⟨?_, ?_⟩
    · filter_upwards [ae_restrict_mem measurableSet_Ioi] with t ht
      have t0 : 0 < t := b0.trans ht
      refine (integrable_exp_freq2 (show 0 < π ^ 2 * t by positivity)).mono' ?_
        (Eventually.of_forall fun ξ => (normG ξ t).le)
      refine (Measurable.mul (continuous_phase x).measurable ?_).aestronglyMeasurable
      exact continuous_ofReal.measurable.comp ((measurable_const.mul measurable_freq2).exp)
    · refine (integrableOn_inv_sqrt_cube b0).congr_fun (fun t ht => ?_) measurableSet_Ioi
      have t0 : 0 < t := b0.trans ht
      have h := integral_phase_exp_freq2 t0 0
      have ph : ∀ ξ : Pt 2, phase 0 ξ = 1 := fun ξ => by simp [phase]
      simp only [ph, one_mul] at h
      rw [integral_complex_ofReal] at h
      have h' := ofReal_injective h
      have z : freq2 (0 : Pt 2) = 0 := by simp [freq2]
      rw [z, neg_zero, zero_div, Real.exp_zero, mul_one] at h'
      change _ = ∫ ξ : Pt 2, ‖G ξ t‖
      simp only [normG]
      exact h'.symm
  have swap : invF (nucleusHat Z a) x = ((-(Z * π) : ℝ) : ℂ) * ∫ t in Ioi b, ∫ ξ : Pt 2, G ξ t := by
    unfold invF
    rw [integral_congr_ae hat]
    simp only [integral_const_mul]
    rw [integral_integral_swap prod]
  have inner : ∫ t in Ioi b, ∫ ξ : Pt 2, G ξ t
      = ((∫ t in Ioi b, (Real.sqrt (π * t))⁻¹ ^ 3 * Real.exp (-freq2 x / t) : ℝ) : ℂ) := by
    rw [← integral_complex_ofReal]
    refine setIntegral_congr_fun measurableSet_Ioi fun t ht => ?_
    exact integral_phase_exp_freq2 (b0.trans ht) x
  -- substitute `t = s⁻²`
  have subst : ∫ t in Ioi b, (Real.sqrt (π * t))⁻¹ ^ 3 * Real.exp (-freq2 x / t)
      = 2 * (π * Real.sqrt π)⁻¹ * gaussMoment a 0 (sqDist 0 x) := by
    set f : ℝ → ℝ := fun t => (Real.sqrt (π * t))⁻¹ ^ 3 * Real.exp (-freq2 x / t) with hf
    have h := integral_comp_rpow_Ioi ((Ioi b).indicator f) (p := -2) (by norm_num)
    rw [setIntegral_indicator measurableSet_Ioi, Ioi_inter_Ioi, max_eq_right b0.le] at h
    rw [← h]
    have e : ∀ s ∈ Ioi (0 : ℝ), (|(-2 : ℝ)| * s ^ ((-2 : ℝ) - 1)) • (Ioi b).indicator f (s ^ (-2 : ℝ))
        = (Ioo 0 a).indicator (fun s => 2 * (π * Real.sqrt π)⁻¹ * Real.exp (-s ^ 2 * sqDist 0 x)) s := by
      intro s (s0 : 0 < s)
      have p2 : s ^ (-2 : ℝ) = (s ^ 2)⁻¹ := by
        rw [Real.rpow_neg s0.le, Real.rpow_two]
      have iff : s ^ (-2 : ℝ) ∈ Ioi b ↔ s ∈ Ioo 0 a := by
        rw [p2, hb, mem_Ioi, inv_lt_inv₀ (by positivity) (by positivity), mem_Ioo,
          pow_lt_pow_iff_left₀ s0.le ha.le two_ne_zero]
        exact ⟨fun h => ⟨s0, h⟩, fun h => h.2⟩
      by_cases m : s ∈ Ioo 0 a
      · rw [indicator_of_mem m, indicator_of_mem (iff.2 m), hf]
        have t0 : 0 < s ^ (-2 : ℝ) := Real.rpow_pos_of_pos s0 _
        have c3 : (s ^ (-2 : ℝ)) ^ (-(3 / 2) : ℝ) = s ^ 3 := by
          rw [← Real.rpow_mul s0.le, show (-2 : ℝ) * -(3 / 2) = ((3 : ℕ) : ℝ) by norm_num, Real.rpow_natCast]
        have c1 : s ^ ((-2 : ℝ) - 1) = (s ^ 3)⁻¹ := by
          rw [show (-2 : ℝ) - 1 = -((3 : ℕ) : ℝ) by norm_num, Real.rpow_neg s0.le, Real.rpow_natCast]
        have ex : -freq2 x / s ^ (-2 : ℝ) = -s ^ 2 * sqDist 0 x := by
          rw [p2, div_inv_eq_mul, show freq2 x = sqDist 0 x by simp [freq2, sqDist]]
          ring
        simp only [smul_eq_mul]
        rw [inv_sqrt_cube_eq t0, c3, c1, ex, abs_neg, abs_two]
        have : s ^ 3 ≠ 0 := (pow_pos s0 3).ne'
        field_simp
      · rw [indicator_of_notMem m, indicator_of_notMem (fun c => m (iff.1 c)), smul_zero]
    rw [setIntegral_congr_fun measurableSet_Ioi e, setIntegral_indicator measurableSet_Ioo,
      show Ioi (0 : ℝ) ∩ Ioo 0 a = Ioo 0 a from inter_eq_right.2 fun s hs => hs.1, integral_const_mul]
    unfold gaussMoment
    rw [intervalIntegral.integral_of_le ha.le, integral_Ioc_eq_integral_Ioo]
    simp
  rw [swap, inner, subst, ← ofReal_mul]
  congr 1
  unfold nucleusPot
  have : π ≠ 0 := pi_pos.ne'
  have sp : Real.sqrt π ≠ 0 := (Real.sqrt_pos.2 pi_pos).ne'
  field_simp

/-- **A Gaussian nucleus gives infinitely differentiable states**: every state with integrable Fourier transform
that solves the Fourier-side equation for the Gaussian nucleus has derivatives of every order and solves
`H ψ = E ψ` at every point with the potential `nucleusPot`. **No such state is constructed here.**

Register: C5, C6, F1, F3. -/
theorem gaussian_nucleus_regularity (Z : ℝ) {a : ℝ} (ha : 0 < a) {u : Pt 2 → ℂ} {E : ℝ} (hu : Integrable u)
    (heq : FourierEquation (nucleusHat Z a) u E) :
    (∀ m : ℕ, ContDiff ℝ m (invF u)) ∧
      ∀ x, ham (nucleusPot 0 Z a) (invF u) x = (E : ℂ) * invF u x := by
  have real : ∀ x, (invF (nucleusHat Z a) x).im = 0 := fun x => by rw [invF_nucleusHat Z ha, ofReal_im]
  have V : (fun y => (invF (nucleusHat Z a) y).re) = nucleusPot 0 Z a := by
    funext y
    rw [invF_nucleusHat Z ha, ofReal_re]
  have w := integrable_nucleusHat Z ha
  refine ⟨fun m => (fourier_regularity_smooth hu w (moments_nucleusHat Z ha) real heq m).1, fun x => ?_⟩
  have := (fourier_regularity hu w (moments_nucleusHat Z ha 0) real heq).2.2 x
  rwa [V] at this

/-! ### A nontrivial solution -/

/-- `π exp(-2π|ξ|)`, the transform of `1/(1+x²)`. -/
noncomputable def lorentzHat (ξ : Pt 0) : ℂ := ((π * Real.exp (-(2 * π) * |ξ 0|) : ℝ) : ℂ)

/-- `π (1 - 4π|ξ|) exp(-2π|ξ|)`. -/
noncomputable def lorentzPotHat (ξ : Pt 0) : ℂ := ((π * ((1 - 4 * π * |ξ 0|) * Real.exp (-(2 * π) * |ξ 0|)) : ℝ) : ℂ)

theorem integral_pt0 {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] (f : ℝ → E) :
    ∫ ξ : Pt 0, f (ξ 0) = ∫ s, f s :=
  (volume_preserving_funUnique (Fin 1) ℝ).integral_comp (MeasurableEquiv.funUnique (Fin 1) ℝ).measurableEmbedding f

theorem integrable_pt0 {E : Type*} [NormedAddCommGroup E] {f : ℝ → E} (h : Integrable f) :
    Integrable (fun ξ : Pt 0 => f (ξ 0)) :=
  ((volume_preserving_funUnique (Fin 1) ℝ).integrable_comp_emb
    (MeasurableEquiv.funUnique (Fin 1) ℝ).measurableEmbedding).2 h

theorem integrable_abs_pow_exp (k : ℕ) {c : ℝ} (hc : 0 < c) :
    Integrable (fun s : ℝ => |s| ^ k * Real.exp (-c * |s|)) := by
  have half : IntegrableOn (fun s : ℝ => |s| ^ k * Real.exp (-c * |s|)) (Ioi 0) := by
    have h : IntegrableOn (fun s : ℝ => s ^ (k : ℝ) * Real.exp (-c * s ^ (1 : ℝ))) (Ioi 0) :=
      integrableOn_rpow_mul_exp_neg_mul_rpow (by
        have : (0 : ℝ) ≤ k := Nat.cast_nonneg k
        linarith) one_pos hc
    refine h.congr_fun (fun s (hs : 0 < s) => ?_) measurableSet_Ioi
    simp only [Real.rpow_natCast, Real.rpow_one, abs_of_pos hs]
  have other : IntegrableOn (fun s : ℝ => |s| ^ k * Real.exp (-c * |s|)) (Iic 0) := by
    have h : IntegrableOn (fun s : ℝ => |s| ^ k * Real.exp (-c * |s|)) (Ici 0) :=
      (integrableOn_Ici_iff_integrableOn_Ioi (by simp)).2 half
    have := h.comp_neg
    simpa only [abs_neg, neg_Ici, neg_zero] using this
  have := other.union half
  rwa [Iic_union_Ioi, integrableOn_univ] at this

theorem integrable_lorentzHat : Integrable lorentzHat := by
  refine integrable_pt0 (f := fun s => ((π * Real.exp (-(2 * π) * |s|) : ℝ) : ℂ)) (Integrable.ofReal ?_)
  have := integrable_abs_pow_exp 0 (show 0 < 2 * π by positivity)
  simp only [pow_zero, one_mul] at this
  exact this.const_mul π

theorem norm_pt0 (ξ : Pt 0) : ‖ξ‖ = |ξ 0| := by
  refine le_antisymm ((pi_norm_le_iff_of_nonneg (abs_nonneg _)).2 fun i => ?_) ?_
  · rw [Fin.fin_one_eq_zero i, Real.norm_eq_abs]
  · rw [← Real.norm_eq_abs]
    exact norm_le_pi_norm ξ 0

theorem moments_lorentzPotHat (K : ℕ) : Moments K lorentzPotHat := by
  intro k _
  have c : 0 < 2 * π := by positivity
  set g : ℝ → ℝ := fun s => π * ((1 - 4 * π * |s|) * Real.exp (-(2 * π) * |s|)) with hg
  have cg : Continuous g := by
    simp only [hg]
    fun_prop
  have e : (fun ξ : Pt 0 => ‖ξ‖ ^ k * ‖lorentzPotHat ξ‖) = fun ξ => (fun s => |s| ^ k * ‖g s‖) (ξ 0) := by
    funext ξ
    rw [norm_pt0, lorentzPotHat, Complex.norm_real]
  rw [e]
  refine integrable_pt0 (f := fun s => |s| ^ k * ‖g s‖) ?_
  refine (((integrable_abs_pow_exp k c).const_mul π).add
    ((integrable_abs_pow_exp (k + 1) c).const_mul (π * (4 * π)))).mono'
    ((continuous_abs.pow k).mul cg.norm).aestronglyMeasurable (Eventually.of_forall fun s => ?_)
  have ng : ‖g s‖ = π * (abs (1 - 4 * π * abs s) * Real.exp (-(2 * π) * abs s)) := by
    simp only [hg, Real.norm_eq_abs, abs_mul, abs_of_pos pi_pos, abs_of_pos (Real.exp_pos _)]
  rw [Real.norm_of_nonneg (mul_nonneg (pow_nonneg (abs_nonneg s) k) (norm_nonneg _)), Pi.add_apply, ng]
  have t : abs (1 - 4 * π * abs s) ≤ 1 + 4 * π * abs s := by
    refine (abs_sub _ _).trans_eq ?_
    rw [abs_one, abs_of_nonneg (by positivity : (0:ℝ) ≤ 4 * π * |s|)]
  have := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right t
    (Real.exp_pos (-(2 * π) * |s|)).le) pi_pos.le) (pow_nonneg (abs_nonneg s) k)
  exact this.trans_eq (by ring)

/-- The convolution on the half line `ξ ≥ 0`. -/
theorem lorentz_convolution {y : ℝ} (hy : 0 ≤ y) :
    ∫ s : ℝ, (1 - 4 * π * |s|) * Real.exp (-(2 * π) * |s|) * Real.exp (-(2 * π) * |y - s|)
      = -(2 * π * y ^ 2) * Real.exp (-(2 * π) * y) := by
  set f : ℝ → ℝ := fun s => (1 - 4 * π * |s|) * Real.exp (-(2 * π) * |s|) * Real.exp (-(2 * π) * |y - s|) with hf
  have c : 0 < 4 * π := by positivity
  -- the primitive `s exp(-4πs)` on a half line
  have base : IntegrableOn (fun s : ℝ => (1 - 4 * π * s) * Real.exp (-(4 * π) * s)) (Ioi 0) ∧
      ∫ s in Ioi (0 : ℝ), (1 - 4 * π * s) * Real.exp (-(4 * π) * s) = 0 := by
    have e0 : IntegrableOn (fun s : ℝ => Real.exp (-(4 * π) * s)) (Ioi 0) :=
      integrableOn_exp_mul_Ioi (neg_neg_of_pos c) 0
    have e1 : IntegrableOn (fun s : ℝ => s * Real.exp (-(4 * π) * s)) (Ioi 0) := by
      refine ((integrable_abs_pow_exp 1 c).integrableOn).congr_fun (fun s (hs : 0 < s) => ?_) measurableSet_Ioi
      simp only [pow_one, abs_of_pos hs]
    have int : IntegrableOn (fun s : ℝ => (1 - 4 * π * s) * Real.exp (-(4 * π) * s)) (Ioi 0) := by
      refine IntegrableOn.congr_fun (e0.sub (e1.const_mul (4 * π))) (fun s _ => ?_) measurableSet_Ioi
      simp only [Pi.sub_apply]
      ring
    refine ⟨int, ?_⟩
    have D : ∀ s : ℝ, HasDerivAt (fun s => s * Real.exp (-(4 * π) * s)) ((1 - 4 * π * s) * Real.exp (-(4 * π) * s)) s := by
      intro s
      exact ((hasDerivAt_id s).mul (((hasDerivAt_id s).const_mul (-(4 * π))).exp)).congr_deriv
        (by simp only [id_eq]; ring)
    have lim : Tendsto (fun s : ℝ => s * Real.exp (-(4 * π) * s)) atTop (𝓝 0) := by
      have := tendsto_rpow_mul_exp_neg_mul_atTop_nhds_zero 1 (4 * π) c
      simpa only [Real.rpow_one] using this
    rw [integral_Ioi_of_hasDerivAt_of_tendsto' (fun s _ => D s) int lim]
    simp
  have left : IntegrableOn f (Iic 0) ∧ ∫ s in Iic (0 : ℝ), f s = 0 := by
    have e : EqOn (fun s => f (-s)) (fun s => Real.exp (-(2 * π) * y) * ((1 - 4 * π * s) * Real.exp (-(4 * π) * s)))
        (Ioi 0) := by
      intro s (hs : 0 < s)
      simp only [hf, abs_neg, abs_of_pos hs, sub_neg_eq_add, abs_of_pos (add_pos_of_nonneg_of_pos hy hs)]
      rw [show -(4 * π) * s = -(2 * π) * s + -(2 * π) * s by ring, Real.exp_add,
        show -(2 * π) * (y + s) = -(2 * π) * y + -(2 * π) * s by ring, Real.exp_add]
      ring
    have int : IntegrableOn (fun s => f (-s)) (Ici 0) :=
      (integrableOn_Ici_iff_integrableOn_Ioi (by simp)).2
        (IntegrableOn.congr_fun (base.1.const_mul _) e.symm measurableSet_Ioi)
    refine ⟨?_, ?_⟩
    · have := int.comp_neg
      simpa only [neg_neg, neg_Ici, neg_zero] using this
    · have := integral_comp_neg_Iic (0 : ℝ) (fun s => f (-s))
      simp only [neg_neg, neg_zero] at this
      rw [this, setIntegral_congr_fun measurableSet_Ioi e, integral_const_mul, base.2, mul_zero]
  have middle : ∫ s in (0 : ℝ)..y, f s = (y - 2 * π * y ^ 2) * Real.exp (-(2 * π) * y) := by
    have e : EqOn f (fun s => Real.exp (-(2 * π) * y) * (1 - 4 * π * s)) (uIcc 0 y) := by
      intro s hs
      rw [uIcc_of_le hy] at hs
      simp only [hf, abs_of_nonneg hs.1, abs_of_nonneg (sub_nonneg.2 hs.2)]
      rw [mul_assoc, ← Real.exp_add, mul_comm]
      congr 2
      ring
    have D : ∀ s : ℝ, HasDerivAt (fun s => s - 2 * π * s ^ 2) (1 - 4 * π * s) s := fun s =>
      ((hasDerivAt_id s).sub ((hasDerivAt_pow 2 s).const_mul (2 * π))).congr_deriv (by push_cast; ring)
    have I : ∫ s in (0 : ℝ)..y, (1 - 4 * π * s) = y - 2 * π * y ^ 2 := by
      rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun s _ => D s)
        ((by fun_prop : Continuous fun s : ℝ => 1 - 4 * π * s).intervalIntegrable _ _)]
      ring
    rw [intervalIntegral.integral_congr e, intervalIntegral.integral_const_mul, I]
    ring
  have right : IntegrableOn f (Ioi y) ∧ ∫ s in Ioi y, f s = -y * Real.exp (-(2 * π) * y) := by
    have e : EqOn (fun t => f (t + y))
        (fun t => Real.exp (-(2 * π) * y) * ((1 - 4 * π * t) * Real.exp (-(4 * π) * t)
          - 4 * π * y * Real.exp (-(4 * π) * t))) (Ioi 0) := by
      intro t (ht : 0 < t)
      have p : 0 ≤ t + y := by linarith
      have q : y - (t + y) = -t := by ring
      simp only [hf, abs_of_nonneg p, q, abs_neg, abs_of_pos ht]
      rw [show -(4 * π) * t = -(2 * π) * t + -(2 * π) * t by ring, Real.exp_add,
        show -(2 * π) * (t + y) = -(2 * π) * t + -(2 * π) * y by ring, Real.exp_add]
      ring
    have e0 : IntegrableOn (fun s : ℝ => 4 * π * y * Real.exp (-(4 * π) * s)) (Ioi 0) :=
      (integrableOn_exp_mul_Ioi (neg_neg_of_pos c) 0).const_mul _
    have int : IntegrableOn (fun t => f (t + y)) (Ioi 0) :=
      IntegrableOn.congr_fun ((base.1.sub e0).const_mul (Real.exp (-(2 * π) * y))) e.symm measurableSet_Ioi
    have shift : MeasurePreserving (fun t : ℝ => t + y) volume volume := measurePreserving_add_right volume y
    have emb : MeasurableEmbedding (fun t : ℝ => t + y) := measurableEmbedding_addRight y
    have pre : (fun t : ℝ => t + y) ⁻¹' Ioi y = Ioi 0 := by
      ext t
      simp
    refine ⟨?_, ?_⟩
    · refine (shift.integrableOn_comp_preimage emb).1 ?_
      rw [pre]
      exact int
    · rw [← shift.setIntegral_preimage_emb emb, pre, setIntegral_congr_fun measurableSet_Ioi e,
        integral_const_mul, integral_sub base.1 e0, base.2, integral_const_mul,
        integral_exp_mul_Ioi (neg_neg_of_pos c) 0]
      rw [mul_zero, Real.exp_zero, neg_div_neg_eq]
      have : π ≠ 0 := pi_pos.ne'
      field_simp
      ring
  have cf : Continuous f := by
    simp only [hf]
    fun_prop
  have mid : IntegrableOn f (Ioc 0 y) := cf.integrableOn_Ioc
  have upper : IntegrableOn f (Ioi 0) := by
    have := mid.union right.1
    rwa [Ioc_union_Ioi_eq_Ioi hy] at this
  have split : ∫ s, f s = (∫ s in Iic (0 : ℝ), f s) + ((∫ s in (0 : ℝ)..y, f s) + ∫ s in Ioi y, f s) := by
    rw [intervalIntegral.integral_of_le hy,
      ← setIntegral_union (Ioc_disjoint_Ioi le_rfl) measurableSet_Ioi mid right.1, Ioc_union_Ioi_eq_Ioi hy,
      ← setIntegral_union (Iic_disjoint_Ioi le_rfl) measurableSet_Ioi left.1 upper, Iic_union_Ioi,
      setIntegral_univ]
  rw [split, left.2, middle, right.2]
  ring

theorem lorentz_equation : FourierEquation lorentzPotHat lorentzHat 0 := by
  refine Eventually.of_forall fun ξ => ?_
  set y := ξ 0 with hy
  have c : conv lorentzPotHat lorentzHat ξ
      = ((π ^ 2 * ∫ s : ℝ, (1 - 4 * π * |s|) * Real.exp (-(2 * π) * |s|) * Real.exp (-(2 * π) * |y - s|) : ℝ) : ℂ) := by
    unfold conv
    rw [← integral_const_mul, ← integral_complex_ofReal, ← integral_pt0]
    refine integral_congr_ae (Eventually.of_forall fun η => ?_)
    simp only [lorentzPotHat, lorentzHat, Pi.sub_apply, ← ofReal_mul, ← hy]
    congr 1
    ring
  have all : ∫ s : ℝ, (1 - 4 * π * |s|) * Real.exp (-(2 * π) * |s|) * Real.exp (-(2 * π) * |y - s|)
      = -(2 * π * |y| ^ 2) * Real.exp (-(2 * π) * |y|) := by
    rcases le_total 0 y with h | h
    · rw [abs_of_nonneg h]
      exact lorentz_convolution h
    · rw [abs_of_nonpos h, ← lorentz_convolution (neg_nonneg.2 h), ← integral_neg_eq_self]
      refine integral_congr_ae (Eventually.of_forall fun s => ?_)
      simp only [abs_neg]
      rw [show y - -s = -(-y - s) by ring, abs_neg]
  have f : freq2 ξ = |y| ^ 2 := by
    rw [sq_abs]
    simp [freq2, hy]
  rw [c, all, f, lorentzHat, ← hy, ← ofReal_mul, ← ofReal_add, ofReal_eq_zero]
  ring

theorem invF_lorentzPotHat_real (x : Pt 0) : (invF lorentzPotHat x).im = 0 := by
  have conj : (starRingEnd ℂ) (invF lorentzPotHat x) = invF lorentzPotHat x := by
    unfold invF
    rw [← integral_conj, ← integral_neg_eq_self]
    refine integral_congr_ae (Eventually.of_forall fun ξ => ?_)
    have a : lorentzPotHat (-ξ) = lorentzPotHat ξ := by simp [lorentzPotHat]
    have b : (starRingEnd ℂ) (phase x (-ξ)) = phase x ξ := by
      unfold phase
      rw [← Complex.exp_conj, map_mul, Complex.conj_ofReal, Complex.conj_I]
      congr 1
      simp only [Pi.neg_apply, neg_mul, Finset.sum_neg_distrib]
      push_cast
      ring
    have d : (starRingEnd ℂ) (lorentzPotHat ξ) = lorentzPotHat ξ := Complex.conj_ofReal _
    simp only [map_mul, a, b, d]
  exact Complex.conj_eq_iff_im.1 conj

theorem invF_lorentzHat_zero : invF lorentzHat 0 = 1 := by
  have ph : ∀ ξ : Pt 0, phase 0 ξ = 1 := fun ξ => by simp [phase]
  have h : ∫ s : ℝ, π * Real.exp (-(2 * π) * |s|) = 1 := by
    have c : 0 < 2 * π := by positivity
    have a := integral_comp_abs (f := fun s => π * Real.exp (-(2 * π) * s))
    rw [a, integral_const_mul, integral_exp_mul_Ioi (neg_neg_of_pos c) 0, mul_zero, Real.exp_zero, neg_div_neg_eq]
    have : π ≠ 0 := pi_pos.ne'
    field_simp
  unfold invF
  simp only [ph, one_mul, lorentzHat]
  rw [integral_pt0 (fun s => ((π * Real.exp (-(2 * π) * |s|) : ℝ) : ℂ)), integral_complex_ofReal, h, ofReal_one]

/-- **The hypotheses of the regularity theorem have a nonzero solution** with an integrable transform: in one
dimension, `u = π exp(-2π|ξ|)`, `W = π(1-4π|ξ|) exp(-2π|ξ|)`, `E = 0`; the state has value `1` at the origin, is
infinitely differentiable and solves `H ψ = 0` everywhere. (By computation outside Lean, `ψ = 1/(1+x²)` and
`V = (3x²-1)/(1+x²)²`; these closed forms are not proved here.)

Register: C6, F1. -/
theorem lorentz_example :
    invF lorentzHat 0 = 1 ∧ (∀ m : ℕ, ContDiff ℝ m (invF lorentzHat)) ∧
      ∀ x, ham (fun y => (invF lorentzPotHat y).re) (invF lorentzHat) x = 0 := by
  have w : Integrable lorentzPotHat := by
    have meas : AEStronglyMeasurable lorentzPotHat volume := by
      refine Continuous.aestronglyMeasurable ?_
      unfold lorentzPotHat
      fun_prop
    exact (integrable_norm_iff meas).1 (moments_lorentzPotHat 0).norm_integrable
  have r := invF_lorentzPotHat_real
  refine ⟨invF_lorentzHat_zero, fun m => (fourier_regularity_smooth integrable_lorentzHat w moments_lorentzPotHat
    r lorentz_equation m).1, fun x => ?_⟩
  have := (fourier_regularity integrable_lorentzHat w (moments_lorentzPotHat 0) r lorentz_equation).2.2 x
  rwa [ofReal_zero, zero_mul] at this

end AimProofs.Cusps
