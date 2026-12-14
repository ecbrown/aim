/- Copyright (C) 2026 Eric Brown -/
import Mathlib.Analysis.Calculus.ParametricIntervalIntegral
import Mathlib.Analysis.Calculus.Taylor
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus

/-! The Boys function, its recursions, and truncation bounds for the ways of evaluating it. -/

namespace AimProofs.Integrals

open Real intervalIntegral Set
open scoped Nat

/-- The Boys function `F_n(T)`. -/
noncomputable def boys (n : ℕ) (T : ℝ) : ℝ := ∫ t in (0 : ℝ)..1, t ^ (2 * n) * exp (-T * t ^ 2)

lemma boys_intble (n : ℕ) (T a b : ℝ) :
    IntervalIntegrable (fun t : ℝ => t ^ (2 * n) * exp (-T * t ^ 2)) MeasureTheory.volume a b :=
  (by fun_prop : Continuous fun t : ℝ => t ^ (2 * n) * exp (-T * t ^ 2)).intervalIntegrable a b

theorem boys_zero_right (n : ℕ) : boys n 0 = 1 / (2 * n + 1) := by
  simp [boys, integral_pow]

theorem boys_nonneg (n : ℕ) (T : ℝ) : 0 ≤ boys n T := by
  refine integral_nonneg zero_le_one fun t _ => ?_
  have h : 0 ≤ t ^ (2 * n) := by rw [pow_mul]; positivity
  exact mul_nonneg h (exp_pos _).le

theorem boys_antitone (n : ℕ) : Antitone (boys n) := by
  intro S T h
  refine integral_mono_on zero_le_one (boys_intble n T 0 1) (boys_intble n S 0 1) fun t _ => ?_
  have h0 : 0 ≤ t ^ (2 * n) := by rw [pow_mul]; positivity
  refine mul_le_mul_of_nonneg_left (exp_le_exp.2 ?_) h0
  nlinarith [sq_nonneg t]

theorem boys_le (n : ℕ) {T : ℝ} (hT : 0 ≤ T) : boys n T ≤ 1 / (2 * n + 1) :=
  boys_zero_right n ▸ boys_antitone n hT

theorem boys_succ_le (n : ℕ) (T : ℝ) : boys (n + 1) T ≤ boys n T := by
  refine integral_mono_on zero_le_one (boys_intble _ T 0 1) (boys_intble n T 0 1) fun t ht => ?_
  refine mul_le_mul_of_nonneg_right ?_ (exp_pos _).le
  exact pow_le_pow_of_le_one ht.1 ht.2 (by omega)

theorem boys_add_le (n k : ℕ) (T : ℝ) : boys (n + k) T ≤ boys n T := by
  induction k with
  | zero => simp
  | succ k ih => exact (boys_succ_le (n + k) T).trans ih

/-- `dF_n/dT = -F_{n+1}`. -/
theorem hasDerivAt_boys (n : ℕ) (T : ℝ) : HasDerivAt (boys n) (-boys (n + 1) T) T := by
  have key := hasDerivAt_integral_of_dominated_loc_of_deriv_le
    (μ := MeasureTheory.volume) (a := (0 : ℝ)) (b := 1) (x₀ := T) (s := Metric.ball T 1)
    (F := fun x t : ℝ => t ^ (2 * n) * exp (-x * t ^ 2))
    (F' := fun x t : ℝ => -(t ^ (2 * (n + 1)) * exp (-x * t ^ 2)))
    (bound := fun _ => exp (|T| + 1))
    (Metric.ball_mem_nhds T one_pos)
    (Filter.Eventually.of_forall fun x =>
      (by fun_prop : Continuous fun t : ℝ => t ^ (2 * n) * exp (-x * t ^ 2)).aestronglyMeasurable)
    (boys_intble n T 0 1)
    (by fun_prop : Continuous fun t : ℝ => -(t ^ (2 * (n + 1)) * exp (-T * t ^ 2))).aestronglyMeasurable
    (Filter.Eventually.of_forall fun t ht x hx => by
      rw [uIoc_of_le zero_le_one] at ht
      have ht0 : 0 ≤ t := ht.1.le
      have h1 : t ^ (2 * (n + 1)) ≤ 1 := pow_le_one₀ ht0 ht.2
      have h2 : t ^ 2 ≤ 1 := pow_le_one₀ ht0 ht.2
      have h3 : |x| ≤ |T| + 1 := by
        rw [Metric.mem_ball, Real.dist_eq] at hx
        have := abs_sub_abs_le_abs_sub x T
        linarith
      have h4 : -x * t ^ 2 ≤ |T| + 1 := by
        have : -x * t ^ 2 ≤ |x| * t ^ 2 := mul_le_mul_of_nonneg_right (neg_le_abs x) (sq_nonneg t)
        have : |x| * t ^ 2 ≤ |x| * 1 := mul_le_mul_of_nonneg_left h2 (abs_nonneg x)
        linarith
      rw [norm_neg, Real.norm_of_nonneg (mul_nonneg (pow_nonneg ht0 _) (exp_pos _).le)]
      calc t ^ (2 * (n + 1)) * exp (-x * t ^ 2) ≤ 1 * exp (|T| + 1) :=
            mul_le_mul h1 (exp_le_exp.2 h4) (exp_pos _).le zero_le_one
        _ = exp (|T| + 1) := one_mul _)
    intervalIntegrable_const
    (Filter.Eventually.of_forall fun t _ x _ => by
      have h := ((((hasDerivAt_id x).neg).mul_const (t ^ 2)).exp).const_mul (t ^ (2 * n))
      refine h.congr_deriv ?_
      simp only [Pi.neg_apply, id]
      ring)
  have h := key.2
  rw [intervalIntegral.integral_neg] at h
  exact h

/-- The recursion between neighbouring orders: `(2n+1) F_n = 2T F_{n+1} + exp(-T)`. -/
theorem boys_recursion (n : ℕ) (T : ℝ) :
    (2 * n + 1) * boys n T = 2 * T * boys (n + 1) T + exp (-T) := by
  have hd : ∀ t : ℝ, HasDerivAt (fun t : ℝ => t ^ (2 * n + 1) * exp (-T * t ^ 2))
      ((2 * n + 1) * (t ^ (2 * n) * exp (-T * t ^ 2))
        - 2 * T * (t ^ (2 * (n + 1)) * exp (-T * t ^ 2))) t := by
    intro t
    have h := (hasDerivAt_pow (2 * n + 1) t).mul (((hasDerivAt_pow 2 t).const_mul (-T)).exp)
    refine h.congr_deriv ?_
    simp only [Nat.add_sub_cancel]
    push_cast
    ring
  have h := integral_eq_sub_of_hasDerivAt (a := 0) (b := 1) (fun t _ => hd t)
    (((boys_intble n T 0 1).const_mul _).sub ((boys_intble (n + 1) T 0 1).const_mul _))
  rw [integral_sub ((boys_intble n T 0 1).const_mul _) ((boys_intble (n + 1) T 0 1).const_mul _),
    intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul] at h
  have e : ∀ k, boys k T = ∫ x in (0 : ℝ)..1, x ^ (2 * k) * exp (-(T * x ^ 2)) := by
    intro k; simp [boys, neg_mul]
  simp at h
  rw [e, e]
  linarith

theorem boys_downward (n : ℕ) (T : ℝ) :
    boys n T = (2 * T * boys (n + 1) T + exp (-T)) / (2 * n + 1) := by
  rw [← boys_recursion]
  field_simp

theorem boys_upward (n : ℕ) {T : ℝ} (hT : T ≠ 0) :
    boys (n + 1) T = ((2 * n + 1) * boys n T - exp (-T)) / (2 * T) := by
  rw [boys_recursion]
  field_simp
  ring

/-- `(2m+1)(2m+3)...(2m+2k-1)`, a product of `k` factors. -/
noncomputable def oddProd (m k : ℕ) : ℝ := ∏ j ∈ Finset.range k, (2 * (m : ℝ) + 2 * j + 1)

lemma oddProd_pos (m k : ℕ) : 0 < oddProd m k := Finset.prod_pos fun _ _ => by positivity

lemma oddProd_succ (m k : ℕ) : oddProd m (k + 1) = oddProd m k * (2 * (m : ℝ) + 2 * k + 1) :=
  Finset.prod_range_succ _ _

/-- The series of the Boys function with its exact remainder after `K` terms. -/
theorem boys_series (m K : ℕ) (T : ℝ) :
    boys m T = exp (-T) * ∑ k ∈ Finset.range K, (2 * T) ^ k / oddProd m (k + 1)
      + (2 * T) ^ K / oddProd m K * boys (m + K) T := by
  induction K with
  | zero => simp [oddProd]
  | succ K ih =>
    have hr := boys_downward (m + K) T
    push_cast at hr
    rw [ih, Finset.sum_range_succ, hr, oddProd_succ, show m + K + 1 = m + (K + 1) from rfl]
    have h1 := (oddProd_pos m K).ne'
    have h2 : (2 * ((m : ℝ) + K) + 1) ≠ 0 := by positivity
    have h3 : (2 * (m : ℝ) + 2 * K + 1) ≠ 0 := by positivity
    field_simp
    ring

/-- A bound on `F_n(T)` for orders above `T - 1/2`. -/
theorem boys_le_exp_div (n : ℕ) {T : ℝ} (hT : 0 ≤ T) (h : 2 * T < 2 * n + 1) :
    boys n T ≤ exp (-T) / (2 * n + 1 - 2 * T) := by
  rw [le_div_iff₀ (by linarith)]
  have := mul_le_mul_of_nonneg_left (boys_succ_le n T) (by linarith : 0 ≤ 2 * T)
  nlinarith [boys_recursion n T]

/-- Truncation error of the all-positive series after `K ≥ 1` terms, in terms of the last term kept. -/
theorem boys_series_tail (m K : ℕ) {T : ℝ} (hT : 0 ≤ T) (h : 2 * T < 2 * (m + K) + 1) :
    0 ≤ boys m T - exp (-T) * ∑ k ∈ Finset.range K, (2 * T) ^ k / oddProd m (k + 1) ∧
      boys m T - exp (-T) * ∑ k ∈ Finset.range K, (2 * T) ^ k / oddProd m (k + 1)
        ≤ (2 * T) ^ K / oddProd m K * (exp (-T) / (2 * (m + K) + 1 - 2 * T)) := by
  have e := boys_series m K T
  have hc : 0 ≤ (2 * T) ^ K / oddProd m K :=
    div_nonneg (pow_nonneg (by linarith) _) (oddProd_pos _ _).le
  have hb := boys_le_exp_div (m + K) hT (by push_cast; linarith)
  push_cast at hb
  rw [e, add_sub_cancel_left]
  exact ⟨mul_nonneg hc (boys_nonneg _ _), mul_le_mul_of_nonneg_left hb hc⟩

/-- Stopping rule of the series: if the last term kept, the `K+1`-st, is at most `ε` times the partial sum and its
denominator exceeds `2T`, the neglected part is at most `ε T F_m(T)`. -/
theorem boys_series_stop (m K : ℕ) {T ε : ℝ} (hT : 0 ≤ T) (hε : 0 ≤ ε)
    (hden : 2 * T < 2 * (m + K) + 1)
    (hterm : (2 * T) ^ K / oddProd m (K + 1)
      ≤ ε * ∑ k ∈ Finset.range (K + 1), (2 * T) ^ k / oddProd m (k + 1)) :
    boys m T - exp (-T) * ∑ k ∈ Finset.range (K + 1), (2 * T) ^ k / oddProd m (k + 1)
      ≤ ε * T * boys m T := by
  have h2 : 2 * T < 2 * (m + (K + 1 : ℕ)) + 1 := by push_cast; linarith
  obtain ⟨h0, h1⟩ := boys_series_tail m (K + 1) hT h2
  set S := ∑ k ∈ Finset.range (K + 1), (2 * T) ^ k / oddProd m (k + 1) with hS
  have hSF : exp (-T) * S ≤ boys m T := by linarith
  refine h1.trans ?_
  have hgap : 2 ≤ 2 * ((m : ℝ) + (K + 1 : ℕ)) + 1 - 2 * T := by push_cast; linarith
  have e : (2 * T) ^ (K + 1) / oddProd m (K + 1) = (2 * T) ^ K / oddProd m (K + 1) * (2 * T) := by
    rw [pow_succ]; ring
  have hq : exp (-T) / (2 * ((m : ℝ) + (K + 1 : ℕ)) + 1 - 2 * T) ≤ exp (-T) / 2 :=
    div_le_div_of_nonneg_left (exp_pos _).le two_pos hgap
  have ht : 0 ≤ (2 * T) ^ K / oddProd m (K + 1) :=
    div_nonneg (pow_nonneg (by linarith) _) (oddProd_pos _ _).le
  rw [e]
  calc (2 * T) ^ K / oddProd m (K + 1) * (2 * T)
          * (exp (-T) / (2 * ((m : ℝ) + (K + 1 : ℕ)) + 1 - 2 * T))
        ≤ (ε * S) * (2 * T) * (exp (-T) / 2) := by
          refine mul_le_mul (mul_le_mul_of_nonneg_right hterm (by linarith)) hq ?_ ?_
          · exact div_nonneg (exp_pos _).le (le_trans (by norm_num) hgap)
          · exact mul_nonneg (ht.trans hterm) (by linarith)
    _ = ε * T * (exp (-T) * S) := by ring
    _ ≤ ε * T * boys m T := mul_le_mul_of_nonneg_left hSF (mul_nonneg hε hT)

lemma deriv_boys (n : ℕ) : deriv (boys n) = fun T => -boys (n + 1) T :=
  funext fun T => (hasDerivAt_boys n T).deriv

theorem iteratedDeriv_boys (k n : ℕ) :
    iteratedDeriv k (boys n) = fun T => (-1) ^ k * boys (n + k) T := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [iteratedDeriv_succ, ih]
    funext T
    rw [((hasDerivAt_boys (n + k) T).const_mul ((-1 : ℝ) ^ k)).deriv, pow_succ,
      show n + k + 1 = n + (k + 1) from rfl]
    ring

theorem contDiff_boys (k n : ℕ) : ContDiff ℝ k (boys n) := by
  induction k generalizing n with
  | zero => exact contDiff_zero.2 (continuous_iff_continuousAt.2 fun T => (hasDerivAt_boys n T).continuousAt)
  | succ k ih =>
    rw [Nat.cast_add, Nat.cast_one, contDiff_succ_iff_deriv]
    refine ⟨fun T => (hasDerivAt_boys n T).differentiableAt, by simp, ?_⟩
    rw [deriv_boys]
    exact (ih (n + 1)).neg

/-- Taylor expansion of `F_m` about `T₀` with the Lagrange remainder, as used with a table of Boys values. -/
theorem boys_taylor (m K : ℕ) {T T0 : ℝ} (h : T0 ≠ T) :
    ∃ ξ ∈ uIoo T0 T, boys m T - ∑ k ∈ Finset.range (K + 1), boys (m + k) T0 * (T0 - T) ^ k / k !
      = boys (m + (K + 1)) ξ * (T0 - T) ^ (K + 1) / (K + 1)! := by
  obtain ⟨ξ, hξ, e⟩ := taylor_mean_remainder_lagrange_iteratedDeriv (f := boys m) (n := K) h
    (contDiff_boys (K + 1) m).contDiffOn
  refine ⟨ξ, hξ, ?_⟩
  have hs : taylorWithinEval (boys m) K (uIcc T0 T) T0 T
      = ∑ k ∈ Finset.range (K + 1), boys (m + k) T0 * (T0 - T) ^ k / k ! := by
    rw [taylor_within_apply]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [iteratedDerivWithin_eq_iteratedDeriv (uniqueDiffOn_uIcc h)
      (contDiff_boys k m).contDiffAt left_mem_uIcc, iteratedDeriv_boys]
    rw [show T0 - T = (-1) * (T - T0) by ring, mul_pow, smul_eq_mul]
    ring
  rw [hs, iteratedDeriv_boys] at e
  rw [e, show T0 - T = (-1) * (T - T0) by ring, mul_pow]
  ring

/-- Truncation error of the tabulated expansion with `K+1` terms: at most `|T₀ - T|^{K+1}/(K+1)!` times
`F_{m+K+1}` at the smaller of the two arguments. -/
theorem boys_taylor_bound (m K : ℕ) (T T0 : ℝ) :
    |boys m T - ∑ k ∈ Finset.range (K + 1), boys (m + k) T0 * (T0 - T) ^ k / k !|
      ≤ boys (m + (K + 1)) (min T0 T) * |T0 - T| ^ (K + 1) / (K + 1)! := by
  rcases eq_or_ne T0 T with h | h
  · subst h
    rw [Finset.sum_range_succ']
    simp
  · obtain ⟨ξ, hξ, e⟩ := boys_taylor m K h
    rw [e, abs_div, abs_mul, abs_pow, abs_of_nonneg (boys_nonneg _ _), Nat.abs_cast]
    gcongr
    exact boys_antitone _ hξ.1.le

/-- Relative form: the truncation error is at most `e^{|T₀-T|} |T₀-T|^{K+1}/(K+1)!` times `F_m(T)`. -/
theorem boys_taylor_rel (m K : ℕ) (T T0 : ℝ) :
    |boys m T - ∑ k ∈ Finset.range (K + 1), boys (m + k) T0 * (T0 - T) ^ k / k !|
      ≤ exp |T0 - T| * |T0 - T| ^ (K + 1) / (K + 1)! * boys m T := by
  have hmin : boys (m + (K + 1)) (min T0 T) ≤ exp |T0 - T| * boys m T := by
    refine le_trans (boys_add_le m (K + 1) _) ?_
    rw [boys, boys, ← intervalIntegral.integral_const_mul]
    refine integral_mono_on zero_le_one (boys_intble _ _ 0 1) ((boys_intble _ _ 0 1).const_mul _)
      fun t ht => ?_
    have h0 : 0 ≤ t ^ (2 * m) := by rw [pow_mul]; positivity
    rw [show exp |T0 - T| * (t ^ (2 * m) * exp (-T * t ^ 2))
        = t ^ (2 * m) * exp (|T0 - T| + -T * t ^ 2) by rw [exp_add]; ring]
    refine mul_le_mul_of_nonneg_left (exp_le_exp.2 ?_) h0
    have h2 : t ^ 2 ≤ 1 := pow_le_one₀ ht.1 ht.2
    have h3 : T - min T0 T ≤ |T0 - T| := by
      rcases le_total T0 T with h | h
      · rw [min_eq_left h, abs_sub_comm]; exact le_abs_self _
      · rw [min_eq_right h, sub_self]; exact abs_nonneg _
    have h4 : 0 ≤ T - min T0 T := sub_nonneg.2 (min_le_right _ _)
    nlinarith [mul_le_mul_of_nonneg_left h2 h4]
  refine (boys_taylor_bound m K T T0).trans ?_
  rw [show exp |T0 - T| * |T0 - T| ^ (K + 1) / (K + 1)! * boys m T
      = exp |T0 - T| * boys m T * |T0 - T| ^ (K + 1) / (K + 1)! by ring]
  gcongr

/-- `F_0(T)` is the error-function integral scaled by `1/√T`. -/
theorem boys_zero_eq_gauss_integral {T : ℝ} (hT : 0 < T) :
    boys 0 T = (∫ s in (0 : ℝ)..√T, exp (-s ^ 2)) / √T := by
  have h := intervalIntegral.integral_comp_mul_left (a := (0 : ℝ)) (b := 1) (fun s => exp (-s ^ 2))
    (Real.sqrt_ne_zero'.2 hT)
  have e : (fun x => exp (-(√T * x) ^ 2)) = fun t => t ^ (2 * 0) * exp (-T * t ^ 2) := by
    funext t
    rw [mul_pow, Real.sq_sqrt hT.le]
    simp
  rw [e] at h
  rw [boys, h]
  simp [div_eq_inv_mul]

/-- Upward recursion multiplies an error in the starting value by `(2k+1)/(2T)` at each step. If `G` satisfies the
same recursion as the computed values and `m ≤ T`, the error has not grown. -/
theorem boys_upward_error {T : ℝ} (hT : 0 < T) (G : ℕ → ℝ) (M : ℕ)
    (hG : ∀ k < M, G (k + 1) = ((2 * k + 1) * G k - exp (-T)) / (2 * T)) (hM : (M : ℝ) ≤ T) :
    ∀ m ≤ M, |G m - boys m T| ≤ |G 0 - boys 0 T| := by
  intro m
  induction m with
  | zero => intro _; exact le_rfl
  | succ m ih =>
    intro hm
    have hmT : (2 * (m : ℝ) + 1) / (2 * T) ≤ 1 := by
      have : ((m + 1 : ℕ) : ℝ) ≤ T := le_trans (by exact_mod_cast hm) hM
      push_cast at this
      rw [div_le_one (by positivity)]
      linarith
    have e : G (m + 1) - boys (m + 1) T = (2 * m + 1) / (2 * T) * (G m - boys m T) := by
      rw [hG m (by omega), boys_upward m hT.ne']
      ring
    rw [e, abs_mul, abs_of_nonneg (by positivity : (0 : ℝ) ≤ (2 * m + 1) / (2 * T))]
    exact le_trans (mul_le_of_le_one_left (abs_nonneg _) hmT) (ih (by omega))

end AimProofs.Integrals
