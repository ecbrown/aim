/- Copyright (C) 2026 Eric Brown -/
import AimProofs.IntegralsPrimitive
import Mathlib.Analysis.Complex.Exponential

/-! Statements instantiated at the constants and forms the integral code uses. Exact real arithmetic throughout:
nothing here bounds rounding. -/

namespace AimProofs.Integrals

open Real MeasureTheory Set
open scoped Nat

/-- The small-argument branch `1/(2m+1) - T/(2m+3)` and its error. -/
theorem boys_small (m : ℕ) {T : ℝ} (hT : 0 ≤ T) :
    |boys m T - (1 / (2 * m + 1) - T / (2 * m + 3))| ≤ T ^ 2 / (2 * (2 * m + 5)) := by
  have h := boys_taylor_bound m 1 T 0
  rw [min_eq_left hT] at h
  simp only [Finset.sum_range_succ, Finset.sum_range_zero, zero_add, add_zero, boys_zero_right, pow_zero,
    pow_one, Nat.factorial_zero, Nat.factorial_one, Nat.cast_one, div_one, mul_one, zero_sub, abs_neg,
    show (1 : ℕ) + 1 = 2 from rfl, Nat.factorial_two, Nat.cast_ofNat, sq_abs] at h
  have e : (1 : ℝ) / (2 * m + 1) + 1 / (2 * ((m + 1 : ℕ) : ℝ) + 1) * -T
      = 1 / (2 * m + 1) - T / (2 * m + 3) := by
    push_cast; ring
  rw [e] at h
  refine h.trans (le_of_eq ?_)
  have : (2 * (m : ℝ) + 5) ≠ 0 := by positivity
  push_cast
  rw [show 2 * ((m : ℝ) + 2) + 1 = 2 * m + 5 by ring]
  field_simp

/-- The eight-term table expansion about a point within `0.05`: truncation in terms of `F_{m+8}`. -/
theorem boys_table_truncation (m : ℕ) {T T0 : ℝ} (h : |T0 - T| ≤ 1 / 20) :
    |boys m T - ∑ k ∈ Finset.range 8, boys (m + k) T0 * (T0 - T) ^ k / k !|
      ≤ (1 / 20) ^ 8 / 8 ! * boys (m + 8) (min T0 T) := by
  refine (boys_taylor_bound m 7 T T0).trans ?_
  rw [show (7 : ℕ) + 1 = 8 from rfl, mul_comm (boys (m + 8) _), mul_div_right_comm]
  exact mul_le_mul_of_nonneg_right
    (div_le_div_of_nonneg_right (pow_le_pow_left₀ (abs_nonneg _) h 8) (Nat.cast_nonneg _)) (boys_nonneg _ _)

/-- The same relative to `F_m(T)`: at most `1.02e-15`. -/
theorem boys_table_truncation_rel (m : ℕ) {T T0 : ℝ} (h : |T0 - T| ≤ 1 / 20) :
    |boys m T - ∑ k ∈ Finset.range 8, boys (m + k) T0 * (T0 - T) ^ k / k !|
      ≤ 102 / 10 ^ 17 * boys m T := by
  refine (boys_taylor_rel m 7 T T0).trans (mul_le_mul_of_nonneg_right ?_ (boys_nonneg _ _))
  rw [show (7 : ℕ) + 1 = 8 from rfl]
  have e : exp |T0 - T| ≤ 20 / 19 := by
    refine (exp_le_exp.2 h).trans ((exp_bound_div_one_sub_of_interval (by norm_num) (by norm_num)).trans ?_)
    norm_num
  have p : |T0 - T| ^ 8 ≤ (1 / 20) ^ 8 := pow_le_pow_left₀ (abs_nonneg _) h 8
  calc exp |T0 - T| * |T0 - T| ^ 8 / (8 ! : ℝ) ≤ 20 / 19 * (1 / 20) ^ 8 / (8 ! : ℝ) := by gcongr
    _ ≤ 102 / 10 ^ 17 := by norm_num [Nat.factorial]

/-- Downward recursion does not enlarge a relative error, for `T ≥ 0`. -/
theorem boys_downward_error (m : ℕ) {T ε G : ℝ} (hT : 0 ≤ T) (hε : 0 ≤ ε)
    (h : |G - boys (m + 1) T| ≤ ε * boys (m + 1) T) :
    |(2 * T * G + exp (-T)) / (2 * m + 1) - boys m T| ≤ ε * boys m T := by
  have d : (0 : ℝ) < 2 * m + 1 := by positivity
  have e : (2 * T * G + exp (-T)) / (2 * m + 1) - boys m T = 2 * T * (G - boys (m + 1) T) / (2 * m + 1) := by
    rw [boys_downward m T]; ring
  rw [e, abs_div, abs_mul, abs_of_nonneg (by linarith : 0 ≤ 2 * T), abs_of_pos d, div_le_iff₀ d]
  have r := boys_recursion m T
  have h1 := mul_le_mul_of_nonneg_left h (by linarith : 0 ≤ 2 * T)
  have h2 := mul_nonneg hε (exp_pos (-T)).le
  linear_combination h1 + h2 - ε * r

/-- A series stopped because its last term is a small fraction of the sum has passed its largest term: the next
denominator exceeds `2T`. So a stopping test without that condition implies it. -/
theorem boys_series_stop_den (m K : ℕ) {T ε : ℝ} (hT : 0 < T) (hK : (K + 1) * ε < 1)
    (hterm : (2 * T) ^ K / oddProd m (K + 1)
      ≤ ε * ∑ k ∈ Finset.range (K + 1), (2 * T) ^ k / oddProd m (k + 1)) :
    2 * T < 2 * (m + K) + 1 := by
  by_contra hc
  push Not at hc
  set a : ℕ → ℝ := fun k => (2 * T) ^ k / oddProd m (k + 1) with ha
  have pos : ∀ k, 0 < a k := fun k => div_pos (pow_pos (by linarith) _) (oddProd_pos _ _)
  have up : ∀ k < K, a k ≤ a (k + 1) := by
    intro k hk
    have d : 2 * (m : ℝ) + 2 * (k + 1 : ℕ) + 1 ≤ 2 * T := by
      have : ((k : ℝ) + 1) ≤ K := by exact_mod_cast hk
      push_cast; linarith
    have e : a (k + 1) = a k * (2 * T / (2 * (m : ℝ) + 2 * (k + 1 : ℕ) + 1)) := by
      simp only [ha]
      rw [pow_succ, oddProd_succ m (k + 1), div_mul_div_comm]
    rw [e]
    exact le_mul_of_one_le_right (pos k).le ((one_le_div (by positivity)).2 d)
  have le : ∀ j ≤ K, a (K - j) ≤ a K := by
    intro j
    induction j with
    | zero => intro _; simp
    | succ j ih =>
      intro hj
      refine le_trans ?_ (ih (by omega))
      have := up (K - (j + 1)) (by omega)
      rwa [show K - (j + 1) + 1 = K - j by omega] at this
  have s : ∑ k ∈ Finset.range (K + 1), a k ≤ (K + 1) * a K := by
    have := Finset.sum_le_card_nsmul (Finset.range (K + 1)) a (a K) fun k hk => by
      have hk' : k ≤ K := by simpa [Nat.lt_succ_iff] using hk
      have := le (K - k) (by omega)
      rwa [show K - (K - k) = k by omega] at this
    simpa using this
  have hε : 0 ≤ ε := by
    by_contra h
    push Not at h
    have : ε * ∑ k ∈ Finset.range (K + 1), a k ≤ 0 :=
      mul_nonpos_of_nonpos_of_nonneg h.le (Finset.sum_nonneg fun k _ => (pos k).le)
    exact absurd (lt_of_lt_of_le (pos K) (hterm.trans this)) (lt_irrefl _)
  have : a K ≤ ε * ((K + 1) * a K) := hterm.trans (mul_le_mul_of_nonneg_left s hε)
  have : a K * 1 ≤ a K * ((K + 1) * ε) := by linear_combination this
  exact absurd (le_of_mul_le_mul_left this (pos K)) (not_le.2 hK)

/-- Dropping `erf` in `F_0`: the error of `√(π/T)/2` is between `0` and `exp(-T)/(2T)`. -/
theorem boys_zero_asymptotic {T : ℝ} (hT : 0 < T) :
    0 ≤ √(π / T) / 2 - boys 0 T ∧ √(π / T) / 2 - boys 0 T ≤ exp (-T) / (2 * T) := by
  have i : Integrable fun t : ℝ => exp (-T * t ^ 2) := integrable_exp_neg_mul_sq hT
  have i' : Integrable fun t : ℝ => t * exp (-T * t ^ 2) := integrable_mul_exp_neg_mul_sq hT
  have split : √(π / T) / 2 - boys 0 T = ∫ t in Ioi (1 : ℝ), exp (-T * t ^ 2) := by
    rw [← integral_gaussian_Ioi, boys, ← intervalIntegral.integral_interval_add_Ioi
      (f := fun t : ℝ => exp (-T * t ^ 2)) (a := 0) (b := 1) i.integrableOn i.integrableOn]
    simp
  have tail : ∫ t in Ioi (1 : ℝ), t * exp (-T * t ^ 2) = exp (-T) / (2 * T) := by
    have hd : ∀ t : ℝ, HasDerivAt (fun t => -(exp (-T * t ^ 2) / (2 * T))) (t * exp (-T * t ^ 2)) t := by
      intro t
      refine ((((hasDerivAt_pow 2 t).const_mul (-T)).exp.div_const (2 * T)).neg).congr_deriv ?_
      push_cast
      field_simp
    have lim : Filter.Tendsto (fun t => -(exp (-T * t ^ 2) / (2 * T))) Filter.atTop (nhds 0) := by
      have h1 : Filter.Tendsto (fun t : ℝ => T * t ^ 2) Filter.atTop Filter.atTop :=
        (Filter.tendsto_pow_atTop two_ne_zero).const_mul_atTop hT
      have h2 := (tendsto_exp_neg_atTop_nhds_zero.comp h1).div_const (2 * T) |>.neg
      simpa [Function.comp_def, neg_mul] using h2
    rw [integral_Ioi_of_hasDerivAt_of_tendsto' (fun t _ => hd t) i'.integrableOn lim]
    simp
  rw [split]
  refine ⟨setIntegral_nonneg measurableSet_Ioi fun t _ => (exp_pos _).le, ?_⟩
  rw [← tail]
  refine setIntegral_mono_on i.integrableOn i'.integrableOn measurableSet_Ioi fun t ht => ?_
  exact le_mul_of_one_le_left (exp_pos _).le (le_of_lt ht)

/-- The large-argument branch without `erf` and without the `exp(-T)` term of the recursion: the absolute error
stays below `exp(-T)/T` while `2m ≤ T`. -/
theorem boys_asymptotic {T : ℝ} (hT : 0 < T) (G : ℕ → ℝ) (M : ℕ) (h0 : G 0 = √(π / T) / 2)
    (hG : ∀ k < M, G (k + 1) = (2 * k + 1) / (2 * T) * G k) (hM : 2 * (M : ℝ) ≤ T) :
    ∀ m ≤ M, 0 ≤ G m - boys m T ∧ G m - boys m T ≤ exp (-T) / T := by
  have e0 := boys_zero_asymptotic hT
  have half : exp (-T) / (2 * T) = exp (-T) / T / 2 := by ring
  have B : 0 ≤ exp (-T) / T := div_nonneg (exp_pos _).le hT.le
  intro m
  induction m with
  | zero => intro _; rw [h0]; exact ⟨e0.1, e0.2.trans (by rw [half]; linarith)⟩
  | succ m ih =>
    intro hm
    obtain ⟨l, u⟩ := ih (by omega)
    have c : (2 * (m : ℝ) + 1) / (2 * T) ≤ 1 / 2 := by
      have : ((m + 1 : ℕ) : ℝ) ≤ M := by exact_mod_cast hm
      push_cast at this
      rw [div_le_iff₀ (by positivity)]
      linarith
    have c0 : 0 ≤ (2 * (m : ℝ) + 1) / (2 * T) := by positivity
    have e : G (m + 1) - boys (m + 1) T
        = (2 * m + 1) / (2 * T) * (G m - boys m T) + exp (-T) / (2 * T) := by
      rw [hG m (by omega), boys_upward m hT.ne']
      ring
    rw [e, half]
    refine ⟨add_nonneg (mul_nonneg c0 l) (by linarith), ?_⟩
    have := mul_le_mul c u l (by norm_num : (0 : ℝ) ≤ 1 / 2)
    linarith

/-- A normalised combination of monomials of one total degree `L`, with the shell radial constant. `s k k'` gives
the half exponents of a pair of terms when all three sums are even; other pairs integrate to zero. The weight
`norm2` computed from the double factorials is exactly the squared norm, so dividing by its root normalises. -/
theorem shell_combination_normalised {α D : ℝ} (hα : 0 < α) (hD : 0 < D) {L : ℕ} {ι : Type*} (S : Finset ι)
    (c : ι → ℝ) (e : ι → Fin 3 → ℕ) (he : ∀ k ∈ S, ∑ i, e k i = L) (norm2 : ℝ) (hn : 0 < norm2)
    (h : norm2 = ∑ k ∈ S, ∑ k' ∈ S, if ∀ i, Even (e k i + e k' i)
      then c k * c k' * ((∏ i, ((e k i + e k' i - 1)‼ : ℝ)) / D) else 0) :
    ∫ v : Fin 3 → ℝ, ((2 * α / π) ^ ((3 : ℝ) / 4) * √((4 * α) ^ L / D) * (√norm2)⁻¹
        * ∑ k ∈ S, c k * ∏ i, (v i) ^ (e k i) * exp (-α * (v i) ^ 2)) ^ 2 = 1 := by
  set N := (2 * α / π) ^ ((3 : ℝ) / 4) * √((4 * α) ^ L / D) with hN
  have h2 : (0 : ℝ) < 2 * α := by positivity
  have pair : ∀ (k k' : ι) (v : Fin 3 → ℝ),
      (∏ i, (v i) ^ (e k i) * exp (-α * (v i) ^ 2)) * (∏ i, (v i) ^ (e k' i) * exp (-α * (v i) ^ 2))
        = ∏ i, (v i) ^ (e k i + e k' i) * exp (-(2 * α) * (v i) ^ 2) := by
    intro k k' v
    rw [← Finset.prod_mul_distrib]
    refine Finset.prod_congr rfl fun i _ => ?_
    rw [pow_add, show -(2 * α) * v i ^ 2 = -α * v i ^ 2 + -α * v i ^ 2 by ring, exp_add]
    ring
  have int : ∀ n : Fin 3 → ℕ, Integrable fun v : Fin 3 → ℝ => ∏ i, (v i) ^ (n i) * exp (-(2 * α) * (v i) ^ 2) :=
    fun n => Integrable.fintype_prod (f := fun i (x : ℝ) => x ^ (n i) * exp (-(2 * α) * x ^ 2))
      fun i => integrable_moment h2 (n i)
  have ex : ∀ v : Fin 3 → ℝ, (N * (√norm2)⁻¹ * ∑ k ∈ S, c k * ∏ i, (v i) ^ (e k i) * exp (-α * (v i) ^ 2)) ^ 2
      = ∑ k ∈ S, ∑ k' ∈ S, (N ^ 2 * norm2⁻¹ * (c k * c k'))
          * ∏ i, (v i) ^ (e k i + e k' i) * exp (-(2 * α) * (v i) ^ 2) := by
    intro v
    rw [mul_pow, mul_pow, inv_pow, sq_sqrt hn.le, sq (∑ k ∈ S, _), Finset.sum_mul_sum, Finset.mul_sum]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun k' _ => ?_
    rw [← pair]
    ring
  simp_rw [ex]
  rw [integral_finsetSum _ fun k _ => integrable_finsetSum _ fun k' _ => (int _).const_mul _]
  have val : ∀ k ∈ S, ∀ k' ∈ S, N ^ 2 * ∫ v : Fin 3 → ℝ, ∏ i, (v i) ^ (e k i + e k' i) * exp (-(2 * α) * (v i) ^ 2)
      = if ∀ i, Even (e k i + e k' i) then (∏ i, ((e k i + e k' i - 1)‼ : ℝ)) / D else 0 := by
    intro k hk k' hk'
    split_ifs with hev
    · choose s hs using hev
      have hs' : ∀ i, e k i + e k' i = 2 * s i := fun i => by rw [hs i, two_mul]
      rw [hN, shell_primitive_overlap hα hD (e k) (e k') (he k hk) (he k' hk') s hs']
      simp_rw [hs']
    · push Not at hev
      obtain ⟨i, hi⟩ := hev
      rw [integral_monomial_gauss_3d_odd h2 (fun i => e k i + e k' i) hi, mul_zero]
  have : ∑ k ∈ S, ∫ v : Fin 3 → ℝ, ∑ k' ∈ S, (N ^ 2 * norm2⁻¹ * (c k * c k'))
        * ∏ i, (v i) ^ (e k i + e k' i) * exp (-(2 * α) * (v i) ^ 2)
      = norm2⁻¹ * ∑ k ∈ S, ∑ k' ∈ S, if ∀ i, Even (e k i + e k' i)
          then c k * c k' * ((∏ i, ((e k i + e k' i - 1)‼ : ℝ)) / D) else 0 := by
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun k hk => ?_
    rw [integral_finsetSum _ fun k' _ => (int _).const_mul _, Finset.mul_sum]
    refine Finset.sum_congr rfl fun k' hk' => ?_
    have := val k hk k' hk'
    rw [integral_const_mul, show N ^ 2 * norm2⁻¹ * (c k * c k')
        * (∫ v : Fin 3 → ℝ, ∏ i, (v i) ^ (e k i + e k' i) * exp (-(2 * α) * (v i) ^ 2))
        = norm2⁻¹ * (c k * c k') * (N ^ 2
          * ∫ v : Fin 3 → ℝ, ∏ i, (v i) ^ (e k i + e k' i) * exp (-(2 * α) * (v i) ^ 2)) by ring, this]
    split_ifs <;> ring
  rw [this, ← h, inv_mul_cancel₀ hn.ne']

/-- Bounded by a multiple of a Gaussian about the origin. -/
def GaussBounded (f : R3 → ℝ) : Prop := ∃ c b : ℝ, 0 < b ∧ ∀ x, |f x| ≤ c * exp (-b * ‖x‖ ^ 2)

lemma gaussBounded_of_centre {f : R3 → ℝ} {c b : ℝ} (hb : 0 < b) (P : R3)
    (h : ∀ x, |f x| ≤ c * exp (-b * ‖x - P‖ ^ 2)) : GaussBounded f := by
  have hc : 0 ≤ c := nonneg_of_mul_nonneg_left ((abs_nonneg _).trans (h P)) (exp_pos _)
  refine ⟨c * exp (b * ‖P‖ ^ 2), b / 2, by positivity, fun x => (h x).trans ?_⟩
  rw [mul_assoc, ← exp_add]
  refine mul_le_mul_of_nonneg_left (exp_le_exp.2 ?_) hc
  have t : ‖x‖ ≤ ‖x - P‖ + ‖P‖ := by simpa using norm_add_le (x - P) P
  have t2 : ‖x‖ ^ 2 ≤ 2 * ‖x - P‖ ^ 2 + 2 * ‖P‖ ^ 2 := by
    nlinarith [pow_le_pow_left₀ (norm_nonneg x) t 2, sq_nonneg (‖x - P‖ - ‖P‖)]
  nlinarith [mul_le_mul_of_nonneg_left t2 hb.le]

lemma GaussBounded.add {f g : R3 → ℝ} (hf : GaussBounded f) (hg : GaussBounded g) :
    GaussBounded fun x => f x + g x := by
  obtain ⟨c, b, hb, h⟩ := hf
  obtain ⟨c', b', hb', h'⟩ := hg
  have hc : 0 ≤ c := nonneg_of_mul_nonneg_left ((abs_nonneg _).trans (h 0)) (exp_pos _)
  have hc' : 0 ≤ c' := nonneg_of_mul_nonneg_left ((abs_nonneg _).trans (h' 0)) (exp_pos _)
  refine ⟨c + c', min b b', lt_min hb hb', fun x => (abs_add_le _ _).trans ?_⟩
  rw [add_mul]
  refine add_le_add ((h x).trans ?_) ((h' x).trans ?_)
  · exact mul_le_mul_of_nonneg_left (exp_le_exp.2 (by
      nlinarith [mul_le_mul_of_nonneg_right (min_le_left b b') (sq_nonneg ‖x‖)])) hc
  · exact mul_le_mul_of_nonneg_left (exp_le_exp.2 (by
      nlinarith [mul_le_mul_of_nonneg_right (min_le_right b b') (sq_nonneg ‖x‖)])) hc'

lemma GaussBounded.const_mul {f : R3 → ℝ} (hf : GaussBounded f) (w : ℝ) : GaussBounded fun x => w * f x := by
  obtain ⟨c, b, hb, h⟩ := hf
  refine ⟨|w| * c, b, hb, fun x => ?_⟩
  rw [abs_mul, mul_assoc]
  exact mul_le_mul_of_nonneg_left (h x) (abs_nonneg _)

lemma GaussBounded.sum {ι : Type*} (s : Finset ι) {f : ι → R3 → ℝ} (h : ∀ k ∈ s, GaussBounded (f k)) :
    GaussBounded fun x => ∑ k ∈ s, f k x := by
  classical
  induction s using Finset.induction with
  | empty => exact ⟨0, 1, one_pos, by simp⟩
  | insert a s ha ih =>
    simp only [Finset.sum_insert ha]
    exact (h a (Finset.mem_insert_self _ _)).add (ih fun k hk => h k (Finset.mem_insert_of_mem hk))

lemma gaussBounded_lam {p : ℝ} (hp : 0 < p) (n : Fin 3 → ℕ) (P : Fin 3 → ℝ) : GaussBounded (lam p n P) := by
  obtain ⟨K, _, h⟩ := lam_bound hp n
  exact gaussBounded_of_centre (by positivity : 0 < p / 4) (WithLp.toLp 2 P) fun x => h P P x fun _ => by simp

lemma gaussBounded_pair {α β : ℝ} (h : 0 < α + β) (A B : Fin 3 → ℝ) (i j : Fin 3 → ℕ) :
    GaussBounded fun r => prim α A i r * prim β B j r := by
  simp_rw [prim_mul_prim h.ne']
  exact GaussBounded.sum _ fun n _ => (gaussBounded_lam h n _).const_mul _

/-- A contracted orbital-pair density: any finite combination of products of two primitives. -/
noncomputable def pairDensity {ι : Type*} (s : Finset ι) (w α β : ι → ℝ) (A B : ι → Fin 3 → ℝ)
    (i j : ι → Fin 3 → ℕ) (r : R3) : ℝ :=
  ∑ k ∈ s, w k * (prim (α k) (A k) (i k) r * prim (β k) (B k) (j k) r)

lemma measurable_pairDensity {ι : Type*} (s : Finset ι) (w α β : ι → ℝ) (A B : ι → Fin 3 → ℝ)
    (i j : ι → Fin 3 → ℕ) : Measurable (pairDensity s w α β A B i j) := by
  unfold pairDensity prim cgauss
  fun_prop

/-- The screening inequality for contracted Cartesian pair densities with positive exponent sums, with no
convergence hypothesis: `|(ab|cd)| ≤ √(ab|ab) √(cd|cd)`. -/
theorem pairDensity_schwarz {ι κ : Type*} (s : Finset ι) (w α β : ι → ℝ) (A B : ι → Fin 3 → ℝ)
    (i j : ι → Fin 3 → ℕ) (h : ∀ k ∈ s, 0 < α k + β k)
    (s' : Finset κ) (w' α' β' : κ → ℝ) (A' B' : κ → Fin 3 → ℝ) (i' j' : κ → Fin 3 → ℕ)
    (h' : ∀ k ∈ s', 0 < α' k + β' k) :
    |coulomb (pairDensity s w α β A B i j) (pairDensity s' w' α' β' A' B' i' j')|
      ≤ √(coulomb (pairDensity s w α β A B i j) (pairDensity s w α β A B i j))
        * √(coulomb (pairDensity s' w' α' β' A' B' i' j') (pairDensity s' w' α' β' A' B' i' j')) := by
  have conv : ∀ f : R3 → ℝ, Measurable f → GaussBounded f → CoulombIntegrable f f := by
    rintro f m ⟨c, b, hb, hf⟩
    exact coulombIntegrable_of_le_gauss m hb 0 (by simpa using hf)
  have m := measurable_pairDensity s w α β A B i j
  have m' := measurable_pairDensity s' w' α' β' A' B' i' j'
  exact coulomb_schwarz m m'
    (conv _ m (GaussBounded.sum _ fun k hk => (gaussBounded_pair (h k hk) _ _ _ _).const_mul _))
    (conv _ m' (GaussBounded.sum _ fun k hk => (gaussBounded_pair (h' k hk) _ _ _ _).const_mul _))

/-- The density-weighted quartet rule: contracting one quartet of integrals, each within `Q_ab Q_cd`, with density
elements of size at most `dmax`, gives at most (number of terms) times `Q_ab Q_cd dmax`. -/
theorem weighted_screening {ι : Type*} (S : Finset ι) (I D : ι → ℝ) {Q dmax : ℝ} (hQ : 0 ≤ Q)
    (hI : ∀ k ∈ S, |I k| ≤ Q) (hD : ∀ k ∈ S, |D k| ≤ dmax) :
    |∑ k ∈ S, I k * D k| ≤ S.card * (Q * dmax) := by
  refine (Finset.abs_sum_le_sum_abs _ _).trans ?_
  rw [← nsmul_eq_mul]
  refine Finset.sum_le_card_nsmul _ _ _ fun k hk => ?_
  rw [abs_mul]
  exact mul_le_mul (hI k hk) (hD k hk) (abs_nonneg _) hQ

end AimProofs.Integrals
