/- Copyright (C) 2026 Eric Brown -/
/-
Rational interval arithmetic with outward rounding, and an enclosure of the real exponential at rational points,
written so that the Lean kernel can run it. Used by the certificate checker.
-/
import Mathlib.Analysis.Complex.Exponential
import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Algebra.Order.Floor.Ring
import Mathlib.Data.Rat.Floor
import Mathlib.Data.Rat.Cast.Order
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum

namespace AimProofs.Certify

/-- A pair of rational end points. Nothing requires `lo ≤ hi`. -/
structure Iv where
  lo : ℚ
  hi : ℚ

namespace Iv

/-- The real number `x` lies between the end points. -/
def Mem (x : ℝ) (I : Iv) : Prop := (I.lo : ℝ) ≤ x ∧ x ≤ (I.hi : ℝ)

/-- A single rational number. -/
def pt (q : ℚ) : Iv := ⟨q, q⟩

/-- Sum. -/
def add (I J : Iv) : Iv := ⟨I.lo + J.lo, I.hi + J.hi⟩

/-- Negative. -/
def neg (I : Iv) : Iv := ⟨-I.hi, -I.lo⟩

/-- Product with a rational constant. -/
def smul (q : ℚ) (I : Iv) : Iv := if 0 ≤ q then ⟨q * I.lo, q * I.hi⟩ else ⟨q * I.hi, q * I.lo⟩

/-- Product: the extremes of the four products of end points. -/
def mul (I J : Iv) : Iv :=
  ⟨min (min (I.lo * J.lo) (I.lo * J.hi)) (min (I.hi * J.lo) (I.hi * J.hi)),
   max (max (I.lo * J.lo) (I.lo * J.hi)) (max (I.hi * J.lo) (I.hi * J.hi))⟩

/-- Finite sum. -/
def sum {n : ℕ} (f : Fin n → Iv) : Iv := ⟨∑ i, (f i).lo, ∑ i, (f i).hi⟩

/-- An upper bound for the absolute value of the members. -/
def mag (I : Iv) : ℚ := max (-I.lo) I.hi

/-- A lower bound for the absolute value of the members; it is not positive when zero is inside. -/
def mig (I : Iv) : ℚ := max I.lo (-I.hi)

/-- Square, using that squares are not negative. -/
def sq (I : Iv) : Iv := ⟨(max (mig I) 0) ^ 2, (mag I) ^ 2⟩

/-- Denominator used for outward rounding. -/
def scale : ℚ := 1000000000

/-- Outward rounding to multiples of `1 / scale`. -/
def round (I : Iv) : Iv := ⟨(⌊I.lo * scale⌋ : ℚ) / scale, (⌈I.hi * scale⌉ : ℚ) / scale⟩

theorem mem_pt (q : ℚ) : Mem (q : ℝ) (pt q) := ⟨le_rfl, le_rfl⟩

theorem mem_add {x y : ℝ} {I J : Iv} (hx : Mem x I) (hy : Mem y J) : Mem (x + y) (add I J) := by
  simp only [Mem, add, Rat.cast_add]
  exact ⟨add_le_add hx.1 hy.1, add_le_add hx.2 hy.2⟩

theorem mem_neg {x : ℝ} {I : Iv} (hx : Mem x I) : Mem (-x) (neg I) := by
  simp only [Mem, neg, Rat.cast_neg]
  exact ⟨neg_le_neg hx.2, neg_le_neg hx.1⟩

theorem mem_smul (q : ℚ) {x : ℝ} {I : Iv} (hx : Mem x I) : Mem ((q : ℝ) * x) (smul q I) := by
  unfold smul Mem
  split_ifs with h
  · have h' : (0 : ℝ) ≤ q := by exact_mod_cast h
    simp only [Rat.cast_mul]
    exact ⟨mul_le_mul_of_nonneg_left hx.1 h', mul_le_mul_of_nonneg_left hx.2 h'⟩
  · have h' : (q : ℝ) ≤ 0 := by exact_mod_cast (not_le.1 h).le
    simp only [Rat.cast_mul]
    exact ⟨mul_le_mul_of_nonpos_left hx.2 h', mul_le_mul_of_nonpos_left hx.1 h'⟩

/-- A linear function on a segment lies between its values at the ends. -/
theorem between {a b x c : ℝ} (ha : a ≤ x) (hb : x ≤ b) :
    min (a * c) (b * c) ≤ x * c ∧ x * c ≤ max (a * c) (b * c) := by
  rcases le_total 0 c with h | h
  · exact ⟨(min_le_left _ _).trans (mul_le_mul_of_nonneg_right ha h),
      (mul_le_mul_of_nonneg_right hb h).trans (le_max_right _ _)⟩
  · exact ⟨(min_le_right _ _).trans (mul_le_mul_of_nonpos_right hb h),
      (mul_le_mul_of_nonpos_right ha h).trans (le_max_left _ _)⟩

theorem mem_mul {x y : ℝ} {I J : Iv} (hx : Mem x I) (hy : Mem y J) : Mem (x * y) (mul I J) := by
  have h : min ((I.lo : ℝ) * y) ((I.hi : ℝ) * y) ≤ x * y ∧ x * y ≤ max ((I.lo : ℝ) * y) ((I.hi : ℝ) * y) :=
    between hx.1 hx.2
  have h1 : ∀ c : ℝ, min (c * (J.lo : ℝ)) (c * (J.hi : ℝ)) ≤ c * y ∧ c * y ≤ max (c * (J.lo : ℝ)) (c * (J.hi : ℝ)) := by
    intro c
    simp only [mul_comm c]
    exact between hy.1 hy.2
  simp only [Mem, mul, Rat.cast_min, Rat.cast_max, Rat.cast_mul]
  exact ⟨(min_le_min (h1 _).1 (h1 _).1).trans h.1, h.2.trans (max_le_max (h1 _).2 (h1 _).2)⟩

theorem mem_sum {n : ℕ} {x : Fin n → ℝ} {f : Fin n → Iv} (h : ∀ i, Mem (x i) (f i)) :
    Mem (∑ i, x i) (sum f) := by
  simp only [Mem, sum, Rat.cast_sum]
  exact ⟨Finset.sum_le_sum fun i _ => (h i).1, Finset.sum_le_sum fun i _ => (h i).2⟩

theorem abs_le_mag {x : ℝ} {I : Iv} (h : Mem x I) : |x| ≤ (mag I : ℝ) := by
  simp only [mag, Rat.cast_max, Rat.cast_neg]
  exact abs_le'.2 ⟨h.2.trans (le_max_right _ _), (neg_le_neg h.1).trans (le_max_left _ _)⟩

theorem mig_le_abs {x : ℝ} {I : Iv} (h : Mem x I) : (mig I : ℝ) ≤ |x| := by
  simp only [mig, Rat.cast_max, Rat.cast_neg]
  exact max_le (h.1.trans (le_abs_self x)) ((neg_le_neg h.2).trans (neg_le_abs x))

theorem mem_sq {x : ℝ} {I : Iv} (h : Mem x I) : Mem (x ^ 2) (sq I) := by
  rw [Mem, ← sq_abs x]
  constructor
  · show (((max (mig I) 0) ^ 2 : ℚ) : ℝ) ≤ |x| ^ 2
    rw [Rat.cast_pow, Rat.cast_max, Rat.cast_zero]
    exact pow_le_pow_left₀ (le_max_right _ _) (max_le (mig_le_abs h) (abs_nonneg _)) 2
  · show |x| ^ 2 ≤ (((mag I) ^ 2 : ℚ) : ℝ)
    rw [Rat.cast_pow]
    exact pow_le_pow_left₀ (abs_nonneg _) (abs_le_mag h) 2

theorem mem_round {x : ℝ} {I : Iv} (h : Mem x I) : Mem x (round I) := by
  have hs : (0 : ℚ) < scale := by norm_num [scale]
  have h1 : (⌊I.lo * scale⌋ : ℚ) / scale ≤ I.lo := (div_le_iff₀ hs).2 (Int.floor_le _)
  have h2 : I.hi ≤ (⌈I.hi * scale⌉ : ℚ) / scale := (le_div_iff₀ hs).2 (Int.le_ceil _)
  exact ⟨le_trans (Rat.cast_le.2 h1) h.1, le_trans h.2 (Rat.cast_le.2 h2)⟩

/-- Taylor sum of the exponential, terms of degree below 8, in Horner form. -/
def taylor (t : ℚ) : ℚ :=
  1 + t * (1 + t / 2 * (1 + t / 3 * (1 + t / 4 * (1 + t / 5 * (1 + t / 6 * (1 + t / 7))))))

/-- Bound for the Taylor remainder when `|t| ≤ 1`. -/
def remainder (t : ℚ) : ℚ := |t| ^ 8 * (9 / (40320 * 8))

/-- One squaring step of an enclosure of a non-negative number. -/
def square (I : Iv) : Iv := round ⟨(max I.lo 0) ^ 2, I.hi ^ 2⟩

/-- Enclosure of `exp q` for rational `q`. For `|q| ≤ 8`: Taylor at `q / 8`, then three squarings. Outside that range
only the crude bounds `[0, 1]` (negative `q`) or `[0, 3 ^ ⌈q⌉]`. -/
def expPt (q : ℚ) : Iv :=
  if |q| ≤ 8 then
    square (square (square (round ⟨taylor (q / 8) - remainder (q / 8), taylor (q / 8) + remainder (q / 8)⟩)))
  else if q ≤ 0 then ⟨0, 1⟩ else ⟨0, 3 ^ ⌈q⌉.toNat⟩

/-- Enclosure of the exponential over an interval, by monotonicity. -/
def exp (I : Iv) : Iv := ⟨(expPt I.lo).lo, (expPt I.hi).hi⟩

theorem mem_taylor {t : ℚ} (ht : |t| ≤ 1) :
    Mem (Real.exp t) ⟨taylor t - remainder t, taylor t + remainder t⟩ := by
  have ht' : |(t : ℝ)| ≤ 1 := by exact_mod_cast ht
  have h := Real.exp_bound ht' (n := 8) (by norm_num)
  have e1 : (∑ m ∈ Finset.range 8, (t : ℝ) ^ m / m.factorial) = (taylor t : ℝ) := by
    simp only [Finset.sum_range_succ, Finset.sum_range_zero, taylor, Nat.factorial]
    push_cast
    ring
  have e2 : |(t : ℝ)| ^ 8 * ((Nat.succ 8 : ℕ) / ((Nat.factorial 8 : ℕ) * (8 : ℕ) : ℝ)) = (remainder t : ℝ) := by
    simp only [remainder, Nat.factorial]
    push_cast
    ring
  rw [e1] at h
  have h' := abs_le.1 (h.trans_eq e2)
  simp only [Mem, Rat.cast_sub, Rat.cast_add]
  exact ⟨by linarith [h'.1], by linarith [h'.2]⟩

theorem mem_square {y : ℝ} {I : Iv} (hy : 0 ≤ y) (h : Mem y I) : Mem (y ^ 2) (square I) := by
  refine mem_round ⟨?_, ?_⟩
  · have : ((max I.lo 0 : ℚ) : ℝ) ≤ y := by
      rw [Rat.cast_max, Rat.cast_zero]
      exact max_le h.1 hy
    rw [Rat.cast_pow]
    refine pow_le_pow_left₀ ?_ this 2
    exact_mod_cast le_max_right I.lo 0
  · show y ^ 2 ≤ ((I.hi ^ 2 : ℚ) : ℝ)
    rw [Rat.cast_pow]
    exact pow_le_pow_left₀ hy h.2 2

theorem mem_expPt (q : ℚ) : Mem (Real.exp q) (expPt q) := by
  unfold expPt
  split_ifs with h h0
  · have ht : |q / 8| ≤ 1 := by
      rw [abs_div, abs_of_pos (by norm_num : (0 : ℚ) < 8), div_le_one (by norm_num)]
      exact h
    have a := mem_round (mem_taylor ht)
    have b := mem_square (Real.exp_pos _).le a
    have c := mem_square (sq_nonneg _) b
    have d := mem_square (sq_nonneg _) c
    have e : Real.exp q = ((Real.exp ((q / 8 : ℚ) : ℝ) ^ 2) ^ 2) ^ 2 := by
      rw [← pow_mul, ← pow_mul, ← Real.exp_nat_mul]
      push_cast
      ring_nf
    rw [e]
    exact d
  · refine ⟨by simpa using (Real.exp_pos _).le, ?_⟩
    have : (q : ℝ) ≤ 0 := by exact_mod_cast h0
    simpa using Real.exp_le_one_iff.2 this
  · refine ⟨by simpa using (Real.exp_pos _).le, ?_⟩
    have hq : (q : ℝ) ≤ (⌈q⌉.toNat : ℝ) := by
      have h1 : q ≤ (⌈q⌉.toNat : ℚ) := by
        refine (Int.le_ceil q).trans ?_
        exact_mod_cast Int.self_le_toNat ⌈q⌉
      exact_mod_cast h1
    show Real.exp q ≤ (((3 : ℚ) ^ ⌈q⌉.toNat : ℚ) : ℝ)
    rw [Rat.cast_pow]
    refine (Real.exp_le_exp.2 hq).trans ?_
    rw [← Real.exp_one_pow]
    exact pow_le_pow_left₀ (Real.exp_pos 1).le (by exact_mod_cast Real.exp_one_lt_three.le) _

theorem mem_exp {x : ℝ} {I : Iv} (h : Mem x I) : Mem (Real.exp x) (exp I) :=
  ⟨(mem_expPt I.lo).1.trans (Real.exp_le_exp.2 h.1), (Real.exp_le_exp.2 h.2).trans (mem_expPt I.hi).2⟩

end Iv

end AimProofs.Certify
