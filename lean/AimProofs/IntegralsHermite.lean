/- Copyright (C) 2026 Eric Brown -/
import AimProofs.IntegralsGaussian
import Mathlib.MeasureTheory.Group.Integral
import Mathlib.MeasureTheory.Measure.Haar.OfBasis

/-! Hermite Gaussians, the McMurchie-Davidson expansion coefficients by the code's recursion, and the overlap and
kinetic integrals obtained from them. -/

namespace AimProofs.Integrals

open Real MeasureTheory Polynomial

/-- The polynomial factor of the Hermite Gaussian of order `t` and exponent `p`. -/
noncomputable def hpoly (p : ℝ) : ℕ → ℝ[X]
  | 0 => 1
  | t + 1 => C (2 * p) * X * hpoly p t - derivative (hpoly p t)

theorem derivative_hpoly (p : ℝ) (t : ℕ) :
    derivative (hpoly p (t + 1)) = C (2 * p * (t + 1)) * hpoly p t := by
  induction t with
  | zero => simp [hpoly]
  | succ t ih =>
    have e : derivative (hpoly p (t + 1 + 1))
        = C (2 * p) * hpoly p (t + 1) + C (2 * p) * X * derivative (hpoly p (t + 1))
          - derivative (derivative (hpoly p (t + 1))) := by
      rw [hpoly, derivative_sub, derivative_mul, derivative_C_mul, derivative_X, mul_one]
    have r : hpoly p (t + 1) = C (2 * p) * X * hpoly p t - derivative (hpoly p t) := rfl
    have h2 : C (2 * p * ((t : ℝ) + 1)) = C (2 * p) * C ((t : ℝ) + 1) := map_mul _ _ _
    have h3 : C (2 * p * (((t + 1 : ℕ) : ℝ) + 1)) = C (2 * p) * (C ((t : ℝ) + 1) + 1) := by
      rw [map_mul C (2 * p), Nat.cast_add_one, map_add C ((t : ℝ) + 1), map_one]
    rw [e, ih, derivative_C_mul, h3, h2, r]
    ring

/-- `y H_t = H_{t+1}/(2p) + t H_{t-1}`. -/
theorem X_mul_hpoly {p : ℝ} (hp : p ≠ 0) (t : ℕ) :
    X * hpoly p t = C (1 / (2 * p)) * hpoly p (t + 1) + C (t : ℝ) * hpoly p (t - 1) := by
  have h1 : C (1 / (2 * p)) * C (2 * p) = 1 := by
    rw [← map_mul, one_div_mul_cancel (by simpa using hp), map_one]
  cases t with
  | zero =>
    simp only [hpoly, derivative_one, sub_zero, mul_one, Nat.cast_zero, map_zero, zero_mul, add_zero, zero_add]
    linear_combination (-X : ℝ[X]) * h1
  | succ t =>
    have r : hpoly p (t + 1 + 1)
        = C (2 * p) * X * hpoly p (t + 1) - derivative (hpoly p (t + 1)) := rfl
    rw [r, derivative_hpoly, Nat.add_sub_cancel, map_mul C (2 * p) ((t : ℝ) + 1), Nat.cast_add_one]
    linear_combination (C ((t : ℝ) + 1) * hpoly p t - X * hpoly p (t + 1)) * h1

/-- One raising step of the code's recursion, with `c = 1/(2p)` and `X` the distance `P - A` or `P - B`. -/
noncomputable def estep (c X : ℝ) (s : ℕ → ℝ) : ℕ → ℝ :=
  fun t => X * s t + (t + 1) * s (t + 1) + if 0 < t then c * s (t - 1) else 0

/-- The expansion coefficients `E[i][j][t]` in the code's order: raise `i` at `j = 0`, then raise `j`. -/
noncomputable def ecoef (p PA PB k : ℝ) (i j : ℕ) : ℕ → ℝ :=
  (estep (1 / (2 * p)) PB)^[j] ((estep (1 / (2 * p)) PA)^[i] fun t => if t = 0 then k else 0)

theorem ecoef_zero_zero (p PA PB k : ℝ) (t : ℕ) : ecoef p PA PB k 0 0 t = if t = 0 then k else 0 := rfl

theorem ecoef_succ_i (p PA PB k : ℝ) (i : ℕ) :
    ecoef p PA PB k (i + 1) 0 = estep (1 / (2 * p)) PA (ecoef p PA PB k i 0) := by
  simp [ecoef, Function.iterate_succ_apply']

theorem ecoef_succ_j (p PA PB k : ℝ) (i j : ℕ) :
    ecoef p PA PB k i (j + 1) = estep (1 / (2 * p)) PB (ecoef p PA PB k i j) := by
  simp [ecoef, Function.iterate_succ_apply']

lemma estep_support {c X : ℝ} {s : ℕ → ℝ} {n : ℕ} (h : ∀ t, n < t → s t = 0) :
    ∀ t, n + 1 < t → estep c X s t = 0 := by
  intro t ht
  rw [estep, h t (by omega), h (t + 1) (by omega), h (t - 1) (by omega)]
  simp

/-- The coefficients vanish above order `i + j`, as the zero-filled arrays of the code assume. -/
theorem ecoef_support (p PA PB k : ℝ) (i j t : ℕ) (h : i + j < t) : ecoef p PA PB k i j t = 0 := by
  induction j generalizing t with
  | zero =>
    induction i generalizing t with
    | zero => rw [ecoef_zero_zero, if_neg (by omega)]
    | succ i ih =>
      rw [ecoef_succ_i]
      exact estep_support (n := i) (fun u hu => ih u (by omega)) t (by omega)
  | succ j ih =>
    rw [ecoef_succ_j]
    exact estep_support (n := i + j) ih t (by omega)

lemma estep_expand {p : ℝ} (hp : p ≠ 0) (a : ℝ) (s : ℕ → ℝ) (n : ℕ) (hs : ∀ t, n < t → s t = 0) :
    (X + C a) * ∑ t ∈ Finset.range (n + 1), C (s t) * hpoly p t
      = ∑ t ∈ Finset.range (n + 2), C (estep (1 / (2 * p)) a s t) * hpoly p t := by
  have e1 : ∑ t ∈ Finset.range (n + 2), C (a * s t) * hpoly p t
      = ∑ t ∈ Finset.range (n + 1), C (a * s t) * hpoly p t := by
    rw [Finset.sum_range_succ, hs (n + 1) (by omega)]
    simp
  have e2 : ∑ t ∈ Finset.range (n + 2), C (((t : ℝ) + 1) * s (t + 1)) * hpoly p t
      = ∑ t ∈ Finset.range (n + 1), C ((t : ℝ) * s t) * hpoly p (t - 1) := by
    have h := Finset.sum_range_succ' (fun t => C ((t : ℝ) * s t) * hpoly p (t - 1)) (n + 2)
    rw [Finset.sum_range_succ, Finset.sum_range_succ, hs (n + 1) (by omega), hs (n + 2) (by omega)] at h
    simpa using h.symm
  have e3 : ∑ t ∈ Finset.range (n + 2), C (if 0 < t then 1 / (2 * p) * s (t - 1) else 0) * hpoly p t
      = ∑ t ∈ Finset.range (n + 1), C (1 / (2 * p) * s t) * hpoly p (t + 1) := by
    rw [Finset.sum_range_succ']
    simp
  simp only [estep, map_add C, add_mul (R := ℝ[X]), Finset.sum_add_distrib]
  rw [e1, e2, e3, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib, Finset.mul_sum, Finset.mul_sum,
    ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun t _ => ?_
  simp only [map_mul C]
  linear_combination C (s t) * X_mul_hpoly hp t

/-- The expansion theorem: the product of the two monomials, times `k`, is the Hermite sum with the coefficients of
the recursion. Here `y = x - P`, so `y + PA = x - A` when `PA = P - A`. -/
theorem hermite_expansion {p : ℝ} (hp : p ≠ 0) (PA PB k : ℝ) (i j : ℕ) :
    C k * (X + C PA) ^ i * (X + C PB) ^ j
      = ∑ t ∈ Finset.range (i + j + 1), C (ecoef p PA PB k i j t) * hpoly p t := by
  induction j with
  | zero =>
    induction i with
    | zero => simp [ecoef_zero_zero, hpoly]
    | succ i ih =>
      rw [pow_zero, mul_one] at ih ⊢
      rw [ecoef_succ_i, show i + 1 + 0 + 1 = i + 2 from rfl,
        ← estep_expand hp PA _ i (fun t ht => ecoef_support p PA PB k i 0 t (by omega))]
      rw [show i + 0 + 1 = i + 1 from rfl] at ih
      rw [← ih, pow_succ]
      ring
  | succ j ih =>
    rw [ecoef_succ_j, show i + (j + 1) + 1 = i + j + 2 from rfl,
      ← estep_expand hp PB _ (i + j) (fun t ht => ecoef_support p PA PB k i j t ht), ← ih, pow_succ]
    ring

/-- The Hermite Gaussian of order `t` centred at `P`. -/
noncomputable def hgauss (p : ℝ) (t : ℕ) (P x : ℝ) : ℝ := aeval (x - P) (hpoly p t) * exp (-p * (x - P) ^ 2)

/-- Differentiating with respect to the centre raises the order: `Λ_t` is the `t`-th derivative of `Λ_0`. -/
theorem hasDerivAt_hgauss_centre (p : ℝ) (t : ℕ) (P x : ℝ) :
    HasDerivAt (fun P => hgauss p t P x) (hgauss p (t + 1) P x) P := by
  have h := (hasDerivAt_poly_gauss p (hpoly p t) (x - P)).comp P ((hasDerivAt_id P).const_sub x)
  refine h.congr_deriv ?_
  rw [hgauss, hpoly]
  simp only [coe_aeval_eq_eval, eval_sub]
  ring

theorem iteratedDeriv_hgauss (p : ℝ) (t : ℕ) (x : ℝ) :
    iteratedDeriv t (fun P => hgauss p 0 P x) = fun P => hgauss p t P x := by
  induction t with
  | zero => simp
  | succ t ih =>
    rw [iteratedDeriv_succ, ih]
    exact funext fun P => (hasDerivAt_hgauss_centre p t P x).deriv

theorem integrable_hgauss {p : ℝ} (hp : 0 < p) (t : ℕ) (P : ℝ) : Integrable (hgauss p t P) :=
  (integrable_poly_gauss hp (hpoly p t)).comp_sub_right P

/-- Only the order-zero Hermite Gaussian has a non-zero integral. -/
theorem integral_hgauss {p : ℝ} (hp : 0 < p) (t : ℕ) (P : ℝ) :
    ∫ x, hgauss p t P x = if t = 0 then √(π / p) else 0 := by
  unfold hgauss
  rw [integral_sub_right_eq_self (fun y => aeval y (hpoly p t) * exp (-p * y ^ 2)) P]
  cases t with
  | zero => simpa [hpoly] using integral_gaussian p
  | succ t =>
    have h := integral_deriv_poly_gauss hp (hpoly p t)
    have e : derivative (hpoly p t) - C (2 * p) * X * hpoly p t = -hpoly p (t + 1) := by
      rw [hpoly]; ring
    simp_rw [e, map_neg, neg_mul, integral_neg, neg_eq_zero] at h
    simpa [neg_mul] using h

/-- A product of two one-dimensional Cartesian Gaussians written in Hermite Gaussians about `P`. -/
theorem product_hermite {α β : ℝ} (h : α + β ≠ 0) (A B x : ℝ) (i j : ℕ) :
    (x - A) ^ i * exp (-α * (x - A) ^ 2) * ((x - B) ^ j * exp (-β * (x - B) ^ 2))
      = ∑ t ∈ Finset.range (i + j + 1),
          ecoef (α + β) ((α * A + β * B) / (α + β) - A) ((α * A + β * B) / (α + β) - B)
              (exp (-(α * β / (α + β)) * (A - B) ^ 2)) i j t
            * hgauss (α + β) t ((α * A + β * B) / (α + β)) x := by
  set P := (α * A + β * B) / (α + β) with hP
  set k := exp (-(α * β / (α + β)) * (A - B) ^ 2) with hk
  have e := congrArg (aeval (x - P)) (hermite_expansion h (P - A) (P - B) k i j)
  simp only [coe_aeval_eq_eval, eval_mul, eval_C, eval_pow, eval_add, eval_X, eval_finsetSum,
    show x - P + (P - A) = x - A by ring, show x - P + (P - B) = x - B by ring] at e
  have g := gaussian_product_1d h A B x
  rw [← hP, ← hk] at g
  rw [show (x - A) ^ i * exp (-α * (x - A) ^ 2) * ((x - B) ^ j * exp (-β * (x - B) ^ 2))
      = (x - A) ^ i * (x - B) ^ j * (exp (-α * (x - A) ^ 2) * exp (-β * (x - B) ^ 2)) by ring, g,
    show (x - A) ^ i * (x - B) ^ j * (k * exp (-(α + β) * (x - P) ^ 2))
      = k * (x - A) ^ i * (x - B) ^ j * exp (-(α + β) * (x - P) ^ 2) by ring, e, Finset.sum_mul]
  exact Finset.sum_congr rfl fun t _ => by rw [hgauss, coe_aeval_eq_eval, mul_assoc]

/-- A one-dimensional Cartesian Gaussian. -/
noncomputable def cgauss (α A : ℝ) (i : ℕ) (x : ℝ) : ℝ := (x - A) ^ i * exp (-α * (x - A) ^ 2)

/-- The `E_0` coefficient of the pair, with the code's `P`, `PA`, `PB` and `k_AB`. -/
noncomputable def pairE0 (α β A B : ℝ) (i j : ℕ) : ℝ :=
  ecoef (α + β) ((α * A + β * B) / (α + β) - A) ((α * A + β * B) / (α + β) - B)
    (exp (-(α * β / (α + β)) * (A - B) ^ 2)) i j 0

theorem integrable_cgauss_mul {α β : ℝ} (h : 0 < α + β) (A B : ℝ) (i j : ℕ) :
    Integrable fun x => cgauss α A i x * cgauss β B j x := by
  unfold cgauss
  simp_rw [product_hermite h.ne']
  exact integrable_finsetSum _ fun t _ => (integrable_hgauss h t _).const_mul _

/-- The one-dimensional overlap is `E_0 √(π/p)`. -/
theorem overlap_1d {α β : ℝ} (h : 0 < α + β) (A B : ℝ) (i j : ℕ) :
    ∫ x, cgauss α A i x * cgauss β B j x = pairE0 α β A B i j * √(π / (α + β)) := by
  unfold cgauss pairE0
  simp_rw [product_hermite h.ne']
  rw [integral_finsetSum _ fun t _ => (integrable_hgauss h t _).const_mul _]
  simp_rw [integral_const_mul, integral_hgauss h]
  simp

/-- The three-dimensional overlap of two primitive Cartesian Gaussians factorises. -/
theorem overlap_3d {α β : ℝ} (h : 0 < α + β) (A B : Fin 3 → ℝ) (i j : Fin 3 → ℕ) :
    ∫ v : Fin 3 → ℝ, ∏ d, cgauss α (A d) (i d) (v d) * cgauss β (B d) (j d) (v d)
      = ∏ d, pairE0 α β (A d) (B d) (i d) (j d) * √(π / (α + β)) := by
  rw [integral_fintype_prod_volume_eq_prod
    (fun d (x : ℝ) => cgauss α (A d) (i d) x * cgauss β (B d) (j d) x)]
  exact Finset.prod_congr rfl fun d _ => overlap_1d h _ _ _ _

/-- First derivative of a one-dimensional Cartesian Gaussian. -/
noncomputable def cgauss' (β B : ℝ) (j : ℕ) (x : ℝ) : ℝ :=
  aeval (x - B) (derivative (X ^ j) - C (2 * β) * X * X ^ j : ℝ[X]) * exp (-β * (x - B) ^ 2)

theorem hasDerivAt_cgauss (β B : ℝ) (j : ℕ) (x : ℝ) : HasDerivAt (cgauss β B j) (cgauss' β B j x) x := by
  have h := (hasDerivAt_poly_gauss β (X ^ j) (x - B)).comp x ((hasDerivAt_id x).sub_const B)
  simp only [coe_aeval_eq_eval, eval_pow, eval_X, mul_one] at h
  exact h

/-- `-(1/2) g_j'' = β(2j+1) g_j - 2β² g_{j+2} - (j(j-1)/2) g_{j-2}`, the combination in the kinetic code. -/
theorem kinetic_pointwise (β B : ℝ) (j : ℕ) (x : ℝ) :
    HasDerivAt (cgauss' β B j)
      (-2 * (β * (2 * j + 1) * cgauss β B j x - 2 * β ^ 2 * cgauss β B (j + 2) x
        - (j : ℝ) * (j - 1) / 2 * cgauss β B (j - 2) x)) x := by
  have h := (hasDerivAt_poly_gauss β (derivative (X ^ j) - C (2 * β) * X * X ^ j) (x - B)).comp x
    ((hasDerivAt_id x).sub_const B)
  rw [mul_one] at h
  refine h.congr_deriv ?_
  unfold cgauss
  simp only [coe_aeval_eq_eval]
  match j with
  | 0 => simp; ring
  | 1 => simp; ring
  | n + 2 =>
    simp only [derivative_sub, derivative_mul, derivative_C, derivative_X, derivative_X_pow, eval_sub,
      eval_add, eval_mul, eval_C, eval_X, eval_pow, zero_mul, zero_add, mul_one, Nat.add_sub_cancel,
      show n + 2 - 1 = n + 1 from rfl, Nat.cast_add, Nat.cast_one, Nat.cast_ofNat]
    ring

/-- The one-dimensional kinetic integral from overlap coefficients, in the code's form. -/
theorem kinetic_1d {α β : ℝ} (h : 0 < α + β) (A B : ℝ) (i j : ℕ) :
    ∫ x, cgauss α A i x * (-(1 / 2) * deriv (deriv (cgauss β B j)) x)
      = (β * (2 * j + 1) * pairE0 α β A B i j - 2 * β ^ 2 * pairE0 α β A B i (j + 2)
          - (j : ℝ) * (j - 1) / 2 * pairE0 α β A B i (j - 2)) * √(π / (α + β)) := by
  have d1 : deriv (cgauss β B j) = cgauss' β B j := funext fun x => (hasDerivAt_cgauss β B j x).deriv
  have e : ∀ x, cgauss α A i x * (-(1 / 2) * deriv (deriv (cgauss β B j)) x)
      = β * (2 * j + 1) * (cgauss α A i x * cgauss β B j x)
        - 2 * β ^ 2 * (cgauss α A i x * cgauss β B (j + 2) x)
        - (j : ℝ) * (j - 1) / 2 * (cgauss α A i x * cgauss β B (j - 2) x) := by
    intro x
    rw [d1, (kinetic_pointwise β B j x).deriv]
    ring
  simp_rw [e]
  have I := fun m => integrable_cgauss_mul h A B i m
  have I1 := (I j).const_mul (β * (2 * j + 1))
  have I2 := (I (j + 2)).const_mul (2 * β ^ 2)
  have I3 := (I (j - 2)).const_mul ((j : ℝ) * (j - 1) / 2)
  rw [integral_sub (by exact I1.sub I2) I3, integral_sub I1 I2, integral_const_mul, integral_const_mul,
    integral_const_mul, overlap_1d h, overlap_1d h, overlap_1d h]
  ring

end AimProofs.Integrals
