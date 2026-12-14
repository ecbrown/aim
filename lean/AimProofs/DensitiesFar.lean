/- Copyright (C) 2026 Eric Brown -/
/-
Register F7 (the gradient points inward outside some ball) and countability of the critical set for Gaussian
densities: two sufficient conditions for F7, and counterexamples when they fail.
-/
import AimProofs.DensitiesBridge

open Matrix Set Filter MeasureTheory
open scoped Topology

namespace AimProofs.Densities

open AimProofs.Certify (dotL dotL_apply jac)

variable {n P M : ℕ}

/-! ### Sufficient condition 1: one orbital with nonnegative coefficients on s primitives -/

theorem Prim.eval_zero_s {g : Prim n} (h : g.l = 0) (x : Fin n → ℝ) :
    g.value 0 x = Real.exp (-(g.α * ∑ k, (x k - g.A k) ^ 2)) := by
  rw [g.eval_zero x, h]
  simp

theorem Prim.eval_grad_s {g : Prim n} (h : g.l = 0) (x : Fin n → ℝ) (k : Fin n) :
    g.value (bump 0 k) x = -(2 * g.α * (x k - g.A k)) * g.value 0 x := by
  rw [Prim.value, Prim.value, ← Finset.prod_erase_mul _ _ (Finset.mem_univ k),
    ← Finset.prod_erase_mul _ (fun j => fac (g.l j) g.α ((0 : Fin n → ℕ) j) (x j - g.A j)) (Finset.mem_univ k)]
  have e : ∏ j ∈ Finset.univ.erase k, fac (g.l j) g.α (bump 0 k j) (x j - g.A j) =
      ∏ j ∈ Finset.univ.erase k, fac (g.l j) g.α ((0 : Fin n → ℕ) j) (x j - g.A j) :=
    Finset.prod_congr rfl fun j hj => by rw [bump, Function.update_of_ne (Finset.ne_of_mem_erase hj)]
  rw [e]
  have f : fac (g.l k) g.α (bump 0 k k) (x k - g.A k) =
      -(2 * g.α * (x k - g.A k)) * fac (g.l k) g.α ((0 : Fin n → ℕ) k) (x k - g.A k) := by
    rw [bump, Function.update_self]
    simp only [h, Pi.zero_apply, zero_add, fac, CharP.cast_eq_zero, zero_mul, zero_sub, pow_zero, pow_one]
    ring
  rw [f]
  ring

namespace Orbitals

variable (S : Orbitals n P M)

/-- All primitives are s type with positive exponent, all coefficients are nonnegative, each orbital has a positive
one, occupations are positive and there is an orbital. -/
structure PositiveS : Prop where
  s : ∀ p, (S.g p).l = 0
  exp : ∀ p, 0 < (S.g p).α
  coef : ∀ i p, 0 ≤ S.c i p
  some : ∀ i, ∃ p, 0 < S.c i p
  occ : ∀ i, 0 < S.occ i
  orbital : 0 < M

variable {S}

theorem PositiveS.orb_pos (h : S.PositiveS) (i : Fin M) (x : Fin n → ℝ) : 0 < S.orb i 0 x := by
  obtain ⟨p, hp⟩ := h.some i
  refine Finset.sum_pos' (fun q _ => mul_nonneg (h.coef i q) ?_) ⟨p, Finset.mem_univ p, mul_pos hp ?_⟩ <;>
    rw [Prim.eval_zero_s (h.s _)]
  · exact (Real.exp_pos _).le
  · exact Real.exp_pos _

theorem PositiveS.rho_pos (h : S.PositiveS) (x : Fin n → ℝ) : 0 < S.rho x := by
  have : Nonempty (Fin M) := ⟨⟨0, h.orbital⟩⟩
  exact Finset.sum_pos (fun i _ => mul_pos (h.occ i) (pow_pos (h.orb_pos i x) 2)) Finset.univ_nonempty

/-- Beyond the ball of radius `R` about the origin, which contains all centres strictly, every orbital and hence the
density decreases along the radius. -/
theorem PositiveS.inward (h : S.PositiveS) {R : ℝ} (R0 : 0 ≤ R) (hA : ∀ p, ∑ k, (S.g p).A k ^ 2 < R ^ 2)
    {x : Fin n → ℝ} (hx : R ^ 2 ≤ ∑ k, x k ^ 2) : ∑ k, S.drho x k * x k < 0 := by
  have prim : ∀ p, ∑ k, (S.g p).value (bump 0 k) x * x k < 0 := by
    intro p
    have inner : 0 < ∑ k, (x k - (S.g p).A k) * x k := by
      have two : ∑ k, (x k - (S.g p).A k) * x k =
          (∑ k, x k ^ 2 - ∑ k, (S.g p).A k ^ 2) / 2 + (∑ k, (x k - (S.g p).A k) ^ 2) / 2 := by
        rw [← Finset.sum_sub_distrib, Finset.sum_div, Finset.sum_div, ← Finset.sum_add_distrib]
        exact Finset.sum_congr rfl fun k _ => by ring
      have := Finset.sum_nonneg (s := Finset.univ) fun k (_ : k ∈ Finset.univ) => sq_nonneg (x k - (S.g p).A k)
      have := hA p
      rw [two]
      linarith
    have e : ∑ k, (S.g p).value (bump 0 k) x * x k =
        -(2 * (S.g p).α * (S.g p).value 0 x) * ∑ k, (x k - (S.g p).A k) * x k := by
      rw [Finset.mul_sum]
      exact Finset.sum_congr rfl fun k _ => by rw [Prim.eval_grad_s (h.s p)]; ring
    rw [e]
    refine mul_neg_of_neg_of_pos (neg_neg_of_pos (mul_pos (mul_pos two_pos (h.exp p)) ?_)) inner
    rw [Prim.eval_zero_s (h.s p)]
    exact Real.exp_pos _
  have orb : ∀ i, ∑ k, S.orb i (bump 0 k) x * x k < 0 := by
    intro i
    have e : ∑ k, S.orb i (bump 0 k) x * x k = ∑ p, S.c i p * ∑ k, (S.g p).value (bump 0 k) x * x k := by
      simp only [Orbitals.orb, Finset.sum_mul, Finset.mul_sum]
      rw [Finset.sum_comm]
      exact Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => by ring
    rw [e]
    obtain ⟨p, hp⟩ := h.some i
    exact Finset.sum_neg' (fun q _ => mul_nonpos_of_nonneg_of_nonpos (h.coef i q) (prim q).le)
      ⟨p, Finset.mem_univ p, mul_neg_of_pos_of_neg hp (prim p)⟩
  have e : ∑ k, S.drho x k * x k = ∑ i, 2 * S.occ i * S.orb i 0 x * ∑ k, S.orb i (bump 0 k) x * x k := by
    simp only [Orbitals.drho, Finset.sum_mul, Finset.mul_sum]
    rw [Finset.sum_comm]
    exact Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => by ring
  rw [e]
  have : Nonempty (Fin M) := ⟨⟨0, h.orbital⟩⟩
  exact Finset.sum_neg (fun i _ => mul_neg_of_pos_of_neg
    (mul_pos (mul_pos two_pos (h.occ i)) (h.orb_pos i x)) (orb i)) Finset.univ_nonempty

end Orbitals

/-! ### Functions dominated by a Gaussian -/

/-- `|f x| ≤ K (1 + ‖x‖)^N exp(-β Σ x_k²)`. -/
def GaussDom (β : ℝ) (f : (Fin n → ℝ) → ℝ) : Prop :=
  ∃ K N, 0 ≤ K ∧ ∀ x : Fin n → ℝ, |f x| ≤ K * (1 + ‖x‖) ^ (N : ℕ) * Real.exp (-(β * ∑ k, x k ^ 2))

theorem GaussDom.tendsto {β : ℝ} {f : (Fin n → ℝ) → ℝ} (h : GaussDom β f) (hβ : 0 < β) (hn : 0 < n) :
    Tendsto f (cocompact (Fin n → ℝ)) (𝓝 0) := by
  have : Nonempty (Fin n) := ⟨⟨0, hn⟩⟩
  obtain ⟨K, N, K0, h⟩ := h
  have one : Tendsto (fun r : ℝ => (1 + r) ^ N * Real.exp (-(β * r ^ 2))) atTop (𝓝 0) := by
    have m := (tendsto_rpow_mul_exp_neg_mul_atTop_nhds_zero (N : ℝ) β hβ).const_mul ((2 : ℝ) ^ N)
    rw [mul_zero] at m
    refine squeeze_zero' ?_ ?_ m
    · filter_upwards [eventually_ge_atTop 0] with r hr
      exact mul_nonneg (pow_nonneg (by linarith) _) (Real.exp_pos _).le
    · filter_upwards [eventually_ge_atTop 1] with r hr
      rw [Real.rpow_natCast, ← mul_assoc, ← mul_pow]
      refine mul_le_mul (pow_le_pow_left₀ (by linarith) (by linarith) _) (Real.exp_le_exp.2 ?_)
        (Real.exp_pos _).le (pow_nonneg (by linarith) _)
      have : r ≤ r ^ 2 := by nlinarith
      nlinarith
  have two := (one.comp (tendsto_norm_cocompact_atTop (E := Fin n → ℝ))).const_mul K
  rw [mul_zero] at two
  refine squeeze_zero_norm (fun x => ?_) two
  have nx : ‖x‖ ^ 2 ≤ ∑ k, x k ^ 2 := by
    have : ‖x‖ ≤ √(∑ k, x k ^ 2) := by
      refine (pi_norm_le_iff_of_nonneg (Real.sqrt_nonneg _)).2 fun i => ?_
      rw [Real.norm_eq_abs]
      refine Real.abs_le_sqrt ?_
      exact Finset.single_le_sum (f := fun k => x k ^ 2) (fun _ _ => sq_nonneg _) (Finset.mem_univ i)
    calc ‖x‖ ^ 2 ≤ √(∑ k, x k ^ 2) ^ 2 := pow_le_pow_left₀ (norm_nonneg _) this 2
      _ = _ := Real.sq_sqrt (Finset.sum_nonneg fun _ _ => sq_nonneg _)
  rw [Real.norm_eq_abs]
  refine (h x).trans ?_
  simp only [Function.comp]
  rw [← mul_assoc]
  exact mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 (neg_le_neg (mul_le_mul_of_nonneg_left nx hβ.le)))
    (mul_nonneg K0 (pow_nonneg (by positivity) _))

theorem GaussDom.add {β : ℝ} {f g : (Fin n → ℝ) → ℝ} (hf : GaussDom β f) (hg : GaussDom β g) :
    GaussDom β fun x => f x + g x := by
  obtain ⟨K, N, K0, hf⟩ := hf
  obtain ⟨L, N', L0, hg⟩ := hg
  refine ⟨K + L, max N N', add_nonneg K0 L0, fun x => (abs_add_le _ _).trans ?_⟩
  have b : (1 : ℝ) ≤ 1 + ‖x‖ := by linarith [norm_nonneg x]
  rw [add_mul, add_mul]
  refine add_le_add ((hf x).trans ?_) ((hg x).trans ?_)
  · exact mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left (pow_le_pow_right₀ b (le_max_left _ _)) K0)
      (Real.exp_pos _).le
  · exact mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left (pow_le_pow_right₀ b (le_max_right _ _)) L0)
      (Real.exp_pos _).le

theorem GaussDom.zero (β : ℝ) : GaussDom β fun _ : Fin n → ℝ => (0 : ℝ) :=
  ⟨0, 0, le_rfl, fun _ => by simp⟩

theorem GaussDom.sum {β : ℝ} {ι : Type*} (s : Finset ι) {f : ι → (Fin n → ℝ) → ℝ} (h : ∀ i ∈ s, GaussDom β (f i)) :
    GaussDom β fun x => ∑ i ∈ s, f i x := by
  classical
  induction s using Finset.induction_on with
  | empty => simpa using GaussDom.zero β
  | insert a s ha ih =>
    simp only [Finset.sum_insert ha]
    exact (h a (Finset.mem_insert_self _ _)).add (ih fun i hi => h i (Finset.mem_insert_of_mem hi))

theorem GaussDom.mul_poly {β : ℝ} {f g : (Fin n → ℝ) → ℝ} (hf : GaussDom β f) {C : ℝ} {m : ℕ} (C0 : 0 ≤ C)
    (hg : ∀ x, |g x| ≤ C * (1 + ‖x‖) ^ m) : GaussDom β fun x => g x * f x := by
  obtain ⟨K, N, K0, hf⟩ := hf
  refine ⟨C * K, m + N, mul_nonneg C0 K0, fun x => ?_⟩
  have b : (0 : ℝ) ≤ 1 + ‖x‖ := by linarith [norm_nonneg x]
  rw [abs_mul]
  refine (mul_le_mul (hg x) (hf x) (abs_nonneg _) (mul_nonneg C0 (pow_nonneg b _))).trans (le_of_eq ?_)
  rw [pow_add]; ring

theorem abs_coord_sub (x C : Fin n → ℝ) (k : Fin n) : |x k - C k| ≤ (1 + ‖C‖) * (1 + ‖x‖) := by
  have a : |x k| ≤ ‖x‖ := by simpa using norm_le_pi_norm x k
  have b : |C k| ≤ ‖C‖ := by simpa using norm_le_pi_norm C k
  have := norm_nonneg x
  have := norm_nonneg C
  calc |x k - C k| ≤ |x k| + |C k| := abs_sub _ _
    _ ≤ _ := by nlinarith

theorem exists_fac_bound (l : ℕ) (α : ℝ) (d : ℕ) (A : ℝ) :
    ∃ C, 0 ≤ C ∧ ∀ t : ℝ, |fac l α d (t - A)| ≤ C * (1 + |t|) ^ (l + 2) * Real.exp (-(α * (t - A) ^ 2)) := by
  have mono : ∀ (m : ℕ), m ≤ l + 2 → ∀ t : ℝ, |(t - A) ^ m| ≤ (1 + |A|) ^ (l + 2) * (1 + |t|) ^ (l + 2) := by
    intro m hm t
    have a1 : (1 : ℝ) ≤ 1 + |A| := by linarith [abs_nonneg A]
    have t1 : (1 : ℝ) ≤ 1 + |t| := by linarith [abs_nonneg t]
    have : |t - A| ≤ (1 + |A|) * (1 + |t|) := by
      refine (abs_sub _ _).trans ?_
      nlinarith [abs_nonneg A, abs_nonneg t]
    rw [abs_pow, ← mul_pow]
    exact (pow_le_pow_left₀ (abs_nonneg _) this m).trans (pow_le_pow_right₀ (one_le_mul_of_one_le_of_one_le a1 t1) hm)
  have poly : ∀ (c : ℝ) (m : ℕ), m ≤ l + 2 → ∀ t : ℝ,
      |c * (t - A) ^ m| ≤ |c| * (1 + |A|) ^ (l + 2) * (1 + |t|) ^ (l + 2) := by
    intro c m hm t
    rw [abs_mul, mul_assoc]
    exact mul_le_mul_of_nonneg_left (mono m hm t) (abs_nonneg _)
  have fin : ∀ (c : ℝ), 0 ≤ c → (∀ t : ℝ, ∀ q : ℝ,
      q = (match d with
        | 0 => (t - A) ^ l
        | 1 => l * (t - A) ^ (l - 1) - 2 * α * (t - A) ^ (l + 1)
        | _ => l * (l - 1 : ℕ) * (t - A) ^ (l - 2) - 2 * α * (2 * l + 1) * (t - A) ^ l +
            4 * α ^ 2 * (t - A) ^ (l + 2)) → |q| ≤ c * (1 + |A|) ^ (l + 2) * (1 + |t|) ^ (l + 2)) →
      ∃ C, 0 ≤ C ∧ ∀ t : ℝ, |fac l α d (t - A)| ≤ C * (1 + |t|) ^ (l + 2) * Real.exp (-(α * (t - A) ^ 2)) := by
    intro c c0 h
    refine ⟨c * (1 + |A|) ^ (l + 2), mul_nonneg c0 (pow_nonneg (by positivity) _), fun t => ?_⟩
    unfold fac
    rw [abs_mul, Real.abs_exp]
    exact mul_le_mul_of_nonneg_right (h t _ rfl) (Real.exp_pos _).le
  rcases d with _ | _ | d
  · refine fin 1 zero_le_one fun t q hq => ?_
    subst hq
    simpa using poly 1 l (by omega) t
  · refine fin (|(l : ℝ)| + |2 * α|) (by positivity) fun t q hq => ?_
    subst hq
    refine (abs_sub _ _).trans ?_
    rw [add_mul, add_mul]
    exact add_le_add (poly _ _ (by omega) t) (poly _ _ (by omega) t)
  · refine fin (|(l : ℝ) * (l - 1 : ℕ)| + |2 * α * (2 * l + 1)| + |4 * α ^ 2|) (by positivity) fun t q hq => ?_
    subst hq
    refine (abs_add_le _ _).trans ?_
    rw [add_mul, add_mul, add_mul, add_mul]
    exact add_le_add ((abs_sub _ _).trans (add_le_add (poly _ _ (by omega) t) (poly _ _ (by omega) t)))
      (poly _ _ (by omega) t)

/-- A primitive tighter than `a`, multiplied by `exp(a |x - C|²)`, is still dominated by a Gaussian. -/
theorem Prim.gaussDom (g : Prim n) (d : Fin n → ℕ) {a : ℝ} (h : a < g.α) (C : Fin n → ℝ) :
    GaussDom ((g.α - a) / 2) fun x => Real.exp (a * ∑ k, (x k - C k) ^ 2) * g.value d x := by
  set β := g.α - a with hβ
  have β0 : 0 < β := sub_pos.2 h
  choose K K0 hK using fun k => exists_fac_bound (g.l k) g.α (d k) (g.A k)
  -- the exponent in one coordinate
  have expo : ∀ (k : Fin n) (t : ℝ), a * (t - C k) ^ 2 - g.α * (t - g.A k) ^ 2 ≤
      (g.α * g.A k - a * C k) ^ 2 * (2 / β) + a * C k ^ 2 - g.α * g.A k ^ 2 - β / 2 * t ^ 2 := by
    intro k t
    have sq0 : 0 ≤ β / 2 * (t - 2 * (g.α * g.A k - a * C k) / β) ^ 2 := mul_nonneg (by linarith) (sq_nonneg _)
    have e : β / 2 * (t - 2 * (g.α * g.A k - a * C k) / β) ^ 2 =
        β / 2 * t ^ 2 - 2 * (g.α * g.A k - a * C k) * t + (g.α * g.A k - a * C k) ^ 2 * (2 / β) := by
      field_simp
      ring
    have e2 : a * (t - C k) ^ 2 - g.α * (t - g.A k) ^ 2 =
        -(β * t ^ 2) + 2 * (g.α * g.A k - a * C k) * t + a * C k ^ 2 - g.α * g.A k ^ 2 := by
      rw [hβ]; ring
    rw [e2]
    linarith
  set E : Fin n → ℝ := fun k => (g.α * g.A k - a * C k) ^ 2 * (2 / β) + a * C k ^ 2 - g.α * g.A k ^ 2 with hE
  refine ⟨∏ k, K k * Real.exp (E k), ∑ k, (g.l k + 2),
    Finset.prod_nonneg fun k _ => mul_nonneg (K0 k) (Real.exp_pos _).le, fun x => ?_⟩
  have split : Real.exp (a * ∑ k, (x k - C k) ^ 2) * g.value d x =
      ∏ k, Real.exp (a * (x k - C k) ^ 2) * fac (g.l k) g.α (d k) (x k - g.A k) := by
    rw [Finset.prod_mul_distrib, ← Real.exp_sum, Finset.mul_sum]; rfl
  have rhs : (∏ k, K k * Real.exp (E k)) * (1 + ‖x‖) ^ (∑ k, (g.l k + 2)) *
        Real.exp (-(β / 2 * ∑ k, x k ^ 2)) =
      ∏ k, K k * Real.exp (E k) * (1 + ‖x‖) ^ (g.l k + 2) * Real.exp (-(β / 2 * x k ^ 2)) := by
    simp only [Finset.prod_mul_distrib, Finset.prod_pow_eq_pow_sum, ← Real.exp_sum, Finset.mul_sum,
      Finset.sum_neg_distrib]
  dsimp only
  rw [split, rhs, Finset.abs_prod]
  refine Finset.prod_le_prod₀ (fun _ _ => abs_nonneg _) fun k _ => ?_
  rw [abs_mul, Real.abs_exp]
  have xk : (1 + |x k|) ^ (g.l k + 2) ≤ (1 + ‖x‖) ^ (g.l k + 2) := by
    have : |x k| ≤ ‖x‖ := by simpa using norm_le_pi_norm x k
    exact pow_le_pow_left₀ (by positivity) (by linarith) _
  refine (mul_le_mul_of_nonneg_left (hK k (x k)) (Real.exp_pos _).le).trans ?_
  have ex : Real.exp (a * (x k - C k) ^ 2) * Real.exp (-(g.α * (x k - g.A k) ^ 2)) ≤
      Real.exp (E k) * Real.exp (-(β / 2 * x k ^ 2)) := by
    rw [← Real.exp_add, ← Real.exp_add]
    refine Real.exp_le_exp.2 ?_
    have := expo k (x k)
    simp only [hE]
    linarith
  calc Real.exp (a * (x k - C k) ^ 2) * (K k * (1 + |x k|) ^ (g.l k + 2) * Real.exp (-(g.α * (x k - g.A k) ^ 2)))
      = (K k * (1 + |x k|) ^ (g.l k + 2)) *
          (Real.exp (a * (x k - C k) ^ 2) * Real.exp (-(g.α * (x k - g.A k) ^ 2))) := by ring
    _ ≤ (K k * (1 + ‖x‖) ^ (g.l k + 2)) * (Real.exp (E k) * Real.exp (-(β / 2 * x k ^ 2))) :=
        mul_le_mul (mul_le_mul_of_nonneg_left xk (K0 k)) ex (by positivity)
          (mul_nonneg (K0 k) (pow_nonneg (by positivity) _))
    _ = _ := by ring

/-! ### Sufficient condition 2: one centre carries the most diffuse functions -/

/-- The algebra of the far field: `u = q + τ` and `q = s + w`. -/
theorem diffuse_ineq {ι : Type*} [Fintype ι] (occ q τ σ s w : ι → ℝ) (occ0 : ∀ i, 0 ≤ occ i)
    (hq : ∀ i, q i = s i + w i) (T : ℝ) :
    ∑ i, occ i * (q i + τ i) * (-T * (q i + τ i) + w i + σ i) ≤
      -(T - 2) * ∑ i, occ i * (q i + τ i) ^ 2 + (∑ i, occ i * (τ i + s i) ^ 2 + ∑ i, occ i * σ i ^ 2) / 2 := by
  rw [← Finset.sum_add_distrib, Finset.sum_div, Finset.mul_sum, ← Finset.sum_add_distrib]
  refine Finset.sum_le_sum fun i _ => ?_
  have e : w i = (q i + τ i) - τ i - s i := by rw [hq]; ring
  rw [e]
  nlinarith [mul_nonneg (occ0 i) (sq_nonneg (q i + τ i + (τ i + s i))),
    mul_nonneg (occ0 i) (sq_nonneg (q i + τ i - σ i))]

namespace Orbitals

variable (S : Orbitals n P M)

/-- A split of the orbitals into the most diffuse part, `exp(-a |x-C|²) (s i + w i · (x - C))` (s and p functions on
the single centre `C`), and a combination `S.c` of primitives with exponents larger than `a`. -/
structure Diffuse (a : ℝ) (C : Fin n → ℝ) (s : Fin M → ℝ) (w : Fin M → Fin n → ℝ) (T : Orbitals n P M) : Prop where
  a_pos : 0 < a
  tight : ∀ p, a < (T.g p).α
  orb : ∀ i x, S.orb i 0 x = Real.exp (-(a * ∑ k, (x k - C k) ^ 2)) * (s i + ∑ k, w i k * (x k - C k)) +
    T.orb i 0 x

/-- **F7 from one diffuse centre.** If one centre carries the most diffuse functions (s and p), occupations are
nonnegative, and the diffuse polynomial `Σ occ (s + w·y)²` is bounded below by a positive number, then the density
decreases along rays from that centre outside some ball. -/
theorem inward_of_diffuse {a : ℝ} {C : Fin n → ℝ} {s : Fin M → ℝ} {w : Fin M → Fin n → ℝ} {T : Orbitals n P M}
    (h : S.Diffuse a C s w T) (hn : 0 < n) (occ : ∀ i, 0 ≤ S.occ i) {m : ℝ} (m0 : 0 < m)
    (low : ∀ y : Fin n → ℝ, m ≤ ∑ i, S.occ i * (s i + ∑ k, w i k * y k) ^ 2) :
    ∃ R : ℝ, ∀ x, R ^ 2 ≤ ∑ k, (x k - C k) ^ 2 → ∑ k, S.drho x k * (x k - C k) < 0 := by
  set r2 : (Fin n → ℝ) → ℝ := fun x => ∑ k, (x k - C k) ^ 2 with hr2
  set E : (Fin n → ℝ) → ℝ := fun x => Real.exp (a * r2 x) with hE
  set τ : Fin M → (Fin n → ℝ) → ℝ := fun i x => E x * T.orb i 0 x with hτ
  set σ : Fin M → (Fin n → ℝ) → ℝ := fun i x =>
    E x * ∑ k, T.orb i (bump 0 k) x * (x k - C k) + 2 * a * r2 x * τ i x with hσ
  set q : Fin M → (Fin n → ℝ) → ℝ := fun i x => s i + ∑ k, w i k * (x k - C k) with hq
  -- the tight part, weighted, vanishes at infinity
  have β : ∀ p, 0 < ((T.g p).α - a) / 2 := fun p => by linarith [h.tight p]
  have coordb : ∀ k : Fin n, ∀ x : Fin n → ℝ, |x k - C k| ≤ (1 + ‖C‖) * (1 + ‖x‖) ^ 1 := fun k x => by
    simpa using abs_coord_sub x C k
  have r2b : ∀ x : Fin n → ℝ, |2 * a * r2 x| ≤ (2 * a * (n * (1 + ‖C‖) ^ 2)) * (1 + ‖x‖) ^ 2 := by
    intro x
    have le : r2 x ≤ ∑ _k : Fin n, ((1 + ‖C‖) * (1 + ‖x‖)) ^ 2 := by
      refine Finset.sum_le_sum fun k _ => ?_
      rw [← sq_abs]
      exact pow_le_pow_left₀ (abs_nonneg _) (abs_coord_sub x C k) 2
    rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul] at le
    have nn : 0 ≤ r2 x := Finset.sum_nonneg fun _ _ => sq_nonneg _
    rw [abs_of_nonneg (mul_nonneg (mul_nonneg zero_le_two h.a_pos.le) nn)]
    refine (mul_le_mul_of_nonneg_left le (mul_nonneg zero_le_two h.a_pos.le)).trans (le_of_eq ?_)
    ring
  have τ0 : ∀ i, Tendsto (τ i) (cocompact (Fin n → ℝ)) (𝓝 0) := by
    intro i
    have e : τ i = fun x => ∑ p, T.c i p * (E x * (T.g p).value 0 x) := by
      funext x
      simp only [hτ, Orbitals.orb, Finset.mul_sum]
      exact Finset.sum_congr rfl fun _ _ => by ring
    rw [e]
    have := tendsto_finsetSum Finset.univ fun p (_ : p ∈ Finset.univ) =>
      (((T.g p).gaussDom 0 (h.tight p) C).tendsto (β p) hn).const_mul (T.c i p)
    simp only [mul_zero, Finset.sum_const_zero] at this
    exact this
  have σ0 : ∀ i, Tendsto (σ i) (cocompact (Fin n → ℝ)) (𝓝 0) := by
    intro i
    have e : σ i = fun x => ∑ p, T.c i p *
        (∑ k, (x k - C k) * (E x * (T.g p).value (bump 0 k) x) + (2 * a * r2 x) * (E x * (T.g p).value 0 x)) := by
      funext x
      have e1 : E x * ∑ k, T.orb i (bump 0 k) x * (x k - C k) =
          ∑ p, T.c i p * ∑ k, (x k - C k) * (E x * (T.g p).value (bump 0 k) x) := by
        simp only [Orbitals.orb, Finset.sum_mul, Finset.mul_sum]
        rw [Finset.sum_comm]
        exact Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => by ring
      have e2 : 2 * a * r2 x * τ i x = ∑ p, T.c i p * ((2 * a * r2 x) * (E x * (T.g p).value 0 x)) := by
        simp only [hτ, Orbitals.orb, Finset.mul_sum]
        exact Finset.sum_congr rfl fun _ _ => by ring
      simp only [hσ, e1, e2, ← Finset.sum_add_distrib, ← mul_add]
    rw [e]
    have := tendsto_finsetSum Finset.univ fun p (_ : p ∈ Finset.univ) => by
      have one : GaussDom (((T.g p).α - a) / 2) fun x => ∑ k, (x k - C k) * (E x * (T.g p).value (bump 0 k) x) :=
        GaussDom.sum _ fun k _ => ((T.g p).gaussDom (bump 0 k) (h.tight p) C).mul_poly
          (by positivity) (coordb k)
      have two : GaussDom (((T.g p).α - a) / 2) fun x => (2 * a * r2 x) * (E x * (T.g p).value 0 x) :=
        ((T.g p).gaussDom 0 (h.tight p) C).mul_poly
          (mul_nonneg (mul_nonneg zero_le_two h.a_pos.le) (by positivity)) r2b
      exact ((one.add two).tendsto (β p) hn).const_mul (T.c i p)
    simp only [mul_zero, Finset.sum_const_zero] at this
    exact this
  -- eventual bounds
  have A : Tendsto (fun x => ∑ i, S.occ i * τ i x ^ 2) (cocompact (Fin n → ℝ)) (𝓝 0) := by
    have := tendsto_finsetSum Finset.univ fun i (_ : i ∈ Finset.univ) => ((τ0 i).pow 2).const_mul (S.occ i)
    simp only [ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, mul_zero, Finset.sum_const_zero] at this
    exact this
  have B : Tendsto (fun x => ∑ i, S.occ i * (τ i x + s i) ^ 2 + ∑ i, S.occ i * σ i x ^ 2) (cocompact (Fin n → ℝ))
      (𝓝 (∑ i, S.occ i * s i ^ 2)) := by
    have one := tendsto_finsetSum Finset.univ fun i (_ : i ∈ Finset.univ) =>
      (((τ0 i).add_const (s i)).pow 2).const_mul (S.occ i)
    have two := tendsto_finsetSum Finset.univ fun i (_ : i ∈ Finset.univ) => ((σ0 i).pow 2).const_mul (S.occ i)
    have := one.add two
    simp only [zero_add, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, mul_zero, Finset.sum_const_zero,
      add_zero] at this
    exact this
  set B0 := ∑ i, S.occ i * s i ^ 2 + 1 with hB0
  have ev := (A.eventually (gt_mem_nhds (show (0 : ℝ) < m / 4 by linarith))).and
    (B.eventually (gt_mem_nhds (show ∑ i, S.occ i * s i ^ 2 < B0 by linarith)))
  obtain ⟨K, hK, sub⟩ := mem_cocompact.1 ev
  obtain ⟨ρ0, hρ⟩ := hK.exists_bound_of_continuousOn (f := r2) (by fun_prop)
  set L := max (max ρ0 (1 / a)) ((2 + 2 * B0 / m) / (2 * a)) with hL
  have B00 : 0 < B0 := by
    have : 0 ≤ ∑ i, S.occ i * s i ^ 2 := Finset.sum_nonneg fun i _ => mul_nonneg (occ i) (sq_nonneg _)
    linarith
  have L0 : 0 < L := lt_of_lt_of_le (one_div_pos.2 h.a_pos) ((le_max_right _ _).trans (le_max_left _ _))
  refine ⟨√(L + 1), fun x hx => ?_⟩
  rw [Real.sq_sqrt (by linarith)] at hx
  have far : L < r2 x := lt_of_lt_of_le (lt_add_one L) hx
  have out : x ∉ K := by
    intro hxK
    have := hρ x hxK
    rw [Real.norm_eq_abs] at this
    exact absurd ((le_abs_self _).trans this)
      (not_le.2 (lt_of_le_of_lt ((le_max_left _ _).trans (le_max_left _ _)) far))
  obtain ⟨hA, hB⟩ : _ ∧ _ := sub out
  -- the size of the coefficient
  have T2 : 2 * B0 / m < 2 * a * r2 x - 2 := by
    have : (2 + 2 * B0 / m) / (2 * a) < r2 x := lt_of_le_of_lt (le_max_right _ _) far
    rw [div_lt_iff₀ (mul_pos two_pos h.a_pos)] at this
    linarith
  have Q : m / 4 ≤ ∑ i, S.occ i * (q i x + τ i x) ^ 2 := by
    have : ∑ i, S.occ i * q i x ^ 2 / 2 - ∑ i, S.occ i * τ i x ^ 2 ≤ ∑ i, S.occ i * (q i x + τ i x) ^ 2 := by
      rw [← Finset.sum_sub_distrib]
      refine Finset.sum_le_sum fun i _ => ?_
      nlinarith [mul_nonneg (occ i) (sq_nonneg (q i x + 2 * τ i x))]
    have lw : m ≤ ∑ i, S.occ i * q i x ^ 2 := low fun k => x k - C k
    rw [← Finset.sum_div] at this
    linarith
  -- the radial derivative
  have EE : E x * Real.exp (-(a * r2 x)) = 1 := by
    rw [hE, ← Real.exp_add, add_neg_cancel, Real.exp_zero]
  have val : ∀ i, E x * S.orb i 0 x = q i x + τ i x := by
    intro i
    rw [h.orb i x, mul_add, ← mul_assoc, EE, one_mul]
  have der : ∀ i, E x * ∑ k, S.orb i (bump 0 k) x * (x k - C k) =
      -(2 * a * r2 x) * (q i x + τ i x) + ∑ k, w i k * (x k - C k) + σ i x := by
    intro i
    -- both sides are derivatives of the same function
    have d1 : HasFDerivAt (S.orb i 0) (dotL fun k => S.orb i (bump 0 k) x) x :=
      S.hasFDerivAt_orb i (fun _ => zero_le_one) x
    have dr2 : HasFDerivAt r2 (dotL fun k => 2 * (x k - C k)) x := by
      have h1 : ∀ k : Fin n, HasFDerivAt (fun y : Fin n → ℝ => (y k - C k) ^ 2)
          ((2 * (x k - C k)) • ContinuousLinearMap.proj (R := ℝ) k) x := by
        intro k
        have := ((hasFDerivAt_apply (𝕜 := ℝ) k x).sub_const (C k)).pow 2
        simpa using this
      refine (HasFDerivAt.fun_sum (u := Finset.univ) fun k _ => h1 k).congr_fderiv ?_
      ext v
      simp [dotL_apply]
    have dq : HasFDerivAt (q i) (dotL (w i)) x := by
      have h1 : ∀ k : Fin n, HasFDerivAt (fun y : Fin n → ℝ => w i k * (y k - C k))
          (w i k • ContinuousLinearMap.proj (R := ℝ) k) x := fun k =>
        ((hasFDerivAt_apply (𝕜 := ℝ) k x).sub_const (C k)).const_mul (w i k)
      refine ((HasFDerivAt.fun_sum (u := Finset.univ) fun k _ => h1 k).const_add (s i)).congr_fderiv ?_
      ext v
      simp [dotL_apply]
    have dT : HasFDerivAt (T.orb i 0) (dotL fun k => T.orb i (bump 0 k) x) x :=
      T.hasFDerivAt_orb i (fun _ => zero_le_one) x
    have d2 := (((dr2.const_mul a).fun_neg.exp).mul dq).add dT
    have fe : S.orb i 0 = fun y => Real.exp (-(a * r2 y)) * q i y + T.orb i 0 y := funext (h.orb i)
    have u := DFunLike.congr_fun (d1.unique (by rw [fe]; exact d2)) (fun k => x k - C k)
    simp only [ContinuousLinearMap.add_apply, ContinuousLinearMap.smul_apply, ContinuousLinearMap.neg_apply,
      dotL_apply, smul_eq_mul] at u
    have s2 : ∑ k, 2 * (x k - C k) * (x k - C k) = 2 * r2 x := by
      rw [hr2, Finset.mul_sum]
      exact Finset.sum_congr rfl fun _ _ => by ring
    rw [u, s2]
    simp only [hσ, hτ]
    linear_combination (q i x * (-(a * (2 * r2 x))) + ∑ k, w i k * (x k - C k)) * EE
  have total : E x ^ 2 * ∑ k, S.drho x k * (x k - C k) =
      2 * ∑ i, S.occ i * (q i x + τ i x) *
        (-(2 * a * r2 x) * (q i x + τ i x) + ∑ k, w i k * (x k - C k) + σ i x) := by
    have e : ∑ k, S.drho x k * (x k - C k) =
        ∑ i, 2 * S.occ i * S.orb i 0 x * ∑ k, S.orb i (bump 0 k) x * (x k - C k) := by
      simp only [Orbitals.drho, Finset.sum_mul, Finset.mul_sum]
      rw [Finset.sum_comm]
      exact Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => by ring
    rw [e, Finset.mul_sum, Finset.mul_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    have d := der i
    rw [← val i] at d ⊢
    rw [← d]
    ring
  have bound := diffuse_ineq S.occ (fun i => q i x) (fun i => τ i x) (fun i => σ i x) s
    (fun i => ∑ k, w i k * (x k - C k)) occ (fun _ => rfl) (2 * a * r2 x)
  have neg : E x ^ 2 * ∑ k, S.drho x k * (x k - C k) < 0 := by
    rw [total]
    refine mul_neg_of_pos_of_neg two_pos (lt_of_le_of_lt bound ?_)
    have : B0 / 2 < (2 * a * r2 x - 2) * ∑ i, S.occ i * (q i x + τ i x) ^ 2 := by
      have p : 0 < 2 * a * r2 x - 2 := lt_trans (div_pos (mul_pos two_pos B00) m0) T2
      refine lt_of_lt_of_le ?_ (mul_le_mul_of_nonneg_left Q p.le)
      rw [div_lt_iff₀ m0] at T2
      linarith
    linarith
  by_contra c
  exact absurd neg (not_lt.2 (mul_nonneg (sq_nonneg _) (not_lt.1 c)))

end Orbitals

end AimProofs.Densities
