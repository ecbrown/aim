/- Copyright (C) 2026 Eric Brown -/
import AimProofs.IntegralsHermite
import AimProofs.IntegralsHermiteCoulomb
import AimProofs.IntegralsSchwarz
import Mathlib.Analysis.Calculus.ParametricIntegral
import Mathlib.Topology.Algebra.Polynomial

/-! Hermite Coulomb integrals by differentiation of the spherical ones, and the nuclear attraction and
two-electron integrals of primitive Cartesian Gaussians in the form the code sums them. -/

namespace AimProofs.Integrals

open Real MeasureTheory Polynomial

/-- A shifted Hermite Gaussian is bounded, uniformly for centres within distance one, by a wider Gaussian. -/
lemma hgauss_bound {p : ℝ} (hp : 0 < p) (t : ℕ) :
    ∃ K, 0 ≤ K ∧ ∀ P0 P x : ℝ, |P - P0| ≤ 1 → |hgauss p t P x| ≤ K * exp (-(p / 4) * (x - P0) ^ 2) := by
  have poly : ∀ q : ℝ[X], ∃ K, 0 ≤ K ∧ ∀ y d : ℝ, |d| ≤ 1 →
      |aeval (y - d) q| ≤ K * exp (p / 4 * y ^ 2) := by
    intro q
    simp only [coe_aeval_eq_eval]
    induction q using Polynomial.induction_on' with
    | add a b ha hb =>
      obtain ⟨A, hA, ha⟩ := ha
      obtain ⟨B, hB, hb⟩ := hb
      refine ⟨A + B, add_nonneg hA hB, fun y d hd => ?_⟩
      rw [eval_add, add_mul]
      exact (abs_add_le _ _).trans (add_le_add (ha y d hd) (hb y d hd))
    | monomial n a =>
      refine ⟨|a| * (n.factorial * exp (1 + 1 / p)), by positivity, fun y d hd => ?_⟩
      rw [eval_monomial, abs_mul, abs_pow, mul_assoc]
      refine mul_le_mul_of_nonneg_left ?_ (abs_nonneg _)
      have h1 : |y - d| ≤ |y| + 1 := (abs_sub _ _).trans (by linarith)
      have h2 := pow_div_factorial_le_exp (|y| + 1) (by positivity) n
      rw [div_le_iff₀ (by positivity)] at h2
      have h3 : |y| + 1 ≤ (1 + 1 / p) + p / 4 * y ^ 2 := by
        have : 0 ≤ p * (|y| / 2 - 1 / p) ^ 2 := mul_nonneg hp.le (sq_nonneg _)
        have e : p * (|y| / 2 - 1 / p) ^ 2 = p / 4 * y ^ 2 - |y| + 1 / p := by
          rw [← sq_abs y]; field_simp; ring
        linarith
      calc |y - d| ^ n ≤ (|y| + 1) ^ n := pow_le_pow_left₀ (abs_nonneg _) h1 n
        _ ≤ exp (|y| + 1) * n.factorial := h2
        _ ≤ exp ((1 + 1 / p) + p / 4 * y ^ 2) * n.factorial :=
            mul_le_mul_of_nonneg_right (exp_le_exp.2 h3) (by positivity)
        _ = n.factorial * exp (1 + 1 / p) * exp (p / 4 * y ^ 2) := by rw [exp_add]; ring
  obtain ⟨K, hK, h⟩ := poly (hpoly p t)
  refine ⟨K * exp p, by positivity, fun P0 P x hd => ?_⟩
  have e : x - P = (x - P0) - (P - P0) := by ring
  rw [hgauss, abs_mul, abs_exp, e]
  have g : -p * (x - P0 - (P - P0)) ^ 2 ≤ p + -(p / 2) * (x - P0) ^ 2 := by
    have hd2 : (P - P0) ^ 2 ≤ 1 := by
      rw [← sq_abs]; exact pow_le_one₀ (abs_nonneg _) hd
    nlinarith [mul_nonneg hp.le (sq_nonneg (x - P0 - 2 * (P - P0))),
      mul_le_mul_of_nonneg_left hd2 hp.le]
  refine (mul_le_mul (h _ _ hd) (exp_le_exp.2 g) (exp_pos _).le (by positivity)).trans (le_of_eq ?_)
  rw [mul_assoc, mul_assoc, ← exp_add, ← exp_add]
  ring_nf

/-- A three-dimensional Hermite Gaussian of orders `n` centred at `P`. -/
noncomputable def lam (p : ℝ) (n : Fin 3 → ℕ) (P : Fin 3 → ℝ) (r : R3) : ℝ := ∏ d, hgauss p (n d) (P d) (r d)

@[fun_prop] lemma measurable_lam (p : ℝ) (n : Fin 3 → ℕ) (P : Fin 3 → ℝ) : Measurable (lam p n P) := by
  refine Finset.measurable_prod _ fun d _ => ?_
  have h : Continuous (hgauss p (n d) (P d)) :=
    ((Polynomial.continuous_aeval (hpoly p (n d))).comp (continuous_id.sub continuous_const)).mul (by fun_prop)
  exact h.measurable.comp (by fun_prop)

lemma gauss_prod (b : ℝ) (P : Fin 3 → ℝ) (r : R3) :
    ∏ d, exp (-b * (r d - P d) ^ 2) = exp (-b * ‖r - WithLp.toLp 2 P‖ ^ 2) := by
  rw [← exp_sum, EuclideanSpace.norm_sq_eq, Finset.mul_sum]
  simp [Real.norm_eq_abs, sq_abs]

lemma lam_bound {p : ℝ} (hp : 0 < p) (n : Fin 3 → ℕ) :
    ∃ K, 0 ≤ K ∧ ∀ (P0 P : Fin 3 → ℝ) (r : R3), (∀ d, |P d - P0 d| ≤ 1) →
      |lam p n P r| ≤ K * exp (-(p / 4) * ‖r - WithLp.toLp 2 P0‖ ^ 2) := by
  choose K hK h using fun d => hgauss_bound hp (n d)
  refine ⟨∏ d, K d, Finset.prod_nonneg fun d _ => hK d, fun P0 P r hd => ?_⟩
  rw [lam, Finset.abs_prod, ← gauss_prod, ← Finset.prod_mul_distrib]
  exact Finset.prod_le_prod₀ (fun _ _ => abs_nonneg _) fun d _ => h d _ _ _ (hd d)

/-- Raise the order in direction `d`. -/
def raise (n : Fin 3 → ℕ) (d : Fin 3) : Fin 3 → ℕ := Function.update n d (n d + 1)

lemma hasDerivAt_lam (p : ℝ) (n : Fin 3 → ℕ) (P : Fin 3 → ℝ) (d : Fin 3) (r : R3) (s : ℝ) :
    HasDerivAt (fun s => lam p n (Function.update P d s) r) (lam p (raise n d) (Function.update P d s) r) s := by
  have split : ∀ (m : Fin 3 → ℕ) (s : ℝ), lam p m (Function.update P d s) r
      = hgauss p (m d) s (r d) * ∏ e ∈ Finset.univ.erase d, hgauss p (m e) (P e) (r e) := by
    intro m s
    rw [lam, ← Finset.mul_prod_erase _ _ (Finset.mem_univ d), Function.update_self]
    congr 1
    exact Finset.prod_congr rfl fun e he => by rw [Function.update_of_ne (Finset.ne_of_mem_erase he)]
  simp only [split]
  have rest : ∏ e ∈ Finset.univ.erase d, hgauss p (raise n d e) (P e) (r e)
      = ∏ e ∈ Finset.univ.erase d, hgauss p (n e) (P e) (r e) :=
    Finset.prod_congr rfl fun e he => by rw [raise, Function.update_of_ne (Finset.ne_of_mem_erase he)]
  rw [rest, show raise n d d = n d + 1 from Function.update_self ..]
  exact (hasDerivAt_hgauss_centre p (n d) s (r d)).mul_const _

/-- Differentiation under the integral with respect to one component of the centre, for any weight whose
Gaussian-damped integrals converge absolutely. -/
lemma hasDerivAt_integral_lam {α : Type*} [MeasurableSpace α] {μ : Measure α} (proj : α → R3) (hproj : Measurable proj)
    (w : α → ℝ) (hw : Measurable w) {p : ℝ} (hp : 0 < p)
    (hint : ∀ (b : ℝ), 0 < b → ∀ c : R3, Integrable (fun a => exp (-b * ‖proj a - c‖ ^ 2) * |w a|) μ)
    (n : Fin 3 → ℕ) (P : Fin 3 → ℝ) (d : Fin 3) :
    HasDerivAt (fun s => ∫ a, lam p n (Function.update P d s) (proj a) * w a ∂μ)
      (∫ a, lam p (raise n d) P (proj a) * w a ∂μ) (P d) := by
  obtain ⟨K, hK, h⟩ := lam_bound hp (raise n d)
  obtain ⟨K0, hK0, h0⟩ := lam_bound hp n
  have p4 : 0 < p / 4 := by positivity
  have meas : ∀ (m : Fin 3 → ℕ) (Q : Fin 3 → ℝ),
      AEStronglyMeasurable (fun a => lam p m Q (proj a) * w a) μ := fun m Q =>
    (((measurable_lam p m Q).comp hproj).mul hw).aestronglyMeasurable
  have dom : ∀ (C : ℝ) (m : Fin 3 → ℕ) (Q : Fin 3 → ℝ),
      (∀ a, |lam p m Q (proj a)| ≤ C * exp (-(p / 4) * ‖proj a - WithLp.toLp 2 P‖ ^ 2)) →
      ∀ a, ‖lam p m Q (proj a) * w a‖ ≤ C * (exp (-(p / 4) * ‖proj a - WithLp.toLp 2 P‖ ^ 2) * |w a|) := by
    intro C m Q hb a
    rw [norm_mul, Real.norm_eq_abs, Real.norm_eq_abs, ← mul_assoc]
    exact mul_le_mul_of_nonneg_right (hb a) (abs_nonneg _)
  have close : ∀ s ∈ Metric.ball (P d) 1, ∀ e, |Function.update P d s e - P e| ≤ 1 := by
    intro s hs e
    rcases eq_or_ne e d with rfl | he
    · rw [Function.update_self]
      exact (le_of_lt (by simpa [Real.dist_eq] using hs))
    · simp [Function.update_of_ne he]
  have key := hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := μ) (x₀ := P d) (s := Metric.ball (P d) 1)
    (F := fun s a => lam p n (Function.update P d s) (proj a) * w a)
    (F' := fun s a => lam p (raise n d) (Function.update P d s) (proj a) * w a)
    (bound := fun a => K * (exp (-(p / 4) * ‖proj a - WithLp.toLp 2 P‖ ^ 2) * |w a|))
    (Metric.ball_mem_nhds _ one_pos)
    (Filter.Eventually.of_forall fun s => meas _ _)
    (((hint _ p4 (WithLp.toLp 2 P)).const_mul K0).mono' (meas _ _)
      (Filter.Eventually.of_forall (dom K0 n _ fun a =>
        h0 P _ _ (close (P d) (Metric.mem_ball_self one_pos)))))
    (meas _ _)
    (Filter.Eventually.of_forall fun a s hs => dom K _ _ (fun a => h P _ _ (close s hs)) a)
    ((hint _ p4 (WithLp.toLp 2 P)).const_mul K)
    (Filter.Eventually.of_forall fun a s _ => (hasDerivAt_lam p n P d (proj a) s).mul_const _)
  have := key.2
  simp only [Function.update_eq_self] at this
  exact this

/-- `R^0_{tuv}` at a vector argument. -/
noncomputable def rvec (θ : ℝ) (n : Fin 3 → ℕ) (X : Fin 3 → ℝ) : ℝ := hermiteR θ 0 (n 0) (n 1) (n 2) (X 0) (X 1) (X 2)

lemma hasDerivAt_rvec (θ : ℝ) (n : Fin 3 → ℕ) (X : Fin 3 → ℝ) (d : Fin 3) :
    HasDerivAt (fun s => rvec θ n (Function.update X d s)) (rvec θ (raise n d) X) (X d) := by
  fin_cases d
  · simpa [rvec, raise] using hasDerivAt_hermiteR_x θ 0 (n 0) (n 1) (n 2) (X 0) (X 1) (X 2)
  · simpa [rvec, raise] using hasDerivAt_hermiteR_y θ 0 (n 0) (n 1) (n 2) (X 0) (X 1) (X 2)
  · simpa [rvec, raise] using hasDerivAt_hermiteR_z θ 0 (n 0) (n 1) (n 2) (X 0) (X 1) (X 2)

/-- Any family that starts from `c F_0(θ |P - C|²)` and is raised by differentiation in the components of `P` is
`c R^0_{tuv}(P - C)`. -/
lemma eq_rvec_of_deriv (θ c : ℝ) (C : Fin 3 → ℝ) (J : (Fin 3 → ℕ) → (Fin 3 → ℝ) → ℝ)
    (h0 : ∀ P, J ![0, 0, 0] P = c * rvec θ ![0, 0, 0] (P - C))
    (hd : ∀ n P d, HasDerivAt (fun s => J n (Function.update P d s)) (J (raise n d) P) (P d))
    (t u v : ℕ) (P : Fin 3 → ℝ) : J ![t, u, v] P = c * rvec θ ![t, u, v] (P - C) := by
  have step : ∀ (n : Fin 3 → ℕ) (d : Fin 3), (∀ P, J n P = c * rvec θ n (P - C)) →
      ∀ P, J (raise n d) P = c * rvec θ (raise n d) (P - C) := by
    intro n d h P
    refine (hd n P d).unique ?_
    simp only [h]
    have upd : ∀ s, Function.update P d s - C = Function.update (P - C) d (s - C d) := by
      intro s
      funext e
      rcases eq_or_ne e d with rfl | he
      · simp
      · simp [Function.update_of_ne he]
    simp only [upd]
    have r := (hasDerivAt_rvec θ n (P - C) d).comp_of_eq (P d) ((hasDerivAt_id (P d)).sub_const (C d)) (by simp)
    rw [mul_one] at r
    exact r.const_mul c
  have hz : ∀ v P, J ![0, 0, v] P = c * rvec θ ![0, 0, v] (P - C) := by
    intro v
    induction v with
    | zero => exact h0
    | succ v ih =>
      have r : raise ![0, 0, v] 2 = ![0, 0, v + 1] := by
        funext e; fin_cases e <;> simp [raise]
      rw [← r]
      exact step _ _ ih
  have hy : ∀ u v P, J ![0, u, v] P = c * rvec θ ![0, u, v] (P - C) := by
    intro u v
    induction u with
    | zero => exact hz v
    | succ u ih =>
      have r : raise ![0, u, v] 1 = ![0, u + 1, v] := by
        funext e; fin_cases e <;> simp [raise]
      rw [← r]
      exact step _ _ ih
  revert P
  induction t with
  | zero => exact hy u v
  | succ t ih =>
    have r : raise ![t, u, v] 0 = ![t + 1, u, v] := by
      funext e; fin_cases e <;> simp [raise]
    rw [← r]
    exact step _ _ ih

lemma rvec_zero (θ : ℝ) (P C : Fin 3 → ℝ) :
    rvec θ ![0, 0, 0] (P - C) = boys 0 (θ * ‖WithLp.toLp 2 P - WithLp.toLp 2 C‖ ^ 2) := by
  have : ‖WithLp.toLp 2 P - WithLp.toLp 2 C‖ ^ 2 = (P 0 - C 0) ^ 2 + (P 1 - C 1) ^ 2 + (P 2 - C 2) ^ 2 := by
    rw [EuclideanSpace.norm_sq_eq, Fin.sum_univ_three]
    simp [Real.norm_eq_abs, sq_abs]
  simp [rvec, hermiteR, rlift, rseed, this]

lemma lam_zero (p : ℝ) (P : Fin 3 → ℝ) (r : R3) :
    lam p ![0, 0, 0] P r = exp (-p * ‖r - WithLp.toLp 2 P‖ ^ 2) := by
  rw [lam, ← gauss_prod]
  refine Finset.prod_congr rfl fun d _ => ?_
  have : (![0, 0, 0] : Fin 3 → ℕ) d = 0 := by fin_cases d <;> rfl
  simp [this, hgauss, hpoly]

lemma integrable_gauss_inv {b : ℝ} (hb : 0 < b) (c C : R3) :
    Integrable fun r : R3 => exp (-b * ‖r - c‖ ^ 2) * |‖r - C‖⁻¹| := by
  simp_rw [abs_of_nonneg (inv_nonneg.2 (norm_nonneg _))]
  refine ⟨(by fun_prop : Measurable fun r : R3 => exp (-b * ‖r - c‖ ^ 2) * ‖r - C‖⁻¹).aestronglyMeasurable, ?_⟩
  rw [hasFiniteIntegral_iff_ofReal (Filter.Eventually.of_forall fun r => by positivity)]
  simp_rw [ENNReal.ofReal_mul (exp_pos _).le]
  rw [lintegral_gauss_coulomb hb]
  exact ENNReal.ofReal_lt_top

/-- The Coulomb potential integral of a Hermite Gaussian: `∫ Λ_tuv / |r - C| = (2π/p) R^0_tuv(P - C)`. -/
theorem integral_hermite_coulomb {p : ℝ} (hp : 0 < p) (t u v : ℕ) (P C : Fin 3 → ℝ) :
    ∫ r : R3, lam p ![t, u, v] P r * ‖r - WithLp.toLp 2 C‖⁻¹ = 2 * π / p * rvec p ![t, u, v] (P - C) := by
  refine eq_rvec_of_deriv p (2 * π / p) C (fun n P => ∫ r : R3, lam p n P r * ‖r - WithLp.toLp 2 C‖⁻¹)
    (fun P => ?_) (fun n P d => ?_) t u v P
  · simp_rw [lam_zero]
    rw [nuclear_attraction_s hp, rvec_zero]
  · exact hasDerivAt_integral_lam (μ := volume) id measurable_id _ (by fun_prop) hp
      (fun b hb c => integrable_gauss_inv hb c _) n P d

lemma integrable_gauss_gauss_inv {a b : ℝ} (ha : 0 < a) (hb : 0 < b) (c e : R3) :
    Integrable fun z : R3 × R3 => exp (-a * ‖z.1 - c‖ ^ 2) * exp (-b * ‖z.2 - e‖ ^ 2) * ‖z.1 - z.2‖⁻¹ := by
  refine ⟨(by fun_prop : Measurable fun z : R3 × R3 =>
    exp (-a * ‖z.1 - c‖ ^ 2) * exp (-b * ‖z.2 - e‖ ^ 2) * ‖z.1 - z.2‖⁻¹).aestronglyMeasurable, ?_⟩
  rw [hasFiniteIntegral_iff_ofReal (Filter.Eventually.of_forall fun r => by positivity)]
  have h : ∀ z : R3 × R3, ENNReal.ofReal (exp (-a * ‖z.1 - c‖ ^ 2) * exp (-b * ‖z.2 - e‖ ^ 2) * ‖z.1 - z.2‖⁻¹)
      = ENNReal.ofReal (exp (-a * ‖z.1 - c‖ ^ 2)) * ENNReal.ofReal (exp (-b * ‖z.2 - e‖ ^ 2))
        * ENNReal.ofReal ‖z.1 - z.2‖⁻¹ := fun z => by
    rw [ENNReal.ofReal_mul (by positivity), ENNReal.ofReal_mul (exp_pos _).le]
  simp_rw [h]
  rw [lintegral_gauss_gauss_coulomb ha hb]
  exact ENNReal.ofReal_lt_top

/-- The two-electron integral of two Hermite Gaussians:
`2π^{5/2}/(pq√(p+q)) (-1)^{τ+ν+φ} R^0_{t+τ,u+ν,v+φ}(pq/(p+q), P - Q)`. -/
theorem eri_hermite {p q : ℝ} (hp : 0 < p) (hq : 0 < q) (n m : Fin 3 → ℕ) (P Q : Fin 3 → ℝ) :
    ∫ z : R3 × R3, lam p n P z.1 * lam q m Q z.2 * ‖z.1 - z.2‖⁻¹
      = 2 * π ^ 2 * √π / (p * q * √(p + q)) * (-1) ^ (m 0 + m 1 + m 2)
        * rvec (p * q / (p + q)) ![n 0 + m 0, n 1 + m 1, n 2 + m 2] (P - Q) := by
  set θ := p * q / (p + q) with hθ
  set c := 2 * π ^ 2 * √π / (p * q * √(p + q)) with hc
  have p4 : 0 < p / 4 := by positivity
  have q4 : 0 < q / 4 := by positivity
  -- raise the orders of the first Gaussian, the second being spherical
  have first : ∀ (t u v : ℕ) (P Q : Fin 3 → ℝ),
      ∫ z : R3 × R3, lam p ![t, u, v] P z.1 * (lam q ![0, 0, 0] Q z.2 * ‖z.1 - z.2‖⁻¹)
        = c * rvec θ ![t, u, v] (P - Q) := by
    intro t u v P Q
    refine eq_rvec_of_deriv θ c Q
      (fun n P => ∫ z : R3 × R3, lam p n P z.1 * (lam q ![0, 0, 0] Q z.2 * ‖z.1 - z.2‖⁻¹))
      (fun P => ?_) (fun n P d => ?_) t u v P
    · simp_rw [lam_zero, ← mul_assoc]
      rw [eri_ssss hp hq, rvec_zero]
    · refine hasDerivAt_integral_lam (μ := volume) Prod.fst measurable_fst
        (fun z : R3 × R3 => lam q ![0, 0, 0] Q z.2 * ‖z.1 - z.2‖⁻¹) (by fun_prop) hp (fun b hb e => ?_) n P d
      refine (integrable_gauss_gauss_inv hb hq e (WithLp.toLp 2 Q)).congr (Filter.Eventually.of_forall fun z => ?_)
      simp only [lam_zero]
      rw [abs_of_nonneg (by positivity), mul_assoc]
  -- then the second: differentiating a function of `P - Q` in `Q` changes the sign
  have second : ∀ (t u v : ℕ) (Q : Fin 3 → ℝ),
      ∫ z : R3 × R3, lam q ![t, u, v] Q z.2 * (lam p n P z.1 * ‖z.1 - z.2‖⁻¹)
        = c * (-1) ^ (t + u + v) * rvec θ ![n 0 + t, n 1 + u, n 2 + v] (P - Q) := by
    have hn : n = ![n 0, n 1, n 2] := by funext e; fin_cases e <;> rfl
    have J : ∀ (m : Fin 3 → ℕ) (Q : Fin 3 → ℝ) (d : Fin 3),
        HasDerivAt (fun s => ∫ z : R3 × R3, lam q m (Function.update Q d s) z.2 * (lam p n P z.1 * ‖z.1 - z.2‖⁻¹))
          (∫ z : R3 × R3, lam q (raise m d) Q z.2 * (lam p n P z.1 * ‖z.1 - z.2‖⁻¹)) (Q d) := by
      intro m Q d
      refine hasDerivAt_integral_lam (μ := volume) Prod.snd measurable_snd
        (fun z : R3 × R3 => lam p n P z.1 * ‖z.1 - z.2‖⁻¹) (by fun_prop) hq (fun b hb e => ?_) m Q d
      obtain ⟨K, hK, h⟩ := lam_bound hp n
      refine ((integrable_gauss_gauss_inv p4 hb (WithLp.toLp 2 P) e).const_mul K).mono'
        (by fun_prop : Measurable fun z : R3 × R3 =>
          exp (-b * ‖z.2 - e‖ ^ 2) * |lam p n P z.1 * ‖z.1 - z.2‖⁻¹|).aestronglyMeasurable
        (Filter.Eventually.of_forall fun z => ?_)
      rw [Real.norm_of_nonneg (by positivity), abs_mul, abs_of_nonneg (inv_nonneg.2 (norm_nonneg _))]
      have := h P P z.1 (fun d => by simp)
      calc exp (-b * ‖z.2 - e‖ ^ 2) * (|lam p n P z.1| * ‖z.1 - z.2‖⁻¹)
          ≤ exp (-b * ‖z.2 - e‖ ^ 2) * (K * exp (-(p / 4) * ‖z.1 - WithLp.toLp 2 P‖ ^ 2) * ‖z.1 - z.2‖⁻¹) :=
            mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right this (inv_nonneg.2 (norm_nonneg _)))
              (exp_pos _).le
        _ = K * (exp (-(p / 4) * ‖z.1 - WithLp.toLp 2 P‖ ^ 2) * exp (-b * ‖z.2 - e‖ ^ 2) * ‖z.1 - z.2‖⁻¹) := by
            ring
    have base : ∀ Q : Fin 3 → ℝ, ∫ z : R3 × R3, lam q ![0, 0, 0] Q z.2 * (lam p n P z.1 * ‖z.1 - z.2‖⁻¹)
        = c * rvec θ ![n 0, n 1, n 2] (P - Q) := by
      intro Q
      rw [← first, ← hn]
      exact integral_congr_ae (Filter.Eventually.of_forall fun z => by ring)
    -- the derivative of `R(P - Q)` in a component of `Q` changes sign
    have R : ∀ (k : Fin 3 → ℕ) (Q : Fin 3 → ℝ) (d : Fin 3),
        HasDerivAt (fun s => rvec θ k (P - Function.update Q d s)) (-rvec θ (raise k d) (P - Q)) (Q d) := by
      intro k Q d
      have e : ∀ s, P - Function.update Q d s = Function.update (P - Q) d (P d - s) := by
        intro s
        funext e
        rcases eq_or_ne e d with rfl | he
        · simp
        · simp [Function.update_of_ne he]
      simp only [e]
      have := (hasDerivAt_rvec θ k (P - Q) d).comp_of_eq (Q d) ((hasDerivAt_id (Q d)).const_sub (P d)) (by simp)
      rw [mul_neg_one] at this
      exact this
    have step : ∀ (k : Fin 3 → ℕ) (d : Fin 3) (a : ℝ) (j : Fin 3 → ℕ),
        (∀ Q : Fin 3 → ℝ, ∫ z : R3 × R3, lam q k Q z.2 * (lam p n P z.1 * ‖z.1 - z.2‖⁻¹)
          = a * rvec θ j (P - Q)) →
        ∀ Q : Fin 3 → ℝ, ∫ z : R3 × R3, lam q (raise k d) Q z.2 * (lam p n P z.1 * ‖z.1 - z.2‖⁻¹)
          = -a * rvec θ (raise j d) (P - Q) := by
      intro k d a j h Q
      refine (J k Q d).unique ?_
      simp only [h]
      refine ((R j Q d).const_mul a).congr_deriv ?_
      ring
    have hz : ∀ v (Q : Fin 3 → ℝ), ∫ z : R3 × R3, lam q ![0, 0, v] Q z.2 * (lam p n P z.1 * ‖z.1 - z.2‖⁻¹)
        = c * (-1) ^ v * rvec θ ![n 0, n 1, n 2 + v] (P - Q) := by
      intro v
      induction v with
      | zero => simpa using base
      | succ v ih =>
        have r : raise ![0, 0, v] 2 = ![0, 0, v + 1] := by funext e; fin_cases e <;> simp [raise]
        have r' : raise ![n 0, n 1, n 2 + v] 2 = ![n 0, n 1, n 2 + (v + 1)] := by
          funext e; fin_cases e <;> simp [raise, add_assoc]
        intro Q
        have := step _ 2 _ _ ih Q
        rw [r, r'] at this
        rw [this, pow_succ]; ring
    have hy : ∀ u v (Q : Fin 3 → ℝ), ∫ z : R3 × R3, lam q ![0, u, v] Q z.2 * (lam p n P z.1 * ‖z.1 - z.2‖⁻¹)
        = c * (-1) ^ (u + v) * rvec θ ![n 0, n 1 + u, n 2 + v] (P - Q) := by
      intro u v
      induction u with
      | zero => simpa using hz v
      | succ u ih =>
        have r : raise ![0, u, v] 1 = ![0, u + 1, v] := by funext e; fin_cases e <;> simp [raise]
        have r' : raise ![n 0, n 1 + u, n 2 + v] 1 = ![n 0, n 1 + (u + 1), n 2 + v] := by
          funext e; fin_cases e <;> simp [raise, add_assoc]
        intro Q
        have := step _ 1 _ _ ih Q
        rw [r, r'] at this
        rw [this, show u + 1 + v = (u + v) + 1 by ring, pow_succ]; ring
    intro t u v
    induction t with
    | zero => intro Q; simpa using hy u v Q
    | succ t ih =>
      have r : raise ![t, u, v] 0 = ![t + 1, u, v] := by funext e; fin_cases e <;> simp [raise]
      have r' : raise ![n 0 + t, n 1 + u, n 2 + v] 0 = ![n 0 + (t + 1), n 1 + u, n 2 + v] := by
        funext e; fin_cases e <;> simp [raise, add_assoc]
      intro Q
      have := step _ 0 _ _ ih Q
      rw [r, r'] at this
      rw [this, show t + 1 + u + v = (t + u + v) + 1 by ring, pow_succ]; ring
  have hm : m = ![m 0, m 1, m 2] := by funext e; fin_cases e <;> rfl
  have := second (m 0) (m 1) (m 2) Q
  rw [← hm] at this
  rw [← this]
  exact integral_congr_ae (Filter.Eventually.of_forall fun z => by ring)

end AimProofs.Integrals
