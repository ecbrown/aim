/- Copyright (C) 2026 Eric Brown -/
/-
What Gaussian densities do not guarantee.

`shell`: the density `r² exp(-r²)` of a filled p shell is analytic, positive almost everywhere, decays and satisfies
register F7, but has a whole sphere of critical points: countability fails by symmetry.

`planes`: `(x₀² - 1)² exp(-r²) + exp(-4 r²)` is strictly positive everywhere, with nonnegative occupations, and
violates the inward-gradient condition F7 about every centre.
-/
import AimProofs.DensitiesFar
import Mathlib.Analysis.Real.Cardinality
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic

open Matrix Set Filter MeasureTheory
open scoped Topology

namespace AimProofs.Densities

open AimProofs.Certify (dotL dotL_apply jac)

theorem hasFDerivAt_sumsq (x : Fin 3 → ℝ) :
    HasFDerivAt (fun y : Fin 3 → ℝ => ∑ k, y k ^ 2) (dotL fun k => 2 * x k) x := by
  have h1 : ∀ k : Fin 3, HasFDerivAt (fun y : Fin 3 → ℝ => y k ^ 2)
      ((2 * x k) • ContinuousLinearMap.proj (R := ℝ) k) x := by
    intro k
    have := (hasFDerivAt_apply (𝕜 := ℝ) k x).pow 2
    simpa using this
  refine (HasFDerivAt.fun_sum (u := Finset.univ) fun k _ => h1 k).congr_fderiv ?_
  ext v
  simp [dotL_apply]

/-! ### A sphere of critical points -/

/-- Three p functions at the origin, each doubly weighted equally. -/
noncomputable def shell : Orbitals 3 3 3 :=
  ⟨fun p => ⟨0, 1 / 2, Pi.single p 1⟩, fun i p => if i = p then 1 else 0, fun _ => 1⟩

theorem shell_orb (i : Fin 3) (x : Fin 3 → ℝ) : shell.orb i 0 x = x i * Real.exp (-(1 / 2 * ∑ k, x k ^ 2)) := by
  simp only [Orbitals.orb, shell, ite_mul, one_mul, zero_mul, Finset.sum_ite_eq, Finset.mem_univ, if_true,
    Prim.eval_zero, Pi.zero_apply, sub_zero]
  congr 1
  fin_cases i <;> simp [Fin.prod_univ_three]

theorem shell_rho : shell.rho = fun x => (∑ k, x k ^ 2) * Real.exp (-(∑ k, x k ^ 2)) := by
  funext x
  have e : Real.exp (-(1 / 2 * ∑ k, x k ^ 2)) ^ 2 = Real.exp (-(∑ k, x k ^ 2)) := by
    rw [sq, ← Real.exp_add]; ring_nf
  simp only [Orbitals.rho, shell_orb, mul_pow, e]
  rw [Finset.sum_mul]
  simp [shell]

theorem shell_drho (x : Fin 3 → ℝ) :
    shell.drho x = fun k => 2 * x k * (1 - ∑ j, x j ^ 2) * Real.exp (-(∑ j, x j ^ 2)) := by
  have h : HasFDerivAt shell.rho
      (dotL fun k => 2 * x k * (1 - ∑ j, x j ^ 2) * Real.exp (-(∑ j, x j ^ 2))) x := by
    rw [shell_rho]
    refine ((hasFDerivAt_sumsq x).mul (hasFDerivAt_sumsq x).fun_neg.exp).congr_fderiv ?_
    ext v
    simp only [ContinuousLinearMap.add_apply, ContinuousLinearMap.smul_apply, ContinuousLinearMap.neg_apply,
      dotL_apply, smul_eq_mul, mul_neg, Finset.mul_sum, ← Finset.sum_neg_distrib, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun k _ => by ring
  funext k
  have := DFunLike.congr_fun ((shell.hasFDerivAt_rho x).unique h) (Pi.single k 1)
  rwa [dotL_single, dotL_single] at this

/-- **Countability fails by symmetry.** All the other hypotheses hold: nonnegative occupations, positive almost
everywhere, decay, and the gradient points inward outside the ball of radius 2. -/
theorem shell_uncountable :
    (∀ i, 0 ≤ shell.occ i) ∧ (∀ᵐ x : Fin 3 → ℝ, 0 < shell.rho x) ∧
    Tendsto shell.rho (cocompact (Fin 3 → ℝ)) (𝓝 0) ∧ Topo.InwardAtInfinity (n := 2) (Topo.grad shell.rho) ∧
    ¬ (Basins.criticalSet shell.rho).Countable := by
  have occ : ∀ i, 0 ≤ shell.occ i := fun _ => zero_le_one
  have g : Basins.gradient shell.rho = shell.drho := basins_gradient_eq shell.hasFDerivAt_rho
  refine ⟨occ, shell.rho_ae_pos occ ⟨Pi.single 0 1, ?_⟩,
    shell.rho_tendsto_zero (fun _ => by norm_num [shell]) (by norm_num), ⟨2, fun x hx => ?_⟩, fun c => ?_⟩
  · simp [shell_rho, Fin.sum_univ_three]
  · change ∑ i, Basins.gradient shell.rho x i * x i < 0
    have e : ∑ i, Basins.gradient shell.rho x i * x i =
        2 * (∑ j, x j ^ 2) * (1 - ∑ j, x j ^ 2) * Real.exp (-(∑ j, x j ^ 2)) := by
      rw [g, shell_drho, Finset.mul_sum, Finset.sum_mul, Finset.sum_mul]
      exact Finset.sum_congr rfl fun _ _ => by ring
    have r : (4 : ℝ) ≤ ∑ j, x j ^ 2 := by
      have := hx
      simp only [Topo.sq] at this
      linarith
    rw [e]
    exact mul_neg_of_neg_of_pos (mul_neg_of_pos_of_neg (by linarith) (by linarith)) (Real.exp_pos _)
  · set γ : ℝ → (Fin 3 → ℝ) := fun t => ![Real.cos t, Real.sin t, 0] with hγ
    have unit : ∀ t, ∑ j, γ t j ^ 2 = 1 := fun t => by
      simp [hγ, Fin.sum_univ_three, Real.cos_sq_add_sin_sq]
    have sub : MapsTo γ (Ioo 0 Real.pi) (Basins.criticalSet shell.rho) := by
      intro t _
      refine ⟨?_, ?_⟩
      · rw [g, shell_drho]
        funext k
        simp [unit]
      · simp [shell_rho, unit, Real.exp_pos]
    have inj : InjOn γ (Ioo 0 Real.pi) := by
      intro a ha b hb e
      have : Real.cos a = Real.cos b := by simpa [hγ] using congrFun e 0
      exact Real.injOn_cos (Ioo_subset_Icc_self ha) (Ioo_subset_Icc_self hb) this
    have := sub.countable_of_injOn inj c
    rw [Cardinal.Real.Ioo_countable_iff] at this
    exact absurd Real.pi_pos (not_lt.2 this)

/-! ### Inward gradient fails -/

/-- `ψ₁ = (x₀² - 1) exp(-r²/2)`, `ψ₂ = exp(-2 r²)`, one electron each. -/
noncomputable def planes : Orbitals 3 3 2 :=
  ⟨![⟨0, 1 / 2, ![2, 0, 0]⟩, ⟨0, 1 / 2, 0⟩, ⟨0, 2, 0⟩], ![![1, -1, 0], ![0, 0, 1]], ![1, 1]⟩

theorem planes_rho : planes.rho = fun x =>
    (x 0 ^ 2 - 1) ^ 2 * Real.exp (-(∑ k, x k ^ 2)) + Real.exp (-(4 * ∑ k, x k ^ 2)) := by
  funext x
  have o0 : planes.orb 0 0 x = (x 0 ^ 2 - 1) * Real.exp (-(1 / 2 * ∑ k, x k ^ 2)) := by
    simp [Orbitals.orb, planes, Fin.sum_univ_three, Prim.eval_zero, Fin.prod_univ_three]
    ring
  have o1 : planes.orb 1 0 x = Real.exp (-(2 * ∑ k, x k ^ 2)) := by
    simp [Orbitals.orb, planes, Fin.sum_univ_three, Prim.eval_zero, Fin.prod_univ_three]
  have e1 : Real.exp (-(1 / 2 * ∑ k, x k ^ 2)) ^ 2 = Real.exp (-(∑ k, x k ^ 2)) := by
    rw [sq, ← Real.exp_add]; ring_nf
  have e2 : Real.exp (-(2 * ∑ k, x k ^ 2)) ^ 2 = Real.exp (-(4 * ∑ k, x k ^ 2)) := by
    rw [sq, ← Real.exp_add]; ring_nf
  simp only [Orbitals.rho, Fin.sum_univ_two, o0, o1, mul_pow, e1, e2]
  simp [planes]

theorem planes_pos (x : Fin 3 → ℝ) : 0 < planes.rho x := by
  rw [planes_rho]
  exact add_pos_of_nonneg_of_pos (mul_nonneg (sq_nonneg _) (Real.exp_pos _).le) (Real.exp_pos _)

theorem planes_radial (x c : Fin 3 → ℝ) : ∑ k, planes.drho x k * (x k - c k) =
    Real.exp (-(∑ k, x k ^ 2)) * ((x 0 - c 0) * (x 0 * (4 - 2 * (x 0 ^ 2 - 1)) * (x 0 ^ 2 - 1)) -
      2 * (x 0 ^ 2 - 1) ^ 2 * (x 1 * (x 1 - c 1) + x 2 * (x 2 - c 2))) -
    8 * Real.exp (-(4 * ∑ k, x k ^ 2)) * ((x 0 - c 0) * x 0 + x 1 * (x 1 - c 1) + x 2 * (x 2 - c 2)) := by
  have h0 : HasFDerivAt (fun y : Fin 3 → ℝ => (y 0 ^ 2 - 1) ^ 2)
      ((4 * x 0 * (x 0 ^ 2 - 1)) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) 0) x := by
    refine ((((hasFDerivAt_apply (𝕜 := ℝ) (0 : Fin 3) x).pow 2).sub_const 1).pow 2).congr_fderiv ?_
    ext v
    simp
    ring
  have h := ((h0.mul (hasFDerivAt_sumsq x).fun_neg.exp).add ((hasFDerivAt_sumsq x).const_mul 4).fun_neg.exp)
  have u := DFunLike.congr_fun ((planes.hasFDerivAt_rho x).unique
    (h.congr_of_eventuallyEq (Eventually.of_forall fun y => by rw [planes_rho]; rfl))) (fun k => x k - c k)
  rw [dotL_apply] at u
  rw [u]
  simp [dotL_apply, Fin.sum_univ_three]
  ring

/-- **A strictly positive Gaussian density that violates F7 about every centre.** However large the ball, there is a
point outside it at which the density increases along the ray from the centre. -/
theorem planes_not_inward (c : Fin 3 → ℝ) (R : ℝ) :
    ∃ x : Fin 3 → ℝ, R ^ 2 ≤ ∑ k, (x k - c k) ^ 2 ∧ 0 < ∑ k, planes.drho x k * (x k - c k) := by
  obtain ⟨s, s2, sc⟩ : ∃ s : ℝ, s ^ 2 = 1 ∧ s - c 0 ≠ 0 := by
    by_cases h : c 0 = 1
    · exact ⟨-1, by norm_num, by rw [h]; norm_num⟩
    · exact ⟨1, by norm_num, sub_ne_zero.2 (Ne.symm h)⟩
  set κ := (s - c 0) / 2 with hκ
  have κ0 : κ ≠ 0 := div_ne_zero sc two_ne_zero
  set X : ℝ → (Fin 3 → ℝ) := fun T => ![s + κ * (T⁻¹) ^ 2, c 1 + T, c 2] with hX
  set r : ℝ → ℝ := fun T => ∑ k, X T k ^ 2 with hr
  set x0 : ℝ → ℝ := fun T => s + κ * (T⁻¹) ^ 2 with hx0
  have i0 : Tendsto (fun T : ℝ => T⁻¹) atTop (𝓝 0) := tendsto_inv_atTop_zero
  have t0 : Tendsto x0 atTop (𝓝 s) := by simpa [hx0] using ((i0.pow 2).const_mul κ).const_add s
  have tx1 : Tendsto (fun T => 1 + c 1 * T⁻¹) atTop (𝓝 1) := by simpa using (i0.const_mul (c 1)).const_add 1
  -- `h T²` for `h = x₀² - 1`
  set H : ℝ → ℝ := fun T => 2 * s * κ + κ ^ 2 * (T⁻¹) ^ 2 with hH
  have tH : Tendsto H atTop (𝓝 (2 * s * κ)) := by
    simpa [hH] using ((i0.pow 2).const_mul (κ ^ 2)).const_add (2 * s * κ)
  have th : Tendsto (fun T => x0 T ^ 2 - 1) atTop (𝓝 0) := by simpa [s2] using (t0.pow 2).sub_const 1
  -- the tight Gaussian is negligible
  have decay : ∀ k : ℕ, Tendsto (fun T => T ^ k * Real.exp (-(3 * r T))) atTop (𝓝 0) := by
    intro k
    refine squeeze_zero' ?_ ?_ (Real.tendsto_pow_mul_exp_neg_atTop_nhds_zero k)
    · filter_upwards [eventually_ge_atTop 0] with T hT
      exact mul_nonneg (pow_nonneg hT _) (Real.exp_pos _).le
    · filter_upwards [eventually_ge_atTop (max 0 (1 + 2 * |c 1|))] with T hT
      have T0 : 0 ≤ T := (le_max_left _ _).trans hT
      have T1 : 1 + 2 * |c 1| ≤ T := (le_max_right _ _).trans hT
      refine mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 (neg_le_neg ?_)) (pow_nonneg T0 _)
      have le : (c 1 + T) ^ 2 ≤ r T := by
        have : r T = x0 T ^ 2 + (c 1 + T) ^ 2 + c 2 ^ 2 := by simp [hr, hX, hx0, Fin.sum_univ_three]
        nlinarith [sq_nonneg (x0 T), sq_nonneg (c 2)]
      have a := neg_abs_le (c 1)
      have b := abs_nonneg (c 1)
      have : (T + 1) / 2 ≤ c 1 + T := by linarith
      nlinarith [sq_nonneg (T - 1)]
  set main : ℝ → ℝ := fun T =>
    (x0 T - c 0) * (x0 T * (4 - 2 * (x0 T ^ 2 - 1))) * H T - 2 * H T * H T * (1 + c 1 * T⁻¹) with hmain
  set tail : ℝ → ℝ := fun T => 8 * ((x0 T - c 0) * x0 T * (T ^ 2 * Real.exp (-(3 * r T))) +
    (1 + c 1 * T⁻¹) * (T ^ 4 * Real.exp (-(3 * r T)))) with htail
  have lim : Tendsto (fun T => main T - tail T) atTop (𝓝 (8 * κ ^ 2)) := by
    have m := (((t0.sub_const (c 0)).mul (t0.mul ((th.const_mul 2).const_sub 4))).mul tH).sub
      (((tH.const_mul 2).mul tH).mul tx1)
    have t := ((((t0.sub_const (c 0)).mul t0).mul (decay 2)).add (tx1.mul (decay 4))).const_mul 8
    have e : (s - c 0) * (s * (4 - 2 * 0)) * (2 * s * κ) - 2 * (2 * s * κ) * (2 * s * κ) * 1 -
        8 * ((s - c 0) * s * 0 + 1 * 0) = 8 * κ ^ 2 := by
      have : s - c 0 = 2 * κ := by rw [hκ]; ring
      rw [this]
      linear_combination (8 * κ ^ 2 * 1) * s2
    rw [← e]
    exact m.sub t
  have pos := lim.eventually (lt_mem_nhds (show (0 : ℝ) < 8 * κ ^ 2 by positivity))
  obtain ⟨T, hT, T1⟩ := (pos.and (eventually_ge_atTop (max 1 |R|))).exists
  have T0 : T ≠ 0 := (lt_of_lt_of_le zero_lt_one ((le_max_left _ _).trans T1)).ne'
  refine ⟨X T, ?_, ?_⟩
  · have a : R ^ 2 ≤ T ^ 2 := by
      rw [← sq_abs R]
      exact pow_le_pow_left₀ (abs_nonneg _) ((le_max_right _ _).trans T1) 2
    have : ∑ k, (X T k - c k) ^ 2 = (x0 T - c 0) ^ 2 + T ^ 2 := by simp [hX, hx0, Fin.sum_univ_three]
    nlinarith [sq_nonneg (x0 T - c 0)]
  · have h4 : x0 T ^ 2 - 1 = H T * (T⁻¹) ^ 2 := by
      simp only [hx0, hH]
      linear_combination s2
    have e : ∑ k, planes.drho (X T) k * (X T k - c k) =
        Real.exp (-(r T)) * (T⁻¹) ^ 2 * (main T - tail T) := by
      rw [planes_radial]
      have a0 : X T 0 = x0 T := rfl
      have a1 : X T 1 = c 1 + T := rfl
      have a2 : X T 2 = c 2 := rfl
      have ex : Real.exp (-(4 * r T)) = Real.exp (-(r T)) * Real.exp (-(3 * r T)) := by
        rw [← Real.exp_add]; ring_nf
      change Real.exp (-(r T)) * _ - 8 * Real.exp (-(4 * r T)) * _ = _
      rw [ex, a0, a1, a2, h4]
      simp only [hmain, htail]
      rw [h4]
      field_simp
      ring
    rw [e]
    exact mul_pos (mul_pos (Real.exp_pos _) (pow_pos (inv_pos.2 (lt_of_lt_of_le zero_lt_one
      ((le_max_left _ _).trans T1))) 2)) hT

/-- In particular the register condition F7 (balls about the origin) fails. -/
theorem planes_not_inwardAtInfinity : ¬ Topo.InwardAtInfinity (n := 2) (Topo.grad planes.rho) := by
  rintro ⟨R, h⟩
  obtain ⟨x, hx, pos⟩ := planes_not_inward 0 R
  simp only [Pi.zero_apply, sub_zero] at hx pos
  have g : Topo.grad (n := 2) planes.rho = planes.drho := topo_grad_eq (m := 2) planes.hasFDerivAt_rho
  have := h x hx
  rw [g] at this
  exact lt_asymm pos this

end AimProofs.Densities
