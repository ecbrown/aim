/- Copyright (C) 2026 Eric Brown -/
/-
Densities from finite Gaussian bases: Cartesian primitives, orbitals as finite combinations of them (contraction is
absorbed in the coefficients), and a density `Σ i, n i * (ψ i)^2` with occupation numbers `n`. First and second
derivatives in closed form, analyticity, smoothness and decay.
-/
import AimProofs.CertifyGaussian
import Mathlib.Analysis.Analytic.Constructions
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Exponential
import Mathlib.Analysis.Calculus.ContDiff.Operations
import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics
import Mathlib.Analysis.Matrix.PosDef

open Matrix Set Filter
open scoped Topology ContDiff

namespace AimProofs.Densities

open AimProofs.Certify (dotL dotL_apply jac)

variable {n P M : ℕ}

/-- The one-dimensional factor `t^l exp(-α t²)` (`d = 0`), its first (`d = 1`) and second (`d ≥ 2`) derivative. -/
noncomputable def fac (l : ℕ) (α : ℝ) (d : ℕ) (t : ℝ) : ℝ :=
  (match d with
    | 0 => t ^ l
    | 1 => l * t ^ (l - 1) - 2 * α * t ^ (l + 1)
    | _ => l * (l - 1 : ℕ) * t ^ (l - 2) - 2 * α * (2 * l + 1) * t ^ l + 4 * α ^ 2 * t ^ (l + 2)) *
  Real.exp (-(α * t ^ 2))

theorem hasDerivAt_expsq (α t : ℝ) :
    HasDerivAt (fun s => Real.exp (-(α * s ^ 2))) (-(2 * α * t) * Real.exp (-(α * t ^ 2))) t := by
  have h := (((hasDerivAt_pow 2 t).const_mul α).fun_neg).exp
  refine h.congr_deriv ?_
  simp; ring

theorem hasDerivAt_fac0 (l : ℕ) (α t : ℝ) : HasDerivAt (fac l α 0) (fac l α 1 t) t := by
  have h := (hasDerivAt_pow l t).mul (hasDerivAt_expsq α t)
  refine h.congr_deriv ?_
  simp only [fac]
  ring

theorem natCast_mul_pow_pred (l : ℕ) (t : ℝ) : (l : ℝ) * t ^ (l - 1) * t = l * t ^ l := by
  rcases l with _ | l
  · simp
  · rw [Nat.add_sub_cancel, pow_succ]; ring

theorem hasDerivAt_fac1 (l : ℕ) (α t : ℝ) : HasDerivAt (fac l α 1) (fac l α 2 t) t := by
  have h := (((hasDerivAt_pow (l - 1) t).const_mul (l : ℝ)).sub
    ((hasDerivAt_pow (l + 1) t).const_mul (2 * α))).mul (hasDerivAt_expsq α t)
  refine h.congr_deriv ?_
  simp only [fac, Pi.sub_apply, Nat.add_sub_cancel, show l - 1 - 1 = l - 2 by omega]
  have e := natCast_mul_pow_pred l t
  push_cast
  linear_combination (-(2 * α) * Real.exp (-(α * t ^ 2))) * e

theorem hasDerivAt_fac {l : ℕ} {α : ℝ} {d : ℕ} (hd : d ≤ 1) (t : ℝ) :
    HasDerivAt (fac l α d) (fac l α (d + 1) t) t := by
  interval_cases d
  · exact hasDerivAt_fac0 l α t
  · exact hasDerivAt_fac1 l α t

/-- A Cartesian Gaussian primitive: centre, exponent and powers. -/
structure Prim (n : ℕ) where
  A : Fin n → ℝ
  α : ℝ
  l : Fin n → ℕ

/-- The primitive differentiated `d k` times in coordinate `k` (each `d k ≤ 2`). `d = 0` is the primitive itself. -/
noncomputable def Prim.value (g : Prim n) (d : Fin n → ℕ) (x : Fin n → ℝ) : ℝ :=
  ∏ k, fac (g.l k) g.α (d k) (x k - g.A k)

theorem Prim.eval_zero (g : Prim n) (x : Fin n → ℝ) :
    g.value 0 x = (∏ k, (x k - g.A k) ^ g.l k) * Real.exp (-(g.α * ∑ k, (x k - g.A k) ^ 2)) := by
  simp only [Prim.value, Pi.zero_apply, fac]
  rw [Finset.prod_mul_distrib, ← Real.exp_sum, Finset.mul_sum, Finset.sum_neg_distrib]

/-- One more derivative in coordinate `k`. -/
def bump (d : Fin n → ℕ) (k : Fin n) : Fin n → ℕ := Function.update d k (d k + 1)

theorem Prim.hasFDerivAt_eval (g : Prim n) {d : Fin n → ℕ} (hd : ∀ k, d k ≤ 1) (x : Fin n → ℝ) :
    HasFDerivAt (g.value d) (dotL fun k => g.value (bump d k) x) x := by
  have h1 : ∀ k : Fin n, HasFDerivAt (fun y : Fin n → ℝ => fac (g.l k) g.α (d k) (y k - g.A k))
      (fac (g.l k) g.α (d k + 1) (x k - g.A k) • ContinuousLinearMap.proj (R := ℝ) k) x := by
    intro k
    exact (hasDerivAt_fac (hd k) _).comp_hasFDerivAt x ((hasFDerivAt_apply (𝕜 := ℝ) k x).sub_const (g.A k))
  have h := HasFDerivAt.finsetProd (u := Finset.univ) fun k _ => h1 k
  refine h.congr_fderiv ?_
  ext v
  simp only [dotL_apply, ContinuousLinearMap.sum_apply, ContinuousLinearMap.smul_apply,
    ContinuousLinearMap.proj_apply, smul_eq_mul]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [← mul_assoc]
  congr 1
  rw [Prim.value, ← Finset.prod_erase_mul _ _ (Finset.mem_univ k)]
  congr 1
  · refine Finset.prod_congr rfl fun j hj => ?_
    rw [bump, Function.update_of_ne (Finset.ne_of_mem_erase hj)]
  · rw [bump, Function.update_self]

theorem Prim.analyticOnNhd (g : Prim n) (d : Fin n → ℕ) : AnalyticOnNhd ℝ (g.value d) univ := by
  intro x _
  refine Finset.analyticAt_fun_prod _ fun k _ => ?_
  have t : AnalyticAt ℝ (fun y : Fin n → ℝ => y k - g.A k) x :=
    ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin n => ℝ) k).analyticAt x).sub analyticAt_const
  have e : AnalyticAt ℝ (fun y : Fin n → ℝ => Real.exp (-(g.α * (y k - g.A k) ^ 2))) x :=
    ((analyticAt_const.fun_mul (AnalyticAt.fun_pow t 2)).fun_neg).rexp
  unfold fac
  refine AnalyticAt.fun_mul ?_ e
  rcases d k with _ | _ | m
  · exact AnalyticAt.fun_pow t _
  · exact (analyticAt_const.fun_mul (AnalyticAt.fun_pow t _)).fun_sub (analyticAt_const.fun_mul (AnalyticAt.fun_pow t _))
  · exact ((analyticAt_const.fun_mul (AnalyticAt.fun_pow t _)).fun_sub (analyticAt_const.fun_mul (AnalyticAt.fun_pow t _))).fun_add
      (analyticAt_const.fun_mul (AnalyticAt.fun_pow t _))

/-- Orbitals `ψ i = Σ p, c i p * g p` over primitives `g p`, with occupation numbers `occ i`. A contracted basis
function is a fixed combination of primitives, so contracted orbitals are of this form. -/
structure Orbitals (n P M : ℕ) where
  g : Fin P → Prim n
  c : Fin M → Fin P → ℝ
  occ : Fin M → ℝ

namespace Orbitals

variable (S : Orbitals n P M)

/-- Orbital `i`, differentiated according to `d`. -/
noncomputable def orb (i : Fin M) (d : Fin n → ℕ) (x : Fin n → ℝ) : ℝ := ∑ p, S.c i p * (S.g p).value d x

/-- The density. -/
noncomputable def rho (x : Fin n → ℝ) : ℝ := ∑ i, S.occ i * (S.orb i 0 x) ^ 2

/-- First derivatives of the density. -/
noncomputable def drho (x : Fin n → ℝ) (k : Fin n) : ℝ :=
  ∑ i, 2 * S.occ i * (S.orb i 0 x * S.orb i (bump 0 k) x)

/-- Second derivatives of the density. -/
noncomputable def ddrho (x : Fin n → ℝ) : Matrix (Fin n) (Fin n) ℝ :=
  Matrix.of fun k j => ∑ i, 2 * S.occ i *
    (S.orb i (bump 0 j) x * S.orb i (bump 0 k) x + S.orb i 0 x * S.orb i (bump (bump 0 k) j) x)

theorem hasFDerivAt_orb (i : Fin M) {d : Fin n → ℕ} (hd : ∀ k, d k ≤ 1) (x : Fin n → ℝ) :
    HasFDerivAt (S.orb i d) (dotL fun k => S.orb i (bump d k) x) x := by
  have h := HasFDerivAt.fun_sum (u := Finset.univ) fun p _ => ((S.g p).hasFDerivAt_eval hd x).const_mul (S.c i p)
  refine h.congr_fderiv ?_
  ext v
  simp only [ContinuousLinearMap.sum_apply, ContinuousLinearMap.smul_apply, dotL_apply, smul_eq_mul, orb,
    Finset.mul_sum, Finset.sum_mul]
  rw [Finset.sum_comm]
  exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun a _ => by ring

theorem hasFDerivAt_rho (x : Fin n → ℝ) : HasFDerivAt S.rho (dotL (S.drho x)) x := by
  have h := HasFDerivAt.fun_sum (u := Finset.univ) fun i _ =>
    (((S.hasFDerivAt_orb i (d := 0) (fun _ => zero_le_one) x).pow 2).const_mul (S.occ i))
  refine h.congr_fderiv ?_
  ext v
  simp only [ContinuousLinearMap.sum_apply, ContinuousLinearMap.smul_apply, dotL_apply, smul_eq_mul, drho,
    Finset.sum_mul, Finset.mul_sum]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun k _ => ?_
  simp
  ring

theorem bump_zero_le (k j : Fin n) : bump (0 : Fin n → ℕ) k j ≤ 1 := by
  unfold bump
  rcases eq_or_ne j k with h | h
  · subst h; simp
  · simp [Function.update_of_ne h]

theorem hasFDerivAt_drho (x : Fin n → ℝ) : HasFDerivAt S.drho (jac (S.ddrho x)) x := by
  refine hasFDerivAt_pi'.2 fun k => ?_
  have h := HasFDerivAt.fun_sum (u := Finset.univ) fun i _ =>
    (((S.hasFDerivAt_orb i (d := 0) (fun _ => zero_le_one) x).mul
      (S.hasFDerivAt_orb i (d := bump 0 k) (bump_zero_le k) x)).const_mul (2 * S.occ i))
  refine h.congr_fderiv ?_
  ext v
  have e : ((ContinuousLinearMap.proj (R := ℝ) k).comp (jac (S.ddrho x))) v = ∑ j, S.ddrho x k j * v j := rfl
  rw [e]
  simp only [ContinuousLinearMap.sum_apply, ContinuousLinearMap.smul_apply, ContinuousLinearMap.add_apply,
    dotL_apply, smul_eq_mul, ddrho, Matrix.of_apply, Finset.sum_mul]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun i _ => ?_
  simp only [Finset.mul_sum, ← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl fun j _ => by ring

theorem fderiv_rho_eq_zero_iff (x : Fin n → ℝ) : fderiv ℝ S.rho x = 0 ↔ S.drho x = 0 := by
  rw [(S.hasFDerivAt_rho x).fderiv, AimProofs.Certify.dotL_eq_zero]

theorem orb_analyticOnNhd (i : Fin M) (d : Fin n → ℕ) : AnalyticOnNhd ℝ (S.orb i d) univ := fun x hx =>
  Finset.analyticAt_fun_sum _ fun p _ => analyticAt_const.mul ((S.g p).analyticOnNhd d x hx)

/-- **Analyticity**: no hypothesis. -/
theorem rho_analyticOnNhd : AnalyticOnNhd ℝ S.rho univ := fun x hx =>
  Finset.analyticAt_fun_sum _ fun i _ => analyticAt_const.mul ((S.orb_analyticOnNhd i 0 x hx).pow 2)

/-- **Smoothness** of every order: no hypothesis. -/
theorem rho_contDiff {m : WithTop ℕ∞} : ContDiff ℝ m S.rho :=
  contDiff_iff_contDiffAt.2 fun x => (S.rho_analyticOnNhd x (mem_univ x)).contDiffAt

theorem rho_nonneg (h : ∀ i, 0 ≤ S.occ i) (x : Fin n → ℝ) : 0 ≤ S.rho x :=
  Finset.sum_nonneg fun i _ => mul_nonneg (h i) (sq_nonneg _)

end Orbitals

/-! ### Decay -/

theorem tendsto_pow_mul_expsq (l : ℕ) {α : ℝ} (hα : 0 < α) :
    Tendsto (fun t : ℝ => t ^ l * Real.exp (-(α * t ^ 2))) (cocompact ℝ) (𝓝 0) := by
  rw [tendsto_zero_iff_norm_tendsto_zero]
  have key : Tendsto (fun s : ℝ => s ^ l * Real.exp (-(α * s ^ 2))) atTop (𝓝 0) := by
    have h := tendsto_rpow_mul_exp_neg_mul_atTop_nhds_zero (l : ℝ) α hα
    refine squeeze_zero' ?_ ?_ h
    · filter_upwards [eventually_ge_atTop 0] with s hs
      exact mul_nonneg (pow_nonneg hs _) (Real.exp_pos _).le
    · filter_upwards [eventually_ge_atTop 1] with s hs
      rw [Real.rpow_natCast]
      refine mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 ?_) (pow_nonneg (zero_le_one.trans hs) _)
      have : s ≤ s ^ 2 := by nlinarith
      nlinarith
  have n : Tendsto (fun t : ℝ => ‖t‖) (cocompact ℝ) atTop := tendsto_norm_cocompact_atTop
  refine (key.comp n).congr fun t => ?_
  simp only [Function.comp, norm_mul, norm_pow, Real.norm_eq_abs, Real.abs_exp, sq_abs]

theorem exists_bound_pow_mul_expsq (l : ℕ) {α : ℝ} (hα : 0 < α) :
    ∃ C, ∀ t : ℝ, ‖t ^ l * Real.exp (-(α * t ^ 2))‖ ≤ C := by
  have c : Continuous fun t : ℝ => t ^ l * Real.exp (-(α * t ^ 2)) := by fun_prop
  have z := tendsto_pow_mul_expsq l hα
  have := c.bounded_above_of_compact_support
  have e := (z.norm.eventually (gt_mem_nhds (show ‖(0:ℝ)‖ < 1 by simp)))
  obtain ⟨K, hK, sub⟩ := mem_cocompact.1 e
  obtain ⟨C, hC⟩ := hK.exists_bound_of_continuousOn c.continuousOn
  refine ⟨max C 1, fun t => ?_⟩
  by_cases h : t ∈ K
  · exact (hC t h).trans (le_max_left _ _)
  · exact (le_of_lt (sub h)).trans (le_max_right _ _)

/-- A primitive with positive exponent vanishes at infinity. -/
theorem Prim.tendsto_zero (g : Prim n) (hα : 0 < g.α) (hn : 0 < n) :
    Tendsto (g.value 0) (cocompact (Fin n → ℝ)) (𝓝 0) := by
  have : Nonempty (Fin n) := ⟨⟨0, hn⟩⟩
  -- each factor is bounded and vanishes at infinity in its own coordinate
  choose C hC using fun k => exists_bound_pow_mul_expsq (g.l k) hα
  have f0 : ∀ k t, fac (g.l k) g.α 0 t = t ^ g.l k * Real.exp (-(g.α * t ^ 2)) := fun _ _ => rfl
  rw [Metric.tendsto_nhds]
  intro ε hε
  set B := ∑ k, ∏ j ∈ Finset.univ.erase k, (max (C j) 0) with hB
  have B0 : 0 ≤ B := Finset.sum_nonneg fun _ _ => Finset.prod_nonneg fun _ _ => le_max_right _ _
  set δ := ε / (B + 1) with hδ
  have δ0 : 0 < δ := div_pos hε (by linarith)
  have small : ∀ k, ∀ᶠ t in cocompact ℝ, ‖fac (g.l k) g.α 0 (t - g.A k)‖ < δ := by
    intro k
    have s : Tendsto (fun t : ℝ => t - g.A k) (cocompact ℝ) (cocompact ℝ) :=
      (Homeomorph.subRight (g.A k)).isClosedEmbedding.tendsto_cocompact
    have := ((tendsto_pow_mul_expsq (g.l k) hα).comp s).norm
    rw [norm_zero] at this
    exact this.eventually (gt_mem_nhds δ0)
  choose K hK sub using fun k => mem_cocompact.1 (small k)
  refine mem_cocompact.2 ⟨Set.pi univ K, isCompact_univ_pi hK, fun x hx => ?_⟩
  simp only [mem_compl_iff, mem_univ_pi, not_forall] at hx
  obtain ⟨k, hk⟩ := hx
  have hs : ‖fac (g.l k) g.α 0 (x k - g.A k)‖ < δ := sub k hk
  change dist (g.value 0 x) 0 < ε
  rw [dist_zero_right, Prim.value, norm_prod, ← Finset.mul_prod_erase _ _ (Finset.mem_univ k)]
  simp only [Pi.zero_apply]
  have rest : ∏ j ∈ Finset.univ.erase k, ‖fac (g.l j) g.α 0 (x j - g.A j)‖ ≤ B := by
    refine le_trans (Finset.prod_le_prod₀ (fun _ _ => norm_nonneg _) fun j _ => ?_)
      (Finset.single_le_sum (f := fun k => ∏ j ∈ Finset.univ.erase k, (max (C j) 0))
        (fun _ _ => Finset.prod_nonneg fun _ _ => le_max_right _ _) (Finset.mem_univ k))
    rw [f0]
    exact (hC j _).trans (le_max_left _ _)
  calc ‖fac (g.l k) g.α 0 (x k - g.A k)‖ * ∏ j ∈ Finset.univ.erase k, ‖fac (g.l j) g.α 0 (x j - g.A j)‖
      ≤ δ * B := mul_le_mul hs.le rest (Finset.prod_nonneg fun _ _ => norm_nonneg _) δ0.le
    _ < δ * (B + 1) := by nlinarith
    _ = ε := by rw [hδ]; field_simp

/-- **Decay**: with positive exponents (and at least one coordinate) the density vanishes at infinity. -/
theorem Orbitals.rho_tendsto_zero (S : Orbitals n P M) (hα : ∀ p, 0 < (S.g p).α) (hn : 0 < n) :
    Tendsto S.rho (cocompact (Fin n → ℝ)) (𝓝 0) := by
  have o : ∀ i, Tendsto (S.orb i 0) (cocompact (Fin n → ℝ)) (𝓝 0) := by
    intro i
    have := tendsto_finsetSum Finset.univ fun p (_ : p ∈ Finset.univ) =>
      ((S.g p).tendsto_zero (hα p) hn).const_mul (S.c i p)
    simp only [mul_zero, Finset.sum_const_zero] at this
    exact this
  have := tendsto_finsetSum Finset.univ fun i (_ : i ∈ Finset.univ) => ((o i).pow 2).const_mul (S.occ i)
  simp only [ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, mul_zero, Finset.sum_const_zero] at this
  exact this

end AimProofs.Densities
