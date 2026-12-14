/- Copyright (C) 2026 Eric Brown -/
/-
Zero-flux level-set surface perturbation and tangential transport identities (F1).

Proves:
1. First- and second-order normal perturbation identities for normalized curves `n(λ) = N(λ) / ‖N(λ)‖`
   and general `C²` unit-vector curves (`⟨n0, n1⟩ = 0` and `⟨n0, n2⟩ = -(1/2) ‖n1‖²`).
2. Tangential decomposition `V = V_tan + (V · n) n`, orthogonality `V_tan · n = 0`, and Pythagoras
   `‖V‖² = ‖V_tan‖² + (V · n)²`.
3. First- and second-order expansions of `⟨F(λ), n(λ)⟩ = 0` for `F0 + λ F1 + λ² F2` and `n0 + λ n1 + λ² n2`,
   together with the `C²` calculus transport identities for `⟨F(λ), n(λ)⟩ = 0` near `λ = 0`.
-/
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.ContDiff.Basic
import Mathlib.Analysis.InnerProductSpace.Calculus

open scoped InnerProductSpace Topology
open Filter

namespace AimProofs.Aim

section AlgebraicTransport

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- Tangential projection of `V` onto the hyperplane orthogonal to `n`: `V - ⟨V, n⟩ n`. -/
def tangentialProj (n V : E) : E :=
  V - (inner ℝ V n) • n

/-- When `‖n‖ = 1`, `tangentialProj n V` is orthogonal to `n`. -/
theorem tangentialProj_orthogonal {n V : E} (hn : ‖n‖ = 1) :
    inner ℝ (tangentialProj n V) n = 0 := by
  unfold tangentialProj
  rw [inner_sub_left, inner_smul_left, real_inner_self_eq_norm_sq, hn]
  simp

/-- Tangential-normal decomposition of any vector `V` along a direction `n`. -/
theorem tangential_decomposition (n V : E) :
    V = tangentialProj n V + (inner ℝ V n) • n := by
  unfold tangentialProj
  abel

/-- Pythagorean identity `‖V‖² = ‖V_tan‖² + ⟨V, n⟩²` for unit `n`. -/
theorem pythagoras_tangential {n V : E} (hn : ‖n‖ = 1) :
    ‖V‖ ^ 2 = ‖tangentialProj n V‖ ^ 2 + (inner ℝ V n) ^ 2 := by
  have hdec := tangential_decomposition n V
  have hort : inner ℝ (tangentialProj n V) ((inner ℝ V n) • n) = 0 := by
    rw [inner_smul_right, tangentialProj_orthogonal hn, mul_zero]
  have hnorm : ‖tangentialProj n V + (inner ℝ V n) • n‖ ^ 2
      = ‖tangentialProj n V‖ ^ 2 + ‖(inner ℝ V n) • n‖ ^ 2 := by
    simpa only [sq] using
      norm_add_sq_eq_norm_sq_add_norm_sq_of_inner_eq_zero _ _ hort
  rw [← hdec] at hnorm
  rw [hnorm, norm_smul, hn, Real.norm_eq_abs, mul_one, sq_abs]

/-- Polynomial expansion of `⟨F0 + λ F1 + λ² F2, n0 + λ n1 + λ² n2⟩` in powers of `λ`. -/
theorem zero_flux_poly_expansion (F0 F1 F2 n0 n1 n2 : E) (lam : ℝ) :
    inner ℝ (F0 + lam • F1 + lam ^ 2 • F2) (n0 + lam • n1 + lam ^ 2 • n2)
      = inner ℝ F0 n0
        + lam * (inner ℝ F0 n1 + inner ℝ F1 n0)
        + lam ^ 2 * (inner ℝ F0 n2 + inner ℝ F1 n1 + inner ℝ F2 n0)
        + lam ^ 3 * (inner ℝ F1 n2 + inner ℝ F2 n1)
        + lam ^ 4 * (inner ℝ F2 n2) := by
  simp only [inner_add_left, inner_add_right, inner_smul_left, inner_smul_right,
    starRingEnd_apply, star_trivial]
  ring

/-- Algebraic perturbation transport laws from order-0, order-1, and order-2 zero-flux conditions:
`⟨F0, n0⟩ = 0`, `⟨F1, n0⟩ = -⟨F0, n1⟩`, and `⟨F2, n0⟩ = -(⟨F1, n1⟩ + ⟨F0, n2⟩)`. -/
theorem zero_flux_perturbation_expansion {F0 F1 F2 n0 n1 n2 : E}
    (h0 : inner ℝ F0 n0 = 0)
    (h1 : inner ℝ F0 n1 + inner ℝ F1 n0 = 0)
    (h2 : inner ℝ F0 n2 + inner ℝ F1 n1 + inner ℝ F2 n0 = 0) :
    inner ℝ F0 n0 = 0 ∧
      inner ℝ F1 n0 = -inner ℝ F0 n1 ∧
      inner ℝ F2 n0 = -(inner ℝ F1 n1 + inner ℝ F0 n2) := by
  refine ⟨h0, by linarith, by linarith⟩

/-- Combined first-order tangential transport identity when `n1 = r0⁻¹ • tangentialProj n0 N1`. -/
theorem zero_flux_first_order_tangential {F0 F1 n0 N1 : E} {r0 : ℝ}
    (h1 : inner ℝ F0 (r0⁻¹ • tangentialProj n0 N1) + inner ℝ F1 n0 = 0) :
    inner ℝ F1 n0 = -r0⁻¹ * inner ℝ F0 (tangentialProj n0 N1) := by
  rw [inner_smul_right] at h1
  linarith

end AlgebraicTransport

section CalculusTransport

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- Unnormalized normal curve `N(λ) = N0 + λ N1 + λ² N2`. -/
def normalCurve (N0 N1 N2 : E) (lam : ℝ) : E :=
  N0 + lam • N1 + lam ^ 2 • N2

/-- Normalized unit normal curve `n(λ) = ‖N(λ)‖⁻¹ • N(λ)`. -/
noncomputable def unitNormal (N0 N1 N2 : E) (lam : ℝ) : E :=
  (‖normalCurve N0 N1 N2 lam‖)⁻¹ • normalCurve N0 N1 N2 lam

theorem hasDerivAt_normalCurve (N0 N1 N2 : E) (lam : ℝ) :
    HasDerivAt (normalCurve N0 N1 N2) (N1 + (2 * lam) • N2) lam := by
  have h1 : HasDerivAt (fun t : ℝ => N0 + t • N1) N1 lam := by
    have ht : HasDerivAt (fun t : ℝ => t • N1) ((1 : ℝ) • N1) lam :=
      (hasDerivAt_id lam).smul_const N1
    simpa using ht.const_add N0
  have h2 : HasDerivAt (fun t : ℝ => t ^ 2 • N2) ((2 * lam) • N2) lam := by
    have hsq : HasDerivAt (fun t : ℝ => t ^ 2) (2 * lam) lam := by
      simpa using (hasDerivAt_pow 2 lam)
    exact hsq.smul_const N2
  exact h1.add h2

theorem hasDerivAt_inner_self_unit {n : ℝ → E} {t : ℝ} {n' : E} (hd : HasDerivAt n n' t) :
    HasDerivAt (fun s => inner ℝ (n s) (n s)) (2 * inner ℝ (n t) n') t := by
  have h := hd.inner ℝ hd
  have h2 : inner ℝ (n t) n' + inner ℝ n' (n t) = 2 * inner ℝ (n t) n' := by
    rw [real_inner_comm n' (n t)]
    ring
  simpa [h2] using h

/-- **First-order normal perturbation identity**: for any differentiable curve `n : ℝ → E` with `‖n(λ)‖ = 1`
near `0`, `⟨n(0), n'(0)⟩ = 0`. -/
theorem normal_perturbation_first_order {n : ℝ → E} (hn : ∀ᶠ s in 𝓝 0, ‖n s‖ = 1)
    (hd : DifferentiableAt ℝ n 0) :
    inner ℝ (n 0) (deriv n 0) = 0 := by
  have hconst : (fun s => inner ℝ (n s) (n s)) =ᶠ[𝓝 0] fun _ => (1 : ℝ) := by
    filter_upwards [hn] with s hs
    rw [real_inner_self_eq_norm_sq, hs, one_pow]
  have hderiv := (hasDerivAt_inner_self_unit hd.hasDerivAt).congr_of_eventuallyEq hconst.symm
  have h0 : HasDerivAt (fun _ : ℝ => (1 : ℝ)) 0 0 := hasDerivAt_const 0 (1 : ℝ)
  have heq := hderiv.unique h0
  linarith

/-- **Second-order normal perturbation identity**: for any `C²` curve `n : ℝ → E` with `‖n(λ)‖ = 1`
near `0`, setting `n0 = n 0`, `n1 = deriv n 0`, and `n2 = (1/2) • deriv (deriv n) 0` (the second Taylor
coefficient), `⟨n0, n2⟩ = -(1/2) ‖n1‖²`. -/
theorem normal_perturbation_second_order {n : ℝ → E} (hn : ∀ᶠ s in 𝓝 0, ‖n s‖ = 1)
    (hC2 : ContDiffAt ℝ 2 n 0) :
    inner ℝ (n 0) ((1 / 2 : ℝ) • deriv (deriv n) 0) = -(1 / 2 : ℝ) * ‖deriv n 0‖ ^ 2 := by
  have hd1 : DifferentiableAt ℝ n 0 := hC2.differentiableAt (by simp)
  have hd_ev : ∀ᶠ s in 𝓝 0, DifferentiableAt ℝ n s :=
    hC2.eventually (by simp) |>.mono fun s hs => hs.differentiableAt (by simp)
  have hd2 : DifferentiableAt ℝ (deriv n) 0 := by
    have hf1 : ContDiffAt ℝ 1 (deriv n) 0 := by
      have hf : ContDiffAt ℝ 1 (fderiv ℝ n) 0 := hC2.fderiv_right (m := 1) (by norm_num)
      change ContDiffAt ℝ 1 (fun s => fderiv ℝ n s 1) 0
      exact hf.clm_apply contDiffAt_const
    exact hf1.differentiableAt (by simp)
  have h1_ev : ∀ᶠ s in 𝓝 0, inner ℝ (n s) (deriv n s) = 0 := by
    filter_upwards [hn.eventually_nhds, hd_ev] with s hs_norm hs_diff
    have hconst : (fun u => inner ℝ (n u) (n u)) =ᶠ[𝓝 s] fun _ => (1 : ℝ) := by
      filter_upwards [hs_norm] with u hu
      rw [real_inner_self_eq_norm_sq, hu, one_pow]
    have hds := (hasDerivAt_inner_self_unit hs_diff.hasDerivAt).congr_of_eventuallyEq (hconst.mono fun _ hu => hu.symm)
    have h0 := hds.unique (hasDerivAt_const s (1 : ℝ))
    linarith
  have hprod : HasDerivAt (fun s => inner ℝ (n s) (deriv n s))
      (inner ℝ (n 0) (deriv (deriv n) 0) + inner ℝ (deriv n 0) (deriv n 0)) 0 :=
    hd1.hasDerivAt.inner ℝ hd2.hasDerivAt
  have hzero : HasDerivAt (fun _ : ℝ => (0 : ℝ)) 0 0 := hasDerivAt_const 0 (0 : ℝ)
  have heq := (hprod.congr_of_eventuallyEq (h1_ev.mono fun _ hs => hs.symm)).unique hzero
  rw [real_inner_self_eq_norm_sq] at heq
  rw [inner_smul_right]
  linarith

/-- Explicit derivative of the normalized curve `unitNormal N0 N1 N2` at `λ = 0` when `N0 ≠ 0`:
`n'(0) = ‖N0‖⁻¹ • tangentialProj (‖N0‖⁻¹ • N0) N1`. -/
theorem unitNormal_deriv_at_zero {N0 N1 N2 : E} (hN0 : N0 ≠ 0) :
    deriv (unitNormal N0 N1 N2) 0
      = ‖N0‖⁻¹ • tangentialProj (‖N0‖⁻¹ • N0) N1 := by
  have hN0_norm : ‖N0‖ ≠ 0 := norm_ne_zero_iff.mpr hN0
  have hdN : HasDerivAt (normalCurve N0 N1 N2) N1 0 := by
    simpa using hasDerivAt_normalCurve N0 N1 N2 0
  have hN0_eq : normalCurve N0 N1 N2 0 = N0 := by simp [normalCurve]
  have hd_norm : HasDerivAt (fun t => ‖normalCurve N0 N1 N2 t‖)
      (inner ℝ (‖N0‖⁻¹ • N0) N1) 0 := by
    have hn2 : HasDerivAt (fun t => ‖normalCurve N0 N1 N2 t‖ ^ 2)
        (2 * inner ℝ N0 N1) 0 := by
      have hsq : ∀ t, ‖normalCurve N0 N1 N2 t‖ ^ 2 = inner ℝ (normalCurve N0 N1 N2 t) (normalCurve N0 N1 N2 t) :=
        fun t => (real_inner_self_eq_norm_sq _).symm
      simp_rw [hsq]
      have h := hdN.inner ℝ hdN
      rw [hN0_eq] at h
      have h2 : inner ℝ N0 N1 + inner ℝ N1 N0 = 2 * inner ℝ N0 N1 := by
        rw [real_inner_comm N1 N0]; ring
      rwa [h2] at h
    have hsqrt : HasDerivAt (fun t => Real.sqrt (‖normalCurve N0 N1 N2 t‖ ^ 2))
        ((2 * inner ℝ N0 N1) / (2 * Real.sqrt (‖N0‖ ^ 2))) 0 := by
      let g : ℝ → ℝ := fun t => ‖normalCurve N0 N1 N2 t‖ ^ 2
      have hsq_pos : g 0 ≠ 0 := by
        dsimp only [g]; rw [hN0_eq]; exact pow_ne_zero 2 hN0_norm
      have hs := HasDerivAt.comp (0 : ℝ) (Real.hasDerivAt_sqrt hsq_pos) (hn2 : HasDerivAt g (2 * inner ℝ N0 N1) 0)
      have hmul : 1 / (2 * Real.sqrt (g 0)) * (2 * inner ℝ N0 N1)
          = (2 * inner ℝ N0 N1) / (2 * Real.sqrt (‖N0‖ ^ 2)) := by
        dsimp only [g]; rw [hN0_eq]; ring
      rw [hmul] at hs
      exact hs
    have hfun : (fun t => Real.sqrt (‖normalCurve N0 N1 N2 t‖ ^ 2)) = fun t => ‖normalCurve N0 N1 N2 t‖ := by
      funext t; exact Real.sqrt_sq (norm_nonneg _)
    rw [hfun] at hsqrt
    have hval : (2 * inner ℝ N0 N1) / (2 * Real.sqrt (‖N0‖ ^ 2))
        = inner ℝ (‖N0‖⁻¹ • N0) N1 := by
      rw [Real.sqrt_sq (norm_nonneg _), inner_smul_left, starRingEnd_apply, star_trivial,
        mul_div_mul_left _ _ (by norm_num : (2 : ℝ) ≠ 0), div_eq_inv_mul]
    rwa [hval] at hsqrt
  have hd_inv : HasDerivAt (fun t => (‖normalCurve N0 N1 N2 t‖)⁻¹)
      (-(inner ℝ (‖N0‖⁻¹ • N0) N1) / ‖N0‖ ^ 2) 0 := by
    have h0 : ‖normalCurve N0 N1 N2 0‖ ≠ 0 := by rw [hN0_eq]; exact hN0_norm
    have h := hd_norm.inv h0
    rwa [hN0_eq] at h
  have hd_unit := hd_inv.smul hdN
  rw [hN0_eq] at hd_unit
  have hunit_eq : ‖N0‖⁻¹ • N1 + (-(inner ℝ (‖N0‖⁻¹ • N0) N1) / ‖N0‖ ^ 2) • N0
      = ‖N0‖⁻¹ • tangentialProj (‖N0‖⁻¹ • N0) N1 := by
    unfold tangentialProj
    rw [real_inner_comm N1 (‖N0‖⁻¹ • N0), smul_sub, smul_smul, smul_smul, sub_eq_add_neg]
    congr 1
    rw [← neg_smul, neg_div]
    congr 1
    rw [sq, div_eq_mul_inv, mul_inv]
    ring
  rw [hunit_eq] at hd_unit
  exact hd_unit.deriv

/-- **Normal perturbation identities for `unitNormal N0 N1 N2`**: when `N0 ≠ 0`, the normalized normal
`n(λ)` is `C²` near `0` with `‖n(λ)‖ = 1` near `0`, so `⟨n0, n1⟩ = 0` and `⟨n0, n2⟩ = -(1/2) ‖n1‖²`. -/
theorem unit_normal_expansion_identities {N0 N1 N2 : E} (hN0 : N0 ≠ 0) :
    let n := unitNormal N0 N1 N2
    inner ℝ (n 0) (deriv n 0) = 0 ∧
      inner ℝ (n 0) ((1 / 2 : ℝ) • deriv (deriv n) 0) = -(1 / 2 : ℝ) * ‖deriv n 0‖ ^ 2 := by
  have hN_C2 : ContDiff ℝ 2 (normalCurve N0 N1 N2) := by
    unfold normalCurve
    exact (contDiff_const.add (contDiff_id.smul contDiff_const)).add ((contDiff_id.pow 2).smul contDiff_const)
  have hN0_eq : normalCurve N0 N1 N2 0 ≠ 0 := by simpa [normalCurve] using hN0
  have hN_cont : Continuous (normalCurve N0 N1 N2) := hN_C2.continuous
  have hne : ∀ᶠ s in 𝓝 0, normalCurve N0 N1 N2 s ≠ 0 :=
    hN_cont.continuousAt.eventually_ne hN0_eq
  have hnorm_ev : ∀ᶠ s in 𝓝 0, ‖unitNormal N0 N1 N2 s‖ = 1 := by
    filter_upwards [hne] with s hs
    unfold unitNormal
    rw [norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ (norm_ne_zero_iff.mpr hs)]
  have hn_C2 : ContDiffAt ℝ 2 (unitNormal N0 N1 N2) 0 := by
    have hnormsq : ContDiffAt ℝ 2 (fun s => ‖normalCurve N0 N1 N2 s‖ ^ 2) 0 := by
      have hsq : (fun s => ‖normalCurve N0 N1 N2 s‖ ^ 2) = fun s => inner ℝ (normalCurve N0 N1 N2 s) (normalCurve N0 N1 N2 s) :=
        funext fun s => (real_inner_self_eq_norm_sq _).symm
      rw [hsq]
      exact hN_C2.contDiffAt.inner ℝ hN_C2.contDiffAt
    have hnorm_C2 : ContDiffAt ℝ 2 (fun s => ‖normalCurve N0 N1 N2 s‖) 0 := by
      have hsqrt : (fun s => ‖normalCurve N0 N1 N2 s‖) = fun s => Real.sqrt (‖normalCurve N0 N1 N2 s‖ ^ 2) :=
        funext fun s => (Real.sqrt_sq (norm_nonneg _)).symm
      rw [hsqrt]
      exact hnormsq.sqrt (pow_ne_zero 2 (norm_ne_zero_iff.mpr hN0_eq))
    exact (hnorm_C2.inv (norm_ne_zero_iff.mpr hN0_eq)).smul hN_C2.contDiffAt
  exact ⟨normal_perturbation_first_order hnorm_ev (hn_C2.differentiableAt (by simp)),
    normal_perturbation_second_order hnorm_ev hn_C2⟩

/-- **Calculus transport along a zero-flux curve**: if `⟨F(λ), n(λ)⟩ = 0` near `0` for `C²` curves `F, n`,
then `⟨F(0), n(0)⟩ = 0`, `⟨F'(0), n(0)⟩ = -⟨F(0), n'(0)⟩`, and
`⟨F''(0), n(0)⟩ = -(2 ⟨F'(0), n'(0)⟩ + ⟨F(0), n''(0)⟩)`. -/
theorem zero_flux_curve_transport {F n : ℝ → E}
    (hF : ContDiffAt ℝ 2 F 0) (hn : ContDiffAt ℝ 2 n 0)
    (hzf : ∀ᶠ s in 𝓝 0, inner ℝ (F s) (n s) = 0) :
    inner ℝ (F 0) (n 0) = 0 ∧
      inner ℝ (deriv F 0) (n 0) = -inner ℝ (F 0) (deriv n 0) ∧
      inner ℝ (deriv (deriv F) 0) (n 0)
        = -(2 * inner ℝ (deriv F 0) (deriv n 0) + inner ℝ (F 0) (deriv (deriv n) 0)) := by
  have h0 : inner ℝ (F 0) (n 0) = 0 := hzf.self_of_nhds
  have hF_ev : ∀ᶠ s in 𝓝 0, DifferentiableAt ℝ F s :=
    hF.eventually (by simp) |>.mono fun s hs => hs.differentiableAt (by simp)
  have hn_ev : ∀ᶠ s in 𝓝 0, DifferentiableAt ℝ n s :=
    hn.eventually (by simp) |>.mono fun s hs => hs.differentiableAt (by simp)
  have hd_ev : ∀ᶠ s in 𝓝 0, inner ℝ (deriv F s) (n s) + inner ℝ (F s) (deriv n s) = 0 := by
    filter_upwards [hzf.eventually_nhds, hF_ev, hn_ev] with s hzs hFs hns
    have hd := (hFs.hasDerivAt.inner ℝ hns.hasDerivAt).congr_of_eventuallyEq (hzs.mono fun _ hx => hx.symm)
    have hcz := hd.unique (hasDerivAt_const s (0 : ℝ))
    linarith
  have h1 : inner ℝ (deriv F 0) (n 0) + inner ℝ (F 0) (deriv n 0) = 0 := hd_ev.self_of_nhds
  have dF1 : ContDiffAt ℝ 1 (deriv F) 0 := by
    change ContDiffAt ℝ 1 (fun s => fderiv ℝ F s 1) 0
    exact (hF.fderiv_right (m := 1) (by norm_num)).clm_apply contDiffAt_const
  have dn1 : ContDiffAt ℝ 1 (deriv n) 0 := by
    change ContDiffAt ℝ 1 (fun s => fderiv ℝ n s 1) 0
    exact (hn.fderiv_right (m := 1) (by norm_num)).clm_apply contDiffAt_const
  have hd2_1 : HasDerivAt (fun s => inner ℝ (deriv F s) (n s))
      (inner ℝ (deriv F 0) (deriv n 0) + inner ℝ (deriv (deriv F) 0) (n 0)) 0 :=
    (dF1.differentiableAt (by simp)).hasDerivAt.inner ℝ (hn.differentiableAt (by simp)).hasDerivAt
  have hd2_2 : HasDerivAt (fun s => inner ℝ (F s) (deriv n s))
      (inner ℝ (F 0) (deriv (deriv n) 0) + inner ℝ (deriv F 0) (deriv n 0)) 0 :=
    (hF.differentiableAt (by simp)).hasDerivAt.inner ℝ (dn1.differentiableAt (by simp)).hasDerivAt
  have h2_eq := ((hd2_1.add hd2_2).congr_of_eventuallyEq (hd_ev.mono fun _ hx => hx.symm)).unique
    (hasDerivAt_const 0 (0 : ℝ))
  refine ⟨h0, by linarith, by linarith⟩

end CalculusTransport

end AimProofs.Aim
