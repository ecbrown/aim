/- Copyright (C) 2026 Eric Brown -/
/-
First variation of the real stationary Schroedinger functional on a rectangular box, with its surface term.

`F(ψ) = ∫_box (1/2)|∇ψ|² + W ψ²`, where `W` is the potential energy minus the energy `ε` (atomic units).
The box is fixed: neither its faces nor its shape are varied, so this is not Schwinger's variation of an open
atom, and a box is not an atomic basin. `ψ` is twice and the variation `η` once continuously differentiable.
-/
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import AimProofs.BoxFlux

open MeasureTheory Set

namespace AimProofs

variable {n : ℕ}

/-- The functional `∫ (1/2) Σ (∂_i ψ)² + W ψ²` over the box. -/
noncomputable def schroedingerFunctional (W : (Fin (n + 1) → ℝ) → ℝ) (a b : Fin (n + 1) → ℝ)
    (ψ : (Fin (n + 1) → ℝ) → ℝ) : ℝ :=
  ∫ x in Icc a b, ((1 / 2) * ∑ i, partialD i ψ x ^ 2 + W x * ψ x ^ 2)

/-- The term linear in the variation. -/
noncomputable def linearTerm (W : (Fin (n + 1) → ℝ) → ℝ) (a b : Fin (n + 1) → ℝ)
    (ψ η : (Fin (n + 1) → ℝ) → ℝ) : ℝ :=
  ∫ x in Icc a b, (∑ i, partialD i ψ x * partialD i η x + 2 * W x * ψ x * η x)

/-- The surface term: the flux of `η ∇ψ` through the faces of the box. -/
noncomputable def surfaceTerm (a b : Fin (n + 1) → ℝ) (ψ η : (Fin (n + 1) → ℝ) → ℝ) : ℝ :=
  ∑ i : Fin (n + 1),
    ((∫ y in Icc (a ∘ i.succAbove) (b ∘ i.succAbove), η (i.insertNth (b i) y) * partialD i ψ (i.insertNth (b i) y)) -
      ∫ y in Icc (a ∘ i.succAbove) (b ∘ i.succAbove), η (i.insertNth (a i) y) * partialD i ψ (i.insertNth (a i) y))

theorem continuous_partialD_of_one {f : (Fin (n + 1) → ℝ) → ℝ} (hf : ContDiff ℝ 1 f) (i : Fin (n + 1)) :
    Continuous (partialD i f) :=
  (hf.continuous_fderiv one_ne_zero).clm_apply continuous_const

theorem partialD_add_smul {ψ η : (Fin (n + 1) → ℝ) → ℝ} (hψ : Differentiable ℝ ψ) (hη : Differentiable ℝ η)
    (t : ℝ) (i : Fin (n + 1)) (x : Fin (n + 1) → ℝ) :
    partialD i (fun y => ψ y + t * η y) x = partialD i ψ x + t * partialD i η x := by
  unfold partialD
  rw [fderiv_fun_add (hψ x) ((hη x).const_mul t), fderiv_const_mul (hη x)]
  rfl

/-- The functional is exactly quadratic along `ψ + t η`. -/
theorem functional_expansion (W : (Fin (n + 1) → ℝ) → ℝ) (hW : Continuous W) (a b : Fin (n + 1) → ℝ)
    (ψ η : (Fin (n + 1) → ℝ) → ℝ) (hψ : ContDiff ℝ 1 ψ) (hη : ContDiff ℝ 1 η) (t : ℝ) :
    schroedingerFunctional W a b (fun y => ψ y + t * η y)
      = schroedingerFunctional W a b ψ + t * linearTerm W a b ψ η + t ^ 2 * schroedingerFunctional W a b η := by
  have cF : ∀ f : (Fin (n + 1) → ℝ) → ℝ, ContDiff ℝ 1 f →
      Continuous (fun x => (1 / 2) * ∑ i, partialD i f x ^ 2 + W x * f x ^ 2) := by
    intro f hf
    exact (continuous_const.mul (continuous_finsetSum _ fun i _ => (continuous_partialD_of_one hf i).pow 2)).add
      (hW.mul (hf.continuous.pow 2))
  have cL : Continuous (fun x => ∑ i, partialD i ψ x * partialD i η x + 2 * W x * ψ x * η x) :=
    (continuous_finsetSum _ fun i _ => (continuous_partialD_of_one hψ i).mul (continuous_partialD_of_one hη i)).add
      (((continuous_const.mul hW).mul hψ.continuous).mul hη.continuous)
  unfold schroedingerFunctional linearTerm
  rw [← integral_const_mul, ← integral_const_mul, ← integral_add, ← integral_add]
  · refine integral_congr_ae (Filter.Eventually.of_forall fun x => ?_)
    simp only [partialD_add_smul (hψ.differentiable one_ne_zero) (hη.differentiable one_ne_zero)]
    have : ∑ i, (partialD i ψ x + t * partialD i η x) ^ 2
        = ∑ i, partialD i ψ x ^ 2 + (2 * t) * ∑ i, partialD i ψ x * partialD i η x
          + t ^ 2 * ∑ i, partialD i η x ^ 2 := by
      rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
      exact Finset.sum_congr rfl fun i _ => by ring
    rw [this]
    ring
  · exact ((cF ψ hψ).integrableOn_Icc).add ((cL.integrableOn_Icc).const_mul t)
  · exact ((cF η hη).integrableOn_Icc).const_mul (t ^ 2)
  · exact (cF ψ hψ).integrableOn_Icc
  · exact (cL.integrableOn_Icc).const_mul t

/-- The derivative of the functional along `ψ + t η` at `t = 0`. -/
theorem hasDerivAt_functional (W : (Fin (n + 1) → ℝ) → ℝ) (hW : Continuous W) (a b : Fin (n + 1) → ℝ)
    (ψ η : (Fin (n + 1) → ℝ) → ℝ) (hψ : ContDiff ℝ 1 ψ) (hη : ContDiff ℝ 1 η) :
    HasDerivAt (fun t : ℝ => schroedingerFunctional W a b (fun y => ψ y + t * η y))
      (linearTerm W a b ψ η) 0 := by
  have h : HasDerivAt (fun t : ℝ => schroedingerFunctional W a b ψ + t * linearTerm W a b ψ η
      + t ^ 2 * schroedingerFunctional W a b η) (linearTerm W a b ψ η) 0 := by
    have h1 := (hasDerivAt_id (0 : ℝ)).mul_const (linearTerm W a b ψ η)
    have h2 := (hasDerivAt_pow 2 (0 : ℝ)).mul_const (schroedingerFunctional W a b η)
    have := (h1.const_add (schroedingerFunctional W a b ψ)).add h2
    exact this.congr_deriv (by simp)
  exact h.congr_of_eventuallyEq (Filter.Eventually.of_forall fun t =>
    functional_expansion W hW a b ψ η hψ hη t)

/-- Integration by parts on the box: the linear term is the volume term with the equation of motion plus the
surface term. -/
theorem linearTerm_eq (W : (Fin (n + 1) → ℝ) → ℝ) (hW : Continuous W) (a b : Fin (n + 1) → ℝ) (hab : a ≤ b)
    (ψ η : (Fin (n + 1) → ℝ) → ℝ) (hψ : ContDiff ℝ 2 ψ) (hη : ContDiff ℝ 1 η) :
    linearTerm W a b ψ η
      = (∫ x in Icc a b, 2 * η x * (-(1 / 2) * lap ψ x + W x * ψ x)) + surfaceTerm a b ψ η := by
  have hψ1 : ContDiff ℝ 1 ψ := hψ.of_le (by norm_num)
  have dP : ∀ i, Differentiable ℝ (partialD i ψ) := fun i => (contDiff_partialD hψ i).differentiable one_ne_zero
  have dη : Differentiable ℝ η := hη.differentiable one_ne_zero
  have deriv : ∀ (i : Fin (n + 1)) (x : Fin (n + 1) → ℝ),
      (fderiv ℝ (fun y => η y * partialD i ψ y) x) (Pi.single i 1)
        = partialD i η x * partialD i ψ x + η x * partialD i (partialD i ψ) x := by
    intro i x
    rw [fderiv_fun_mul (dη x) (dP i x)]
    change η x * partialD i (partialD i ψ) x + partialD i ψ x * partialD i η x = _
    ring
  have cdiv : Continuous (fun x => ∑ i, (partialD i η x * partialD i ψ x + η x * partialD i (partialD i ψ) x)) := by
    refine continuous_finsetSum _ fun i _ => ?_
    refine ((continuous_partialD_of_one hη i).mul (contDiff_partialD hψ i).continuous).add (hη.continuous.mul ?_)
    exact continuous_partialD_of_one (contDiff_partialD hψ i) i
  have gauss : ∫ x in Icc a b, ∑ i, (partialD i η x * partialD i ψ x + η x * partialD i (partialD i ψ) x)
      = surfaceTerm a b ψ η := by
    have := integral_divergence_of_hasFDerivAt_off_countable' a b hab (fun i y => η y * partialD i ψ y)
      (fun i x => fderiv ℝ (fun y => η y * partialD i ψ y) x) ∅ countable_empty
      (fun i => (hη.continuous.mul (contDiff_partialD hψ i).continuous).continuousOn)
      (fun x _ i => ((dη x).mul (dP i x)).hasFDerivAt)
      (by simp only [deriv]; exact cdiv.integrableOn_Icc)
    simp only [deriv] at this
    exact this
  have cvol : Continuous (fun x => 2 * η x * (-(1 / 2) * lap ψ x + W x * ψ x)) :=
    (continuous_const.mul hη.continuous).mul
      ((continuous_const.mul (continuous_lap hψ)).add (hW.mul hψ.continuous))
  rw [← gauss, ← integral_add cvol.integrableOn_Icc cdiv.integrableOn_Icc]
  unfold linearTerm
  refine integral_congr_ae (Filter.Eventually.of_forall fun x => ?_)
  have : ∑ i, (partialD i η x * partialD i ψ x + η x * partialD i (partialD i ψ) x)
      = ∑ i, partialD i ψ x * partialD i η x + η x * lap ψ x := by
    rw [Finset.sum_add_distrib]
    unfold lap
    rw [Finset.mul_sum]
    congr 1
    exact Finset.sum_congr rfl fun i _ => mul_comm _ _
  simp only [this]
  ring

/-- If `ψ` satisfies `-(1/2) Δψ + W ψ = 0` in the box, the first variation is the surface term alone. -/
theorem first_variation_on_solution (W : (Fin (n + 1) → ℝ) → ℝ) (hW : Continuous W) (a b : Fin (n + 1) → ℝ)
    (hab : a ≤ b) (ψ η : (Fin (n + 1) → ℝ) → ℝ) (hψ : ContDiff ℝ 2 ψ) (hη : ContDiff ℝ 1 η)
    (heq : ∀ x ∈ Icc a b, -(1 / 2) * lap ψ x + W x * ψ x = 0) :
    HasDerivAt (fun t : ℝ => schroedingerFunctional W a b (fun y => ψ y + t * η y)) (surfaceTerm a b ψ η) 0 := by
  have h := hasDerivAt_functional W hW a b ψ η (hψ.of_le (by norm_num)) hη
  rw [linearTerm_eq W hW a b hab ψ η hψ hη,
    setIntegral_eq_zero_of_forall_eq_zero (fun x hx => by rw [heq x hx, mul_zero]), zero_add] at h
  exact h

/-- If in addition the normal derivative of the orbital `ψ` (not only of its square) vanishes on the faces, the first
variation is zero for every `η`. -/
theorem first_variation_zero_of_zero_normal_derivative (W : (Fin (n + 1) → ℝ) → ℝ) (hW : Continuous W)
    (a b : Fin (n + 1) → ℝ) (hab : a ≤ b) (ψ η : (Fin (n + 1) → ℝ) → ℝ) (hψ : ContDiff ℝ 2 ψ)
    (hη : ContDiff ℝ 1 η) (heq : ∀ x ∈ Icc a b, -(1 / 2) * lap ψ x + W x * ψ x = 0)
    (hflux : ZeroFluxOnFaces ψ a b) :
    HasDerivAt (fun t : ℝ => schroedingerFunctional W a b (fun y => ψ y + t * η y)) 0 0 := by
  have h := first_variation_on_solution W hW a b hab ψ η hψ hη heq
  have z : surfaceTerm a b ψ η = 0 := by
    unfold surfaceTerm
    refine Finset.sum_eq_zero fun i _ => ?_
    rw [setIntegral_eq_zero_of_forall_eq_zero fun y hy => by rw [(hflux i y hy).2, mul_zero],
      setIntegral_eq_zero_of_forall_eq_zero fun y hy => by rw [(hflux i y hy).1, mul_zero], sub_zero]
  rwa [z] at h

/-- For the variation `η = ψ` (a change of amplitude), zero normal derivative of the density `ψ²` on the faces
removes the surface term. -/
theorem surfaceTerm_self_eq_zero (a b : Fin (n + 1) → ℝ) (ψ : (Fin (n + 1) → ℝ) → ℝ) (hψ : Differentiable ℝ ψ)
    (hflux : ZeroFluxOnFaces (fun x => ψ x ^ 2) a b) : surfaceTerm a b ψ ψ = 0 := by
  have key : ∀ (i : Fin (n + 1)) (x : Fin (n + 1) → ℝ), partialD i (fun y => ψ y ^ 2) x = 0
      → ψ x * partialD i ψ x = 0 := by
    intro i x h
    unfold partialD at h ⊢
    rw [fderiv_fun_pow 2 (hψ x)] at h
    simp at h
    rcases h with h | h
    · rw [h, zero_mul]
    · rw [h, mul_zero]
  unfold surfaceTerm
  refine Finset.sum_eq_zero fun i _ => ?_
  rw [setIntegral_eq_zero_of_forall_eq_zero fun y hy => key i _ (hflux i y hy).2,
    setIntegral_eq_zero_of_forall_eq_zero fun y hy => key i _ (hflux i y hy).1, sub_zero]

/-- On a solution, with zero normal derivative of the density on the faces, the functional is stationary under a
change of amplitude. -/
theorem amplitude_variation_zero_of_zero_flux (W : (Fin (n + 1) → ℝ) → ℝ) (hW : Continuous W)
    (a b : Fin (n + 1) → ℝ) (hab : a ≤ b) (ψ : (Fin (n + 1) → ℝ) → ℝ) (hψ : ContDiff ℝ 2 ψ)
    (heq : ∀ x ∈ Icc a b, -(1 / 2) * lap ψ x + W x * ψ x = 0)
    (hflux : ZeroFluxOnFaces (fun x => ψ x ^ 2) a b) :
    HasDerivAt (fun t : ℝ => schroedingerFunctional W a b (fun y => ψ y + t * ψ y)) 0 0 := by
  have h := first_variation_on_solution W hW a b hab ψ ψ hψ (hψ.of_le (by norm_num)) heq
  rwa [surfaceTerm_self_eq_zero a b ψ (hψ.differentiable two_ne_zero) hflux] at h

end AimProofs
