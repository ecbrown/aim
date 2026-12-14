/- Copyright (C) 2026 Eric Brown -/
import AimProofs.DiracTotalDivergence
import Mathlib.Analysis.Calculus.IteratedDeriv.Defs

open MeasureTheory Set Matrix Complex Filter
open scoped Topology ContDiff ComplexConjugate

/- The parameter varies the field on the fixed box `Icc a b`. No boundary is moved. If a region is selected from
   the state or density, its shape/transport terms are outside these theorems. -/

namespace AimProofs.Action

variable {n : ℕ} {s : Type*} [Fintype s]
variable (γ0 : Matrix s s ℂ) (γ : Fin (n + 1) → Matrix s s ℂ)
  (A : Fin (n + 1) → (Fin (n + 1) → ℝ) → ℝ) (q m : ℝ)

/-- The Dirac action along a fixed-box affine trial variation. -/
noncomputable def diracActionPath (a b : Fin (n + 1) → ℝ)
    (ψ η : (Fin (n + 1) → ℝ) → s → ℂ) : ℝ → ℂ :=
  fun ε => diracAction γ0 γ A q m a b (varied ψ η ε)

/-- On a fixed box, the minimally coupled Dirac action is exactly quadratic along an affine trial field.
The compactly supported test variation is admissible at the box boundary. -/
theorem diracActionPath_expansion (F1_A : ∀ ν, Continuous (A ν))
    (a b : Fin (n + 1) → ℝ) (_hab : a ≤ b)
    (ψ η : (Fin (n + 1) → ℝ) → s → ℂ) (F1_psi : ContDiff ℝ 1 ψ)
    (hη : Test a b η) (ε : ℝ) :
    diracActionPath γ0 γ A q m a b ψ η ε
      = diracAction γ0 γ A q m a b ψ
          + (ε : ℂ) * (∫ x in Icc a b, linearised γ0 γ A q m ψ η x)
          + (ε : ℂ) ^ 2 * (∫ x in Icc a b, lag γ0 γ A q m η x) := by
  have F1_eta : ContDiff ℝ 1 η := hη.smooth.of_le (by exact_mod_cast le_top)
  have c0 : Continuous (lag γ0 γ A q m ψ) := continuous_crossL γ0 γ A q m F1_A F1_psi F1_psi
  have c1 : Continuous (linearised γ0 γ A q m ψ η) := continuous_linearised γ0 γ A q m F1_A F1_psi F1_eta
  have c2 : Continuous (lag γ0 γ A q m η) := continuous_crossL γ0 γ A q m F1_A F1_eta F1_eta
  unfold diracActionPath diracAction
  have i0 : IntegrableOn (lag γ0 γ A q m ψ) (Icc a b) := c0.integrableOn_Icc
  have i1 : IntegrableOn (fun x => (ε : ℂ) * linearised γ0 γ A q m ψ η x) (Icc a b) :=
    c1.integrableOn_Icc.const_mul _
  have i2 : IntegrableOn (fun x => (ε : ℂ) ^ 2 * lag γ0 γ A q m η x) (Icc a b) :=
    c2.integrableOn_Icc.const_mul _
  have i01 : IntegrableOn (fun x => lag γ0 γ A q m ψ x
      + (ε : ℂ) * linearised γ0 γ A q m ψ η x) (Icc a b) := i0.add i1
  rw [← integral_const_mul, ← integral_const_mul, ← integral_add i0 i1, ← integral_add i01 i2]
  exact setIntegral_congr_fun measurableSet_Icc fun x _ =>
    lag_varied γ0 γ A q m ψ η ε x
      (F1_psi.differentiable one_ne_zero x) (F1_eta.differentiable one_ne_zero x)

/-- The first derivative of the fixed-box action along an affine trial variation, at every parameter value. -/
theorem diracActionPath_hasDerivAt (F1_A : ∀ ν, Continuous (A ν))
    (a b : Fin (n + 1) → ℝ) (hab : a ≤ b)
    (ψ η : (Fin (n + 1) → ℝ) → s → ℂ) (F1_psi : ContDiff ℝ 1 ψ)
    (hη : Test a b η) (ε : ℝ) :
    HasDerivAt (diracActionPath γ0 γ A q m a b ψ η)
      ((∫ x in Icc a b, linearised γ0 γ A q m ψ η x)
        + (2 : ℂ) * (ε : ℂ) * (∫ x in Icc a b, lag γ0 γ A q m η x)) ε := by
  let c0 := diracAction γ0 γ A q m a b ψ
  let c1 := ∫ x in Icc a b, linearised γ0 γ A q m ψ η x
  let c2 := ∫ x in Icc a b, lag γ0 γ A q m η x
  have exp : diracActionPath γ0 γ A q m a b ψ η
      = fun t : ℝ => c0 + (t : ℂ) * c1 + (t : ℂ) ^ 2 * c2 := by
    funext t
    exact diracActionPath_expansion γ0 γ A q m F1_A a b hab ψ η F1_psi hη t
  rw [exp]
  have e : HasDerivAt (fun t : ℝ => (t : ℂ)) 1 ε := by
    simpa using (hasDerivAt_id ε).ofReal_comp
  have h := ((e.mul_const c1).const_add c0).add ((e.pow 2).mul_const c2)
  refine h.congr_deriv ?_
  simp [c1, c2, mul_assoc, mul_left_comm, mul_comm]

/-- The exact second variation of the fixed-box Dirac action. It is independent of the base field and of the
variation parameter; the region is fixed and the trial variation has compact support in its interior. -/
theorem diracActionPath_secondVariation (F1_A : ∀ ν, Continuous (A ν))
    (a b : Fin (n + 1) → ℝ) (hab : a ≤ b)
    (ψ η : (Fin (n + 1) → ℝ) → s → ℂ) (F1_psi : ContDiff ℝ 1 ψ)
    (hη : Test a b η) (ε : ℝ) :
    HasDerivAt (fun t : ℝ => deriv (diracActionPath γ0 γ A q m a b ψ η) t)
      ((2 : ℂ) * (∫ x in Icc a b, lag γ0 γ A q m η x)) ε := by
  let c1 := ∫ x in Icc a b, linearised γ0 γ A q m ψ η x
  let c2 := ∫ x in Icc a b, lag γ0 γ A q m η x
  have hfirst : ∀ t : ℝ, HasDerivAt (diracActionPath γ0 γ A q m a b ψ η)
      (c1 + (2 : ℂ) * (t : ℂ) * c2) t := by
    intro t
    simpa [c1, c2, mul_assoc] using
      diracActionPath_hasDerivAt γ0 γ A q m F1_A a b hab ψ η F1_psi hη t
  have heq : (fun t : ℝ => deriv (diracActionPath γ0 γ A q m a b ψ η) t)
      = fun t : ℝ => c1 + (t : ℂ) * ((2 : ℂ) * c2) := by
    funext t
    rw [(hfirst t).deriv]
    ring
  rw [heq]
  have e : HasDerivAt (fun t : ℝ => (t : ℂ)) 1 ε := by
    simpa using (hasDerivAt_id ε).ofReal_comp
  have h := (e.mul_const ((2 : ℂ) * c2)).const_add c1
  refine h.congr_deriv ?_
  simp [c2]

/-- The third variation vanishes identically for the fixed-box Dirac action along an affine trial field. -/
theorem diracActionPath_thirdVariation (F1_A : ∀ ν, Continuous (A ν))
    (a b : Fin (n + 1) → ℝ) (hab : a ≤ b)
    (ψ η : (Fin (n + 1) → ℝ) → s → ℂ) (F1_psi : ContDiff ℝ 1 ψ)
    (hη : Test a b η) (ε : ℝ) :
    HasDerivAt
      (fun t : ℝ => deriv (fun r : ℝ => deriv (diracActionPath γ0 γ A q m a b ψ η) r) t)
      0 ε := by
  let c2 := ∫ x in Icc a b, lag γ0 γ A q m η x
  have hsecond : ∀ t : ℝ, HasDerivAt
      (fun r : ℝ => deriv (diracActionPath γ0 γ A q m a b ψ η) r) ((2 : ℂ) * c2) t := by
    intro t
    simpa [c2] using diracActionPath_secondVariation γ0 γ A q m F1_A a b hab ψ η F1_psi hη t
  have hconst : (fun t : ℝ => deriv (fun r : ℝ => deriv (diracActionPath γ0 γ A q m a b ψ η) r) t)
      = fun _ : ℝ => (2 : ℂ) * c2 := by
    funext t
    exact (hsecond t).deriv
  rw [hconst]
  exact hasDerivAt_const ε ((2 : ℂ) * c2)

/-- Every iterated derivative of order at least three vanishes. -/
theorem diracActionPath_higherVariations_zero (F1_A : ∀ ν, Continuous (A ν))
    (a b : Fin (n + 1) → ℝ) (hab : a ≤ b)
    (ψ η : (Fin (n + 1) → ℝ) → s → ℂ) (F1_psi : ContDiff ℝ 1 ψ)
    (hη : Test a b η) (k : ℕ) (hk : 3 ≤ k) :
    iteratedDeriv k (diracActionPath γ0 γ A q m a b ψ η) = 0 := by
  obtain ⟨j, rfl⟩ := Nat.exists_eq_add_of_le hk
  induction j with
  | zero =>
      funext ε
      have h := diracActionPath_thirdVariation γ0 γ A q m F1_A a b hab ψ η F1_psi hη ε
      have hThird : iteratedDeriv 3 (diracActionPath γ0 γ A q m a b ψ η) ε
          = deriv (fun t : ℝ => deriv (fun r : ℝ => deriv (diracActionPath γ0 γ A q m a b ψ η) r) t) ε := by
        rw [show 3 = 2 + 1 by norm_num, iteratedDeriv_succ,
          show 2 = 1 + 1 by norm_num, iteratedDeriv_succ,
          show 1 = 0 + 1 by norm_num, iteratedDeriv_succ]
        rfl
      rw [hThird]
      exact h.deriv
  | succ j ih =>
      have hk' : 3 ≤ 3 + j := by omega
      rw [show 3 + (j + 1) = (3 + j) + 1 by omega, iteratedDeriv_succ, ih hk']
      simp

end AimProofs.Action
