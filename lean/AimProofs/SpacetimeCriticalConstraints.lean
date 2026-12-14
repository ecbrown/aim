/- Copyright (C) 2026 Eric Brown -/
/-
Counting constraints for smooth spacetime scalars. Static lifts give critical
worldlines. A four-dimensional realization with an inward gradient has a
signed count, under its own boundary and nondegeneracy assumptions.
-/
import Mathlib.Analysis.Calculus.FDeriv.Prod
import AimProofs.TopologyPoincareHopf
import AimProofs.DiracRegionalAction

namespace AimProofs.Spacetime

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- The lift of a fixed spatial field to all time slices. -/
def stationaryLift (f : E → ℝ) (tx : ℝ × E) : ℝ := f tx.2

/-- The stationary lift differentiates through the spatial projection. -/
theorem fderiv_stationaryLift {f : E → ℝ} {x : E} (hf : DifferentiableAt ℝ f x) (t : ℝ) :
    fderiv ℝ (stationaryLift f) (t, x) =
      (fderiv ℝ f x).comp (ContinuousLinearMap.snd ℝ ℝ E) :=
  (hf.hasFDerivAt.comp (t, x) (ContinuousLinearMap.snd ℝ ℝ E).hasFDerivAt).fderiv

/-- A spatial critical point of a time-independent field is a spacetime
critical point at every time. -/
theorem stationaryLift_critical_iff {f : E → ℝ} {x : E} (hf : DifferentiableAt ℝ f x) (t : ℝ) :
    fderiv ℝ (stationaryLift f) (t, x) = 0 ↔ fderiv ℝ f x = 0 := by
  rw [fderiv_stationaryLift hf t]
  constructor
  · intro h
    ext v
    have eq := congrArg (fun A : (ℝ × E) →L[ℝ] ℝ => A (0, v)) h
    simpa using eq
  · intro h
    rw [h]
    simp

/-- The derivative of the stationary lift's differential has the time
basis vector in its kernel, including at every critical point. -/
theorem stationaryLift_hessian_time_kernel {f : E → ℝ} (hf : ContDiff ℝ 2 f) (t : ℝ) (x : E) :
    (fderiv ℝ (fderiv ℝ (stationaryLift f)) (t, x)) (1, 0) = 0 := by
  have smooth : ContDiff ℝ 2 (stationaryLift f) :=
    hf.comp (ContinuousLinearMap.snd ℝ ℝ E).contDiff
  have d : DifferentiableAt ℝ (fderiv ℝ (stationaryLift f)) (t, x) :=
    ((smooth.fderiv_right (m := 1) (by norm_num)).differentiable one_ne_zero) _
  have line : HasDerivAt (fun r : ℝ => (r, x)) (1, 0) t := by
    simpa using (((ContinuousLinearMap.inl ℝ ℝ E).hasFDerivAt.comp_hasDerivAt t
      (hasDerivAt_id t)).add_const ((0 : ℝ), x))
  have chain := d.hasFDerivAt.comp_hasDerivAt t line
  have const : (fderiv ℝ (stationaryLift f) ∘ fun r : ℝ => (r, x)) =
      fun _ => (fderiv ℝ f x).comp (ContinuousLinearMap.snd ℝ ℝ E) := by
    funext r
    exact fderiv_stationaryLift (hf.differentiable (by norm_num) x) r
  rw [const] at chain
  exact chain.unique (hasDerivAt_const t _)

open AimProofs.Topo

/-- A four-dimensional smooth scalar with an inward gradient at infinity
and an exhaustive finite set of nondegenerate roots has the indicated
alternating signature census. `countType` is indexed by negative eigenvalue
count, so the terms run through signatures +4, +2, 0, −2, −4. -/
theorem poincare_hopf_spacetime {f : Pt 3 → ℝ} (hf : ContDiff ℝ 3 f) (hin : InwardAtInfinity (grad f))
    (S : Finset (Pt 3)) (hS : ∀ z, grad f z = 0 ↔ z ∈ S) (hnd : ∀ z ∈ S, (hess f z).det ≠ 0) :
    (countType f S 0 : ℤ) - countType f S 1 + countType f S 2 - countType f S 3 + countType f S 4 = 1 := by
  have h := alternating_count_of_inward hf hin S hS hnd
  simp only [Finset.sum_range_succ, Finset.sum_range_zero] at h
  norm_num at h
  have hc : (countType f S 0 : ℝ) - countType f S 1 + countType f S 2 - countType f S 3 +
      countType f S 4 = 1 := by linarith
  exact_mod_cast hc

/-- The complete finite root set has odd cardinality under the inward and
nondegeneracy hypotheses. The signed count gives parity and leaves the exact
cardinality dependent on the field. -/
theorem odd_card_spacetime_critical_of_inward {f : Pt 3 → ℝ} (hf : ContDiff ℝ 3 f)
    (hin : InwardAtInfinity (grad f)) (S : Finset (Pt 3))
    (hS : ∀ z, grad f z = 0 ↔ z ∈ S) (hnd : ∀ z ∈ S, (hess f z).det ≠ 0) : Odd S.card := by
  have hindex : ∀ z ∈ S, negIndex f z ∈ Finset.range 5 := by
    intro z _
    refine Finset.mem_range.2 (Nat.lt_succ_of_le ?_)
    rw [negIndex_eq (hf.of_le (by norm_num) : ContDiff ℝ 2 f).contDiffAt]
    have := Set.ncard_le_card {i | (hess_isHermitian ((hf.of_le (by norm_num) :
      ContDiff ℝ 2 f).contDiffAt (x := z))).eigenvalues i < 0}
    simpa [numNeg] using this
  have hc : S.card = ∑ k ∈ Finset.range 5, countType f S k :=
    Finset.card_eq_sum_card_fiberwise hindex
  simp only [Finset.sum_range_succ, Finset.sum_range_zero, zero_add] at hc
  have signed := poincare_hopf_spacetime hf hin S hS hnd
  refine ⟨countType f S 1 + countType f S 3, ?_⟩
  omega

/-- The symmetrised Dirac matter density is identically zero on a global
Dirac solution. This is a statement about the matter term of that fixed action
representative, with the stated prescribed potential. -/
theorem diracMatterLag_real_eq_zero_on_solution {s : Type*} [Fintype s]
    (γ0 : Matrix s s ℂ) (γ : Fin 4 → Matrix s s ℂ) (A : Fin 4 → (Fin 4 → ℝ) → ℝ) (q m : ℝ)
    (adj : ∀ μ, Matrix.conjTranspose (γ μ) * γ0 = γ0 * γ μ) (ψ : (Fin 4 → ℝ) → s → ℂ)
    (solves : ∀ x, diracOp γ (fun ν => A ν x) q m (ψ x) (spinorPartial ψ x) = 0) :
    (fun x => (Action.lag γ0 γ A q m ψ x).re) = 0 := by
  funext x
  have hz : Action.lag γ0 γ A q m ψ x = 0 :=
    diracLagrangian_eq_zero_of_dirac γ0 γ adj _ q m _ _ (solves x)
  simp [hz]

end AimProofs.Spacetime
