/- Copyright (C) 2026 Eric Brown -/
/-
The regional action identity on a box with the Dirac equation asked on the box only: a weaker hypothesis found by the
independent review of the headline words, added as a new theorem.
-/
import AimProofs.DiracRegionalAction

open Matrix Complex MeasureTheory Set Filter
open scoped Topology symmDiff
open AimProofs

namespace AimProofs.Action

/-- **The regional action identity, equation on the box only.** The symmetrised Lagrangian of `ψ` vanishes on a compact
set containing the regions; the Dirac equation is asked only on the box at `ε = 0`. -/
theorem regional_action_identity_box_on_box {s : Type*} [Fintype s] {n : ℕ} (γ0 : Matrix s s ℂ)
    (γ : Fin (n + 1) → Matrix s s ℂ) (A : Fin (n + 1) → (Fin (n + 1) → ℝ) → ℝ) (q m : ℝ)
    (C1_adj : ∀ μ, (γ μ)ᴴ * γ0 = γ0 * γ μ) (F1_A : ∀ ν, Continuous (A ν))
    (ψ η : (Fin (n + 1) → ℝ) → s → ℂ) (F1_psi : ContDiff ℝ 1 ψ) (F1_eta : ContDiff ℝ 1 η)
    (K : Set (Fin (n + 1) → ℝ)) (hK : IsCompact K) (Ω : ℝ → Set (Fin (n + 1) → ℝ))
    (meas : ∀ ε, MeasurableSet (Ω ε)) (sub : ∀ ε, Ω ε ⊆ K)
    (cont : Tendsto (fun ε => volume (Ω ε ∆ Ω 0)) (𝓝 0) (𝓝 0))
    (a b : Fin (n + 1) → ℝ) (hab : a ≤ b) (box : Ω 0 = Icc a b)
    (onshell : ∀ x ∈ K, lag γ0 γ A q m ψ x = 0)
    (dir : ∀ x ∈ Icc a b, diracOp γ (fun ν => A ν x) q m (ψ x) (spinorPartial ψ x) = 0) :
    HasDerivAt (fun ε => ∫ x in Ω ε, lag γ0 γ A q m (varied ψ η ε) x)
      (flux a b (boundaryCurrent γ0 γ ψ η)) 0 := by
  have h := regional_action_derivative_of_vanishing γ0 γ A q m F1_A ψ η F1_psi F1_eta K hK Ω meas sub cont onshell
  rw [← integral_divergence _ (contDiff_boundaryCurrent γ0 γ ψ η F1_psi F1_eta) a b hab]
  have e : ∫ x in Ω 0, linearised γ0 γ A q m ψ η x
      = ∫ x in Icc a b, ∑ μ, fderiv ℝ (boundaryCurrent γ0 γ ψ η μ) x (Pi.single μ 1) := by
    rw [box]
    refine setIntegral_congr_fun measurableSet_Icc fun x hx => ?_
    exact linearised_eq_divergence γ0 γ A q m C1_adj ψ η x (F1_psi.differentiable one_ne_zero x)
      (F1_eta.differentiable one_ne_zero x) (dir x hx)
  rwa [e] at h

end AimProofs.Action
