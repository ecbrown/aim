/- Copyright (C) 2026 Eric Brown -/
/-
The regional action identity over a time interval, for a moving region, and an instance of the zero-flux condition
on an exact solution.

The region is the image of a rectangular box under a given family of maps, and its integrals are written on the box
with the Jacobian determinant as weight. Atomic units, one particle, real multiplicative potential, smooth fields.

Register entries (`POSTULATES.md`): B4, E1, F1, F3.
-/
import AimProofs.OpenAtomOneDim

open MeasureTheory Set
open AimProofs.Open (dt dx boxFlux)

namespace AimProofs.OpenAtom

variable {n : ℕ}

/-- **The regional action identity**: for a solution, the action of a moving region between two times is minus a
quarter of the time integral of the pulled-back flux of `∇ρ` through its faces. -/
theorem regional_action {W u v : ℝ × Vec n → ℝ} (hu : ContDiff ℝ 2 u) (hv : ContDiff ℝ 2 v)
    {Φ : ℝ × Vec n → Vec n} (hΦ : ContDiff ℝ 2 Φ) (a b : Vec n) (hab : a ≤ b) (t₁ t₂ : ℝ)
    (heq : ∀ t ∈ Icc t₁ t₂, ∀ ξ ∈ Icc a b, SchrAt W u v (t, Φ (t, ξ))) :
    ∫ t in Icc t₁ t₂, ∫ ξ in Icc a b, jac (slc Φ t) ξ * lagDens W u v (t, Φ (t, ξ))
      = ∫ t in Icc t₁ t₂, -(1 / 4) * boxFlux a b (pullFlux (slc Φ t) (gradx (rho u v) t ∘ slc Φ t)) :=
  setIntegral_congr_fun measurableSet_Icc fun t ht =>
    regional_lagrangian hu hv (contDiff_slc hΦ t) a b hab t (heq t ht)

/-- With zero pulled-back flux of `∇ρ` on every face at every time, the regional action vanishes. -/
theorem regional_action_zero_of_zero_flux {W u v : ℝ × Vec n → ℝ} (hu : ContDiff ℝ 2 u) (hv : ContDiff ℝ 2 v)
    {Φ : ℝ × Vec n → Vec n} (hΦ : ContDiff ℝ 2 Φ) (a b : Vec n) (hab : a ≤ b) (t₁ t₂ : ℝ)
    (heq : ∀ t ∈ Icc t₁ t₂, ∀ ξ ∈ Icc a b, SchrAt W u v (t, Φ (t, ξ)))
    (hflux : ∀ t ∈ Icc t₁ t₂, ZeroPullFlux (slc Φ t) (gradx (rho u v) t ∘ slc Φ t) a b) :
    ∫ t in Icc t₁ t₂, ∫ ξ in Icc a b, jac (slc Φ t) ξ * lagDens W u v (t, Φ (t, ξ)) = 0 :=
  setIntegral_eq_zero_of_forall_eq_zero fun t ht =>
    regional_lagrangian_zero_of_zero_flux hu hv (contDiff_slc hΦ t) a b hab t (heq t ht) (hflux t ht)

namespace Line

/-- An exact solution with a zero-flux interval: for `sin x · exp(-i t/2)` the derivative of the density vanishes at
`π/2` and `3π/2` at every time, and the Lagrangian of that interval vanishes. -/
theorem wave_zero_flux_interval (t : ℝ) :
    dX (rho waveU waveV) (t, Real.pi / 2) = 0 ∧ dX (rho waveU waveV) (t, Real.pi / 2 + Real.pi) = 0 ∧
      ∫ x in (Real.pi / 2)..(Real.pi / 2 + Real.pi), lagDens (fun _ => 0) waveU waveV (t, x) = 0 := by
  have a : dX (rho waveU waveV) (t, Real.pi / 2) = 0 := by
    rw [dX_rho_wave, Real.cos_pi_div_two, mul_zero]
  have b : dX (rho waveU waveV) (t, Real.pi / 2 + Real.pi) = 0 := by
    rw [dX_rho_wave, Real.cos_add_pi, Real.cos_pi_div_two, neg_zero, mul_zero]
  exact ⟨a, b, net_flux_does_not_select.2.1 _ t⟩

end Line

end AimProofs.OpenAtom
