/- Copyright (C) 2026 Eric Brown -/
/-
The virial balance on a smooth image of a box under zero **net** pulled-back flux of the density gradient: weaker than
zero flux on every face, found by the independent review of the headline words, added as a new theorem.
-/
import AimProofs.OpenAtomCoreVirial

open MeasureTheory Set Complex
open AimProofs.Open (boxFlux)
open AimProofs.Core (ham)

namespace AimProofs.OpenAtom

/-- **Virial balance with zero net flux.** Stationary state, smooth image of a box: if the pulled-back flux of `∇ρ`
summed over all faces vanishes, `∫ J (2G - ρ x·∇V)` over the box equals minus the pulled-back surface virial. -/
theorem schroedinger_virial_net_flux {n : ℕ} {V : Vec n → ℝ} {ψ : Vec n → ℂ} (E : ℝ) (hψ : ContDiff ℝ 3 ψ)
    (hV : ContDiff ℝ 1 V) (heq : ∀ y, AimProofs.Core.ham V ψ y = (E : ℂ) * ψ y) {Φ : Vec n → Vec n}
    (hΦ : ContDiff ℝ 2 Φ) (a b : Vec n) (hab : a ≤ b)
    (net : boxFlux a b (pullFlux Φ (gradVec (fun y => normSq (ψ y)) ∘ Φ)) = 0) :
    ∫ ξ in Icc a b, jac Φ ξ * virialSource V ψ (Φ ξ) = -boxFlux a b (pullFlux Φ (surfaceVirialField ψ ∘ Φ)) := by
  have hρ : ContDiff ℝ 2 (fun y => normSq (ψ y)) := AimProofs.Core.contDiff_normSq (hψ.of_le (by norm_num))
  rw [virial_image (S := virialSource V ψ) hΦ (contDiff_surfaceVirialField hψ) hρ a b hab (fun ξ _ => ?_),
    net, mul_zero, zero_sub]
  rw [divg_surfaceVirialField hψ]
  have h := AimProofs.Core.stationary_local_virial V E ψ (Φ ξ) hψ.contDiffAt
    (hV.differentiable one_ne_zero _) (Filter.Eventually.of_forall heq)
  unfold virialSource
  linear_combination h

end AimProofs.OpenAtom
