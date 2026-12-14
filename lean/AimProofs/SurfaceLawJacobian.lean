/- Copyright (C) 2026 Eric Brown -/
import AimProofs.AimLiouvilleFlow

/-!
# The surface law, part 4, differential form: the Jacobian of a divergence-free flow map is one

`SurfaceLawConserved` shows that the flow of a divergence-free tame field preserves volume, from the integral form of
Liouville's theorem. This module gives the differential form: for a twice continuously differentiable family of maps
`Φ(τ, ·)` that starts at the identity and follows a differentiable field `V` of zero divergence, the Jacobian
determinant of every `Φ(τ, ·)` is one. It rests on `Aim.flow_jac_hasDerivAt_liouville`, brought unchanged from the 2.0
line. No such family is constructed here: it is a hypothesis, as is the injectivity needed to pass from a Jacobian of
one to the volume of an image.
-/

open AimProofs.OpenAtom

namespace AimProofs.SurfaceLaw

variable {n : ℕ}

/-- **Liouville's theorem, differential form.** Let `Φ : ℝ × ℝ^(n+1) → ℝ^(n+1)` be twice continuously
differentiable with `Φ(0, ξ) = ξ`, and let it follow a differentiable field `V` with zero divergence:
`∂_τ Φ = V ∘ Φ`. Then the Jacobian determinant of `Φ(τ, ·)` at `ξ` is `1`, for every `τ` and `ξ`. -/
theorem jac_flow_eq_one {Φ : ℝ × Vec n → Vec n} {V : Vec n → Vec n} (hΦ : ContDiff ℝ 2 Φ)
    (hV : Differentiable ℝ V) (hflow : ∀ s y, vel Φ s y = V (slc Φ s y)) (hdiv : ∀ x, divg V x = 0)
    (h0 : ∀ ξ, Φ (0, ξ) = ξ) (τ : ℝ) (ξ : Vec n) : jac (slc Φ τ) ξ = 1 := by
  have hd : ∀ s : ℝ, HasDerivAt (fun r => jac (slc Φ r) ξ) 0 s := by
    intro s
    have h := Aim.flow_jac_hasDerivAt_liouville hΦ hV hflow s ξ
    rwa [hdiv, zero_mul] at h
  have hconst := is_const_of_deriv_eq_zero (f := fun r => jac (slc Φ r) ξ)
    (fun r => (hd r).differentiableAt) (fun r => (hd r).deriv) τ 0
  have e : slc Φ 0 = id := funext h0
  rw [hconst, e, ← det_fderiv_eq_jac, fderiv_id, ContinuousLinearMap.det, ContinuousLinearMap.coe_id,
    LinearMap.det_id]

end AimProofs.SurfaceLaw
