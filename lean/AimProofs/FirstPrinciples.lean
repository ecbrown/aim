/- Copyright (C) 2026 Eric Brown -/
import AimProofs.SurfaceLaw
import AimProofs.SelectorUniqueness
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Calculus.Deriv.Basic
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Complex.RealDeriv
import Mathlib.Tactic.Linarith

/-!
# First principles: from the variation classes to ρ and its flux condition

The chain of `concordance/first-principles.md`. Postulates (named there):

* **P1 (state).** The system is described by a complex amplitude `ψ`; observables are sesquilinear in `ψ`.
* **P2 (open subsystem).** A subsystem is a region `Ω`; its action is the bulk action restricted to `Ω`.
* **P3 (locality of the variation class).** The admissible variations are local one-body deformations: a real
  scaling `δψ = ε ψ` (the amplitude channel) and a phase `δψ = −(i/ħ) α ψ` (the phase channel), with `ε, α` arbitrary
  functions of position.
* **P4 (isotropy).** A boundary rule built at each point from one scalar field and its gradient is covariant under
  all linear isometries.

What this file proves, in the order of the argument:

1. `hasDerivAt_normSq`: the derivative of `|ψ|²` along a line is `2 Re(ψ̄ ψ′)` (the Leibniz step by which the density
   appears).
2. `scaling_channel`, `phase_channel`: for `δψ = ε ψ` the boundary integrand `δψ̄ ψ′ + ψ̄′ δψ` is the real number
   `ε (|ψ|²)′`, and for the phase it is the real number `−2(α/ħ) Im(ψ̄ψ′)`, the probability current.
   So the amplitude channel carries the gradient of `ρ = |ψ|²`, and only that.
3. `scaling_flux_vanishes_iff`: the amplitude-channel boundary term vanishes for every `ε` exactly when `ρ′ = 0` there.
4. The covariance step (P4) is `SurfaceLaw.covariant_parallel`; the equivalence of the flux conditions is
   `SelectorUniqueness.zeroFlux_iff_J0` and `SurfaceLaw.flux_iff_of_parallel`.
5. `yamabe_virial_agree`: the virial pin `α = ½` and the 3D conformal coupling `ξ₃ = 1/8` agree (`α = 4 ξ₃`), and
   the general `ξ_d = (d−2)/(4(d−1))` gives `ξ₄ = 1/6`.

What it does not prove: the closure of the argument from P1–P4 to the *uniqueness* of ρ among all scalar fields. That
uniqueness is a statement about which fields the variation produces, and it is argued in the concordance, not proved.
-/

namespace AimProofs.FirstPrinciples

open Complex

/-- **The Leibniz step.** The density `|ψ|²` of a differentiable amplitude has derivative `2 Re(ψ̄ ψ′)`. -/
theorem hasDerivAt_normSq {f : ℝ → ℂ} {f' : ℂ} {x : ℝ} (hf : HasDerivAt f f' x) :
    HasDerivAt (fun t => Complex.normSq (f t)) (2 * (starRingEnd ℂ (f x) * f').re) x := by
  have hre : HasDerivAt (fun t => (f t).re) f'.re x := by
    have h := Complex.reCLM.hasFDerivAt.comp_hasDerivAt x hf
    exact h
  have him : HasDerivAt (fun t => (f t).im) f'.im x := by
    have h := Complex.imCLM.hasFDerivAt.comp_hasDerivAt x hf
    exact h
  have h := HasDerivAt.add (HasDerivAt.mul hre hre) (HasDerivAt.mul him him)
  have heq : (fun t => Complex.normSq (f t)) = fun t => (f t).re * (f t).re + (f t).im * (f t).im := by
    funext t
    exact Complex.normSq_apply (f t)
  rw [heq]
  convert h using 1
  simp [Complex.mul_re, Complex.conj_re, Complex.conj_im]
  ring

/-- **The amplitude channel.** For the real scaling `δψ = ε ψ` the boundary integrand `δψ̄ ψ′ + ψ̄′ δψ` is the real
number `2 ε Re(ψ̄ ψ′) = ε (|ψ|²)′`. -/
theorem scaling_channel (ε : ℝ) (z w : ℂ) :
    starRingEnd ℂ ((ε : ℂ) * z) * w + starRingEnd ℂ w * ((ε : ℂ) * z) = ((2 * ε * (starRingEnd ℂ z * w).re : ℝ) : ℂ) := by
  apply Complex.ext
  · simp [Complex.mul_re, Complex.conj_re, Complex.conj_im, Complex.mul_im]
    ring
  · simp [Complex.mul_re, Complex.conj_re, Complex.conj_im, Complex.mul_im]
    ring

/-- **The phase channel.** For the phase `δψ = −i a ψ` (`a = α/ħ`, real) the boundary integrand is the real number
`−2 a Im(ψ̄ ψ′)`, the probability current (up to the factor). -/
theorem phase_channel (a : ℝ) (z w : ℂ) :
    starRingEnd ℂ (-(Complex.I * (a : ℂ)) * z) * w + starRingEnd ℂ w * (-(Complex.I * (a : ℂ)) * z) =
      ((-(2 * a * (starRingEnd ℂ z * w).im) : ℝ) : ℂ) := by
  apply Complex.ext
  · simp [Complex.mul_re, Complex.conj_re, Complex.conj_im, Complex.mul_im]
    ring
  · simp [Complex.mul_re, Complex.conj_re, Complex.conj_im, Complex.mul_im]
    ring

/-- **The amplitude-channel boundary term vanishes for every local scaling exactly when the density has zero normal
derivative.** (Take `ε = 1`; the converse is immediate.) -/
theorem scaling_flux_vanishes_iff (d : ℝ) : (∀ ε : ℝ, ε * d = 0) ↔ d = 0 := by
  constructor
  · intro h
    simpa using h 1
  · intro h ε
    rw [h, mul_zero]

/-- **The virial pin and the conformal coupling agree in three dimensions.** With `ξ_d = (d − 2)/(4 (d − 1))`, one has
`ξ₃ = 1/8`, `ξ₄ = 1/6`, and `α = 4 ξ₃ = 1/2`; the virial trace `G + (1/2 − α) ∇·J⁰` equals `G` exactly at `α = 1/2`. -/
theorem yamabe_virial_agree :
    ((3 : ℝ) - 2) / (4 * (3 - 1)) = 1 / 8 ∧ ((4 : ℝ) - 2) / (4 * (4 - 1)) = 1 / 6 ∧
      4 * (((3 : ℝ) - 2) / (4 * (3 - 1))) = 1 / 2 ∧
      ∀ (α D : ℝ), D ≠ 0 → ((1 / 2 - α) * D = 0 ↔ α = 1 / 2) := by
  refine ⟨by norm_num, by norm_num, by norm_num, ?_⟩
  intro α D hD
  constructor
  · intro h
    have := (mul_eq_zero.mp h).resolve_right hD
    linarith
  · intro h
    rw [h]
    ring

/-- **Positivity of the kinetic energy of every region fixes the representative.** Take the one-parameter family of
kinetic densities `T_α = G + α ∇²ρ` (the gradient form `G = |ψ′|²` plus a divergence; `α = 0` is the gradient form, and a nonzero `α` of the
sign and size in `KineticIdentity.kineticK_sub_kineticG` is the Laplacian form `K`). On the states `ψ_ε(x) = 1 + ε x²` the origin is a critical point
of `ψ_ε` (so `G = 0` there) and `ρ_ε″(0) = 4ε`. -/
theorem family_values (ε : ℝ) :
    deriv (fun x : ℝ => 1 + ε * x ^ 2) 0 = 0 ∧ deriv (deriv (fun x : ℝ => (1 + ε * x ^ 2) ^ 2)) 0 = 4 * ε := by
  have h1 : deriv (fun x : ℝ => (1 + ε * x ^ 2) ^ 2) = fun x => 4 * ε * x + 4 * ε ^ 2 * x ^ 3 := by
    funext x
    have : HasDerivAt (fun x : ℝ => (1 + ε * x ^ 2) ^ 2) (4 * ε * x + 4 * ε ^ 2 * x ^ 3) x := by
      have hq : HasDerivAt (fun x : ℝ => 1 + ε * x ^ 2) (2 * ε * x) x := by
        have := ((hasDerivAt_pow 2 x).const_mul ε).const_add 1
        convert this using 1
        simp
        ring
      have := hq.pow 2
      convert this using 1
      simp
      ring
    exact this.deriv
  refine ⟨?_, ?_⟩
  · have : HasDerivAt (fun x : ℝ => 1 + ε * x ^ 2) (2 * ε * 0) 0 := by
      have := ((hasDerivAt_pow 2 (0 : ℝ)).const_mul ε).const_add 1
      convert this using 1
      simp
    simp
  · rw [h1]
    have a := (hasDerivAt_id (0 : ℝ)).const_mul (4 * ε)
    have b := (hasDerivAt_pow 3 (0 : ℝ)).const_mul (4 * ε ^ 2)
    have hab := a.add b
    have e : (fun x : ℝ => 4 * ε * x + 4 * ε ^ 2 * x ^ 3) =
        (fun y => 4 * ε * id y) + fun y => 4 * ε ^ 2 * y ^ 3 := by
      funext x
      simp
    rw [e, hab.deriv]
    simp

/-- **A kinetic density `G + α ∇²ρ` that is nonnegative at every point of every state forces `α = 0`.** At the
critical point of `ψ_ε`, `G = 0` and `∇²ρ = 4ε` takes both signs, so `0 ≤ 4αε` for `ε = ±1` gives `α = 0`: the
gradient representative is the only one of the family whose regional kinetic energy is nonnegative on every region. -/
theorem positivity_forces_gradient_representative (α : ℝ)
    (h : ∀ ε : ℝ, 0 ≤ (deriv (fun x : ℝ => 1 + ε * x ^ 2) 0) ^ 2 +
        α * deriv (deriv (fun x : ℝ => (1 + ε * x ^ 2) ^ 2)) 0) : α = 0 := by
  have h1 := h 1
  have h2 := h (-1)
  rw [(family_values 1).1, (family_values 1).2] at h1
  rw [(family_values (-1)).1, (family_values (-1)).2] at h2
  nlinarith

/-- **A nodal surface: unrestricted variation is too strong.** For `ψ(x) = x` (zero at the origin, with a nonzero
slope) the density `ρ = ψ²` has zero derivative at the origin while `ψ` does not. A boundary condition `∇ψ·n = 0` would
exclude such a surface; `∇ρ·n = 0` does not. -/
theorem nodal_example :
    deriv (fun x : ℝ => x ^ 2) 0 = 0 ∧ deriv (fun x : ℝ => x) 0 = 1 := by
  constructor
  · simp
  · simp

end AimProofs.FirstPrinciples
