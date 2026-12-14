/- Copyright (C) 2026 Eric Brown -/
/-
The virial balance of a smooth image of a box, at rest in a stationary state or moving in a time-dependent one,
given the local virial identity as a hypothesis, and what zero flux of `grad rho` removes from it.

The local identity is **assumed here**, in the shape `S - (1/4) ∇²ρ + div P = 0` (stationary) or
`∂_t m = S - (1/4) ∇²ρ + div P` (time-dependent). For one particle in a potential, `S = 2G - ρ x·∇V`,
`P_l = Σ_k x_k σ_kl`, `m = x·j`. Zero flux of `∇ρ` removes the `(1/4) ∇²ρ` term only; the surface virial, the
flux of `P`, stays and is part of the atomic virial.

Register entries (`POSTULATES.md`): E1, E4, F1, F3, F4.
-/
import AimProofs.OpenAtomAction

open MeasureTheory Set
open AimProofs.Open (dt dx boxFlux)

namespace AimProofs.OpenAtom

variable {n : ℕ}

/-- **Virial balance of a smooth image of a box, stationary form.** -/
theorem virial_image {Φ P : Vec n → Vec n} {ρ S : Vec n → ℝ} (hΦ : ContDiff ℝ 2 Φ) (hP : ContDiff ℝ 1 P)
    (hρ : ContDiff ℝ 2 ρ) (a b : Vec n) (hab : a ≤ b)
    (hloc : ∀ ξ ∈ Icc a b, S (Φ ξ) - (1 / 4) * lap ρ (Φ ξ) + divg P (Φ ξ) = 0) :
    ∫ ξ in Icc a b, jac Φ ξ * S (Φ ξ)
      = (1 / 4) * boxFlux a b (pullFlux Φ (gradVec ρ ∘ Φ)) - boxFlux a b (pullFlux Φ (P ∘ Φ)) := by
  have g := contDiff_gradVec hρ
  have c1 : Continuous (fun ξ => (1 / 4) * (jac Φ ξ * divg (gradVec ρ) (Φ ξ))) :=
    continuous_const.mul (continuous_weighted hΦ (continuous_divg g))
  have c2 : Continuous (fun ξ => jac Φ ξ * divg P (Φ ξ)) := continuous_weighted hΦ (continuous_divg hP)
  rw [← image_gauss_pulled hΦ g a b hab, ← image_gauss_pulled hΦ hP a b hab, ← integral_const_mul,
    ← integral_sub c1.integrableOn_Icc c2.integrableOn_Icc]
  refine setIntegral_congr_fun measurableSet_Icc fun ξ hξ => ?_
  have h := hloc ξ hξ
  have e : S (Φ ξ) = (1 / 4) * lap ρ (Φ ξ) - divg P (Φ ξ) := by linarith
  simp only [e, divg_gradVec hρ]
  ring

/-- **Atomic virial form on a zero-flux image of a box**: with zero pulled-back flux of `∇ρ` on the faces, the
integral of `S` equals minus the surface virial. -/
theorem virial_image_zero_flux {Φ P : Vec n → Vec n} {ρ S : Vec n → ℝ} (hΦ : ContDiff ℝ 2 Φ)
    (hP : ContDiff ℝ 1 P) (hρ : ContDiff ℝ 2 ρ) (a b : Vec n) (hab : a ≤ b)
    (hloc : ∀ ξ ∈ Icc a b, S (Φ ξ) - (1 / 4) * lap ρ (Φ ξ) + divg P (Φ ξ) = 0)
    (hflux : ZeroPullFlux Φ (gradVec ρ ∘ Φ) a b) :
    ∫ ξ in Icc a b, jac Φ ξ * S (Φ ξ) = -boxFlux a b (pullFlux Φ (P ∘ Φ)) := by
  rw [virial_image hΦ hP hρ a b hab hloc, boxFlux_eq_zero_of_faces _ a b hflux, mul_zero, zero_sub]

/-- **Virial balance of a moving region.** If `∂_t m = S - (1/4) ∇²ρ + div P` on the region at time `t`, the
content of `m` changes at the rate of the content of `S`, minus a quarter of the flux of `∇ρ`, plus the flux of `P`
and of `m` times the velocity of the boundary. -/
theorem virial_moving_image {Φ : ℝ × Vec n → Vec n} {m ρ : ℝ × Vec n → ℝ} {S : Vec n → ℝ} {P : Vec n → Vec n}
    (hΦ : ContDiff ℝ 2 Φ) (hm : ContDiff ℝ 1 m) (hρ : ContDiff ℝ 2 ρ) (hS : Continuous S)
    (hP : ContDiff ℝ 1 P) (a b : Vec n) (hab : a ≤ b) (t : ℝ)
    (hloc : ∀ ξ ∈ Icc a b, dt m (t, Φ (t, ξ))
      = S (Φ (t, ξ)) - (1 / 4) * lapx ρ (t, Φ (t, ξ)) + divg P (Φ (t, ξ))) :
    HasDerivAt (content Φ m a b)
      ((∫ ξ in Icc a b, jac (slc Φ t) ξ * S (slc Φ t ξ))
        - (1 / 4) * boxFlux a b (pullFlux (slc Φ t) (gradx ρ t ∘ slc Φ t))
        + boxFlux a b (pullFlux (slc Φ t) (P ∘ slc Φ t))
        + boxFlux a b (fun i ξ => m (t, slc Φ t ξ) * pullFlux (slc Φ t) (vel Φ t) i ξ)) t := by
  refine (transport hΦ hm a b hab t).congr_deriv ?_
  have s2 : ContDiff ℝ 2 (slc Φ t) := contDiff_slc hΦ t
  have g := contDiff_gradx hρ t
  have c0 : Continuous (fun ξ => jac (slc Φ t) ξ * S (slc Φ t ξ)) := continuous_weighted s2 hS
  have c1 : Continuous (fun ξ => (1 / 4) * (jac (slc Φ t) ξ * divg (gradx ρ t) (slc Φ t ξ))) :=
    continuous_const.mul (continuous_weighted s2 (continuous_divg g))
  have c2 : Continuous (fun ξ => jac (slc Φ t) ξ * divg P (slc Φ t ξ)) :=
    continuous_weighted s2 (continuous_divg hP)
  have c01 : Continuous (fun ξ => jac (slc Φ t) ξ * S (slc Φ t ξ)
      - (1 / 4) * (jac (slc Φ t) ξ * divg (gradx ρ t) (slc Φ t ξ))) := c0.sub c1
  have e : ∫ ξ in Icc a b, jac (slc Φ t) ξ * dt m (t, slc Φ t ξ)
      = (∫ ξ in Icc a b, jac (slc Φ t) ξ * S (slc Φ t ξ))
        - (1 / 4) * (∫ ξ in Icc a b, jac (slc Φ t) ξ * divg (gradx ρ t) (slc Φ t ξ))
        + ∫ ξ in Icc a b, jac (slc Φ t) ξ * divg P (slc Φ t ξ) := by
    rw [← integral_const_mul, ← integral_sub c0.integrableOn_Icc c1.integrableOn_Icc,
      ← integral_add c01.integrableOn_Icc c2.integrableOn_Icc]
    refine setIntegral_congr_fun measurableSet_Icc fun ξ hξ => ?_
    have h : dt m (t, slc Φ t ξ) = S (slc Φ t ξ) - (1 / 4) * lapx ρ (t, slc Φ t ξ) + divg P (slc Φ t ξ) :=
      hloc ξ hξ
    simp only [h, divg_gradx hρ]
    ring
  rw [e, image_gauss_pulled s2 g a b hab, image_gauss_pulled s2 hP a b hab]

end AimProofs.OpenAtom
