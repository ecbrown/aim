/- Copyright (C) 2026 Eric Brown -/
/-
The moving-region probability balance for a three-particle mixed-species joint density in its full
equal-time Cartesian configuration space. `Vec 8` has nine real coordinates. A local witness at the
end keeps the mass-weighted one-body gradient condition distinct from probability current and boundary
sweep data.
-/
import AimProofs.OpenAtomTransport
import AimProofs.ManyBodyConfig

open Set AimProofs.Open
open AimProofs.OpenAtom

namespace AimProofs.JointTransfer

/-- The equal-time Cartesian configuration of three particles in three dimensions. -/
abbrev Config9 := Vec 8

/-- The tagged one-particle normal used to define a local mass-weighted zero-flux surface. -/
def oneParticleNormal : Fin 3 → ℝ := Pi.single 0 1

/-- A positive local proxy for a mass-weighted one-particle field, with a stationary plane at `r₀ = 0`.
It is not constructed from species marginals and is not a computed MC-AIM state. -/
def massFieldExample (r : Fin 3 → ℝ) : ℝ := 1 + (r 0) ^ 2

/-- A unit joint density on a unit configuration-space cell. -/
def jointDensityExample : ℝ × Config9 → ℝ := fun _ => 1

/-- A constant, divergence-free joint probability current in the first particle coordinate. -/
def jointCurrentExample (i : Fin 9) (_p : ℝ × Config9) : ℝ := if i = 0 then 2 else 0

/-- A local normal velocity for a boundary swept in the first configuration coordinate. -/
def boundaryNormalSpeedExample : ℝ := 1

/-- The field has zero normal derivative on the plane `r₀ = 0`. -/
theorem massFieldExample_zero_conormal (r : Fin 3 → ℝ) (hr : r 0 = 0) :
    AimProofs.ManyBody.D oneParticleNormal massFieldExample r = 0 := by
  have hcoord : HasFDerivAt (fun x : Fin 3 → ℝ => x 0)
      ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) 0)) r := by
    exact (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) 0).hasFDerivAt
  have hmul : HasFDerivAt (fun x : Fin 3 → ℝ => x 0 * x 0)
      (r 0 • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) 0
        + r 0 • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) 0) r := by
    exact hcoord.mul hcoord
  have hgamma : HasFDerivAt (fun x : Fin 3 → ℝ => 1 + (x 0) ^ 2)
      ((0 : (Fin 3 → ℝ) →L[ℝ] ℝ) + (r 0 • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) 0
        + r 0 • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) 0)) r := by
    have hc : HasFDerivAt (fun _ : Fin 3 → ℝ => (1 : ℝ))
        (0 : (Fin 3 → ℝ) →L[ℝ] ℝ) r := hasFDerivAt_const (1 : ℝ) r
    have hp : HasFDerivAt (fun x : Fin 3 → ℝ => x 0 * x 0)
        (r 0 • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) 0
          + r 0 • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) 0) r := hmul
    have heq : (fun x : Fin 3 → ℝ => 1 + (x 0) ^ 2) =
        (fun _ : Fin 3 → ℝ => (1 : ℝ)) + (fun x => x 0 * x 0) := by
      funext x
      simp [pow_two]
    rw [heq]
    exact hc.add hp
  unfold AimProofs.ManyBody.D
  change fderiv ℝ (fun x : Fin 3 → ℝ => 1 + (x 0) ^ 2) r oneParticleNormal = 0
  rw [hgamma.fderiv]
  simp [oneParticleNormal, hr]

/-- On the unit cell, the example density is a positive probability density at unit time slice; its
current has nonzero normal component. The `ρ v` term is the boundary time-sweep contribution. -/
theorem joint_transport_and_sweep_example (p : ℝ × Config9) :
    jointDensityExample p = 1 ∧
      jointCurrentExample 0 p = 2 ∧
      jointDensityExample p * boundaryNormalSpeedExample = 1 ∧
      jointDensityExample p * boundaryNormalSpeedExample - jointCurrentExample 0 p = -1 := by
  simp [jointDensityExample, jointCurrentExample, boundaryNormalSpeedExample]
  norm_num

/-- The local current obeys the configuration-space continuity equation. This witness is a local
uniform-cell model; it is not a claimed molecular wavefunction. -/
theorem jointContinuityExample (p : ℝ × Config9) :
    dt jointDensityExample p + ∑ i : Fin 9, dx i (jointCurrentExample i) p = 0 := by
  change fderiv ℝ (fun _ : ℝ × Config9 => (1 : ℝ)) p (1, 0) +
    ∑ i : Fin 9, fderiv ℝ (fun _ : ℝ × Config9 => if i = 0 then (2 : ℝ) else 0) p
      (0, Pi.single i 1) = 0
  simp only [fderiv_const_apply, zero_apply, Finset.sum_const_zero, zero_add]

/-- **Three-particle moving-region balance.** Specialization of the graph/cap/side/sweep Reynolds
balance to `Fin 9`, the full equal-time Cartesian configuration of three spatial particles. The
flux is the relative pulled-back flux `ρ v_boundary - j`; it includes each cap and side face. -/
theorem balance_mixed_three_particle
    {Φ : ℝ × Config9 → Config9} {ρ : ℝ × Config9 → ℝ}
    {j : Fin 9 → ℝ × Config9 → ℝ}
    (hΦ : ContDiff ℝ 2 Φ) (hρ : ContDiff ℝ 1 ρ) (hj : ∀ k, ContDiff ℝ 1 (j k))
    (a b : Config9) (hab : a ≤ b) (t : ℝ)
    (hcont : ∀ ξ ∈ Icc a b, dt ρ (t, Φ (t, ξ)) +
      ∑ k : Fin 9, dx k (j k) (t, Φ (t, ξ)) = 0) :
    HasDerivAt (content Φ ρ a b)
      (boxFlux a b (fun i ξ =>
        ρ (t, slc Φ t ξ) * pullFlux (slc Φ t) (vel Φ t) i ξ
          - pullFlux (slc Φ t) (curAt j t ∘ slc Φ t) i ξ)) t := by
  exact balance_moving_image hΦ hρ hj a b hab t hcont

end AimProofs.JointTransfer
