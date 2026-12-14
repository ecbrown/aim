/- Copyright (C) 2026 Eric Brown -/
/-
Local 3D punctured-Maxwell and exchange-correlation cumulant Atomic Energy closure (D1, E7, F4, S3).

Formalizes E7 atomic energy `E(Omega) = G(Omega) + V(Omega)` over any finite family of disjoint S3 AIM basins
whose volume integrals sum to the total space integral and whose interatomic surface fluxes cancel pairwise,
yielding exact total energy additivity `∑ i, E_atom i = G_total + V_total` without pairwise `1/2` splits.
Also proves the pointwise and curved Gauss-Green (F4) electrostatic energy identity under D1 (`div E = 4π(ρ_nuc - J0)`).
-/
import Mathlib.Analysis.Real.Pi.Bounds
import AimProofs.AimCurvedGauss

open scoped InnerProductSpace Gradient

namespace AimProofs.Aim

section EnergyPartition

variable {I E : Type*} [Fintype I] [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

/-- A finite family of S3 AIM basins with F4 Gauss-Green functionals, space additivity, and pairwise
cancelling interatomic boundary fluxes. -/
structure AimBasinFamily (I E : Type*) [Fintype I]
    [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] where
  /-- Curved F4 Gauss domain for each atomic basin. -/
  basin : I → CurvedGaussDomain E
  /-- Total space integral functional. -/
  totalInt : (E → ℝ) → ℝ
  /-- S3 partition additivity: basin volume integrals sum to the total space integral. -/
  s3_additivity : ∀ f, (∑ i, (basin i).volInt f) = totalInt f
  /-- Interatomic boundary surface correction term per basin. -/
  interatomicFlux : I → ℝ
  /-- Pairwise cancellation of interatomic surface fluxes across shared AIM surfaces. -/
  flux_cancel : (∑ i, interatomicFlux i) = 0

/-- Atomic kinetic energy `G(Ω_i)` of basin `i` from local kinetic energy density `g_loc`. -/
def atomicKineticG (F : AimBasinFamily I E) (g_loc : E → ℝ) (i : I) : ℝ :=
  (F.basin i).volInt g_loc

/-- E7 atomic potential energy `V(Ω_i)` of basin `i`, combining local 3D field/cumulant energy density
`v_loc` and the interatomic surface flux term. -/
def atomicPotentialV (F : AimBasinFamily I E) (v_loc : E → ℝ) (i : I) : ℝ :=
  (F.basin i).volInt v_loc + F.interatomicFlux i

/-- E7 atomic total energy `E(Ω_i) = G(Ω_i) + V(Ω_i)` without pairwise `1/2` splits. -/
def atomicEnergyE (F : AimBasinFamily I E) (g_loc v_loc : E → ℝ) (i : I) : ℝ :=
  atomicKineticG F g_loc i + atomicPotentialV F v_loc i

/-- Kinetic energy additivity across S3 basins. -/
theorem kinetic_additivity_s3 (F : AimBasinFamily I E) (g_loc : E → ℝ) :
    (∑ i, atomicKineticG F g_loc i) = F.totalInt g_loc :=
  F.s3_additivity g_loc

/-- Potential energy additivity across S3 basins under cancelling interatomic fluxes. -/
theorem potential_additivity_e7 (F : AimBasinFamily I E) (v_loc : E → ℝ) :
    (∑ i, atomicPotentialV F v_loc i) = F.totalInt v_loc := by
  unfold atomicPotentialV
  rw [Finset.sum_add_distrib, F.s3_additivity v_loc, F.flux_cancel, add_zero]

/-- **E7 Atomic Energy Closure**: summing `E_atom i = G_atom i + V_atom i` over any finite S3 AIM
basin partition gives `G_total + V_total` with zero pairwise `1/2` splitting. -/
theorem energy_additivity_e7 (F : AimBasinFamily I E) (g_loc v_loc : E → ℝ) :
    (∑ i, atomicEnergyE F g_loc v_loc i) = F.totalInt g_loc + F.totalInt v_loc := by
  unfold atomicEnergyE
  rw [Finset.sum_add_distrib, kinetic_additivity_s3, potential_additivity_e7]

end EnergyPartition

section Electrostatic

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

/-- Classical electrostatic field energy density `(1 / (8π)) ‖E‖²`. -/
noncomputable def electrostaticFieldDensity (Efield : E → E) (x : E) : ℝ :=
  (1 / (8 * Real.pi)) * ‖Efield x‖ ^ 2

/-- Divergence product rule `div(φ E) = ∇φ · E + φ div E` for differentiable scalar `φ` and vector `E`. -/
theorem vecDiv_smul (φ : E → ℝ) (Efield : E → E) (x : E)
    (hφ : DifferentiableAt ℝ φ x) (hE : DifferentiableAt ℝ Efield x) :
    vecDiv (fun y => φ y • Efield y) x = inner ℝ (∇ φ x) (Efield x) + φ x * vecDiv Efield x := by
  let hb := stdOrthonormalBasis ℝ E
  unfold vecDiv
  have hprod : HasFDerivAt (fun y => φ y • Efield y)
      (φ x • fderiv ℝ Efield x + (fderiv ℝ φ x).smulRight (Efield x)) x :=
    hφ.hasFDerivAt.smul hE.hasFDerivAt
  have hfd : fderiv ℝ (fun y => φ y • Efield y) x
      = φ x • fderiv ℝ Efield x + (fderiv ℝ φ x).smulRight (Efield x) := hprod.fderiv
  have hsum : ∀ i, inner ℝ (fderiv ℝ (fun y => φ y • Efield y) x (hb i)) (hb i)
      = inner ℝ (hb i) (Efield x) * fderiv ℝ φ x (hb i) + φ x * inner ℝ (fderiv ℝ Efield x (hb i)) (hb i) := by
    intro i
    rw [hfd]
    simp only [FunLike.coe_add, FunLike.coe_smul, Pi.add_apply, Pi.smul_apply,
      ContinuousLinearMap.smulRight_apply, inner_add_left, inner_smul_left, real_inner_comm (Efield x) (hb i),
      starRingEnd_apply, star_trivial]
    ring
  rw [Finset.sum_congr rfl fun i _ => hsum i, Finset.sum_add_distrib, ← Finset.mul_sum]
  congr 1
  have hrec : ∑ i, inner ℝ (hb i) (Efield x) * fderiv ℝ φ x (hb i)
      = ∑ i, inner ℝ (∇ φ x) (hb i) * inner ℝ (hb i) (Efield x) := by
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [inner_gradient_left, mul_comm]
  rw [hrec]
  exact OrthonormalBasis.sum_inner_mul_inner hb (∇ φ x) (Efield x)

/-- **Pointwise D1 electrostatic identity**: when `E = -∇φ` and `div E = 4π(ρ_nuc - J0)`,
`(1/(8π)) ‖E‖² + (1/(8π)) div(φ E) = (1/2) (ρ_nuc - J0) φ`. -/
theorem electrostatic_pointwise_identity (φ ρ_nuc J0 : E → ℝ) (Efield : E → E) (x : E)
    (hφ : DifferentiableAt ℝ φ x) (hE : DifferentiableAt ℝ Efield x)
    (hpot : Efield x = -(∇ φ x))
    (hD1 : vecDiv Efield x = 4 * Real.pi * (ρ_nuc x - J0 x)) :
    electrostaticFieldDensity Efield x + (1 / (8 * Real.pi)) * vecDiv (fun y => φ y • Efield y) x
      = (1 / 2) * (ρ_nuc x - J0 x) * φ x := by
  rw [vecDiv_smul φ Efield x hφ hE, hD1]
  have hnorm : inner ℝ (∇ φ x) (Efield x) = -‖Efield x‖ ^ 2 := by
    have h1 : ∇ φ x = -(Efield x) := by rw [hpot, neg_neg]
    rw [h1, inner_neg_left, real_inner_self_eq_norm_sq]
  rw [hnorm]
  unfold electrostaticFieldDensity
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  field_simp
  ring

/-- **Local F4 Gauss-Green electrostatic energy identity**: on any curved Gauss domain `Ω` where `E = -∇φ` and
`div E = 4π(ρ_nuc - J0)`, `volInt ((1/8π) |E|²) + (1/8π) surfFlux (φ E) = volInt ((1/2)(ρ_nuc - J0) φ)`. -/
theorem electrostatic_gauss_green (Ω : CurvedGaussDomain E) (φ ρ_nuc J0 : E → ℝ) (Efield : E → E)
    (hφ : ContDiff ℝ 1 φ) (hE : ContDiff ℝ 1 Efield)
    (hpot : ∀ x, Efield x = -(∇ φ x))
    (hD1 : ∀ x, vecDiv Efield x = 4 * Real.pi * (ρ_nuc x - J0 x)) :
    Ω.volInt (electrostaticFieldDensity Efield) + (1 / (8 * Real.pi)) * Ω.surfFlux (fun y => φ y • Efield y)
      = Ω.volInt (fun x => (1 / 2) * (ρ_nuc x - J0 x) * φ x) := by
  have hsmul : ContDiff ℝ 1 (fun y => φ y • Efield y) := hφ.smul hE
  have hdiv : Ω.volInt (vecDiv (fun y => φ y • Efield y)) = Ω.surfFlux (fun y => φ y • Efield y) :=
    Ω.gauss_div (fun y => φ y • Efield y) hsmul
  have hpt : ∀ x, electrostaticFieldDensity Efield x + (1 / (8 * Real.pi)) * vecDiv (fun y => φ y • Efield y) x
      = (1 / 2) * (ρ_nuc x - J0 x) * φ x := fun x =>
    electrostatic_pointwise_identity φ ρ_nuc J0 Efield x
      (hφ.differentiable one_ne_zero x) (hE.differentiable one_ne_zero x) (hpot x) (hD1 x)
  rw [← hdiv, ← Ω.volInt_smul (1 / (8 * Real.pi)), ← Ω.volInt_add]
  exact volInt_congr Ω hpt

/-- Global S3 electrostatic energy closure across a basin partition. -/
theorem electrostatic_energy_partition {I : Type*} [Fintype I] (F : AimBasinFamily I E)
    (φ ρ_nuc J0 : E → ℝ) (Efield : E → E)
    (hφ : ContDiff ℝ 1 φ) (hE : ContDiff ℝ 1 Efield)
    (hpot : ∀ x, Efield x = -(∇ φ x))
    (hD1 : ∀ x, vecDiv Efield x = 4 * Real.pi * (ρ_nuc x - J0 x)) :
    (∑ i, (F.basin i).volInt (electrostaticFieldDensity Efield))
      + (1 / (8 * Real.pi)) * ∑ i, (F.basin i).surfFlux (fun y => φ y • Efield y)
      = F.totalInt (fun x => (1 / 2) * (ρ_nuc x - J0 x) * φ x) := by
  have heach : ∀ i, (F.basin i).volInt (electrostaticFieldDensity Efield)
      + (1 / (8 * Real.pi)) * (F.basin i).surfFlux (fun y => φ y • Efield y)
      = (F.basin i).volInt (fun x => (1 / 2) * (ρ_nuc x - J0 x) * φ x) := fun i =>
    electrostatic_gauss_green (F.basin i) φ ρ_nuc J0 Efield hφ hE hpot hD1
  calc
    (∑ i, (F.basin i).volInt (electrostaticFieldDensity Efield))
        + (1 / (8 * Real.pi)) * ∑ i, (F.basin i).surfFlux (fun y => φ y • Efield y)
      = ∑ i, ((F.basin i).volInt (electrostaticFieldDensity Efield)
          + (1 / (8 * Real.pi)) * (F.basin i).surfFlux (fun y => φ y • Efield y)) := by
          rw [Finset.sum_add_distrib, Finset.mul_sum]
    _ = ∑ i, (F.basin i).volInt (fun x => (1 / 2) * (ρ_nuc x - J0 x) * φ x) :=
          Finset.sum_congr rfl fun i _ => heach i
    _ = F.totalInt (fun x => (1 / 2) * (ρ_nuc x - J0 x) * φ x) := F.s3_additivity _

end Electrostatic

end AimProofs.Aim
