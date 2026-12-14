/- Copyright (C) 2026 Eric Brown -/
/-
Curved-boundary Gauss-Green closure on regions bounded by the AIM surface (E1, F1, F4).

Parameterizes a region's volume integral functional `volInt` and outward boundary flux functional `surfFlux`
obeying linearity and the F4 Gauss divergence identity `volInt (div V) = surfFlux V`, together with the E1 AIM
surface condition `∇ρ · n = 0` on the boundary. Combines F4 and E1 with `KineticIdentity` and
`CoreComplexKinetic` to prove `volInt (Δ ρ) = 0`, `volInt K = volInt G`, and `volInt (G - K) = 0`.
-/
import Mathlib.Analysis.InnerProductSpace.Laplacian
import Mathlib.Analysis.Calculus.Gradient.Basic
import AimProofs.KineticIdentity
import AimProofs.CoreComplexKinetic

open scoped InnerProductSpace Laplacian Gradient
open AimProofs

namespace AimProofs.Aim

section InnerProduct

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

/-- Coordinate-free divergence of a vector field `V : E → E` at `x`, via the standard orthonormal basis. -/
noncomputable def vecDiv (V : E → E) (x : E) : ℝ :=
  ∑ i, inner ℝ (fderiv ℝ V x (stdOrthonormalBasis ℝ E i)) (stdOrthonormalBasis ℝ E i)

/-- Hypothesis structure for a curved F4 Gauss-Green region in a finite-dimensional real inner product space. -/
structure CurvedGaussDomain (E : Type*) [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E] where
  /-- Boundary set of the region. -/
  bdry : Set E
  /-- Outward unit normal field on the boundary. -/
  normal : E → E
  /-- Volume integral functional over the region. -/
  volInt : (E → ℝ) → ℝ
  /-- Outward boundary flux functional over `bdry`. -/
  surfFlux : (E → E) → ℝ
  /-- Additivity of the volume integral. -/
  volInt_add : ∀ f g, volInt (fun x => f x + g x) = volInt f + volInt g
  /-- Homogeneity of the volume integral. -/
  volInt_smul : ∀ (c : ℝ) f, volInt (fun x => c * f x) = c * volInt f
  /-- Pointwise vanishing normal component on `bdry` implies zero outward boundary flux. -/
  surfFlux_eq_zero_of_normal : ∀ V, (∀ x ∈ bdry, inner ℝ (V x) (normal x) = 0) → surfFlux V = 0
  /-- F4 Gauss-Green divergence theorem on the curved region. -/
  gauss_div : ∀ V, ContDiff ℝ 1 V → volInt (vecDiv V) = surfFlux V

/-- E1: the AIM surface condition `∇ρ · n = 0` pointwise on the boundary of `Ω`. -/
def AimSurface (Ω : CurvedGaussDomain E) (ρ : E → ℝ) : Prop :=
  ∀ x ∈ Ω.bdry, inner ℝ (∇ ρ x) (Ω.normal x) = 0

theorem volInt_zero (Ω : CurvedGaussDomain E) : Ω.volInt (fun _ => 0) = 0 := by
  have h := Ω.volInt_smul 0 (fun _ => 0)
  simpa using h

theorem volInt_sub (Ω : CurvedGaussDomain E) (f g : E → ℝ) :
    Ω.volInt (fun x => f x - g x) = Ω.volInt f - Ω.volInt g := by
  have h1 : (fun x => f x - g x) = fun x => f x + (-1 : ℝ) * g x := by
    funext x
    ring
  rw [h1, Ω.volInt_add, Ω.volInt_smul]
  ring

theorem volInt_congr (Ω : CurvedGaussDomain E) {f g : E → ℝ} (h : ∀ x, f x = g x) :
    Ω.volInt f = Ω.volInt g := by
  have : f = g := funext h
  rw [this]

/-- A C² scalar field has C¹ gradient. -/
theorem contDiff_gradient_of_two {ρ : E → ℝ} (hρ : ContDiff ℝ 2 ρ) : ContDiff ℝ 1 (∇ ρ) := by
  have hf : ContDiff ℝ 1 (fderiv ℝ ρ) := hρ.fderiv_right (m := 1) (by norm_num)
  exact ((InnerProductSpace.toDual ℝ E).symm.toLinearIsometry.toContinuousLinearMap).contDiff.comp hf

/-- For a twice continuously differentiable scalar field `ρ`, `vecDiv (∇ ρ) = Δ ρ`. -/
theorem vecDiv_grad_eq_laplacian {ρ : E → ℝ} (hρ : ContDiff ℝ 2 ρ) (x : E) :
    vecDiv (∇ ρ) x = Δ ρ x := by
  let hb := stdOrthonormalBasis ℝ E
  rw [InnerProductSpace.laplacian_eq_iteratedFDeriv_orthonormalBasis ρ hb]
  unfold vecDiv
  refine Finset.sum_congr rfl fun i _ => ?_
  have hgrad : DifferentiableAt ℝ (∇ ρ) x :=
    (contDiff_gradient_of_two hρ).differentiable one_ne_zero x
  have hpair : (fun y => inner ℝ (∇ ρ y) (hb i)) = fun y => fderiv ℝ ρ y (hb i) := by
    funext y
    rw [inner_gradient_left]
  have hid : fderiv ℝ (fun y => inner ℝ (∇ ρ y) (hb i)) x (hb i)
      = inner ℝ (fderiv ℝ (∇ ρ) x (hb i)) (hb i) := by
    have hL : HasFDerivAt (fun u : E => inner ℝ (hb i) u) (innerSL ℝ (hb i)) (∇ ρ x) :=
      (innerSL ℝ (hb i)).hasFDerivAt
    have hc := hL.comp x hgrad.hasFDerivAt
    have hcom : (fun y => inner ℝ (∇ ρ y) (hb i)) = (fun u : E => inner ℝ (hb i) u) ∘ (∇ ρ) := by
      funext y; exact real_inner_comm _ _
    rw [hcom, hc.fderiv, ContinuousLinearMap.comp_apply, innerSL_apply_apply, real_inner_comm]
  rw [← hid, hpair, iteratedFDeriv_two_apply]
  have hdf : DifferentiableAt ℝ (fderiv ℝ ρ) x :=
    (hρ.fderiv_right (m := 1) (by norm_num)).differentiable one_ne_zero x
  rw [fderiv_clm_apply hdf (differentiableAt_const _)]
  simp [hb]

/-- Net-zero-flux form: if `surfFlux (∇ ρ) = 0`, then `volInt (Δ ρ) = 0`. -/
theorem aim_laplacian_vanishes_of_net_flux (Ω : CurvedGaussDomain E) {ρ : E → ℝ} (hρ : ContDiff ℝ 2 ρ)
    (hnet : Ω.surfFlux (∇ ρ) = 0) : Ω.volInt (Δ ρ) = 0 := by
  have heq : Ω.volInt (vecDiv (∇ ρ)) = Ω.volInt (Δ ρ) :=
    volInt_congr Ω (vecDiv_grad_eq_laplacian hρ)
  rw [← heq, Ω.gauss_div (∇ ρ) (contDiff_gradient_of_two hρ), hnet]

/-- **AIM surface Laplacian theorem**: on any F4 curved Gauss domain bounded by the AIM surface `∇ρ · n = 0` (E1),
the volume integral of `Δ ρ` vanishes. -/
theorem aim_laplacian_vanishes (Ω : CurvedGaussDomain E) {ρ : E → ℝ} (hρ : ContDiff ℝ 2 ρ)
    (haim : AimSurface Ω ρ) : Ω.volInt (Δ ρ) = 0 :=
  aim_laplacian_vanishes_of_net_flux Ω hρ (Ω.surfFlux_eq_zero_of_normal (∇ ρ) haim)

omit [FiniteDimensional ℝ E] in
theorem contDiff_density {ι : Type*} [Fintype ι] (occ : ι → ℝ) (ψ : ι → E → ℝ)
    (hψ : ∀ i, ContDiff ℝ 2 (ψ i)) : ContDiff ℝ 2 (density occ ψ) := by
  unfold density
  exact ContDiff.sum fun i _ => contDiff_const.mul ((hψ i).pow 2)

/-- **AIM kinetic equivalence**: for real orbitals on an F4 curved domain bounded by the AIM surface of `ρ`,
`volInt K = volInt G`. -/
theorem aim_kinetic_K_eq_G {ι : Type*} [Fintype ι] (Ω : CurvedGaussDomain E) (occ : ι → ℝ) (ψ : ι → E → ℝ)
    (hψ : ∀ i, ContDiff ℝ 2 (ψ i)) (haim : AimSurface Ω (density occ ψ)) :
    Ω.volInt (kineticK occ ψ) = Ω.volInt (kineticG occ ψ) := by
  have hdiff : ∀ x, kineticK occ ψ x - kineticG occ ψ x = -(1 / 4) * Δ (density occ ψ) x :=
    fun x => kineticK_sub_kineticG occ ψ x fun i => (hψ i).contDiffAt
  have hsub : Ω.volInt (kineticK occ ψ) - Ω.volInt (kineticG occ ψ) = 0 := by
    rw [← volInt_sub, volInt_congr Ω hdiff, Ω.volInt_smul,
      aim_laplacian_vanishes Ω (contDiff_density occ ψ hψ) haim, mul_zero]
  exact sub_eq_zero.mp hsub

/-- **AIM regional Lagrangian closure**: `volInt (G - K) = 0` on any F4 curved domain bounded by the AIM surface. -/
theorem aim_lagrangian_zero {ι : Type*} [Fintype ι] (Ω : CurvedGaussDomain E) (occ : ι → ℝ) (ψ : ι → E → ℝ)
    (hψ : ∀ i, ContDiff ℝ 2 (ψ i)) (haim : AimSurface Ω (density occ ψ)) :
    Ω.volInt (fun x => kineticG occ ψ x - kineticK occ ψ x) = 0 := by
  rw [volInt_sub, aim_kinetic_K_eq_G Ω occ ψ hψ haim, sub_self]

end InnerProduct

section CoordinateComplex

open AimProofs.Core

variable {n : ℕ}

/-- Divergence of a coordinate vector field `V : Pt n → Pt n`. -/
noncomputable def coordDiv (V : Pt n → Pt n) (x : Pt n) : ℝ :=
  ∑ k, pd k (fun y => V y k) x

/-- Gradient of a scalar field `f : Pt n → ℝ` in Cartesian coordinates. -/
noncomputable def coordGrad (f : Pt n → ℝ) (x : Pt n) : Pt n :=
  fun k => pd k f x

/-- Hypothesis structure for an F4 curved Gauss-Green region in coordinate space `Pt n`. -/
structure CurvedGaussCoord (n : ℕ) where
  /-- Boundary set of the region. -/
  bdry : Set (Pt n)
  /-- Outward unit normal field on the boundary. -/
  normal : Pt n → Pt n
  /-- Volume integral functional. -/
  volInt : (Pt n → ℝ) → ℝ
  /-- Outward boundary flux functional. -/
  surfFlux : (Pt n → Pt n) → ℝ
  /-- Additivity of the volume integral. -/
  volInt_add : ∀ f g, volInt (fun x => f x + g x) = volInt f + volInt g
  /-- Homogeneity of the volume integral. -/
  volInt_smul : ∀ (c : ℝ) f, volInt (fun x => c * f x) = c * volInt f
  /-- Pointwise zero normal flux on `bdry` yields zero surface flux. -/
  surfFlux_eq_zero_of_normal :
    ∀ V, (∀ x ∈ bdry, (∑ k, V x k * normal x k) = 0) → surfFlux V = 0
  /-- F4 Gauss-Green divergence theorem. -/
  gauss_div : ∀ V, ContDiff ℝ 1 V → volInt (coordDiv V) = surfFlux V

/-- E1 AIM surface condition in Cartesian coordinates `Pt n`: `∇ρ · n = 0` on `bdry`. -/
def AimSurfaceCoord (Ω : CurvedGaussCoord n) (ρ : Pt n → ℝ) : Prop :=
  ∀ x ∈ Ω.bdry, (∑ k, coordGrad ρ x k * Ω.normal x k) = 0

theorem coordDiv_grad_eq_lap {ρ : Pt n → ℝ} (x : Pt n) :
    coordDiv (coordGrad ρ) x = lap ρ x := by
  unfold coordDiv coordGrad lap
  refine Finset.sum_congr rfl fun k _ => ?_
  rfl

theorem contDiff_coordGrad {ρ : Pt n → ℝ} (hρ : ContDiff ℝ 2 ρ) : ContDiff ℝ 1 (coordGrad ρ) := by
  refine contDiff_pi.2 fun k => ?_
  exact contDiff_pd (m := 1) hρ (by norm_num) k

/-- Complex-orbital Laplacian vanishes on any F4 region bounded by the AIM surface of `cdensity occ ψ`. -/
theorem aim_complex_lap_vanishes (Ω : CurvedGaussCoord n) {ρ : Pt n → ℝ} (hρ : ContDiff ℝ 2 ρ)
    (haim : AimSurfaceCoord Ω ρ) : Ω.volInt (lap ρ) = 0 := by
  have hc : Ω.volInt (coordDiv (coordGrad ρ)) = Ω.volInt (lap ρ) := by
    have : coordDiv (coordGrad ρ) = lap ρ := funext (coordDiv_grad_eq_lap)
    rw [this]
  rw [← hc, Ω.gauss_div (coordGrad ρ) (contDiff_coordGrad hρ),
    Ω.surfFlux_eq_zero_of_normal (coordGrad ρ) haim]

/-- **Complex-orbital AIM kinetic equivalence** in a real vector potential `A`:
on an F4 curved domain bounded by the AIM surface of `cdensity occ ψ`, `volInt ckineticK = volInt ckineticG`. -/
theorem aim_complex_kinetic_K_eq_G {ι : Type*} [Fintype ι] (Ω : CurvedGaussCoord n) (c : ℝ)
    (A : Fin (n + 1) → Pt n → ℝ) (occ : ι → ℝ) (ψ : ι → Pt n → ℂ)
    (hψ : ∀ a, ContDiff ℝ 2 (ψ a)) (hA : ∀ k, Differentiable ℝ (A k))
    (haim : AimSurfaceCoord Ω (cdensity occ ψ)) :
    Ω.volInt (ckineticK c A occ ψ) = Ω.volInt (ckineticG c A occ ψ) := by
  have hnormSq : ∀ a, ContDiff ℝ 2 (fun y => Complex.normSq (ψ a y)) := by
    intro a
    have hfun : (fun y => Complex.normSq (ψ a y))
        = fun y => (ψ a y).re * (ψ a y).re + (ψ a y).im * (ψ a y).im := by
      funext y; exact Complex.normSq_apply _
    rw [hfun]
    have hr : ContDiff ℝ 2 (fun y => (ψ a y).re) := Complex.reCLM.contDiff.comp (hψ a)
    have hi : ContDiff ℝ 2 (fun y => (ψ a y).im) := Complex.imCLM.contDiff.comp (hψ a)
    exact (hr.mul hr).add (hi.mul hi)
  have hρ : ContDiff ℝ 2 (cdensity occ ψ) := by
    unfold cdensity
    exact ContDiff.sum fun a _ => contDiff_const.mul (hnormSq a)
  have hsub_fn : (fun x => ckineticK c A occ ψ x - ckineticG c A occ ψ x)
      = fun x => -(1 / 4 : ℝ) * lap (cdensity occ ψ) x := by
    funext x
    exact ckineticK_sub_ckineticG c A occ ψ x (fun a => (hψ a).contDiffAt) (fun k => hA k x)
  have hlin : Ω.volInt (ckineticK c A occ ψ) - Ω.volInt (ckineticG c A occ ψ)
      = Ω.volInt (fun x => ckineticK c A occ ψ x - ckineticG c A occ ψ x) := by
    have h1 : (fun x => ckineticK c A occ ψ x - ckineticG c A occ ψ x)
        = fun x => ckineticK c A occ ψ x + (-1 : ℝ) * ckineticG c A occ ψ x := by
      funext x; ring
    rw [h1, Ω.volInt_add, Ω.volInt_smul]
    ring
  have h0 : Ω.volInt (ckineticK c A occ ψ) - Ω.volInt (ckineticG c A occ ψ) = 0 := by
    rw [hlin, hsub_fn, Ω.volInt_smul, aim_complex_lap_vanishes Ω hρ haim, mul_zero]
  exact sub_eq_zero.mp h0

/-- **Complex-orbital AIM regional Lagrangian closure**: `volInt (ckineticG - ckineticK) = 0`. -/
theorem aim_complex_lagrangian_zero {ι : Type*} [Fintype ι] (Ω : CurvedGaussCoord n) (c : ℝ)
    (A : Fin (n + 1) → Pt n → ℝ) (occ : ι → ℝ) (ψ : ι → Pt n → ℂ)
    (hψ : ∀ a, ContDiff ℝ 2 (ψ a)) (hA : ∀ k, Differentiable ℝ (A k))
    (haim : AimSurfaceCoord Ω (cdensity occ ψ)) :
    Ω.volInt (fun x => ckineticG c A occ ψ x - ckineticK c A occ ψ x) = 0 := by
  have h1 : (fun x => ckineticG c A occ ψ x - ckineticK c A occ ψ x)
      = fun x => ckineticG c A occ ψ x + (-1 : ℝ) * ckineticK c A occ ψ x := by
    funext x; ring
  rw [h1, Ω.volInt_add, Ω.volInt_smul, aim_complex_kinetic_K_eq_G Ω c A occ ψ hψ hA haim]
  ring

end CoordinateComplex

end AimProofs.Aim
