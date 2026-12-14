/- Copyright (C) 2026 Eric Brown -/
/-
Abel-Liouville log-Jacobian flow identity along steepest descent V = -∇ρ (F1, F5).

Proves:
1. For any positive `C¹` Jacobian determinant curve `J(τ) > 0` obeying Liouville's ODE
   `dJ/dτ = J(τ) * div V (x τ)`, `d(ln J)/dτ = div V (x τ)`.
2. Specializing to steepest descent `V = -∇ρ`, `div (-∇ρ) = -Δ ρ`, so `d(ln J)/dτ = -∇²ρ (x τ)`,
   contrasting with constant `J ≡ 1` (`d(ln 1)/dτ = 0`) for Eulerian space integration.
3. Explicit flow-map derivation using `OpenAtomBoxImage.jac` and `OpenAtomTransport.dt_jointJac`:
   for any `C²` flow map `Φ(τ, ξ)` solving `∂_τ Φ = V(Φ)` with `V` `C¹`,
   `d/dτ jac (slc Φ τ) ξ = divg V (Φ (τ, ξ)) * jac (slc Φ τ) ξ` and
   `d/dτ ln (jac (slc Φ τ) ξ) = divg V (Φ (τ, ξ))` wherever `jac (slc Φ τ) ξ > 0`.
-/
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import AimProofs.AimCurvedGauss
import AimProofs.OpenAtomTransport

open scoped InnerProductSpace Gradient Laplacian

namespace AimProofs.Aim

section AbstractLiouville

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

/-- **Abel-Liouville log-Jacobian derivative**: if `dJ/dτ = J(τ) * d` and `0 < J(τ)`, then
`HasDerivAt (fun τ => Real.log (J τ)) d τ`. -/
theorem log_jacobian_hasDerivAt {J : ℝ → ℝ} {τ d : ℝ}
    (hJ : HasDerivAt J (J τ * d) τ) (hpos : 0 < J τ) :
    HasDerivAt (fun s => Real.log (J s)) d τ := by
  have hne : J τ ≠ 0 := ne_of_gt hpos
  have hlog := hJ.log hne
  have hsimp : (J τ * d) / J τ = d := by field_simp [hne]
  rwa [hsimp] at hlog

/-- Divergence of steepest descent `-∇ρ` equals `-Δ ρ` for `C²` scalar field `ρ`. -/
theorem steepest_descent_div_grad {ρ : E → ℝ} (hρ : ContDiff ℝ 2 ρ) (x : E) :
    vecDiv (fun y => -(∇ ρ y)) x = -Δ ρ x := by
  have hgrad : DifferentiableAt ℝ (∇ ρ) x :=
    (contDiff_gradient_of_two hρ).differentiable one_ne_zero x
  have hneg : fderiv ℝ (fun y => -(∇ ρ y)) x = -(fderiv ℝ (∇ ρ) x) := fderiv_fun_neg
  unfold vecDiv
  have hsum : ∀ i, inner ℝ (fderiv ℝ (fun y => -(∇ ρ y)) x (stdOrthonormalBasis ℝ E i))
      (stdOrthonormalBasis ℝ E i)
      = -inner ℝ (fderiv ℝ (∇ ρ) x (stdOrthonormalBasis ℝ E i)) (stdOrthonormalBasis ℝ E i) := by
    intro i
    rw [hneg]
    simp [inner_neg_left]
  rw [Finset.sum_congr rfl fun i _ => hsum i, Finset.sum_neg_distrib]
  exact congrArg Neg.neg (vecDiv_grad_eq_laplacian hρ x)

/-- **Steepest-descent Liouville log-Jacobian theorem**: along steepest descent `V = -∇ρ` with
`dJ/dτ = J * div V` and `J(τ) > 0`, `d(ln J)/dτ = -Δ ρ (x τ)`. -/
theorem liouville_steepest_descent_log_jac {ρ : E → ℝ} (hρ : ContDiff ℝ 2 ρ)
    {x : ℝ → E} {J : ℝ → ℝ} {τ : ℝ}
    (hode : HasDerivAt J (J τ * vecDiv (fun y => -(∇ ρ y)) (x τ)) τ)
    (hpos : 0 < J τ) :
    HasDerivAt (fun s => Real.log (J s)) (-Δ ρ (x τ)) τ := by
  rw [steepest_descent_div_grad hρ (x τ)] at hode
  exact log_jacobian_hasDerivAt hode hpos

/-- **Eulerian contrast**: for constant unit Jacobian `J_eul ≡ 1`, `d(ln J_eul)/dτ = 0`. -/
theorem eulerian_constant_jac_log_deriv (τ : ℝ) :
    HasDerivAt (fun _ : ℝ => Real.log (1 : ℝ)) 0 τ :=
  hasDerivAt_const τ (Real.log (1 : ℝ))

end AbstractLiouville

section FlowMapLiouville

open AimProofs.OpenAtom
open AimProofs.Open (dt)

variable {n : ℕ}

/-- **Explicit flow-map Jacobi-Liouville theorem**: for a `C²` flow map `Φ : ℝ × Vec n → Vec n`
satisfying the flow ODE `vel Φ τ = V ∘ slc Φ τ` with `V` differentiable,
`d/dτ jac (slc Φ τ) ξ = divg V (Φ (τ, ξ)) * jac (slc Φ τ) ξ`. -/
theorem flow_jac_hasDerivAt_liouville {Φ : ℝ × Vec n → Vec n} {V : Vec n → Vec n}
    (hΦ : ContDiff ℝ 2 Φ) (hV : Differentiable ℝ V)
    (hflow : ∀ s y, vel Φ s y = V (slc Φ s y)) (τ : ℝ) (ξ : Vec n) :
    HasDerivAt (fun s => jac (slc Φ s) ξ) (divg V (Φ (τ, ξ)) * jac (slc Φ τ) ξ) τ := by
  have hd_joint : DifferentiableAt ℝ (fun p : ℝ × Vec n => jac (slc Φ p.1) p.2) (τ, ξ) :=
    (contDiff_jointJac hΦ).differentiable one_ne_zero (τ, ξ)
  have hcomp : HasDerivAt (fun s => jac (slc Φ s) ξ)
      (dt (fun p => jac (slc Φ p.1) p.2) (τ, ξ)) τ := by
    have hp : HasFDerivAt (fun s : ℝ => (s, ξ)) ((ContinuousLinearMap.id ℝ ℝ).prod 0) τ :=
      (hasFDerivAt_id τ).prodMk (hasFDerivAt_const ξ τ)
    have hc := hd_joint.hasFDerivAt.comp τ hp
    have heq : (fderiv ℝ (fun p : ℝ × Vec n => jac (slc Φ p.1) p.2) (τ, ξ)).comp
        ((ContinuousLinearMap.id ℝ ℝ).prod 0)
        = ContinuousLinearMap.toSpanSingleton ℝ (dt (fun p => jac (slc Φ p.1) p.2) (τ, ξ)) := by
      apply ContinuousLinearMap.ext_ring
      simp [dt]
    rw [heq] at hc
    have hd : HasDerivAt (fun s => jac (slc Φ s) ξ)
        (ContinuousLinearMap.toSpanSingleton ℝ (dt (fun p => jac (slc Φ p.1) p.2) (τ, ξ)) 1) τ :=
      hc.hasDerivAt
    simpa only [ContinuousLinearMap.toSpanSingleton_apply, one_smul] using hd
  have hvel : ∀ i, fderiv ℝ (vel Φ τ) ξ (Pi.single i 1)
      = (fderiv ℝ V (Φ (τ, ξ))) (cols (slc Φ τ) ξ i) := by
    intro i
    have hfun : vel Φ τ = V ∘ slc Φ τ := funext (hflow τ)
    have hcomp_fd : HasFDerivAt (V ∘ slc Φ τ)
        ((fderiv ℝ V (slc Φ τ ξ)).comp (fderiv ℝ (slc Φ τ) ξ)) ξ :=
      (hV (slc Φ τ ξ)).hasFDerivAt.comp ξ
        (((contDiff_slc hΦ τ).differentiable two_ne_zero ξ).hasFDerivAt)
    rw [hfun, hcomp_fd.fderiv]
    rfl
  rw [dt_jointJac hΦ τ ξ] at hcomp
  simp_rw [hvel] at hcomp
  rw [sum_detCols_update_clm (cols (slc Φ τ) ξ) (fderiv ℝ V (Φ (τ, ξ)))] at hcomp
  exact hcomp

/-- **Flow-map log-Jacobian theorem**: when `jac (slc Φ τ) ξ > 0`,
`d/dτ ln (jac (slc Φ τ) ξ) = divg V (Φ (τ, ξ))`. -/
theorem flow_log_jac_hasDerivAt {Φ : ℝ × Vec n → Vec n} {V : Vec n → Vec n}
    (hΦ : ContDiff ℝ 2 Φ) (hV : Differentiable ℝ V)
    (hflow : ∀ s y, vel Φ s y = V (slc Φ s y))
    (τ : ℝ) (ξ : Vec n) (hpos : 0 < jac (slc Φ τ) ξ) :
    HasDerivAt (fun s => Real.log (jac (slc Φ s) ξ)) (divg V (Φ (τ, ξ))) τ := by
  have hode := flow_jac_hasDerivAt_liouville hΦ hV hflow τ ξ
  rw [mul_comm] at hode
  exact log_jacobian_hasDerivAt hode hpos

/-- **Flow-map steepest-descent identity**: for `V(x) = -∇ρ(x)` in Cartesian coordinates (`-pd k ρ`),
`d/dτ ln (jac (slc Φ τ) ξ) = -lap ρ (Φ (τ, ξ))`. -/
theorem flow_log_jac_steepest_descent {Φ : ℝ × Vec n → Vec n} {ρ : Vec n → ℝ}
    (hΦ : ContDiff ℝ 2 Φ) (hρ : ContDiff ℝ 2 ρ)
    (hflow : ∀ s y k, vel Φ s y k = -AimProofs.Core.pd k ρ (slc Φ s y))
    (τ : ℝ) (ξ : Vec n) (hpos : 0 < jac (slc Φ τ) ξ) :
    HasDerivAt (fun s => Real.log (jac (slc Φ s) ξ)) (-AimProofs.lap ρ (Φ (τ, ξ))) τ := by
  let V : Vec n → Vec n := fun x k => -AimProofs.Core.pd k ρ x
  have hV_C1 : ContDiff ℝ 1 V := contDiff_pi.2 fun k =>
    (AimProofs.Core.contDiff_pd (m := 1) hρ (by norm_num) k).neg
  have hflow' : ∀ s y, vel Φ s y = V (slc Φ s y) := fun s y => funext (hflow s y)
  have h := flow_log_jac_hasDerivAt hΦ (hV_C1.differentiable one_ne_zero) hflow' τ ξ hpos
  have hdiv : divg V (Φ (τ, ξ)) = -AimProofs.lap ρ (Φ (τ, ξ)) := by
    unfold divg AimProofs.lap
    have hcomp : ∀ k, fderiv ℝ V (Φ (τ, ξ)) (Pi.single k 1) k
        = -fderiv ℝ (fun x => fderiv ℝ ρ x (Pi.single k 1)) (Φ (τ, ξ)) (Pi.single k 1) := by
      intro k
      have hproj : (fun x => V x k) = fun x => -fderiv ℝ ρ x (Pi.single k 1) := rfl
      have hL : HasFDerivAt (fun v : Vec n => v k)
          (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin (n + 1) => ℝ) k) (V (Φ (τ, ξ))) :=
        (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin (n + 1) => ℝ) k).hasFDerivAt
      have hc := hL.comp (Φ (τ, ξ)) ((hV_C1.differentiable one_ne_zero (Φ (τ, ξ))).hasFDerivAt)
      have hfd1 : fderiv ℝ (fun x => V x k) (Φ (τ, ξ)) (Pi.single k 1)
          = fderiv ℝ V (Φ (τ, ξ)) (Pi.single k 1) k := by
        change fderiv ℝ ((fun v : Vec n => v k) ∘ V) (Φ (τ, ξ)) (Pi.single k 1) = _
        rw [hc.fderiv]
        rfl
      have hdk : DifferentiableAt ℝ (fun x => fderiv ℝ ρ x (Pi.single k 1)) (Φ (τ, ξ)) :=
        ((AimProofs.Core.contDiff_pd (m := 1) hρ (by norm_num) k).differentiable one_ne_zero _)
      rw [← hfd1, hproj, fderiv_fun_neg]
      rfl
    rw [Finset.sum_congr rfl fun k _ => hcomp k, Finset.sum_neg_distrib]
    rfl
  rwa [hdiv] at h

end FlowMapLiouville

end AimProofs.Aim
