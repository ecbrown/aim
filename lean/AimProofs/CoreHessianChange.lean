/- Copyright (C) 2026 Eric Brown -/
/-
The Hessian at a critical point under a smooth change of coordinates, and the invariance of the type
(rank, numbers of positive and negative eigenvalues) of the critical point.

Register entries (`POSTULATES.md`): F1 (both maps twice continuously differentiable at the point), F6 is not
assumed: the statement holds for degenerate critical points too.
-/
import Mathlib.Analysis.Calculus.FDeriv.Symmetric
import AimProofs.Inertia
import AimProofs.CoreCalculus

open Filter Matrix
open scoped Topology

namespace AimProofs.Core

variable {E F : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [NormedAddCommGroup F] [NormedSpace ℝ F]

/-- **Chain rule for the second derivative at a critical point**: the term with the second derivative of the
change of coordinates drops out. -/
theorem fderiv_fderiv_comp_of_critical (f : F → ℝ) (φ : E → F) (x : E) (hf : ContDiffAt ℝ 2 f (φ x))
    (hφ : ContDiffAt ℝ 2 φ x) (hc : fderiv ℝ f (φ x) = 0) (u v : E) :
    fderiv ℝ (fderiv ℝ (f ∘ φ)) x u v = fderiv ℝ (fderiv ℝ f) (φ x) (fderiv ℝ φ x u) (fderiv ℝ φ x v) := by
  have hφd : DifferentiableAt ℝ φ x := hφ.differentiableAt (by simp)
  have ev : fderiv ℝ (f ∘ φ) =ᶠ[𝓝 x] fun y => (fderiv ℝ f (φ y)).comp (fderiv ℝ φ y) := by
    have a : ∀ᶠ y in 𝓝 x, DifferentiableAt ℝ φ y := by
      filter_upwards [(hφ.of_le (m := 1) (by norm_num)).eventually (by simp)] with y hy
      exact hy.differentiableAt (by simp)
    have b : ∀ᶠ y in 𝓝 x, DifferentiableAt ℝ f (φ y) := by
      have : ∀ᶠ z in 𝓝 (φ x), DifferentiableAt ℝ f z := by
        filter_upwards [(hf.of_le (m := 1) (by norm_num)).eventually (by simp)] with z hz
        exact hz.differentiableAt (by simp)
      exact hφd.continuousAt.eventually this
    filter_upwards [a, b] with y h1 h2
    exact fderiv_comp y h2 h1
  have df : DifferentiableAt ℝ (fderiv ℝ f) (φ x) :=
    (hf.fderiv_right (m := 1) (by norm_num)).differentiableAt (by simp)
  have dc : DifferentiableAt ℝ (fun y => fderiv ℝ f (φ y)) x := df.comp x hφd
  have dφ : DifferentiableAt ℝ (fderiv ℝ φ) x :=
    (hφ.fderiv_right (m := 1) (by norm_num)).differentiableAt (by simp)
  have e : fderiv ℝ (fun y => fderiv ℝ f (φ y)) x = (fderiv ℝ (fderiv ℝ f) (φ x)).comp (fderiv ℝ φ x) :=
    fderiv_comp x df hφd
  rw [ev.fderiv_eq, fderiv_clm_comp dc dφ, e, hc]
  simp

/-- The Hessian matrix in Cartesian coordinates. -/
noncomputable def hessianMatrix {d : ℕ} (f : (Fin d → ℝ) → ℝ) (x : Fin d → ℝ) : Matrix (Fin d) (Fin d) ℝ :=
  Matrix.of fun i j => fderiv ℝ (fderiv ℝ f) x (Pi.single i 1) (Pi.single j 1)

/-- The Jacobian matrix, `J i j = ∂_j φ_i`. -/
noncomputable def jacobianMatrix {d : ℕ} (φ : (Fin d → ℝ) → (Fin d → ℝ)) (x : Fin d → ℝ) :
    Matrix (Fin d) (Fin d) ℝ :=
  Matrix.of fun i j => fderiv ℝ φ x (Pi.single j 1) i

theorem hessianMatrix_isHermitian {d : ℕ} (f : (Fin d → ℝ) → ℝ) (x : Fin d → ℝ) (hf : ContDiffAt ℝ 2 f x) :
    (hessianMatrix f x).IsHermitian := by
  refine Matrix.IsHermitian.ext fun i j => ?_
  simp only [hessianMatrix, Matrix.of_apply, star_trivial]
  exact (hf.isSymmSndFDerivAt (by simp)).eq _ _

theorem bilinear_expand {d : ℕ} (B : (Fin d → ℝ) →L[ℝ] (Fin d → ℝ) →L[ℝ] ℝ) (v w : Fin d → ℝ) :
    B v w = ∑ k, ∑ l, v k * B (Pi.single k 1) (Pi.single l 1) * w l := by
  have s : ∀ z : Fin d → ℝ, z = ∑ k, z k • (Pi.single k 1 : Fin d → ℝ) := by
    intro z
    conv_lhs => rw [pi_eq_sum_univ' z]
  conv_lhs => rw [s v, s w]
  simp only [map_sum, map_smul, _root_.sum_apply, FunLike.coe_smul, Pi.smul_apply,
    smul_eq_mul, Finset.mul_sum]
  rw [Finset.sum_comm]
  exact Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun l _ => by ring

/-- At a critical point, `Hess (f ∘ φ) = Jᵀ (Hess f) J`. -/
theorem hessianMatrix_comp_of_critical {d : ℕ} (f : (Fin d → ℝ) → ℝ) (φ : (Fin d → ℝ) → (Fin d → ℝ))
    (x : Fin d → ℝ) (hf : ContDiffAt ℝ 2 f (φ x)) (hφ : ContDiffAt ℝ 2 φ x) (hc : fderiv ℝ f (φ x) = 0) :
    hessianMatrix (f ∘ φ) x = (jacobianMatrix φ x)ᵀ * hessianMatrix f (φ x) * jacobianMatrix φ x := by
  ext i j
  have h := fderiv_fderiv_comp_of_critical f φ x hf hφ hc (Pi.single i 1) (Pi.single j 1)
  rw [show hessianMatrix (f ∘ φ) x i j = fderiv ℝ (fderiv ℝ (f ∘ φ)) x (Pi.single i 1) (Pi.single j 1) from rfl,
    h, bilinear_expand]
  simp only [Matrix.mul_apply, Matrix.transpose_apply, hessianMatrix, jacobianMatrix, Matrix.of_apply,
    Finset.sum_mul]
  rw [Finset.sum_comm]

/-- A critical point stays a critical point, and conversely when the Jacobian matrix is invertible. -/
theorem critical_comp_iff {d : ℕ} (f : (Fin d → ℝ) → ℝ) (φ : (Fin d → ℝ) → (Fin d → ℝ)) (x : Fin d → ℝ)
    (hf : DifferentiableAt ℝ f (φ x)) (hφ : DifferentiableAt ℝ φ x) (hJ : IsUnit (jacobianMatrix φ x).det) :
    fderiv ℝ (f ∘ φ) x = 0 ↔ fderiv ℝ f (φ x) = 0 := by
  rw [fderiv_comp x hf hφ]
  constructor
  · intro h
    have J : ∀ v, fderiv ℝ φ x v = jacobianMatrix φ x *ᵥ v := by
      intro v
      funext i
      have s : v = ∑ k, v k • (Pi.single k 1 : Fin d → ℝ) := by
        conv_lhs => rw [pi_eq_sum_univ' v]
      conv_lhs => rw [s]
      simp only [map_sum, map_smul, Finset.sum_apply, Pi.smul_apply, smul_eq_mul, Matrix.mulVec, dotProduct,
        jacobianMatrix, Matrix.of_apply]
      exact Finset.sum_congr rfl fun k _ => mul_comm _ _
    ext1 w
    have := DFunLike.congr_fun h ((jacobianMatrix φ x)⁻¹ *ᵥ w)
    rwa [ContinuousLinearMap.comp_apply, J, Matrix.mulVec_mulVec, Matrix.mul_nonsing_inv _ hJ,
      Matrix.one_mulVec] at this
  · intro h
    rw [h, ContinuousLinearMap.zero_comp]

/-- **The type of a critical point does not depend on the smooth coordinates.** If `φ` is twice continuously
differentiable at `x` with invertible Jacobian matrix and `φ x` is a critical point of `f`, then `x` is a critical
point of `f ∘ φ`, and the two Hessian matrices have the same numbers of positive and of negative eigenvalues and
the same rank.

Hypotheses: `hf`, `hφ` are F1; `hc` (critical point) and `hJ` (invertible Jacobian) describe the case; `h1`, `h2` follow from `hf` and `hφ`.
Register: F1. -/
theorem criticalType_comp {d : ℕ} (f : (Fin d → ℝ) → ℝ) (φ : (Fin d → ℝ) → (Fin d → ℝ)) (x : Fin d → ℝ)
    (hf : ContDiffAt ℝ 2 f (φ x)) (hφ : ContDiffAt ℝ 2 φ x) (hc : fderiv ℝ f (φ x) = 0)
    (hJ : IsUnit (jacobianMatrix φ x).det)
    (h1 : (hessianMatrix f (φ x)).IsHermitian) (h2 : (hessianMatrix (f ∘ φ) x).IsHermitian) :
    fderiv ℝ (f ∘ φ) x = 0 ∧ AimProofs.numPos h2 = AimProofs.numPos h1
      ∧ AimProofs.numNeg h2 = AimProofs.numNeg h1
      ∧ (hessianMatrix (f ∘ φ) x).rank = (hessianMatrix f (φ x)).rank := by
  have e := hessianMatrix_comp_of_critical f φ x hf hφ hc
  have h3 : ((jacobianMatrix φ x)ᵀ * hessianMatrix f (φ x) * jacobianMatrix φ x).IsHermitian := e ▸ h2
  have key := AimProofs.type_invariant_under_congruence h1 hJ h3
  have ep : AimProofs.numPos h2 = AimProofs.numPos h3 := by
    congr 1
  have en : AimProofs.numNeg h2 = AimProofs.numNeg h3 := by
    congr 1
  refine ⟨(critical_comp_iff f φ x (hf.differentiableAt (by simp)) (hφ.differentiableAt (by simp)) hJ).2 hc,
    ep.trans key.1, en.trans key.2.1, ?_⟩
  rw [e]
  exact key.2.2

end AimProofs.Core
