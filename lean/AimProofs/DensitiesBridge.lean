/- Copyright (C) 2026 Eric Brown -/
/-
One gradient and one Hessian. The certificate checker, the basin theorems and the counting theorems each use their
own definitions; given closed-form derivatives of a density they all agree with them.
-/
import AimProofs.DensitiesNullZeros
import AimProofs.CertifyChecker
import AimProofs.BasinsPartition
import AimProofs.TopologyPoincareHopf

open Matrix Set Filter MeasureTheory
open scoped Topology

namespace AimProofs.Densities

open AimProofs.Certify (dotL dotL_apply jac)

variable {n : ℕ} {ρ : (Fin n → ℝ) → ℝ} {g : (Fin n → ℝ) → Fin n → ℝ} {H : (Fin n → ℝ) → Matrix (Fin n) (Fin n) ℝ}

theorem dotL_single (v : Fin n → ℝ) (k : Fin n) : dotL v (Pi.single k 1) = v k := by
  rw [dotL_apply]
  simp [Pi.single_apply]

theorem basins_gradient_eq (h : ∀ x, HasFDerivAt ρ (dotL (g x)) x) : Basins.gradient ρ = g := by
  funext x k
  rw [Basins.gradient, (h x).fderiv, dotL_single]

theorem basins_hessian_eq (h : ∀ x, HasFDerivAt ρ (dotL (g x)) x) (h2 : ∀ x, HasFDerivAt g (jac (H x)) x)
    (x : Fin n → ℝ) : Basins.hessian ρ x = H x := by
  ext i k
  rw [Basins.hessian, Matrix.of_apply, basins_gradient_eq h, (h2 x).fderiv]
  change (H x *ᵥ Pi.single k 1) i = H x i k
  rw [mulVec_single_one]
  rfl

theorem topo_grad_eq {m : ℕ} {ρ : Topo.Pt m → ℝ} {g : Topo.Pt m → Topo.Pt m}
    (h : ∀ x, HasFDerivAt ρ (dotL (g x)) x) : Topo.grad ρ = g := basins_gradient_eq h

theorem topo_hess_eq {m : ℕ} {ρ : Topo.Pt m → ℝ} {g : Topo.Pt m → Topo.Pt m}
    {H : Topo.Pt m → Matrix (Fin (m + 1)) (Fin (m + 1)) ℝ}
    (h : ∀ x, HasFDerivAt ρ (dotL (g x)) x) (h2 : ∀ x, HasFDerivAt g (jac (H x)) x)
    (x : Topo.Pt m) : Topo.hess ρ x = H x := basins_hessian_eq h h2 x

/-- A positive eigenvalue gives a direction of positive curvature. -/
theorem exists_pos_dir {M : Matrix (Fin n) (Fin n) ℝ} (hM : M.IsHermitian) (h : 0 < numPos hM) :
    ∃ v, 0 < v ⬝ᵥ M *ᵥ v := by
  unfold numPos at h
  obtain ⟨i, hi⟩ := (Set.ncard_pos (Set.toFinite _)).1 h
  refine ⟨⇑(hM.eigenvectorBasis i), ?_⟩
  have u : (⇑(hM.eigenvectorBasis i) : Fin n → ℝ) ⬝ᵥ ⇑(hM.eigenvectorBasis i) = 1 := by
    have := hM.eigenvectorBasis.orthonormal.1 i
    have e := EuclideanSpace.inner_eq_star_dotProduct (𝕜 := ℝ) (hM.eigenvectorBasis i) (hM.eigenvectorBasis i)
    rw [real_inner_self_eq_norm_sq, this, star_trivial] at e
    simpa using e.symm
  rw [hM.mulVec_eigenvectorBasis, dotProduct_smul, u, smul_eq_mul, mul_one]
  exact hi

theorem negIndex_eq_numNeg {m : ℕ} {ρ : Topo.Pt m → ℝ} {x : Topo.Pt m} {M : Matrix (Fin (m + 1)) (Fin (m + 1)) ℝ}
    (e : Topo.hess ρ x = M) (hM : M.IsHermitian) : Topo.negIndex ρ x = numNeg hM := by
  subst e
  rw [Topo.negIndex, dif_pos hM]

end AimProofs.Densities
