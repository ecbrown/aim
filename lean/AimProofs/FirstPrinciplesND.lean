/- Copyright (C) 2026 Eric Brown -/
import AimProofs.FirstPrinciples
import AimProofs.KineticIdentity
import Mathlib.Analysis.InnerProductSpace.Laplacian

/-!
# Positivity forces the gradient representative, in any dimension

The many-dimensional form of `FirstPrinciples.positivity_forces_gradient_representative`. The family of kinetic
densities is `T_α = G + α Δρ` (`G = ½‖∇ψ‖²`, `ρ = ψ²`, as in `KineticIdentity`), on a finite-dimensional real inner
product space with a nonzero vector. If `T_α ≥ 0` at every point of every twice-differentiable state, then `α = 0`. The
test states are `ψ_c = 1 + c ⟪v, x⟫²`: at the origin `G = 0`, `∇ψ_c = 0`, and `Δρ = 4 c ‖v‖²` takes both signs.

Scope: one orbital, the one-parameter family of divergence shifts `α Δρ`. Not covered: other jets of the same order,
and the Dirac inner product (Branch B of the dyadic text), which would use the same argument on the slice's positive
inner product.
-/

open scoped InnerProductSpace Laplacian Gradient

namespace AimProofs.FirstPrinciples

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [FiniteDimensional ℝ E]

/-- the test state: `1 + c ⟪v, x⟫²`. -/
noncomputable def testState (v : E) (c : ℝ) : E → ℝ := fun y => 1 + c * ⟪v, y⟫_ℝ ^ 2

theorem testState_contDiff (v : E) (c : ℝ) : ContDiff ℝ 2 (testState v c) := by
  have hl : ContDiff ℝ 2 (fun y : E => ⟪v, y⟫_ℝ) := (innerSL ℝ v).contDiff
  exact contDiff_const.add (contDiff_const.mul (hl.pow 2))

omit [FiniteDimensional ℝ E] in
theorem testState_zero (v : E) (c : ℝ) : testState v c 0 = 1 := by simp [testState]

theorem testState_grad (v : E) (c : ℝ) : ∇ (testState v c) 0 = 0 := by
  have h : HasFDerivAt (testState v c) (0 : E →L[ℝ] ℝ) 0 := by
    have hl : HasFDerivAt (fun y : E => ⟪v, y⟫_ℝ) (innerSL ℝ v) 0 := (innerSL ℝ v).hasFDerivAt
    have := ((hl.pow 2).const_mul c).const_add 1
    convert this using 1
    all_goals first | rfl | simp
  unfold gradient
  rw [h.fderiv]
  simp

theorem inner_grad (v : E) (x : E) : ∇ (fun y : E => ⟪v, y⟫_ℝ) x = v := by
  have h : HasFDerivAt (fun y : E => ⟪v, y⟫_ℝ) (innerSL ℝ v) x := (innerSL ℝ v).hasFDerivAt
  unfold gradient
  rw [h.fderiv, LinearIsometryEquiv.symm_apply_eq]
  rfl

theorem testState_lap (v : E) (c : ℝ) : Δ (testState v c) 0 = 2 * c * ‖v‖ ^ 2 := by
  have hl : ContDiff ℝ 2 (fun y : E => ⟪v, y⟫_ℝ) := (innerSL ℝ v).contDiff
  have hsq : ContDiffAt ℝ 2 (fun y : E => ⟪v, y⟫_ℝ ^ 2) 0 := (hl.pow 2).contDiffAt
  have hs : ContDiffAt ℝ 2 (fun y : E => c • ⟪v, y⟫_ℝ ^ 2) 0 := hsq.const_smul c
  have e : testState v c = (fun _ => (1 : ℝ)) + (fun y : E => c • ⟪v, y⟫_ℝ ^ 2) := by
    funext y
    simp [testState]
  have e3 : Δ (fun y : E => c • ⟪v, y⟫_ℝ ^ 2) 0 = c • Δ (fun y : E => ⟪v, y⟫_ℝ ^ 2) 0 :=
    InnerProductSpace.laplacian_smul c hsq
  have h0 : Δ (fun _ : E => (1 : ℝ)) 0 = 0 := by
    simp [InnerProductSpace.laplacian_eq_iteratedFDeriv_stdOrthonormalBasis, iteratedFDeriv_const_of_ne]
  rw [e, ContDiffAt.laplacian_add contDiffAt_const hs, e3, h0]
  have h2 := AimProofs.laplacian_sq (x := (0 : E)) hl.contDiffAt
  simp only [inner_grad, inner_zero_right] at h2
  rw [h2]
  simp
  ring

omit [FiniteDimensional ℝ E] in
/-- **Positivity of the kinetic energy of every region fixes the representative, in any dimension.** For the family
`T_α = G + α Δρ` (`G = ½‖∇ψ‖²`, `ρ = ψ²`) on every twice-differentiable amplitude on a finite-dimensional real inner
product space with a nonzero vector: if `T_α ≥ 0` at every point of every state then `α = 0`. The states are
`ψ_c = 1 + c ⟪v, x⟫²` at the origin, where `G = 0` and `Δρ = 4 c ‖v‖²`. -/
theorem positivity_forces_gradient_representative_nd [FiniteDimensional ℝ E] [Nontrivial E] (α : ℝ)
    (h : ∀ ψ : E → ℝ, ContDiff ℝ 2 ψ → ∀ x : E,
      0 ≤ kineticG (fun _ : Unit => (1 : ℝ)) (fun _ => ψ) x +
        α * Δ (density (fun _ : Unit => (1 : ℝ)) (fun _ => ψ)) x) : α = 0 := by
  obtain ⟨v, hv⟩ := exists_ne (0 : E)
  have key : ∀ c : ℝ, 0 ≤ α * (4 * c * ‖v‖ ^ 2) := by
    intro c
    have h1 := h (testState v c) (testState_contDiff v c) 0
    have hd : density (fun _ : Unit => (1 : ℝ)) (fun _ => testState v c) =
        fun y => testState v c y ^ 2 := by
      funext y
      simp [density]
    have hG : kineticG (fun _ : Unit => (1 : ℝ)) (fun _ => testState v c) 0 = 0 := by
      simp [kineticG, testState_grad]
    rw [hd, hG] at h1
    have hψ : ContDiffAt ℝ 2 (testState v c) 0 := (testState_contDiff v c).contDiffAt
    have h2 := AimProofs.laplacian_sq (x := (0 : E)) hψ
    rw [h2, testState_zero, testState_grad, testState_lap] at h1
    simp at h1
    nlinarith [h1]
  have hn : 0 < ‖v‖ ^ 2 := by positivity
  have a1 := key 1
  have a2 := key (-1)
  nlinarith [a1, a2, hn]

end AimProofs.FirstPrinciples
