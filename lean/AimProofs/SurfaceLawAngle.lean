/- Copyright (C) 2026 Eric Brown -/
import Mathlib.Analysis.InnerProductSpace.Projection.Reflection
import Mathlib.Analysis.InnerProductSpace.Projection.Submodule
import Mathlib.Analysis.InnerProductSpace.LinearMap
import Mathlib.Geometry.Euclidean.Angle.Unoriented.Basic

/-!
# The surface law, part 2: angle reduction

A boundary condition `F s g n` at one point depends on the value `s` of a scalar field, on its gradient `g` and on the
unit normal `n` of the boundary there. It is covariant when every linear isometry of the space (rotation or
reflection), applied to `g` and `n` together, leaves it unchanged. Two pairs `(g, n)` and `(g', n')` with the same
lengths and the same inner product are carried one to the other by a linear isometry (two reflections), so a covariant
condition depends on `s`, `‖g‖`, `‖n‖` and `⟪g, n⟫` only: for a unit normal, on `s`, the length of the gradient and the
angle between the normal and the gradient. No dimension is assumed, and the degenerate cases (a zero gradient, a normal
parallel to the gradient) need no separate treatment.
-/

namespace AimProofs.SurfaceLaw

open InnerProductSpace

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- **Two reflections carry one pair to another with the same lengths and inner product.** The first reflection
(across the hyperplane orthogonal to `g - g'`) takes `g` to `g'`; the second (across the hyperplane orthogonal to the
difference of the image of `n` and `n'`) takes that image to `n'` and fixes `g'`, because `n'` and the image of `n`
have the same inner product with `g'`. -/
theorem exists_isometry_of_gram_eq {g n g' n' : E} (hg : ‖g‖ = ‖g'‖) (hn : ‖n‖ = ‖n'‖)
    (hi : ⟪g, n⟫_ℝ = ⟪g', n'⟫_ℝ) : ∃ R : E ≃ₗᵢ[ℝ] E, R g = g' ∧ R n = n' := by
  set R₁ : E ≃ₗᵢ[ℝ] E := (ℝ ∙ (g - g'))ᗮ.reflection with hR₁
  have h1 : R₁ g = g' := Submodule.reflection_sub hg
  have hm : ‖R₁ n‖ = ‖n'‖ := by rw [LinearIsometryEquiv.norm_map, hn]
  have him : ⟪g', R₁ n⟫_ℝ = ⟪g', n'⟫_ℝ := by
    have e : ⟪R₁ g, R₁ n⟫_ℝ = ⟪g, n⟫_ℝ := LinearIsometryEquiv.inner_map_map R₁ g n
    rw [h1] at e
    rw [e, hi]
  set R₂ : E ≃ₗᵢ[ℝ] E := (ℝ ∙ (R₁ n - n'))ᗮ.reflection with hR₂
  have h2 : R₂ (R₁ n) = n' := Submodule.reflection_sub hm
  have hfix : R₂ g' = g' := by
    refine Submodule.reflection_mem_subspace_eq_self ?_
    rw [Submodule.mem_orthogonal_singleton_iff_inner_right, inner_sub_left, real_inner_comm g' (R₁ n),
      real_inner_comm g' n', him, sub_self]
  refine ⟨R₁.trans R₂, ?_, ?_⟩
  · rw [LinearIsometryEquiv.trans_apply, h1, hfix]
  · rw [LinearIsometryEquiv.trans_apply, h2]

/-- A condition `F s g n` on a field value `s`, a gradient `g` and a normal `n` is covariant when every linear
isometry `R` of the space (rotation or reflection), applied to `g` and `n` together, leaves it unchanged. The values
may lie in any type: real numbers for a scalar condition, `Prop` for a predicate. -/
def CovariantCondition {β : Sort*} (F : ℝ → E → E → β) : Prop :=
  ∀ (R : E ≃ₗᵢ[ℝ] E) (s : ℝ) (g n : E), F s (R g) (R n) = F s g n

/-- **A covariant condition depends only on the lengths and the inner product.** Two pairs with the same `‖g‖`,
`‖n‖` and `⟪g, n⟫` give the same value, at the same field value. -/
theorem CovariantCondition.eq_of_gram_eq {β : Sort*} {F : ℝ → E → E → β} (hF : CovariantCondition F) (s : ℝ)
    {g n g' n' : E} (hg : ‖g‖ = ‖g'‖) (hn : ‖n‖ = ‖n'‖) (hi : ⟪g, n⟫_ℝ = ⟪g', n'⟫_ℝ) :
    F s g n = F s g' n' := by
  obtain ⟨R, hRg, hRn⟩ := exists_isometry_of_gram_eq hg hn hi
  rw [← hRg, ← hRn]
  exact (hF R s g n).symm

/-- **A covariant condition is a function of `s`, `‖g‖`, `‖n‖` and `⟪g, n⟫`.** -/
theorem CovariantCondition.exists_factor {β : Sort*} {F : ℝ → E → E → β} (hF : CovariantCondition F) :
    ∃ G : ℝ → ℝ → ℝ → ℝ → β, ∀ (s : ℝ) (g n : E), F s g n = G s ‖g‖ ‖n‖ ⟪g, n⟫_ℝ := by
  let rep : ℝ → ℝ → ℝ → E × E := fun a b c =>
    Classical.epsilon fun p : E × E => ‖p.1‖ = a ∧ ‖p.2‖ = b ∧ ⟪p.1, p.2⟫_ℝ = c
  refine ⟨fun s a b c => F s (rep a b c).1 (rep a b c).2, fun s g n => ?_⟩
  obtain ⟨h1, h2, h3⟩ := Classical.epsilon_spec
    (p := fun p : E × E => ‖p.1‖ = ‖g‖ ∧ ‖p.2‖ = ‖n‖ ∧ ⟪p.1, p.2⟫_ℝ = ⟪g, n⟫_ℝ) ⟨(g, n), rfl, rfl, rfl⟩
  exact hF.eq_of_gram_eq s h1.symm h2.symm h3.symm

/-- **The converse.** Every function of `s`, `‖g‖`, `‖n‖` and `⟪g, n⟫` is covariant, since a linear isometry keeps
lengths and inner products. -/
theorem covariantCondition_of_factor {β : Sort*} (G : ℝ → ℝ → ℝ → ℝ → β) :
    CovariantCondition (fun (s : ℝ) (g n : E) => G s ‖g‖ ‖n‖ ⟪g, n⟫_ℝ) := by
  intro R s g n
  simp only [LinearIsometryEquiv.norm_map, LinearIsometryEquiv.inner_map_map]

/-- **For a fixed gradient, a covariant condition sees a normal of given length only through its inner product with
the gradient.** -/
theorem CovariantCondition.eq_of_inner_eq {β : Sort*} {F : ℝ → E → E → β} (hF : CovariantCondition F) (s : ℝ)
    (g : E) {n n' : E} (hn : ‖n‖ = ‖n'‖) (hi : ⟪g, n⟫_ℝ = ⟪g, n'⟫_ℝ) : F s g n = F s g n' :=
  hF.eq_of_gram_eq s rfl hn hi

/-- **The angle form.** Two pairs with the same lengths and the same (unoriented) angle between `g` and `n` give
the same value of a covariant condition. -/
theorem CovariantCondition.eq_of_angle_eq {β : Sort*} {F : ℝ → E → E → β} (hF : CovariantCondition F) (s : ℝ)
    {g n g' n' : E} (hg : ‖g‖ = ‖g'‖) (hn : ‖n‖ = ‖n'‖)
    (ha : InnerProductGeometry.angle g n = InnerProductGeometry.angle g' n') : F s g n = F s g' n' := by
  refine hF.eq_of_gram_eq s hg hn ?_
  rw [← InnerProductGeometry.cos_angle_mul_norm_mul_norm g n,
    ← InnerProductGeometry.cos_angle_mul_norm_mul_norm g' n', ha, hg, hn]

/-- **Angle reduction.** A covariant condition on a unit normal is a function of the field value, the length of the
gradient and the angle between the normal and the gradient. -/
theorem CovariantCondition.exists_factor_angle {β : Sort*} {F : ℝ → E → E → β} (hF : CovariantCondition F) :
    ∃ G : ℝ → ℝ → ℝ → β, ∀ (s : ℝ) (g n : E), ‖n‖ = 1 →
      F s g n = G s ‖g‖ (InnerProductGeometry.angle g n) := by
  let rep : ℝ → ℝ → E × E := fun r θ =>
    Classical.epsilon fun p : E × E => ‖p.2‖ = 1 ∧ ‖p.1‖ = r ∧ InnerProductGeometry.angle p.1 p.2 = θ
  refine ⟨fun s r θ => F s (rep r θ).1 (rep r θ).2, fun s g n hn => ?_⟩
  obtain ⟨h1, h2, h3⟩ := Classical.epsilon_spec
    (p := fun p : E × E => ‖p.2‖ = 1 ∧ ‖p.1‖ = ‖g‖ ∧
      InnerProductGeometry.angle p.1 p.2 = InnerProductGeometry.angle g n) ⟨(g, n), hn, rfl, rfl⟩
  exact hF.eq_of_angle_eq s h2.symm (by rw [h1, hn]) h3.symm

end AimProofs.SurfaceLaw
