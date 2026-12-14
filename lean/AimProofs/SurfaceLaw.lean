/- Copyright (C) 2026 Eric Brown -/
import Mathlib.Analysis.InnerProductSpace.Projection.Reflection
import Mathlib.Analysis.InnerProductSpace.Projection.Submodule
import Mathlib.Analysis.InnerProductSpace.LinearMap

/-!
# The surface law, part 1: covariance

A boundary rule built at each point from a scalar field value `s` and its gradient `g` alone, and covariant under
every linear isometry of the space (rotations and reflections), gives a vector parallel to `g`, with a factor that
depends only on `s` and `‖g‖`. A flux condition `⟪V s g, n⟫ = 0` built from one scalar field is therefore the
zero-flux condition `⟪g, n⟫ = 0` of its gradient wherever the factor is not zero.
-/

namespace AimProofs.SurfaceLaw

open InnerProductSpace

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- A first-order rule `V s g` (field value `s`, gradient `g`) is covariant when every linear isometry of the space
commutes with it. -/
def Covariant (V : ℝ → E → E) : Prop :=
  ∀ (R : E ≃ₗᵢ[ℝ] E) (s : ℝ) (g : E), V s (R g) = R (V s g)

/-- At a zero gradient a covariant rule gives the zero vector: the point reflection fixes `0`. -/
theorem covariant_at_zero {V : ℝ → E → E} (hV : Covariant V) (s : ℝ) : V s 0 = 0 := by
  have h := hV (LinearIsometryEquiv.neg ℝ) s 0
  simp only [LinearIsometryEquiv.coe_neg, neg_zero] at h
  -- h : V s 0 = -V s 0
  have h2 : (2 : ℝ) • V s 0 = 0 := by
    rw [two_smul]
    nth_rewrite 2 [h]
    exact add_neg_cancel _
  exact (smul_eq_zero.mp h2).resolve_left (by norm_num)

/-- A covariant rule's vector is orthogonal to every vector orthogonal to the gradient: the reflection across the
hyperplane orthogonal to such a vector fixes the gradient, hence fixes the rule's vector. -/
theorem covariant_inner_eq_zero {V : ℝ → E → E} (hV : Covariant V) (s : ℝ) (g w : E) (hw : ⟪g, w⟫_ℝ = 0) :
    ⟪V s g, w⟫_ℝ = 0 := by
  set K : Submodule ℝ E := (ℝ ∙ w)ᗮ
  have hgK : g ∈ K := by
    rw [Submodule.mem_orthogonal_singleton_iff_inner_right]
    rw [real_inner_comm]
    exact hw
  have hwK : w ∈ Kᗮ := by
    rw [Submodule.orthogonal_orthogonal]
    exact Submodule.mem_span_singleton_self w
  have hfix : K.reflection g = g := Submodule.reflection_mem_subspace_eq_self hgK
  have hneg : K.reflection w = -w := Submodule.reflection_mem_subspace_orthogonalComplement_eq_neg hwK
  have hV' : V s g = K.reflection (V s g) := by
    have := hV (K.reflection) s g
    rw [hfix] at this
    exact this
  have key : ⟪V s g, w⟫_ℝ = -⟪V s g, w⟫_ℝ := by
    calc ⟪V s g, w⟫_ℝ = ⟪K.reflection (V s g), K.reflection w⟫_ℝ :=
          (LinearIsometryEquiv.inner_map_map (K.reflection) (V s g) w).symm
      _ = ⟪V s g, -w⟫_ℝ := by rw [← hV', hneg]
      _ = -⟪V s g, w⟫_ℝ := inner_neg_right _ _
  linarith

/-- **Covariance forces the gradient.** A covariant first-order rule gives, at every point, a multiple of the
gradient. -/
theorem covariant_parallel {V : ℝ → E → E} (hV : Covariant V) (s : ℝ) (g : E) : ∃ h : ℝ, V s g = h • g := by
  have hmem : V s g ∈ (ℝ ∙ g)ᗮᗮ := by
    rw [Submodule.mem_orthogonal]
    intro w hw
    rw [Submodule.mem_orthogonal_singleton_iff_inner_right] at hw
    rw [real_inner_comm]
    exact covariant_inner_eq_zero hV s g w hw
  rw [Submodule.orthogonal_orthogonal, Submodule.mem_span_singleton] at hmem
  obtain ⟨h, hh⟩ := hmem
  exact ⟨h, hh.symm⟩

/-- **The factor depends only on the field value and the length of the gradient.** A reflection carries any gradient
to any other of the same length. -/
theorem covariant_factor_radial {V : ℝ → E → E} (hV : Covariant V) (s : ℝ) {g g' : E} (hn : ‖g‖ = ‖g'‖)
    (hg : g ≠ 0) {h h' : ℝ} (hh : V s g = h • g) (hh' : V s g' = h' • g') : h = h' := by
  have hR : (ℝ ∙ (g - g'))ᗮ.reflection g = g' := Submodule.reflection_sub hn
  have h1 : V s g' = h • g' := by
    rw [← hR, hV, hh, LinearIsometryEquiv.map_smul]
  have hg' : g' ≠ 0 := by
    intro h0
    rw [h0, norm_zero, norm_eq_zero] at hn
    exact hg hn
  have h2 : (h - h') • g' = 0 := by
    rw [sub_smul, ← h1, ← hh', sub_self]
  exact sub_eq_zero.mp ((smul_eq_zero.mp h2).resolve_right hg')

/-- **A flux condition along a multiple of the gradient is the zero-flux condition of the gradient** wherever the
factor is not zero; with `covariant_parallel` this applies to every covariant first-order rule. -/
theorem flux_iff_of_parallel {v g n : E} {h : ℝ} (hh : v = h • g) (h0 : h ≠ 0) :
    ⟪v, n⟫_ℝ = 0 ↔ ⟪g, n⟫_ℝ = 0 := by
  rw [hh, real_inner_smul_left]
  constructor
  · intro H
    exact (mul_eq_zero.mp H).resolve_left h0
  · intro H
    rw [H, mul_zero]

end AimProofs.SurfaceLaw
