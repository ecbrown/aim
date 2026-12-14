/- Copyright (C) 2026 Eric Brown -/
import Mathlib.MeasureTheory.Measure.Hausdorff
import AimProofs.SurfaceLawTransfer
import AimProofs.BasinsPartition

/-!
# The surface law, part 3: atoms of a field under a boundary condition, and what determining means

A boundary condition is a relation `F s g n` between a field value `s`, a gradient vector `g` and a unit normal `n`
of Euclidean space `EuclideanSpace ℝ (Fin n)`. A *region admissible for a marked point* `a` of a field `f` on coordinate
space `Fin n → ℝ` is a region that is the interior of its closure (no slits or punctures, so it is open), contains `a`,
has no peak of `f` other than `a` in its closure, and whose frontier is regular (a continuously differentiable
hypersurface with nonzero derivative) off a set of zero `(n - 1)`-dimensional Hausdorff measure (zero area). A *peak* is
a critical point of `f` at positive density with no direction of positive curvature (`AimProofs.Basins.peaks`); a
degenerate one need not be a local maximum. An *atom* of `(f, a)` under `F` is an admissible region such that, at every
frontier point, for every local defining function of the region with a nonzero gradient there, if `f` has a nonzero
gradient there then `F` holds for the value of `f`, the gradient of `f` and the unit outward normal. The point `a` is
marked; that it is a peak is imposed where a statement needs it (`Determining` quantifies over peaks).

A condition is *determining* on a class of fields when, for every field of the class and every peak, any two atoms
agree up to a set of volume zero. This is the uniqueness clause of the surface law. The existence of an atom is a
separate clause and is not part of this definition.

* `SingularSet Ω`: the frontier points of `Ω` that are not regular.
* `IsAdmissible f a Ω`, `IsAtom F f a Ω`, `Determining F 𝒜`.
* `PrescribesAngle F α`: for a positive field value and a nonzero gradient, `F` holds for a unit normal exactly when
  `|⟨n, g⟩| = cos (α s ‖g‖) ‖g‖`, the two-sided angle condition with angle function `α`.
* `IsAtom.of_twoSidedAngle`: an admissible region that satisfies the two-sided angle condition of `α` for a positive
  field is an atom under every condition that prescribes `α`.
-/

open MeasureTheory Filter Set
open scoped Topology InnerProductSpace

namespace AimProofs.SurfaceLaw

section Atoms

variable {n : ℕ}

/-- The frontier points of a region that are not regular boundary points. -/
def SingularSet (Ω : Set (Fin n → ℝ)) : Set (Fin n → ℝ) :=
  {x | x ∈ frontier Ω ∧ ¬ RegularAt Ω x}

/-- A region admissible for the point `a` of the field `f`: regular open (the interior of its closure, so open),
containing `a`, with no peak of `f` other than `a` in its closure, and with a singular frontier of zero
`(n - 1)`-dimensional Hausdorff measure. A peak here is a critical point of `f` at positive density whose Hessian has no
direction of positive curvature (`AimProofs.Basins.peaks`); a degenerate one need not be a local maximum. -/
structure IsAdmissible (f : (Fin n → ℝ) → ℝ) (a : Fin n → ℝ) (Ω : Set (Fin n → ℝ)) : Prop where
  regularOpen : interior (closure Ω) = Ω
  mem : a ∈ Ω
  onlyPeak : ∀ b ∈ AimProofs.Basins.peaks f, b ∈ closure Ω → b = a
  singularNull : Measure.hausdorffMeasure ((n : ℝ) - 1) (SingularSet Ω) = 0

/-- An admissible region is open: it is the interior of its closure. -/
theorem IsAdmissible.isOpen {f : (Fin n → ℝ) → ℝ} {a : Fin n → ℝ} {Ω : Set (Fin n → ℝ)}
    (h : IsAdmissible f a Ω) : IsOpen Ω := by
  rw [← h.regularOpen]
  exact isOpen_interior

/-- An atom of the point `a` of the field `f` under the condition `F`: an admissible region such that, at every
frontier point, for every local defining function `g` of the region with a nonzero gradient there, if `f` has a nonzero
gradient there then `F` holds for the value of `f`, the gradient of `f` and the unit outward normal of `g`. The point
`a` is marked; that it is a peak is imposed where a statement needs it. -/
structure IsAtom (F : ℝ → EuclideanSpace ℝ (Fin n) → EuclideanSpace ℝ (Fin n) → Prop)
    (f : (Fin n → ℝ) → ℝ) (a : Fin n → ℝ) (Ω : Set (Fin n → ℝ)) : Prop extends IsAdmissible f a Ω where
  condition : ∀ x ∈ frontier Ω, ∀ g : (Fin n → ℝ) → ℝ, IsDefiningAt Ω g x → egrad g x ≠ 0 → egrad f x ≠ 0 →
    F (f x) (egrad f x) (‖egrad g x‖⁻¹ • egrad g x)

/-- The uniqueness clause: on every field of the class and at each of its peaks, any two atoms agree almost
everywhere. -/
def Determining (F : ℝ → EuclideanSpace ℝ (Fin n) → EuclideanSpace ℝ (Fin n) → Prop)
    (𝒜 : Set ((Fin n → ℝ) → ℝ)) : Prop :=
  ∀ f ∈ 𝒜, ∀ a ∈ AimProofs.Basins.peaks f, ∀ Ω Ω' : Set (Fin n → ℝ), IsAtom F f a Ω → IsAtom F f a Ω' →
    ∀ᵐ x : Fin n → ℝ, (x ∈ Ω ↔ x ∈ Ω')

/-- The condition `F` prescribes the folded angle `α (s, ‖g‖)` between the normal and the gradient: for a positive field
value, a nonzero gradient and a unit normal, `F s g n` holds exactly when `|⟨n, g⟩| = cos (α s ‖g‖) ‖g‖`. -/
def PrescribesAngle (F : ℝ → EuclideanSpace ℝ (Fin n) → EuclideanSpace ℝ (Fin n) → Prop) (α : ℝ → ℝ → ℝ) : Prop :=
  ∀ s : ℝ, 0 < s → ∀ g m : EuclideanSpace ℝ (Fin n), g ≠ 0 → ‖m‖ = 1 →
    (F s g m ↔ |⟪m, g⟫_ℝ| = Real.cos (α s ‖g‖) * ‖g‖)

/-- **A region that satisfies the angle condition is an atom** for every condition that prescribes the angle. -/
theorem IsAtom.of_twoSidedAngle {F : ℝ → EuclideanSpace ℝ (Fin n) → EuclideanSpace ℝ (Fin n) → Prop}
    {α : ℝ → ℝ → ℝ} (hF : PrescribesAngle F α) {f : (Fin n → ℝ) → ℝ} (hpos : ∀ x, 0 < f x) {a : Fin n → ℝ}
    {Ω : Set (Fin n → ℝ)} (hΩ : IsAdmissible f a Ω) (hang : TwoSidedAngle α f Ω) : IsAtom F f a Ω := by
  refine ⟨hΩ, fun x hx g hg hgne hfne => ?_⟩
  rw [hF (f x) (hpos x) _ _ hfne (by rw [norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ (norm_ne_zero_iff.2 hgne)])]
  have h := hang x hx g hg hfne
  have hn : 0 < ‖egrad g x‖ := norm_pos_iff.2 hgne
  rw [inner_smul_left, abs_mul]
  simp only [RCLike.conj_to_real, abs_inv, abs_norm]
  have h2 : |⟪egrad g x, egrad f x⟫_ℝ| = Real.cos (α (f x) ‖egrad f x‖) * (‖egrad g x‖ * ‖egrad f x‖) := h
  rw [h2]
  field_simp

/-- **Admissible regions from Euclidean space.** Let `Ω` be a regular open subset of Euclidean space that contains
the origin, let every peak of `f` in the closure of the pulled-back region be the origin, and let the singular frontier
of the region pulled back to coordinate space have zero `(n - 1)`-dimensional Hausdorff measure. Then the pulled-back
region is admissible for the point `0` of `f`. -/
theorem isAdmissible_preimage_toLp {Ω : Set (EuclideanSpace ℝ (Fin n))}
    (hreg : interior (closure Ω) = Ω) (h0 : (0 : EuclideanSpace ℝ (Fin n)) ∈ Ω) {f : (Fin n → ℝ) → ℝ}
    (hpeaks : ∀ b ∈ AimProofs.Basins.peaks f, b ∈ closure (WithLp.toLp 2 ⁻¹' Ω : Set (Fin n → ℝ)) → b = 0)
    (hsing : Measure.hausdorffMeasure ((n : ℝ) - 1)
      (SingularSet (WithLp.toLp 2 ⁻¹' Ω : Set (Fin n → ℝ))) = 0) :
    IsAdmissible f 0 (WithLp.toLp 2 ⁻¹' Ω : Set (Fin n → ℝ)) := by
  set T : (Fin n → ℝ) ≃ₜ EuclideanSpace ℝ (Fin n) := (EuclideanSpace.equiv (Fin n) ℝ).symm.toHomeomorph with hT
  have hTe : (T : (Fin n → ℝ) → EuclideanSpace ℝ (Fin n)) = WithLp.toLp 2 := rfl
  refine ⟨?_, ?_, hpeaks, hsing⟩
  · have := T.preimage_interior (closure Ω)
    have h2 := T.preimage_closure Ω
    show interior (closure (T ⁻¹' Ω)) = T ⁻¹' Ω
    rw [← h2, ← this, hreg]
  · show (0 : Fin n → ℝ) ∈ T ⁻¹' Ω
    show T 0 ∈ Ω
    have h00 : T 0 = 0 := rfl
    rw [h00]
    exact h0

end Atoms

end AimProofs.SurfaceLaw
