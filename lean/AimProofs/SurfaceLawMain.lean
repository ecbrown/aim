/- Copyright (C) 2026 Eric Brown -/
import AimProofs.SurfaceLawDetermining
import AimProofs.SurfaceLawVariable

/-!
# The surface law, parts 1 to 3: the combined statement

A formal version of the surface law, with this repository's definitions of peak, atom and tame density. In dimension
at least two, among local, first-order, covariant, two-sided conditions prescribing an angle function that is
continuous and takes values in `[0, π / 2]` on the positive quadrant, determination on a class containing `gauss A 1`
for every `A > 0` forces the right angle. Every atom of any tame density then agrees with the basin of its marked point
up to volume zero. A peak is a critical point at positive density with no
direction of positive curvature; a degenerate one need not be a local maximum. Existence of atoms and the converse
(the right angle is determining) are separate declarations in `SurfaceLawDetermining`.

* `angle_eq_pi_div_two`: rigidity. In dimension at least two, a condition prescribing an angle function that is
  continuous and takes values in `[0, π / 2]` on the positive quadrant, and determining on a class containing
  `gauss A 1` for every `A > 0`, prescribes the right angle at all positive field values and gradient lengths. The proof is `exists_two_regions_of_angle` (two atoms of one Gaussian for every angle that is not a
  right angle somewhere) and the uniqueness clause.
* `surface_law_of_angle`: the combined statement under the hypotheses the proofs use (`AngleCondition`).
* `surface_law`: the same under the hypotheses as the answer lists them (`SurfaceCondition`: the angle condition,
  covariance and two-sidedness).

The conditions are those of `SurfaceLawDetermining`; the atoms are those of `SurfaceLawAtom`.
-/

open MeasureTheory Filter Set
open scoped Topology InnerProductSpace Real

namespace AimProofs.SurfaceLaw

variable {n : ℕ}

/-- **Rigidity for a continuous angle.** Let a boundary condition prescribe an angle function whose restriction to
positive field values and positive gradient lengths is continuous and takes values in `[0, π / 2]`, in dimension at
least two. If it is determining on a class of fields that contains `gauss A 1`, the Gaussian `A exp (-Σᵢ xᵢ²)`, for
every `A > 0`, the angle is a right angle at every positive field value and gradient length. -/
theorem angle_eq_pi_div_two (hn : 2 ≤ n) {F : ℝ → EuclideanSpace ℝ (Fin n) → EuclideanSpace ℝ (Fin n) → Prop}
    {α : ℝ → ℝ → ℝ} (hF : AngleCondition F α) {𝒜 : Set ((Fin n → ℝ) → ℝ)}
    (hG : ∀ A : ℝ, 0 < A → gauss A 1 ∈ 𝒜) (hdet : Determining F 𝒜) :
    ∀ s γ : ℝ, 0 < s → 0 < γ → α s γ = π / 2 := by
  intro s₀ γ₀ hs₀ hγ₀
  by_contra hne
  have hlt : α s₀ γ₀ < π / 2 := lt_of_le_of_ne (hF.range s₀ γ₀ hs₀ hγ₀).2 hne
  obtain ⟨A, hA, Ω, Ω', hΩ, hΩ', hang, hang', hvol⟩ :=
    exists_two_regions_of_angle hn hF.continuous hF.range hs₀ hγ₀ hlt
  exact hdet.false_of_volume_pos (hG A hA) (gauss_zero_mem_peaks hA one_pos)
    (IsAtom.of_twoSidedAngle hF.angle (fun x => gauss_pos hA x) hΩ hang)
    (IsAtom.of_twoSidedAngle hF.angle (fun x => gauss_pos hA x) hΩ' hang') hvol

/-- **The surface law, parts 1 to 3, under the hypotheses the proofs use.** Let a boundary condition `F` on a field
value, a gradient vector and a normal prescribe an angle function `α` that is continuous and takes values in
`[0, π / 2]` on positive field values and positive gradient lengths, in dimension at least two. Let it be determining
on a class `𝒜` containing `gauss A 1`, the Gaussian `A exp (-Σᵢ xᵢ²)`, for every `A > 0`: on every field of the class,
at every peak, any two atoms agree up to a set of volume zero.
Then:
* the condition is the right angle: for a positive field value, a nonzero gradient and a unit normal, `F` holds exactly
  when the normal is orthogonal to the gradient; and
* under it, every atom of a tame density is the basin of its marked point under the gradient flow, up to a set of
  volume zero. -/
theorem surface_law_of_angle (hn : 2 ≤ n)
    {F : ℝ → EuclideanSpace ℝ (Fin n) → EuclideanSpace ℝ (Fin n) → Prop} {α : ℝ → ℝ → ℝ}
    (hF : AngleCondition F α) {𝒜 : Set ((Fin n → ℝ) → ℝ)} (hG : ∀ A : ℝ, 0 < A → gauss A 1 ∈ 𝒜)
    (hdet : Determining F 𝒜) :
    (∀ s : ℝ, 0 < s → ∀ g m : EuclideanSpace ℝ (Fin n), g ≠ 0 → ‖m‖ = 1 → (F s g m ↔ ⟪g, m⟫_ℝ = 0)) ∧
    (∀ f : (Fin n → ℝ) → ℝ, TameDensity f → ∀ (a : Fin n → ℝ) (Ω : Set (Fin n → ℝ)), IsAtom F f a Ω →
      ∀ᵐ x : Fin n → ℝ, (x ∈ Ω ↔ x ∈ AimProofs.Basins.basin (AimProofs.Basins.gradient f) a)) :=
  surface_law_of_rigid (by omega) hF.angle (angle_eq_pi_div_two hn hF hG hdet)

/-- **The surface law, parts 1 to 3.** Let a boundary condition `F` on a field value, a gradient vector and a normal be
local and first order (a relation of those three), covariant under rotations and reflections, two-sided, and prescribe
one angle function `α` that is continuous and takes values in `[0, π / 2]` on positive field values and positive
gradient lengths, in dimension at least two. Let it be determining on a class `𝒜` containing `gauss A 1`, the Gaussian
`A exp (-Σᵢ xᵢ²)`, for every `A > 0`. Then the condition is the
right angle: for a positive field value, a nonzero gradient and a unit normal, `F` holds exactly when the normal is
orthogonal to the gradient; and under it every atom of a tame density is the basin of its marked point, up to a set
of volume zero. The answer asks that the class contain the Gaussians of every width `a`; this statement asks only for
the width `a = 1`, a weaker hypothesis on the class. -/
theorem surface_law (hn : 2 ≤ n) {F : ℝ → EuclideanSpace ℝ (Fin n) → EuclideanSpace ℝ (Fin n) → Prop}
    {α : ℝ → ℝ → ℝ} (hF : SurfaceCondition F α) {𝒜 : Set ((Fin n → ℝ) → ℝ)}
    (hG : ∀ A : ℝ, 0 < A → gauss A 1 ∈ 𝒜) (hdet : Determining F 𝒜) :
    (∀ s : ℝ, 0 < s → ∀ g m : EuclideanSpace ℝ (Fin n), g ≠ 0 → ‖m‖ = 1 → (F s g m ↔ ⟪g, m⟫_ℝ = 0)) ∧
    (∀ f : (Fin n → ℝ) → ℝ, TameDensity f → ∀ (a : Fin n → ℝ) (Ω : Set (Fin n → ℝ)), IsAtom F f a Ω →
      ∀ᵐ x : Fin n → ℝ, (x ∈ Ω ↔ x ∈ AimProofs.Basins.basin (AimProofs.Basins.gradient f) a)) :=
  surface_law_of_angle hn hF.toAngleCondition hG hdet

end AimProofs.SurfaceLaw
