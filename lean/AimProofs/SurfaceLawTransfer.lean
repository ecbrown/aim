/- Copyright (C) 2026 Eric Brown -/
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Analysis.Calculus.ContDiff.Basic
import Mathlib.Topology.Homeomorph.Defs
import AimProofs.SurfaceLawProfile

/-!
# The surface law, part 3: from Euclidean space to coordinate space

The regions and the fields of the determination statements live on coordinate space `Fin n → ℝ`, with its flow and
its basins. The rigidity counterexamples are written on a real inner product space, where Mathlib has the gradient and
the angle. The two are one set with one topology and one volume. This module carries the facts the counterexamples
need through the linear homeomorphism `WithLp.toLp 2 : (Fin n → ℝ) → EuclideanSpace ℝ (Fin n)`.

* A defining function, a regular point, the frontier and regular openness are carried by a continuous linear
  equivalence (`isDefiningAt_comp_equiv`, `regularAt_preimage_equiv`).
* `egrad_comp_toLp`: the Euclidean gradient of a function composed with `toLp` is Mathlib's gradient.
* `TwoSidedAngle` and `OutwardAngle`: the two angle conditions on a boundary, written for every local defining
  function and the gradient vectors of the field and of the defining function.
* `twoSidedAngle_of_radialAngle`, `outwardAngle_of_radialAngle`: a region whose defining functions have gradients at a
  fixed angle with the radial direction satisfies both conditions for every radially decreasing field.
-/

open Filter Set InnerProductSpace
open scoped Topology

namespace AimProofs.SurfaceLaw

section Equiv

variable {X Y : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X] [NormedAddCommGroup Y] [NormedSpace ℝ Y]

/-- A local defining function is carried by a continuous linear equivalence. -/
theorem isDefiningAt_comp_equiv (T : X ≃L[ℝ] Y) {Ω : Set Y} {g : Y → ℝ} {x : X} :
    IsDefiningAt (T ⁻¹' Ω) (g ∘ T) x ↔ IsDefiningAt Ω g (T x) := by
  unfold IsDefiningAt
  have hmap : Tendsto T (𝓝 x) (𝓝 (T x)) := T.continuous.continuousAt
  have hmap' : Tendsto T.symm (𝓝 (T x)) (𝓝 x) := by
    have := T.symm.continuous.continuousAt (x := T x)
    rwa [ContinuousAt, T.symm_apply_apply] at this
  refine and_congr ?_ (and_congr Iff.rfl ?_)
  · have := T.contDiffAt_comp_iff (f := g) (x := T x) (n := 1)
    rwa [T.symm_apply_apply] at this
  · constructor
    · intro h
      have h' := hmap'.eventually h
      filter_upwards [h'] with y hy
      simpa using hy
    · intro h
      exact hmap.eventually h

/-- The regular boundary points of a preimage are the preimages of the regular boundary points. -/
theorem regularAt_preimage_equiv (T : X ≃L[ℝ] Y) {Ω : Set Y} {x : X} :
    RegularAt (T ⁻¹' Ω) x ↔ RegularAt Ω (T x) := by
  constructor
  · rintro ⟨g, hg, hne⟩
    refine ⟨g ∘ T.symm, ?_, ?_⟩
    · have : g = (g ∘ T.symm) ∘ T := by
        funext y
        simp
      rw [this] at hg
      exact (isDefiningAt_comp_equiv T).1 hg
    · intro h
      apply hne
      have hd : fderiv ℝ g x = (fderiv ℝ (g ∘ T.symm) (T x)).comp (T : X →L[ℝ] Y) := by
        have e : g = (g ∘ T.symm) ∘ T := by
          funext y
          simp
        conv_lhs => rw [e]
        exact T.comp_right_fderiv
      rw [hd, h]
      rfl
  · rintro ⟨g, hg, hne⟩
    refine ⟨g ∘ T, (isDefiningAt_comp_equiv T).2 hg, ?_⟩
    intro h
    apply hne
    have hd : fderiv ℝ (g ∘ T) x = (fderiv ℝ g (T x)).comp (T : X →L[ℝ] Y) := T.comp_right_fderiv
    rw [hd] at h
    ext v
    have := congrArg (fun L : X →L[ℝ] ℝ => L (T.symm v)) h
    simpa using this

end Equiv

section Euclid

variable {n : ℕ}

/-- The Euclidean gradient of a function composed with `toLp` is Mathlib's gradient on Euclidean space. -/
theorem egrad_comp_toLp (g : EuclideanSpace ℝ (Fin n) → ℝ) (x : Fin n → ℝ) :
    egrad (fun y : Fin n → ℝ => g (WithLp.toLp 2 y)) x = gradient g (WithLp.toLp 2 x) := by
  refine ext_inner_right ℝ fun w => ?_
  have key := inner_egrad (fun y : Fin n → ℝ => g (WithLp.toLp 2 y)) x (WithLp.ofLp w)
  rw [WithLp.toLp_ofLp] at key
  rw [key]
  have hT : fderiv ℝ (fun y : Fin n → ℝ => g (WithLp.toLp 2 y)) x =
      (fderiv ℝ g (WithLp.toLp 2 x)).comp
        (((EuclideanSpace.equiv (Fin n) ℝ).symm : (Fin n → ℝ) ≃L[ℝ] EuclideanSpace ℝ (Fin n)) :
          (Fin n → ℝ) →L[ℝ] EuclideanSpace ℝ (Fin n)) :=
    (EuclideanSpace.equiv (Fin n) ℝ).symm.comp_right_fderiv (f := g) (x := x)
  have hT' : fderiv ℝ (fun y : Fin n → ℝ => g (WithLp.toLp 2 y)) x (WithLp.ofLp w) =
      fderiv ℝ g (WithLp.toLp 2 x) w := by
    rw [hT]
    rfl
  rw [hT']
  unfold gradient
  rw [toDual_symm_apply]

/-- The angle condition, two-sided: for every local defining function `g` of `Ω` at a frontier point `x` where the
field `f` has a nonzero gradient, `|⟨∇g, ∇f⟩| = cos (α (f x) ‖∇f‖) ‖∇g‖ ‖∇f‖`. A defining function with a zero gradient
(as at a corner) satisfies it trivially. -/
def TwoSidedAngle (α : ℝ → ℝ → ℝ) (f : (Fin n → ℝ) → ℝ) (Ω : Set (Fin n → ℝ)) : Prop :=
  ∀ x ∈ frontier Ω, ∀ g : (Fin n → ℝ) → ℝ, IsDefiningAt Ω g x → egrad f x ≠ 0 →
    |⟪egrad g x, egrad f x⟫_ℝ| = Real.cos (α (f x) ‖egrad f x‖) * (‖egrad g x‖ * ‖egrad f x‖)

/-- The angle condition, outward: the same with the sign kept. The gradient of a defining function points out of the
region. -/
def OutwardAngle (θ : ℝ → ℝ → ℝ) (f : (Fin n → ℝ) → ℝ) (Ω : Set (Fin n → ℝ)) : Prop :=
  ∀ x ∈ frontier Ω, ∀ g : (Fin n → ℝ) → ℝ, IsDefiningAt Ω g x → egrad f x ≠ 0 →
    ⟪egrad g x, egrad f x⟫_ℝ = Real.cos (θ (f x) ‖egrad f x‖) * (‖egrad g x‖ * ‖egrad f x‖)

/-- A radial angle on Euclidean space is a radial angle on coordinate space. -/
theorem radialAngle_preimage {Ω : Set (EuclideanSpace ℝ (Fin n))} {θ : EuclideanSpace ℝ (Fin n) → ℝ}
    (h : RadialAngle Ω θ) {x : Fin n → ℝ} (hx : x ∈ frontier (WithLp.toLp 2 ⁻¹' Ω : Set (Fin n → ℝ)))
    {g : (Fin n → ℝ) → ℝ} (hg : IsDefiningAt (WithLp.toLp 2 ⁻¹' Ω : Set (Fin n → ℝ)) g x) :
    ⟪egrad g x, WithLp.toLp 2 x⟫_ℝ =
      Real.cos (θ (WithLp.toLp 2 x)) * (‖egrad g x‖ * ‖(WithLp.toLp 2 x : EuclideanSpace ℝ (Fin n))‖) := by
  set T : (Fin n → ℝ) ≃L[ℝ] EuclideanSpace ℝ (Fin n) := (EuclideanSpace.equiv (Fin n) ℝ).symm with hT
  have hTx : (T : (Fin n → ℝ) → EuclideanSpace ℝ (Fin n)) = WithLp.toLp 2 := rfl
  have hfr : T x ∈ frontier Ω := by
    have := T.toHomeomorph.preimage_frontier Ω
    have hx' : x ∈ T.toHomeomorph ⁻¹' frontier Ω := by
      rw [this]
      exact hx
    exact hx'
  have hg' : g = (g ∘ T.symm) ∘ T := by
    funext y
    simp
  have hdef : IsDefiningAt Ω (g ∘ T.symm) (T x) := by
    rw [hg'] at hg
    exact (isDefiningAt_comp_equiv T).1 hg
  have := h (T x) hfr (g ∘ T.symm) hdef
  have hE : egrad g x = gradient (g ∘ T.symm) (T x) := by
    conv_lhs => rw [hg']
    exact egrad_comp_toLp (g ∘ T.symm) x
  rw [hE]
  exact this

/-- **A radial angle gives the two-sided angle condition for a radially decreasing field.** Let the gradient of
every defining function of `Ω` make the angle `θ x` with the radial direction, and let the field `f` have gradient a
negative multiple of the radial vector. If `α` takes at each frontier point a value whose cosine is `|cos (θ x)|`, the
region satisfies the two-sided angle condition of `α` for `f`. -/
theorem twoSidedAngle_of_radialAngle {Ω : Set (EuclideanSpace ℝ (Fin n))}
    {θ : EuclideanSpace ℝ (Fin n) → ℝ} (h : RadialAngle Ω θ) {α : ℝ → ℝ → ℝ} {f : (Fin n → ℝ) → ℝ}
    (hf : ∀ x, ∃ c : ℝ, c < 0 ∧ egrad f x = c • (WithLp.toLp 2 x : EuclideanSpace ℝ (Fin n)))
    (hα : ∀ x : Fin n → ℝ, x ∈ frontier (WithLp.toLp 2 ⁻¹' Ω : Set (Fin n → ℝ)) → egrad f x ≠ 0 →
      Real.cos (α (f x) ‖egrad f x‖) = |Real.cos (θ (WithLp.toLp 2 x))|) :
    TwoSidedAngle α f (WithLp.toLp 2 ⁻¹' Ω : Set (Fin n → ℝ)) := by
  intro x hx g hg hne
  obtain ⟨c, hc, hfc⟩ := hf x
  have hrad := radialAngle_preimage h hx hg
  have hnorm : ‖egrad f x‖ = -c * ‖(WithLp.toLp 2 x : EuclideanSpace ℝ (Fin n))‖ := by
    rw [hfc, norm_smul, Real.norm_eq_abs, abs_of_neg hc]
  have hip : ⟪egrad g x, egrad f x⟫_ℝ = c * (Real.cos (θ (WithLp.toLp 2 x)) *
      (‖egrad g x‖ * ‖(WithLp.toLp 2 x : EuclideanSpace ℝ (Fin n))‖)) := by
    rw [hfc, real_inner_smul_right, hrad]
  rw [hip, hα x hx hne, hnorm, abs_mul, abs_mul, abs_mul, abs_of_neg hc, abs_of_nonneg (norm_nonneg _),
    abs_of_nonneg (norm_nonneg _)]
  ring

/-- **A radial angle gives the outward angle condition for a radially decreasing field**: the gradient of a defining
function points outward, the field decreases outward, so the cosine flips sign. -/
theorem outwardAngle_of_radialAngle {Ω : Set (EuclideanSpace ℝ (Fin n))}
    {θ : EuclideanSpace ℝ (Fin n) → ℝ} (h : RadialAngle Ω θ) {θ' : ℝ → ℝ → ℝ} {f : (Fin n → ℝ) → ℝ}
    (hf : ∀ x, ∃ c : ℝ, c < 0 ∧ egrad f x = c • (WithLp.toLp 2 x : EuclideanSpace ℝ (Fin n)))
    (hθ : ∀ x : Fin n → ℝ, x ∈ frontier (WithLp.toLp 2 ⁻¹' Ω : Set (Fin n → ℝ)) → egrad f x ≠ 0 →
      Real.cos (θ' (f x) ‖egrad f x‖) = -Real.cos (θ (WithLp.toLp 2 x))) :
    OutwardAngle θ' f (WithLp.toLp 2 ⁻¹' Ω : Set (Fin n → ℝ)) := by
  intro x hx g hg hne
  obtain ⟨c, hc, hfc⟩ := hf x
  have hrad := radialAngle_preimage h hx hg
  have hnorm : ‖egrad f x‖ = -c * ‖(WithLp.toLp 2 x : EuclideanSpace ℝ (Fin n))‖ := by
    rw [hfc, norm_smul, Real.norm_eq_abs, abs_of_neg hc]
  have hip : ⟪egrad g x, egrad f x⟫_ℝ = c * (Real.cos (θ (WithLp.toLp 2 x)) *
      (‖egrad g x‖ * ‖(WithLp.toLp 2 x : EuclideanSpace ℝ (Fin n))‖)) := by
    rw [hfc, real_inner_smul_right, hrad]
  rw [hip, hθ x hx hne, hnorm]
  ring

end Euclid

end AimProofs.SurfaceLaw
