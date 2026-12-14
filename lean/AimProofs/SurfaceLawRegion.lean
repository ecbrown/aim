/- Copyright (C) 2026 Eric Brown -/
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Analysis.InnerProductSpace.Calculus
import Mathlib.Analysis.Calculus.FDeriv.Equiv
import AimProofs.BasinsGradient

/-!
# The surface law, part 3: regions with a defining function at a boundary point

A boundary point of a region `Ω` is regular when `Ω` is, near the point, the set where one continuously
differentiable function is negative and that function has a derivative that is not zero. Such a function is a local
defining function. This module sets out the definitions and the facts about them that the rigidity and the
determination statements share. A defining function needs only a normed space. The Euclidean structure enters only to
read a derivative as a vector (`egrad`), the gradient of a function on coordinate space `Fin n → ℝ` as a point of
`EuclideanSpace ℝ (Fin n)`.

* `IsDefiningAt Ω g x`: `g` is continuously differentiable at `x`, vanishes there, and near `x` is negative exactly on
  `Ω`.
* `RegularAt Ω x`: some defining function at `x` has a derivative that is not zero.
* `IsDefiningAt.fderiv_eq_smul`: the derivative of any defining function at `x` is a nonnegative multiple of that of
  one with a nonzero derivative, so the normal is fixed by the region.
* `egrad`, `inner_egrad`: the Euclidean gradient vector, and its pairing with a displacement.
-/

open Filter Set
open scoped Topology InnerProductSpace

namespace AimProofs.SurfaceLaw

section Generic

variable {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X]

/-- `g` is a local defining function of `Ω` at `x`: it is continuously differentiable at `x`, it vanishes at `x`, and
near `x` the region `Ω` is the set where `g` is negative. -/
def IsDefiningAt (Ω : Set X) (g : X → ℝ) (x : X) : Prop :=
  ContDiffAt ℝ 1 g x ∧ g x = 0 ∧ ∀ᶠ y in 𝓝 x, (y ∈ Ω ↔ g y < 0)

/-- A regular boundary point: it has a local defining function whose derivative is not zero. -/
def RegularAt (Ω : Set X) (x : X) : Prop :=
  ∃ g : X → ℝ, IsDefiningAt Ω g x ∧ fderiv ℝ g x ≠ 0

/-- Moving from a boundary point in a direction in which a defining function decreases enters the region. -/
theorem IsDefiningAt.eventually_mem {Ω : Set X} {g : X → ℝ} {x v : X} (h : IsDefiningAt Ω g x)
    (hv : fderiv ℝ g x v < 0) : ∀ᶠ t in 𝓝[>] (0 : ℝ), x + t • v ∈ Ω := by
  obtain ⟨hC, hx, hΩ⟩ := h
  have hd : DifferentiableAt ℝ g x := hC.differentiableAt_one
  have hline : HasDerivAt (fun t : ℝ => x + t • v) v 0 := by
    simpa using ((hasDerivAt_id (0 : ℝ)).smul_const v).const_add x
  have h1 : HasFDerivAt g (fderiv ℝ g x) (x + (0 : ℝ) • v) := by
    simpa using hd.hasFDerivAt
  have hcomp : HasDerivAt (fun t : ℝ => g (x + t • v)) (fderiv ℝ g x v) 0 :=
    h1.comp_hasDerivAt (0 : ℝ) hline
  have hneg : ∀ᶠ t in 𝓝[≠] (0 : ℝ), slope (fun t : ℝ => g (x + t • v)) 0 t < 0 :=
    (hasDerivAt_iff_tendsto_slope.1 hcomp).eventually (gt_mem_nhds hv)
  have hneg' : ∀ᶠ t in 𝓝[>] (0 : ℝ), slope (fun t : ℝ => g (x + t • v)) 0 t < 0 :=
    hneg.filter_mono (nhdsWithin_mono _ fun t ht => ne_of_gt ht)
  have hcont : Tendsto (fun t : ℝ => x + t • v) (𝓝[>] (0 : ℝ)) (𝓝 x) := by
    have h0 : Tendsto (fun t : ℝ => x + t • v) (𝓝 (0 : ℝ)) (𝓝 (x + (0 : ℝ) • v)) :=
      hline.continuousAt.tendsto
    simpa using h0.mono_left nhdsWithin_le_nhds
  filter_upwards [hneg', hcont.eventually hΩ, self_mem_nhdsWithin] with t ht hmem htpos
  rw [hmem]
  have htpos' : (0 : ℝ) < t := htpos
  rw [slope_def_field] at ht
  simp only [zero_smul, add_zero, hx, sub_zero] at ht
  have hmul : g (x + t • v) = g (x + t • v) / t * t := by field_simp
  rw [hmul]
  exact mul_neg_of_neg_of_pos ht htpos'

/-- Moving from a boundary point in a direction in which a defining function increases leaves the region. -/
theorem IsDefiningAt.eventually_notMem {Ω : Set X} {g : X → ℝ} {x v : X} (h : IsDefiningAt Ω g x)
    (hv : 0 < fderiv ℝ g x v) : ∀ᶠ t in 𝓝[>] (0 : ℝ), x + t • v ∉ Ω := by
  obtain ⟨hC, hx, hΩ⟩ := h
  have hd : DifferentiableAt ℝ g x := hC.differentiableAt_one
  have hline : HasDerivAt (fun t : ℝ => x + t • v) v 0 := by
    simpa using ((hasDerivAt_id (0 : ℝ)).smul_const v).const_add x
  have h1 : HasFDerivAt g (fderiv ℝ g x) (x + (0 : ℝ) • v) := by
    simpa using hd.hasFDerivAt
  have hcomp : HasDerivAt (fun t : ℝ => g (x + t • v)) (fderiv ℝ g x v) 0 :=
    h1.comp_hasDerivAt (0 : ℝ) hline
  have hpos : ∀ᶠ t in 𝓝[≠] (0 : ℝ), 0 < slope (fun t : ℝ => g (x + t • v)) 0 t :=
    (hasDerivAt_iff_tendsto_slope.1 hcomp).eventually (lt_mem_nhds hv)
  have hpos' : ∀ᶠ t in 𝓝[>] (0 : ℝ), 0 < slope (fun t : ℝ => g (x + t • v)) 0 t :=
    hpos.filter_mono (nhdsWithin_mono _ fun t ht => ne_of_gt ht)
  have hcont : Tendsto (fun t : ℝ => x + t • v) (𝓝[>] (0 : ℝ)) (𝓝 x) := by
    have h0 : Tendsto (fun t : ℝ => x + t • v) (𝓝 (0 : ℝ)) (𝓝 (x + (0 : ℝ) • v)) :=
      hline.continuousAt.tendsto
    simpa using h0.mono_left nhdsWithin_le_nhds
  filter_upwards [hpos', hcont.eventually hΩ, self_mem_nhdsWithin] with t ht hmem htpos
  rw [hmem, not_lt]
  have htpos' : (0 : ℝ) < t := htpos
  rw [slope_def_field] at ht
  simp only [zero_smul, add_zero, hx, sub_zero] at ht
  have hmul : g (x + t • v) = g (x + t • v) / t * t := by field_simp
  rw [hmul]
  exact (mul_pos ht htpos').le

/-- **The normal is determined by the region.** If `g₀` is a defining function at `x` with a nonzero derivative, the
derivative of any defining function at `x` is a nonnegative multiple of it. -/
theorem IsDefiningAt.fderiv_eq_smul {Ω : Set X} {g g₀ : X → ℝ} {x : X} (h : IsDefiningAt Ω g x)
    (h₀ : IsDefiningAt Ω g₀ x) (n₀ : fderiv ℝ g₀ x ≠ 0) :
    ∃ c : ℝ, 0 ≤ c ∧ fderiv ℝ g x = c • fderiv ℝ g₀ x := by
  set ℓ := fderiv ℝ g x with hℓ
  set ℓ₀ := fderiv ℝ g₀ x with hℓ₀
  have hhalf : ∀ v : X, ℓ₀ v < 0 → ℓ v ≤ 0 := by
    intro v hv
    by_contra hpos
    rw [not_le] at hpos
    obtain ⟨t, ht₁, ht₂⟩ := ((h₀.eventually_mem hv).and (h.eventually_notMem hpos)).exists
    exact ht₂ ht₁
  obtain ⟨u₁, hu₁⟩ : ∃ u : X, ℓ₀ u ≠ 0 := by
    by_contra hcon
    exact n₀ (ContinuousLinearMap.ext fun v => by
      by_contra hv
      exact hcon ⟨v, hv⟩)
  set u : X := (ℓ₀ u₁)⁻¹ • u₁ with hu
  have hℓ₀u : ℓ₀ u = 1 := by
    rw [hu, map_smul, smul_eq_mul, inv_mul_cancel₀ hu₁]
  -- the functional `ℓ` vanishes on the kernel of `ℓ₀`
  have hker : ∀ w : X, ℓ₀ w = 0 → ℓ w = 0 := by
    intro w hw
    have one : ∀ w : X, ℓ₀ w = 0 → ℓ w ≤ 0 := by
      intro w hw
      have key : ∀ ε : ℝ, 0 < ε → ℓ w ≤ ε * ℓ u := by
        intro ε hε
        have h2 : ℓ₀ (w - ε • u) < 0 := by
          rw [map_sub, map_smul, hw, hℓ₀u, smul_eq_mul, mul_one, zero_sub, neg_lt_zero]
          exact hε
        have h3 := hhalf _ h2
        rw [map_sub, map_smul, smul_eq_mul] at h3
        linarith
      by_contra hpos
      rw [not_le] at hpos
      rcases le_or_gt (ℓ u) 0 with hnot | hu_pos
      · have := key 1 one_pos
        linarith
      · have hεpos : 0 < ℓ w / (2 * ℓ u) := div_pos hpos (mul_pos two_pos hu_pos)
        have := key _ hεpos
        have e : ℓ w / (2 * ℓ u) * ℓ u = ℓ w / 2 := by field_simp
        linarith
    have h1 := one w hw
    have h2 := one (-w) (by rw [map_neg, hw, neg_zero])
    rw [map_neg] at h2
    linarith
  have hℓeq : ℓ = (ℓ u) • ℓ₀ := by
    ext v
    have hv : ℓ₀ (v - (ℓ₀ v) • u) = 0 := by
      rw [map_sub, map_smul, hℓ₀u, smul_eq_mul, mul_one, sub_self]
    have := hker _ hv
    rw [map_sub, map_smul, smul_eq_mul] at this
    rw [show ((ℓ u) • ℓ₀) v = ℓ u * ℓ₀ v from rfl]
    linarith
  refine ⟨ℓ u, ?_, hℓeq⟩
  have h1 : ℓ₀ (-u) < 0 := by rw [map_neg, hℓ₀u]; norm_num
  have h2 := hhalf _ h1
  rw [map_neg] at h2
  linarith

/-- Near `x`, a frontier point of `Ω` is a zero of a defining function. -/
theorem IsDefiningAt.eventually_frontier_eq_zero {Ω : Set X} {g : X → ℝ} {x : X} (h : IsDefiningAt Ω g x) :
    ∀ᶠ y in 𝓝 x, y ∈ frontier Ω → g y = 0 := by
  obtain ⟨hC, -, hΩ⟩ := h
  have hC' : ∀ᶠ y in 𝓝 x, ContinuousAt g y :=
    (hC.eventually (by simp)).mono fun y hy => hy.continuousAt
  filter_upwards [hΩ.eventually_nhds, hC'] with y hΩy hCy hfr
  have hcl : y ∈ closure Ω := hfr.1
  have hnint : y ∉ interior Ω := hfr.2
  apply le_antisymm
  · by_contra hpos
    rw [not_le] at hpos
    have hev : ∀ᶠ z in 𝓝 y, 0 < g z := hCy.eventually (lt_mem_nhds hpos)
    have hnot : ∀ᶠ z in 𝓝 y, z ∉ Ω := by
      filter_upwards [hev, hΩy] with z hz hzΩ hmem
      exact absurd ((hzΩ.1 hmem)) (not_lt.2 hz.le)
    obtain ⟨z, hz, hzΩ⟩ := mem_closure_iff_nhds.1 hcl _ hnot
    exact hz hzΩ
  · by_contra hneg
    rw [not_le] at hneg
    have hev : ∀ᶠ z in 𝓝 y, g z < 0 := hCy.eventually (gt_mem_nhds hneg)
    have hin : ∀ᶠ z in 𝓝 y, z ∈ Ω := by
      filter_upwards [hev, hΩy] with z hz hzΩ
      exact hzΩ.2 hz
    exact hnint (mem_interior_iff_mem_nhds.2 hin)

/-- A differentiable curve in the frontier through `x`, followed from the right, has velocity in the kernel of the
derivative of a defining function at `x`. -/
theorem IsDefiningAt.fderiv_curve_eq_zero {Ω : Set X} {g : X → ℝ} {x : X} (hg : IsDefiningAt Ω g x)
    {c : ℝ → X} {w : X} (hc0 : c 0 = x) (hc : HasDerivWithinAt c w (Ici 0) 0)
    (hfr : ∀ᶠ s in 𝓝[≥] (0 : ℝ), c s ∈ frontier Ω) : fderiv ℝ g x w = 0 := by
  have hd : DifferentiableAt ℝ g x := hg.1.differentiableAt_one
  have h1 : HasFDerivAt g (fderiv ℝ g x) (c 0) := by
    rw [hc0]
    exact hd.hasFDerivAt
  have h2 : HasDerivWithinAt (g ∘ c) (fderiv ℝ g x w) (Ici 0) 0 := h1.comp_hasDerivWithinAt 0 hc
  have hcont : Tendsto c (𝓝[≥] (0 : ℝ)) (𝓝 x) := by
    rw [← hc0]
    exact hc.continuousWithinAt.tendsto
  have hz : ∀ᶠ s in 𝓝[≥] (0 : ℝ), g (c s) = 0 := by
    filter_upwards [hfr, hcont.eventually hg.eventually_frontier_eq_zero] with s hs hs2 using hs2 hs
  have h3 : HasDerivWithinAt (g ∘ c) 0 (Ici 0) 0 :=
    (hasDerivWithinAt_const (0 : ℝ) (Ici (0 : ℝ)) (0 : ℝ)).congr_of_eventuallyEq hz
      (by simp [hc0, hg.2.1])
  exact (uniqueDiffWithinAt_Ici (0 : ℝ)).eq_deriv _ h2 h3

end Generic

section Euclid

variable {n : ℕ}

/-- The gradient of a function on coordinate space `Fin n → ℝ`, read as a vector of Euclidean space: the coordinate
gradient `AimProofs.Basins.gradient`, with the Euclidean inner product on its coordinates. -/
noncomputable def egrad (g : (Fin n → ℝ) → ℝ) (x : Fin n → ℝ) : EuclideanSpace ℝ (Fin n) :=
  WithLp.toLp 2 (AimProofs.Basins.gradient g x)

/-- The Euclidean gradient pairs with a displacement `v` to give the derivative of `g` along `v`. -/
theorem inner_egrad (g : (Fin n → ℝ) → ℝ) (x v : Fin n → ℝ) :
    ⟪egrad g x, WithLp.toLp 2 v⟫_ℝ = fderiv ℝ g x v := by
  rw [AimProofs.Basins.fderiv_apply_eq_sum]
  simp [egrad, PiLp.inner_apply]

/-- The Euclidean gradient vanishes exactly where the derivative does. -/
theorem egrad_eq_zero_iff (g : (Fin n → ℝ) → ℝ) (x : Fin n → ℝ) : egrad g x = 0 ↔ fderiv ℝ g x = 0 := by
  constructor
  · intro h
    ext v
    rw [← inner_egrad, h, inner_zero_left]
    rfl
  · intro h
    have key : ∀ v : Fin n → ℝ, ⟪egrad g x, WithLp.toLp 2 v⟫_ℝ = 0 := fun v => by
      rw [inner_egrad, h]
      rfl
    have := key (WithLp.ofLp (egrad g x))
    rw [WithLp.toLp_ofLp] at this
    exact inner_self_eq_zero.1 this

end Euclid

end AimProofs.SurfaceLaw
