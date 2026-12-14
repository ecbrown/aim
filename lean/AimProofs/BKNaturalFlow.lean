/- Copyright (C) 2026 Eric Brown -/
/-
The reverse density-gradient derivative used by BK and the volume factors
for a star-shaped launch surface. Derivatives here are Euclidean coordinate
derivatives. The change of variables along the flow also requires a
transverse launch, unique crossings and coverage of the exterior basin.
-/
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Algebra.BigOperators.Field
import AimProofs.Selector

open Filter
open scoped BigOperators Topology

namespace AimProofs.BKNaturalFlow

variable {ι : Type*} [Fintype ι]

noncomputable def magnitude (g : ι → ℝ) : ℝ := Real.sqrt (∑ i, g i ^ 2)

noncomputable def reverseComponent (ε ρ : ℝ) (g : ι → ℝ) (i : ι) : ℝ :=
  -g i / (magnitude g + ε * ρ)

/-- Differentiate the Euclidean gradient norm along one coordinate. -/
theorem magnitude_hasDerivAt (a : ℝ → ι → ℝ) (g h : ι → ℝ)
    (h0 : a 0 = g) (ha : ∀ j, HasDerivAt (fun t => a t j) (h j) 0)
    (hn : 0 < magnitude g) :
    HasDerivAt (fun t => magnitude (a t)) ((∑ j, g j * h j) / magnitude g) 0 := by
  have hspos : 0 < ∑ j, g j ^ 2 := Real.sqrt_pos.mp hn
  have hsum : HasDerivAt (fun t => ∑ j, (a t j) ^ 2)
      (∑ j, 2 * (g j * h j)) 0 := by
    apply HasDerivAt.fun_sum
    intro j _
    apply ((ha j).pow 2).congr_deriv
    rw [h0]
    ring
  have hnonzero : (∑ j, (a 0 j)^2) ≠ 0 := by rw [h0]; exact hspos.ne'
  apply (hsum.sqrt hnonzero).congr_deriv
  rw [h0, ← Finset.mul_sum]
  change 2 * (∑ j, g j * h j) / (2 * magnitude g) = (∑ j, g j * h j) / magnitude g
  field_simp [hn.ne']

/-- Coordinate derivative of a component of the precisely regularized reverse flow. -/
theorem reverseComponent_hasDerivAt (a : ℝ → ι → ℝ) (d : ℝ → ℝ) (g h : ι → ℝ)
    (i : ι) (ε ρ : ℝ) (h0 : a 0 = g) (hd0 : d 0 = ρ)
    (ha : ∀ j, HasDerivAt (fun t => a t j) (h j) 0) (hd : HasDerivAt d (g i) 0)
    (hn : 0 < magnitude g) (hs : 0 < magnitude g + ε * ρ) :
    HasDerivAt (fun t => reverseComponent ε (d t) (a t) i)
      (-(h i) / (magnitude g + ε * ρ) +
       g i * ((∑ j, g j * h j) / magnitude g + ε * g i) / (magnitude g + ε * ρ)^2) 0 := by
  have hscale : HasDerivAt (fun t => magnitude (a t) + ε * d t)
      ((∑ j, g j * h j) / magnitude g + ε * g i) 0 :=
    HasDerivAt.add (magnitude_hasDerivAt a g h h0 ha hn) (hd.const_mul ε)
  have hnonzero : magnitude (a 0) + ε * d 0 ≠ 0 := by rw [h0,hd0]; exact hs.ne'
  apply (HasDerivAt.fun_div (HasDerivAt.neg (ha i)) hscale hnonzero).congr_deriv
  simp only [Pi.neg_apply, h0, hd0]
  field_simp [hs.ne']
  ring

/-- The quadratic form of the Hessian evaluated on the unit gradient. -/
noncomputable def normalCurvature (g : ι → ℝ) (H : ι → ι → ℝ) : ℝ :=
  ∑ i, ∑ j, (g i / magnitude g) * H i j * (g j / magnitude g)

/-- Sum the coordinate derivatives and obtain the expression in the BK C kernel. -/
theorem reverseDivergence_eq_rhs (g : ι → ℝ) (H : ι → ι → ℝ) (ε ρ : ℝ)
    (hH : ∀ i j, H i j = H j i)
    (hn : 0 < magnitude g) (hs : 0 < magnitude g + ε * ρ) :
    let N := magnitude g
    let S := N + ε * ρ
    (∑ i, (-H i i / S + g i * ((∑ j, g j * H j i) / N + ε * g i) / S^2)) =
      ((N / S) * (normalCurvature g H + ε * N) - ∑ i, H i i) / S := by
  let N := magnitude g
  let S := N + ε * ρ
  change (∑ i, (-H i i / S + g i * ((∑ j, g j * H j i) / N + ε * g i) / S^2)) =
    ((N / S) * (normalCurvature g H + ε * N) - ∑ i, H i i) / S
  have hn' : N ≠ 0 := hn.ne'
  have hs' : S ≠ 0 := hs.ne'
  have hsq : N^2 = ∑ i, g i^2 := Real.sq_sqrt (Real.sqrt_pos.mp hn).le
  have hc : normalCurvature g H * N = ∑ i, g i * ((∑ j, g j * H j i) / N) := by
    change (∑ i, ∑ j, (g i / N) * H i j * (g j / N)) * N =
      ∑ i, g i * ((∑ j, g j * H j i) / N)
    rw [Finset.sum_mul]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Finset.sum_mul, Finset.sum_div, Finset.mul_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [hH i j]
    field_simp [hn']
  have hnum : (∑ i, g i * ((∑ j, g j * H j i) / N + ε * g i)) =
      normalCurvature g H * N + ε * N^2 := by
    calc
      _ = (∑ i, g i * ((∑ j, g j * H j i) / N)) + ∑ i, ε * (g i)^2 := by
        rw [← Finset.sum_add_distrib]
        exact Finset.sum_congr rfl fun i _ => by ring
      _ = _ := by rw [← hc, ← Finset.mul_sum, hsq]
  have first : (∑ i, (-H i i / S)) = -(∑ i, H i i) / S := by
    rw [← Finset.sum_div, Finset.sum_neg_distrib]
  have second : (∑ i, (g i * ((∑ j, g j * H j i) / N + ε * g i) / S^2)) =
      (normalCurvature g H * N + ε * N^2) / S^2 := by
    rw [← Finset.sum_div, hnum]
  calc
    _ = (∑ i, (-H i i / S)) + ∑ i, (g i * ((∑ j, g j * H j i) / N + ε * g i) / S^2) :=
      Finset.sum_add_distrib
    _ = _ := by
      rw [first, second]
      field_simp [hs']
      ring

/-- Strict inward ascent is equivalent to positive reverse flux for a positive scale.
The normal may carry a positive area factor. -/
theorem reverse_flux_pos_iff (g n : ι → ℝ) (ε ρ : ℝ)
    (hs : 0 < magnitude g + ε * ρ) :
    0 < ∑ i, reverseComponent ε ρ g i * n i ↔ (∑ i, g i * n i) < 0 := by
  have terms : ∀ i, reverseComponent ε ρ g i * n i =
      -(g i * n i) / (magnitude g + ε * ρ) := by
    intro i
    unfold reverseComponent
    ring
  simp_rw [terms, ← Finset.sum_div, Finset.sum_neg_distrib, div_pos_iff_of_pos_right hs, neg_pos]

/-- At a regular boundary of a high-density region, an outward normal is a
positive multiple of the negative gradient. Its reverse flux is positive. -/
theorem reverse_flux_isodensity_pos (g : ι → ℝ) (ε ρ c : ℝ)
    (hn : 0 < magnitude g) (hs : 0 < magnitude g + ε * ρ) (hc : 0 < c) :
    0 < ∑ i, reverseComponent ε ρ g i * (-(c * g i)) := by
  apply (reverse_flux_pos_iff g (fun i => -(c * g i)) ε ρ hs).2
  have terms : ∀ i, g i * (-(c * g i)) = - (c * g i ^ 2) := fun i => by ring
  simp_rw [terms, Finset.sum_neg_distrib, ← Finset.mul_sum, neg_lt_zero]
  exact mul_pos hc (Real.sqrt_pos.mp hn)

/-- An oriented scalar triple product. -/
def triple (u v w : Fin 3 → ℝ) : ℝ :=
  u 0 * (v 1 * w 2 - v 2 * w 1) -
  u 1 * (v 0 * w 2 - v 2 * w 0) +
  u 2 * (v 0 * w 1 - v 1 * w 0)

/-- A radial graph over the unit sphere adds two angular derivative terms
to the spherical launch weight. Here t₁,t₂ are derivatives of the unit direction,
and d₁,d₂ are the derivatives of the radius in the same two directions. -/
theorem radialGraph_launchJacobian (v n t₁ t₂ : Fin 3 → ℝ) (R d₁ d₂ : ℝ) :
    triple v (fun i => R * t₁ i + d₁ * n i) (fun i => R * t₂ i + d₂ * n i) =
      R^2 * triple v t₁ t₂ + R * d₁ * triple v n t₂ + R * d₂ * triple v t₁ n := by
  simp only [triple]
  ring

/-- The exterior launch can be deformed while its inner core still has the usual
radial volume factor in solid-angle coordinates. -/
theorem radialCore_jacobian (n t₁ t₂ : Fin 3 → ℝ) (r : ℝ) :
    triple n (fun i => r * t₁ i) (fun i => r * t₂ i) =
      r^2 * triple n t₁ t₂ := by
  simpa using radialGraph_launchJacobian n n t₁ t₂ r 0 0

variable {κ : Type*}

/-- Fill the interval under a radial graph along each supplied direction. -/
def radialCore (a : κ → ℝ) (directions : Set (κ → ℝ)) (R : (κ → ℝ) → ℝ) : Set (κ → ℝ) :=
  {x | ∃ u ∈ directions, ∃ r, 0 ≤ r ∧ r < R u ∧ x = a + r • u}

/-- Every segment from the chosen center to a point in the core stays in the
core. The graph radius may vary arbitrarily with direction for this fact. -/
theorem radialCore_segment (a : κ → ℝ) (directions : Set (κ → ℝ)) (R : (κ → ℝ) → ℝ)
    {x : κ → ℝ} (hx : x ∈ radialCore a directions R) {t : ℝ} (ht₀ : 0 ≤ t) (ht₁ : t ≤ 1) :
    a + t • (x - a) ∈ radialCore a directions R := by
  obtain ⟨u, hu, r, hr₀, hr, rfl⟩ := hx
  refine ⟨u, hu, t * r, mul_nonneg ht₀ hr₀, (mul_le_of_le_one_left hr₀ ht₁).trans_lt hr, ?_⟩
  funext i
  simp only [Pi.add_apply, Pi.sub_apply, Pi.smul_apply, smul_eq_mul]
  ring

/-- The forward basin already includes a stationary attractor by its constant path. -/
theorem fixedPoint_mem_basin (V : Select.Space → Select.Space) (a : Select.Space) (ha : V a = 0) :
    a ∈ Select.basinOf V a := by
  refine ⟨fun _ => a, rfl, ?_, tendsto_const_nhds⟩
  intro t _
  simpa only [ha] using (hasDerivAt_const t a)

end AimProofs.BKNaturalFlow
