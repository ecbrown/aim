/-
Copyright (C) 2026 Eric C. Brown
SPDX-License-Identifier: MIT

The field energy of a pair density is its Coulomb energy.

`U ν a b w s = (1 / 8π) ∫ w ⟪E (a z) s, E (b z) s⟫ dν(z)` is the field-energy density at the point `s` of a family of pairs
of charges at `a z`, `b z` with signed weight `w z`. If the Coulomb energy converges absolutely, then `U` is integrable over
space, its integral is `(1/2) ∫ w / |a - b| dν`, and its integrals over the regions of any measurable partition of space,
overlaps and gaps of measure zero allowed, add up to that number. The regions need no regular boundary, and no surface term
appears.

This is a statement about exact integrals. It does not prove that the regions of a computed molecule are a partition, nor
that a program evaluates either side to any accuracy.
-/
import AimProofs.FieldOverlap
import Mathlib.MeasureTheory.Function.SpecialFunctions.Inner

namespace AimProofs

open Real MeasureTheory Set Filter
open scoped ENNReal RealInnerProductSpace

section General

variable {Z : Type*} [MeasurableSpace Z] {ν : Measure Z} [SFinite ν] {a b : Z → R3} {w : Z → ℝ}

/-- The pairs at zero distance carry no weight. -/
def Apart (ν : Measure Z) (a b : Z → R3) (w : Z → ℝ) : Prop := ∀ᵐ z ∂ν, w z ≠ 0 → a z ≠ b z

/-- The density in space of the field energy of the weighted pairs. -/
noncomputable def fieldDensity (ν : Measure Z) (a b : Z → R3) (w : Z → ℝ) (s : R3) : ℝ :=
  (8 * π)⁻¹ * ∫ z, w z * ⟪E (a z) s, E (b z) s⟫ ∂ν

omit [MeasurableSpace Z] in
lemma measurable_overlap (x y : R3) : Measurable fun s : R3 => ⟪E x s, E y s⟫ := by
  have h1 : Measurable fun s : R3 => E x s := by unfold E; fun_prop
  have h2 : Measurable fun s : R3 => E y s := by unfold E; fun_prop
  exact Measurable.inner (𝕜 := ℝ) h1 h2

omit [SFinite ν] in
lemma integrable_pairs (ha : Measurable a) (hb : Measurable b) (hw : Measurable w) (hne : Apart ν a b w)
    (h : Integrable (fun z => w z * ‖a z - b z‖⁻¹) ν) :
    Integrable (fun p : Z × R3 => w p.1 * ⟪E (a p.1) p.2, E (b p.1) p.2⟫) (ν.prod volume) := by
  have hE1 : Measurable fun p : Z × R3 => E (a p.1) p.2 := by unfold E; fun_prop
  have hE2 : Measurable fun p : Z × R3 => E (b p.1) p.2 := by unfold E; fun_prop
  have hm : Measurable fun p : Z × R3 => w p.1 * ⟪E (a p.1) p.2, E (b p.1) p.2⟫ :=
    (hw.comp measurable_fst).mul (Measurable.inner (𝕜 := ℝ) hE1 hE2)
  refine ⟨hm.aestronglyMeasurable, ?_⟩
  unfold HasFiniteIntegral
  rw [lintegral_prod _ hm.eNorm.aemeasurable]
  have bound : ∀ᵐ z ∂ν, ∫⁻ s : R3, ‖w z * ⟪E (a z) s, E (b z) s⟫‖ₑ
      ≤ ENNReal.ofReal (π ^ 3) * ‖w z * ‖a z - b z‖⁻¹‖ₑ := by
    filter_upwards [hne] with z hz
    rcases eq_or_ne (w z) 0 with h0 | h0
    · simp [h0]
    · have hab := hz h0
      simp only [eNorm_mul]
      rw [lintegral_const_mul _ (measurable_overlap (a z) (b z)).eNorm]
      calc ‖w z‖ₑ * ∫⁻ s : R3, ‖⟪E (a z) s, E (b z) s⟫‖ₑ
          ≤ ‖w z‖ₑ * ENNReal.ofReal (π ^ 3 / ‖a z - b z‖) := by gcongr; exact lintegral_overlap_le hab
        _ = ENNReal.ofReal (π ^ 3) * (‖w z‖ₑ * ‖‖a z - b z‖⁻¹‖ₑ) := by
          rw [← ofReal_norm (‖a z - b z‖⁻¹), norm_of_nonneg (by positivity), div_eq_mul_inv,
            ENNReal.ofReal_mul (by positivity)]
          ring
  refine (lintegral_mono_ae bound).trans_lt ?_
  rw [lintegral_const_mul' _ _ ENNReal.ofReal_ne_top]
  exact ENNReal.mul_lt_top ENNReal.ofReal_lt_top h.2

/-- The field-energy density is integrable over space. -/
theorem integrable_fieldDensity (ha : Measurable a) (hb : Measurable b) (hw : Measurable w) (hne : Apart ν a b w)
    (h : Integrable (fun z => w z * ‖a z - b z‖⁻¹) ν) : Integrable (fieldDensity ν a b w) :=
  ((integrable_pairs ha hb hw hne h).integral_prod_right).const_mul _

/-- **The field energy over all space is the Coulomb energy of the pairs.** -/
theorem integral_fieldDensity (ha : Measurable a) (hb : Measurable b) (hw : Measurable w) (hne : Apart ν a b w)
    (h : Integrable (fun z => w z * ‖a z - b z‖⁻¹) ν) :
    ∫ s, fieldDensity ν a b w s = 1 / 2 * ∫ z, w z * ‖a z - b z‖⁻¹ ∂ν := by
  unfold fieldDensity
  rw [integral_const_mul, ← integral_integral_swap (f := fun z s => w z * ⟪E (a z) s, E (b z) s⟫)
    (integrable_pairs ha hb hw hne h)]
  have e : ∀ᵐ z ∂ν, ∫ s : R3, w z * ⟪E (a z) s, E (b z) s⟫ = 4 * π * (w z * ‖a z - b z‖⁻¹) := by
    filter_upwards [hne] with z hz
    rcases eq_or_ne (w z) 0 with h0 | h0
    · simp [h0]
    · rw [integral_const_mul, integral_overlap (hz h0)]
      ring
  rw [integral_congr_ae e, integral_const_mul]
  field_simp
  ring

/-- A measurable partition of space; gaps and overlaps of measure zero are allowed. The theorems take finitely many regions. -/
structure Partition {κ : Type*} (P : κ → Set R3) : Prop where
  measurable : ∀ k, MeasurableSet (P k)
  disjoint : Pairwise fun k l => AEDisjoint volume (P k) (P l)
  covers : ∀ᵐ s : R3, ∃ k, s ∈ P k

lemma sum_partition {κ : Type*} [Fintype κ] {P : κ → Set R3} (hP : Partition P) {f : R3 → ℝ} (hf : Integrable f) :
    ∑ k, ∫ s in P k, f s = ∫ s, f s := by
  have h := integral_iUnion_ae (μ := volume) (s := P) (fun k => (hP.measurable k).nullMeasurableSet) hP.disjoint
    hf.integrableOn
  rw [tsum_fintype] at h
  rw [← h]
  have cover : (⋃ k, P k) =ᵐ[volume] (univ : Set R3) := by
    refine ae_eq_univ.2 ?_
    have hc := hP.covers
    rw [ae_iff] at hc
    refine measure_mono_null (fun s hs => ?_) hc
    simpa using hs
  rw [setIntegral_congr_set cover, setIntegral_univ]

/-- **Closure of the field energy.** The field energies located in the basins add up to the Coulomb energy. -/
theorem sum_basin_fieldEnergy {κ : Type*} [Fintype κ] {P : κ → Set R3} (hP : Partition P) (ha : Measurable a)
    (hb : Measurable b) (hw : Measurable w) (hne : Apart ν a b w)
    (h : Integrable (fun z => w z * ‖a z - b z‖⁻¹) ν) :
    ∑ k, ∫ s in P k, fieldDensity ν a b w s = 1 / 2 * ∫ z, w z * ‖a z - b z‖⁻¹ ∂ν := by
  rw [sum_partition hP (integrable_fieldDensity ha hb hw hne h), integral_fieldDensity ha hb hw hne h]

end General

/-! ### A pair density -/

lemma ae_ne_pair : ∀ᵐ z : R3 × R3, z.1 ≠ z.2 := by
  rw [Measure.volume_eq_prod, Measure.ae_prod_iff_ae_ae]
  · refine Eventually.of_forall fun x => ?_
    filter_upwards [Measure.ae_ne volume x] with y hy using hy.symm
  · exact (measurableSet_eq_fun measurable_fst measurable_snd).compl

/-- The Coulomb energy of `ρ2` converges absolutely. -/
def CoulombFinite (ρ2 : R3 × R3 → ℝ) : Prop := Integrable fun z : R3 × R3 => ρ2 z * ‖z.1 - z.2‖⁻¹

/-- The Coulomb energy `∫∫ ρ2(x, y) / |x - y|`. -/
noncomputable def coulomb (ρ2 : R3 × R3 → ℝ) : ℝ := ∫ z : R3 × R3, ρ2 z * ‖z.1 - z.2‖⁻¹

/-- The field-energy density of a (signed) pair density. -/
noncomputable def pairField (ρ2 : R3 × R3 → ℝ) : R3 → ℝ := fieldDensity volume Prod.fst Prod.snd ρ2

theorem integrable_pairField {ρ2 : R3 × R3 → ℝ} (hm : Measurable ρ2) (h : CoulombFinite ρ2) :
    Integrable (pairField ρ2) :=
  integrable_fieldDensity measurable_fst measurable_snd hm (ae_ne_pair.mono fun _ hz _ => hz) h

/-- **Any pair density.** Over the basins of any partition, the field energy of a measurable pair density with finite
Coulomb energy adds up to half that Coulomb energy. The pair density may be signed (a cumulant, a hole). -/
theorem sum_basin_pairField {κ : Type*} [Fintype κ] {P : κ → Set R3} (hP : Partition P) {ρ2 : R3 × R3 → ℝ}
    (hm : Measurable ρ2) (h : CoulombFinite ρ2) :
    ∑ k, ∫ s in P k, pairField ρ2 s = 1 / 2 * coulomb ρ2 :=
  sum_basin_fieldEnergy hP measurable_fst measurable_snd hm (ae_ne_pair.mono fun _ hz _ => hz) h

end AimProofs
