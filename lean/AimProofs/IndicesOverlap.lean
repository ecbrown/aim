/- Copyright (C) 2026 Eric Brown -/
/-
Atomic overlap matrices over a family of regions.

`α` is the space of one-particle coordinates (space, or space and spin) with a measure `μ`; `φ` is a finite family
of square integrable complex orbitals. Regions are measurable sets. A partition is assumed (register S3 for the
basins of a selector), never constructed.
-/
import Mathlib.MeasureTheory.Function.L2Space
import Mathlib.MeasureTheory.Integral.Bochner.Set
import Mathlib.Analysis.Matrix.PosDef
import Mathlib.Analysis.Complex.Order
import AimProofs.Selector

open MeasureTheory Set Matrix Complex ComplexConjugate
open scoped ComplexOrder

namespace AimProofs.Indices

variable {α : Type*} [MeasurableSpace α] {μ : Measure α} {ι : Type*}

/-- The overlap matrix of the orbitals over the region `A`: entry `i j` is the integral over `A` of
`conj (φ i) * φ j`. -/
noncomputable def aom (μ : Measure α) (φ : ι → α → ℂ) (A : Set α) : Matrix ι ι ℂ :=
  Matrix.of fun i j => ∫ x in A, conj (φ i x) * φ j x ∂μ

/-- The orbitals are orthonormal over all of space. -/
def Orthonormal' [DecidableEq ι] (μ : Measure α) (φ : ι → α → ℂ) : Prop :=
  aom μ φ univ = 1

/-- A finite family of regions that are measurable, overlap only in null sets and cover space up to a null set. -/
structure RegionPartition {κ : Type*} (μ : Measure α) (P : κ → Set α) : Prop where
  measurable : ∀ a, MeasurableSet (P a)
  disjoint : Pairwise fun a b => AEDisjoint μ (P a) (P b)
  covers : ∀ᵐ x ∂μ, ∃ a, x ∈ P a

theorem integrable_conj_mul {φ : ι → α → ℂ} (hφ : ∀ i, MemLp (φ i) 2 μ) (i j : ι) :
    Integrable (fun x => conj (φ i x) * φ j x) μ :=
  (hφ i).star.integrable_mul (hφ j)

/-- Overlap matrices are Hermitian. -/
theorem aom_isHermitian (φ : ι → α → ℂ) (A : Set α) : (aom μ φ A).IsHermitian := by
  refine IsHermitian.ext fun i j => ?_
  simp only [aom, of_apply, Complex.star_def, ← integral_conj, map_mul, Complex.conj_conj, mul_comm]

/-- The quadratic form of an overlap matrix is the integral over the region of the squared modulus of the
combination of orbitals. -/
theorem aom_quadratic [Fintype ι] {φ : ι → α → ℂ} (hφ : ∀ i, MemLp (φ i) 2 μ) (A : Set α) (v : ι → ℂ) :
    star v ⬝ᵥ (aom μ φ A *ᵥ v) = ((∫ x in A, normSq (∑ i, v i * φ i x) ∂μ : ℝ) : ℂ) := by
  rw [← integral_complex_ofReal]
  have h : ∀ x, ((normSq (∑ i, v i * φ i x) : ℝ) : ℂ)
      = ∑ i, ∑ j, conj (v i) * (v j * (conj (φ i x) * φ j x)) := by
    intro x
    rw [normSq_eq_conj_mul_self, map_sum, Finset.sum_mul_sum]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    rw [map_mul]
    ring
  have hi : ∀ i j, Integrable (fun x => conj (v i) * (v j * (conj (φ i x) * φ j x))) (μ.restrict A) :=
    fun i j => (((integrable_conj_mul hφ i j).restrict).const_mul _).const_mul _
  simp_rw [h]
  rw [integral_finsetSum _ fun i _ => integrable_finsetSum _ fun j _ => hi i j]
  simp only [dotProduct, mulVec, Pi.star_apply, Complex.star_def, Finset.mul_sum, aom, of_apply]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [integral_finsetSum _ fun j _ => hi i j]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [integral_const_mul, integral_const_mul]
  ring

/-- Overlap matrices are positive semidefinite. -/
theorem aom_posSemidef [Fintype ι] {φ : ι → α → ℂ} (hφ : ∀ i, MemLp (φ i) 2 μ) (A : Set α) :
    (aom μ φ A).PosSemidef := by
  refine PosSemidef.of_dotProduct_mulVec_nonneg (aom_isHermitian φ A) fun v => ?_
  rw [aom_quadratic hφ]
  exact_mod_cast integral_nonneg fun x => normSq_nonneg _

/-- Overlap matrices add over a finite family of measurable regions with null overlaps. -/
theorem aom_biUnion {κ : Type*} {φ : ι → α → ℂ} (hφ : ∀ i, MemLp (φ i) 2 μ) (P : κ → Set α) (s : Finset κ)
    (hm : ∀ a ∈ s, MeasurableSet (P a)) (hd : (s : Set κ).Pairwise fun a b => AEDisjoint μ (P a) (P b)) :
    aom μ φ (⋃ a ∈ s, P a) = ∑ a ∈ s, aom μ φ (P a) := by
  ext i j
  simp only [aom, of_apply, Matrix.sum_apply]
  rw [← Finset.set_biUnion_coe, biUnion_eq_iUnion, integral_iUnion_ae (s := fun a : (s : Set κ) => P a.1)
      (fun a => (hm a.1 a.2).nullMeasurableSet) (fun a b h => hd a.2 b.2 (Subtype.coe_ne_coe.2 h))
      (integrable_conj_mul hφ i j).integrableOn, tsum_fintype]
  exact Finset.sum_coe_sort s fun a => ∫ x in P a, conj (φ i x) * φ j x ∂μ

/-- Over a partition the overlap matrices sum to the Gram matrix of all space. -/
theorem sum_aom {κ : Type*} [Fintype κ] {φ : ι → α → ℂ} (hφ : ∀ i, MemLp (φ i) 2 μ) {P : κ → Set α}
    (hP : RegionPartition μ P) : ∑ a, aom μ φ (P a) = aom μ φ univ := by
  rw [← aom_biUnion hφ P Finset.univ (fun a _ => hP.measurable a) (hP.disjoint.set_pairwise _)]
  have cover : (⋃ a ∈ (Finset.univ : Finset κ), P a) =ᵐ[μ] (univ : Set α) := by
    refine ae_eq_univ.2 ?_
    have := hP.covers
    rw [ae_iff] at this
    refine measure_mono_null ?_ this
    intro x hx
    simpa using hx
  ext i j
  simp only [aom, of_apply]
  exact setIntegral_congr_set cover

/-- For orthonormal orbitals the overlap matrices of a partition sum to the unit matrix. -/
theorem sum_aom_eq_one {κ : Type*} [Fintype κ] [DecidableEq ι] {φ : ι → α → ℂ} (hφ : ∀ i, MemLp (φ i) 2 μ)
    (ho : Orthonormal' μ φ) {P : κ → Set α} (hP : RegionPartition μ P) : ∑ a, aom μ φ (P a) = 1 := by
  rw [sum_aom hφ hP, ho]

/-- A region and its complement have overlap matrices that sum to the Gram matrix. -/
theorem aom_add_compl {φ : ι → α → ℂ} (hφ : ∀ i, MemLp (φ i) 2 μ) {A : Set α} (hA : MeasurableSet A) :
    aom μ φ A + aom μ φ Aᶜ = aom μ φ univ := by
  ext i j
  simp only [aom, of_apply, Matrix.add_apply, Measure.restrict_univ]
  exact integral_add_compl hA (integrable_conj_mul hφ i j)

/-- For orthonormal orbitals the unit matrix minus an overlap matrix is positive semidefinite. -/
theorem one_sub_aom_posSemidef [Fintype ι] [DecidableEq ι] {φ : ι → α → ℂ} (hφ : ∀ i, MemLp (φ i) 2 μ)
    (ho : Orthonormal' μ φ) {A : Set α} (hA : MeasurableSet A) : (1 - aom μ φ A).PosSemidef := by
  rw [← ho, ← aom_add_compl hφ hA, add_sub_cancel_left]
  exact aom_posSemidef hφ _

/-- The basins of a selector for which S3 holds form a region partition of space. -/
theorem regionPartition_of_selector {State G T I : Type*} (sel : AimProofs.Select.Selector State G T I)
    {s : State} (h : sel.Partition s) : RegionPartition volume (sel.basin s) :=
  ⟨h.measurable, h.disjoint, h.covers⟩

end AimProofs.Indices
