/- Copyright (C) 2026 Eric Brown -/
/-
Exact population identities for isotope pairs related by reflection.

These are measure-theoretic statements: the exchanged population follows from
change of variables under a measure-preserving involution, and normalization
is split over a disjoint pair of basin domains.
-/
module

public import Mathlib.MeasureTheory.Integral.Bochner.Set

public section

open MeasureTheory Set

namespace AimProofs.IsotopeReflection

variable {α : Type*} [MeasurableSpace α] {μ : Measure α}

/-- The population of a measurable spatial region under a density and measure. -/
noncomputable def basinPopulation (ρ : α → ℝ) (Ω : Set α) : ℝ :=
  ∫ x in Ω, ρ x ∂μ

theorem population_sum_of_partition
    {A B : Set α} (ρ : α → ℝ)
    (hρ : Integrable ρ μ)
    (hdisj : Disjoint A B)
    (hB : MeasurableSet B)
    (hcover : A ∪ B =ᵐ[μ] univ) :
    basinPopulation (μ := μ) ρ A + basinPopulation (μ := μ) ρ B = ∫ x, ρ x ∂μ := by
  have hparts := setIntegral_union hdisj hB (hρ.integrableOn) (hρ.integrableOn)
  rw [setIntegral_congr_set hcover, setIntegral_univ] at hparts
  exact hparts.symm

/--
For two reversed mass labels, reflection exchanges their densities. If the
reflection preserves the measure and exchanges the basin domains, the two
left-basin populations sum exactly to the normalized total population.

The density relation is stated as `ρrev (σ x) = ρ x`; the proof first uses the
change-of-variables theorem on the reflected basin and then partitions the
normalized integral into the two disjoint basins. The union cover and reflected
basin exchange are required only μ-almost everywhere, allowing null fixed-point
boundaries such as an interatomic surface.
-/
theorem reversed_pair_left_population_sum
    (σ : α ≃ᵐ α)
    (hσ : ∀ x, σ (σ x) = x)
    (hμ : MeasurePreserving σ μ μ)
    {A B : Set α}
    (hA : MeasurableSet A)
    (hB : MeasurableSet B)
    (hdisj : Disjoint A B)
    (hcover : A ∪ B =ᵐ[μ] univ)
    (hswap : σ ⁻¹' A =ᵐ[μ] B)
    (ρ ρrev : α → ℝ)
    (hρ : Integrable ρ μ)
    (hnorm : ∫ x, ρ x ∂μ = 1)
    (hmirror : ∀ x, ρrev (σ x) = ρ x) :
    basinPopulation (μ := μ) ρ A + basinPopulation (μ := μ) ρrev A = 1 := by
  have hprepre : σ ⁻¹' (σ ⁻¹' A) =ᵐ[μ] A := by
    filter_upwards [] with x
    change σ (σ x) ∈ A ↔ x ∈ A
    rw [hσ x]
  have hpreB : σ ⁻¹' B =ᵐ[μ] A := by
    calc
      σ ⁻¹' B =ᵐ[μ] σ ⁻¹' (σ ⁻¹' A) :=
        (hμ.quasiMeasurePreserving.preimage_ae_eq hswap).symm
      _ =ᵐ[μ] A := hprepre
  have hchangePre := hμ.setIntegral_preimage_emb σ.measurableEmbedding ρ B
  have hchange : ∫ x in A, ρ (σ x) ∂μ = ∫ x in B, ρ x ∂μ := by
    calc
      ∫ x in A, ρ (σ x) ∂μ = ∫ x in σ ⁻¹' B, ρ (σ x) ∂μ :=
        setIntegral_congr_set hpreB.symm
      _ = ∫ x in B, ρ x ∂μ := hchangePre
  have hrev : basinPopulation (μ := μ) ρrev A = basinPopulation (μ := μ) ρ B := by
    unfold basinPopulation
    calc
      ∫ x in A, ρrev x ∂μ = ∫ x in A, ρ (σ x) ∂μ := by
        apply setIntegral_congr_fun hA
        intro x _
        have hx := hmirror (σ x)
        rw [hσ x] at hx
        exact hx
      _ = ∫ x in B, ρ x ∂μ := hchange
  have hparts := population_sum_of_partition (μ := μ) (A := A) (B := B) ρ hρ hdisj hB hcover
  calc
    basinPopulation (μ := μ) ρ A + basinPopulation (μ := μ) ρrev A
        = basinPopulation (μ := μ) ρ A + basinPopulation (μ := μ) ρ B := by rw [hrev]
    _ = ∫ x, ρ x ∂μ := hparts
    _ = 1 := hnorm

/--
An invariant normalized density has exactly half of its population in either
basin when a measure-preserving involution exchanges the two basins μ-almost
everywhere and the basins cover the space μ-almost everywhere.
-/
theorem homonuclear_left_population_half
    (σ : α ≃ᵐ α)
    (hσ : ∀ x, σ (σ x) = x)
    (hμ : MeasurePreserving σ μ μ)
    {A B : Set α}
    (hA : MeasurableSet A)
    (hB : MeasurableSet B)
    (hdisj : Disjoint A B)
    (hcover : A ∪ B =ᵐ[μ] univ)
    (hswap : σ ⁻¹' A =ᵐ[μ] B)
    (ρ : α → ℝ)
    (hρ : Integrable ρ μ)
    (hnorm : ∫ x, ρ x ∂μ = 1)
    (hinvariant : ∀ x, ρ (σ x) = ρ x) :
    basinPopulation (μ := μ) ρ A = (1 / 2 : ℝ) := by
  have hprepre : σ ⁻¹' (σ ⁻¹' A) =ᵐ[μ] A := by
    filter_upwards [] with x
    change σ (σ x) ∈ A ↔ x ∈ A
    rw [hσ x]
  have hpreB : σ ⁻¹' B =ᵐ[μ] A := by
    calc
      σ ⁻¹' B =ᵐ[μ] σ ⁻¹' (σ ⁻¹' A) :=
        (hμ.quasiMeasurePreserving.preimage_ae_eq hswap).symm
      _ =ᵐ[μ] A := hprepre
  have hchangePre := hμ.setIntegral_preimage_emb σ.measurableEmbedding ρ B
  have hchange : ∫ x in A, ρ (σ x) ∂μ = ∫ x in B, ρ x ∂μ := by
    calc
      ∫ x in A, ρ (σ x) ∂μ = ∫ x in σ ⁻¹' B, ρ (σ x) ∂μ :=
        setIntegral_congr_set hpreB.symm
      _ = ∫ x in B, ρ x ∂μ := hchangePre
  have hleftRight : basinPopulation (μ := μ) ρ A = basinPopulation (μ := μ) ρ B := by
    unfold basinPopulation
    calc
      ∫ x in A, ρ x ∂μ = ∫ x in A, ρ (σ x) ∂μ := by
        apply setIntegral_congr_fun hA
        intro x _
        exact (hinvariant x).symm
      _ = ∫ x in B, ρ x ∂μ := hchange
  have hparts := population_sum_of_partition (μ := μ) (A := A) (B := B) ρ hρ hdisj hB hcover
  rw [hleftRight.symm] at hparts
  unfold basinPopulation at hparts ⊢
  nlinarith [hparts, hnorm]

end AimProofs.IsotopeReflection
