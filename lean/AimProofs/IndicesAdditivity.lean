/- Copyright (C) 2026 Eric Brown -/
/-
Additivity of two-point region integrals (the pair terms of an interacting-quantum-atoms decomposition) over a
partition and over groups of regions. The kernel is any integrable function of two points; integrability of a
Coulomb-weighted pair density (register C3, F1) is assumed here, not shown.
-/
import Mathlib.MeasureTheory.Integral.Prod
import AimProofs.IndicesOverlap

open MeasureTheory Set Finset

namespace AimProofs.Indices

variable {α κ : Type*} [MeasurableSpace α] {μ : Measure α} [SFinite μ] {P : κ → Set α} {k : α × α → ℝ}

/-- The integral of a two-point kernel with the first point in `A` and the second in `B`. -/
noncomputable def pairInt (μ : Measure α) (k : α × α → ℝ) (A B : Set α) : ℝ :=
  ∫ z in A ×ˢ B, k z ∂μ.prod μ

/-- The two-point integral of two groups of regions with null overlaps is the sum over all pairs of members. -/
theorem pairInt_group (hk : Integrable k (μ.prod μ)) {G H : Finset κ} (hm : ∀ a, MeasurableSet (P a))
    (hd : Pairwise fun a b => AEDisjoint μ (P a) (P b)) :
    pairInt μ k (⋃ a ∈ G, P a) (⋃ b ∈ H, P b) = ∑ a ∈ G, ∑ b ∈ H, pairInt μ k (P a) (P b) := by
  have e : (⋃ a ∈ G, P a) ×ˢ (⋃ b ∈ H, P b) = ⋃ p : (G ×ˢ H : Finset (κ × κ)), P p.1.1 ×ˢ P p.1.2 := by
    ext z
    simp only [mem_prod, mem_iUnion, Subtype.exists, Finset.mem_product, Prod.exists, exists_prop]
    constructor
    · rintro ⟨⟨a, ha, h1⟩, b, hb, h2⟩
      exact ⟨a, b, ⟨ha, hb⟩, h1, h2⟩
    · rintro ⟨a, b, ⟨ha, hb⟩, h1, h2⟩
      exact ⟨⟨a, ha, h1⟩, b, hb, h2⟩
  have d : Pairwise (Function.onFun (AEDisjoint (μ.prod μ))
      fun p : (G ×ˢ H : Finset (κ × κ)) => P p.1.1 ×ˢ P p.1.2) := by
    intro p q h
    show (μ.prod μ) ((P p.1.1 ×ˢ P p.1.2) ∩ (P q.1.1 ×ˢ P q.1.2)) = 0
    rw [prod_inter_prod, Measure.prod_prod]
    by_cases c : p.1.1 = q.1.1
    · have : p.1.2 ≠ q.1.2 := fun c' => h (Subtype.ext (Prod.ext c c'))
      rw [show μ (P p.1.2 ∩ P q.1.2) = 0 from hd this, mul_zero]
    · rw [show μ (P p.1.1 ∩ P q.1.1) = 0 from hd c, zero_mul]
  rw [pairInt, e, integral_iUnion_ae (fun p => ((hm _).prod (hm _)).nullMeasurableSet) d hk.integrableOn,
    tsum_fintype, ← sum_product']
  exact sum_coe_sort (G ×ˢ H) fun p => pairInt μ k (P p.1) (P p.2)

/-- Over a partition the two-point integral over all space is the sum over all ordered pairs of regions. -/
theorem pairInt_partition [Fintype κ] (hk : Integrable k (μ.prod μ)) (hP : RegionPartition μ P) :
    ∫ z, k z ∂μ.prod μ = ∑ a, ∑ b, pairInt μ k (P a) (P b) := by
  rw [← pairInt_group hk hP.measurable hP.disjoint]
  have cover : (⋃ a ∈ (univ : Finset κ), P a) =ᵐ[μ] (Set.univ : Set α) := by
    refine ae_eq_univ.2 ?_
    have := hP.covers
    rw [ae_iff] at this
    refine measure_mono_null ?_ this
    intro x hx
    simpa using hx
  have : ((⋃ a ∈ (univ : Finset κ), P a) ×ˢ (⋃ a ∈ (univ : Finset κ), P a))
      =ᵐ[μ.prod μ] (Set.univ : Set (α × α)) := by
    rw [← univ_prod_univ]
    exact Measure.set_prod_ae_eq cover cover
  rw [pairInt, setIntegral_congr_set this, setIntegral_univ]

section Groups

variable [DecidableEq κ] (T : κ → ℝ) (M : κ → κ → ℝ)

/-- Self energy of a region: its one-region term plus the two-point term of the region with itself. -/
def eSelf (a : κ) : ℝ :=
  T a + M a a

/-- Interaction energy of two regions: the two ordered two-point terms. -/
def eInt (a b : κ) : ℝ :=
  M a b + M b a

theorem sum_sum_erase (G : Finset κ) (f : κ → κ → ℝ) :
    ∑ a ∈ G, ∑ b ∈ G, f a b = ∑ a ∈ G, f a a + ∑ a ∈ G, ∑ b ∈ G.erase a, f a b := by
  rw [← sum_add_distrib]
  exact sum_congr rfl fun a ha => (add_sum_erase G (f a) ha).symm

/-- **Self plus half the interactions** of a group equals all its one-region terms plus all ordered two-point terms
among its members. -/
theorem group_energy (G : Finset κ) :
    ∑ a ∈ G, eSelf T M a + 1 / 2 * ∑ a ∈ G, ∑ b ∈ G.erase a, eInt M a b
      = ∑ a ∈ G, T a + ∑ a ∈ G, ∑ b ∈ G, M a b := by
  have swap : ∑ a ∈ G, ∑ b ∈ G.erase a, M b a = ∑ a ∈ G, ∑ b ∈ G.erase a, M a b := by
    refine sum_comm' fun a b => ?_
    simp only [mem_erase, ne_eq]
    exact ⟨fun ⟨h1, h2, h3⟩ => ⟨⟨Ne.symm h2, h1⟩, h3⟩, fun ⟨⟨h1, h2⟩, h3⟩ => ⟨h2, Ne.symm h1, h3⟩⟩
  rw [sum_sum_erase G M]
  simp only [eSelf, eInt, sum_add_distrib, swap]
  ring

/-- The interaction of two groups is the sum of the interactions of all pairs of their members. -/
theorem group_interaction (G H : Finset κ) :
    ∑ a ∈ G, ∑ b ∈ H, M a b + ∑ b ∈ H, ∑ a ∈ G, M b a = ∑ a ∈ G, ∑ b ∈ H, eInt M a b := by
  rw [sum_comm (s := H)]
  simp only [eInt, sum_add_distrib]

/-- **Group decomposition of a whole.** If the regions are split into disjoint groups `Q g` that exhaust them, the
total of one-region and two-point terms is the sum of the group self energies plus half the sum of the interactions
of distinct groups. -/
theorem total_by_groups [Fintype κ] {γ : Type*} [Fintype γ] [DecidableEq γ] (grp : κ → γ) :
    let TG : γ → ℝ := fun g => ∑ a with grp a = g, T a
    let MG : γ → γ → ℝ := fun g h => ∑ a with grp a = g, ∑ b with grp b = h, M a b
    ∑ g, eSelf TG MG g + 1 / 2 * ∑ g, ∑ h ∈ univ.erase g, eInt MG g h = ∑ a, T a + ∑ a, ∑ b, M a b := by
  intro TG MG
  rw [group_energy TG MG univ]
  congr 1
  · exact sum_fiberwise _ grp T
  · simp only [MG]
    rw [← sum_fiberwise univ grp fun a => ∑ b, M a b]
    refine sum_congr rfl fun g _ => ?_
    rw [sum_comm]
    refine sum_congr rfl fun a _ => ?_
    exact sum_fiberwise _ grp (M a)

end Groups

end AimProofs.Indices
