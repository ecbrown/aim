/- Copyright (C) 2026 Eric Brown -/
/-
**Property S3 for gradient flows** (`POSTULATES.md` section S, register F5 and F6): when do the basins of a
density's critical points cover space up to measure zero, without overlap?

`ae_basin_peak` is unconditional under the stated hypotheses on the density. `ae_basin_peak_of_converges` is
**conditional**: it assumes by name that almost every point has a trajectory with a limit.
-/
import Mathlib.Analysis.Calculus.InverseFunctionTheorem.FDeriv
import AimProofs.BasinsGradient
import AimProofs.SelectorJ0

open MeasureTheory Filter Set Metric Matrix
open scoped Topology

namespace AimProofs.Basins

variable {n : ℕ}

/-- The critical points of `ρ` at which `ρ` is positive. -/
def criticalSet (ρ : (Fin n → ℝ) → ℝ) : Set (Fin n → ℝ) :=
  {p | gradient ρ p = 0 ∧ 0 < ρ p}

/-- The critical points with positive density at which no direction has positive curvature. Under
nondegeneracy the Hessian there is negative definite (`peak_negDef`). -/
def peaks (ρ : (Fin n → ℝ) → ℝ) : Set (Fin n → ℝ) :=
  {p | p ∈ criticalSet ρ ∧ ¬ ∃ v, 0 < v ⬝ᵥ hessian ρ p *ᵥ v}

/-- Property S3 for a flow `V` and points `a i`: the basins are Borel, disjoint, and cover almost every point. -/
structure BasinPartition {I : Type*} (V : (Fin n → ℝ) → (Fin n → ℝ)) (a : I → (Fin n → ℝ)) : Prop where
  measurable : ∀ i, MeasurableSet (basin V (a i))
  disjoint : Pairwise fun i j => Disjoint (basin V (a i)) (basin V (a j))
  covers : ∀ᵐ x : Fin n → ℝ, ∃ i, x ∈ basin V (a i)

/-- For a once continuously differentiable flow and distinct points, only the covering is in question. -/
theorem basinPartition_of_covers {I : Type*} {V : (Fin n → ℝ) → (Fin n → ℝ)} (hV : ContDiff ℝ 1 V)
    {a : I → (Fin n → ℝ)} (ha : Function.Injective a) (h : ∀ᵐ x : Fin n → ℝ, ∃ i, x ∈ basin V (a i)) :
    BasinPartition V a :=
  ⟨fun _ => measurableSet_basin hV _, fun _ _ hij => basin_disjoint hV (ha.ne hij), h⟩

/-- **Conditional reduction.** Assume that almost every point has a trajectory of `∇ρ` with some limit. Then
almost every trajectory ends at a critical point without a direction of positive curvature. No hypothesis on
nondegeneracy, on the number of critical points or on behaviour at infinity is used beyond the assumption. -/
theorem ae_basin_peak_of_converges {ρ : (Fin n → ℝ) → ℝ} (h : ContDiff ℝ 2 ρ)
    (converges : ∀ᵐ x : Fin n → ℝ, ∃ p, x ∈ basin (gradient ρ) p) :
    ∀ᵐ x : Fin n → ℝ, ∃ p, gradient ρ p = 0 ∧ (¬ ∃ v, 0 < v ⬝ᵥ hessian ρ p *ᵥ v) ∧ x ∈ basin (gradient ρ) p := by
  have cV := contDiff_gradient h
  have null := volume_stable_zero cV {p | ∃ v, 0 < v ⬝ᵥ hessian ρ p *ᵥ v} fun p hp => hasUnstable_gradient h hp
  filter_upwards [converges, measure_eq_zero_iff_ae_notMem.1 null] with x ⟨p, hx⟩ good
  obtain ⟨γ, hγ, hl⟩ := hx
  exact ⟨p, eq_zero_of_tendsto hγ cV.continuous.continuousAt hl, fun up => good ⟨p, up, γ, hγ, hl⟩,
    γ, hγ, hl⟩

/-- Every point of positive density has a trajectory that ends at a critical point of at least that density. -/
theorem exists_basin_critical {ρ : (Fin n → ℝ) → ℝ} (h : ContDiff ℝ 2 ρ)
    (dec : Tendsto ρ (cocompact (Fin n → ℝ)) (𝓝 0)) (count : (criticalSet ρ).Countable) {x : Fin n → ℝ}
    (hx : 0 < ρ x) : ∃ p ∈ criticalSet ρ, ρ x ≤ ρ p ∧ x ∈ basin (gradient ρ) p := by
  obtain ⟨γ, hγ, R, hR⟩ := exists_traj_of_pos h dec hx
  have sub : {p | gradient ρ p = 0 ∧ ρ x ≤ ρ p} ⊆ criticalSet ρ := by
    intro q hq
    exact ⟨hq.1, lt_of_lt_of_le hx hq.2⟩
  obtain ⟨p, cp, le, hl⟩ := tendsto_critical_of_bounded h hγ hR (Set.Countable.mono sub count)
  exact ⟨p, ⟨cp, lt_of_lt_of_le hx le⟩, le, γ, hγ, hl⟩

/-- **S3 for a gradient flow.** Let `ρ` be twice continuously differentiable, positive almost everywhere,
vanishing at infinity, with countably many critical points where it is positive. Then almost every point lies in
the basin of a peak. -/
theorem ae_basin_peak {ρ : (Fin n → ℝ) → ℝ} (h : ContDiff ℝ 2 ρ) (pos : ∀ᵐ x : Fin n → ℝ, 0 < ρ x)
    (dec : Tendsto ρ (cocompact (Fin n → ℝ)) (𝓝 0)) (count : (criticalSet ρ).Countable) :
    ∀ᵐ x : Fin n → ℝ, ∃ p ∈ peaks ρ, x ∈ basin (gradient ρ) p := by
  have cV := contDiff_gradient h
  have null := volume_stable_zero cV {p | ∃ v, 0 < v ⬝ᵥ hessian ρ p *ᵥ v} fun p hp => hasUnstable_gradient h hp
  filter_upwards [pos, measure_eq_zero_iff_ae_notMem.1 null] with x hx good
  obtain ⟨p, cp, _, mem⟩ := exists_basin_critical h dec count hx
  exact ⟨p, ⟨cp, fun up => good ⟨p, up, mem⟩⟩, mem⟩

/-- **Unimodal densities** (this includes radially decreasing ones, and one dimension): if `a` is the only critical
point where `ρ` is positive, then every point of positive density lies in the basin of `a`. -/
theorem unimodal_basin {ρ : (Fin n → ℝ) → ℝ} (h : ContDiff ℝ 2 ρ)
    (dec : Tendsto ρ (cocompact (Fin n → ℝ)) (𝓝 0)) {a : Fin n → ℝ} (only : criticalSet ρ ⊆ {a}) :
    {x | 0 < ρ x} ⊆ basin (gradient ρ) a := by
  intro x hx
  obtain ⟨p, hp, _, mem⟩ := exists_basin_critical h dec ((countable_singleton a).mono only) hx
  rwa [mem_singleton_iff.1 (only hp)] at mem

/-- The same as a partition: label distinct points that include all peaks. -/
theorem basinPartition_of_peaks {I : Type*} {ρ : (Fin n → ℝ) → ℝ} (h : ContDiff ℝ 2 ρ)
    (pos : ∀ᵐ x : Fin n → ℝ, 0 < ρ x) (dec : Tendsto ρ (cocompact (Fin n → ℝ)) (𝓝 0))
    (count : (criticalSet ρ).Countable) {a : I → (Fin n → ℝ)} (ha : Function.Injective a)
    (all : peaks ρ ⊆ range a) : BasinPartition (gradient ρ) a := by
  refine basinPartition_of_covers (contDiff_gradient h) ha ((ae_basin_peak h pos dec count).mono ?_)
  rintro x ⟨p, hp, mem⟩
  obtain ⟨i, rfl⟩ := all hp
  exact ⟨i, mem⟩

/-- Every critical point with positive density is nondegenerate. -/
def Morse (ρ : (Fin n → ℝ) → ℝ) : Prop :=
  ∀ p ∈ criticalSet ρ, ∀ v, hessian ρ p *ᵥ v = 0 → v = 0

/-- Nondegenerate critical points are isolated, hence countably many. -/
theorem countable_criticalSet_of_morse {ρ : (Fin n → ℝ) → ℝ} (h : ContDiff ℝ 2 ρ) (m : Morse ρ) :
    (criticalSet ρ).Countable := by
  have iso : ∀ p : criticalSet ρ, ∃ U : Set (Fin n → ℝ), IsOpen U ∧ (p : Fin n → ℝ) ∈ U ∧
      ∀ q ∈ U, gradient ρ q = 0 → q = p := by
    intro p
    set L := (fderiv ℝ (gradient ρ) p : (Fin n → ℝ) →ₗ[ℝ] (Fin n → ℝ)) with hL
    have inj : Function.Injective L := by
      refine LinearMap.ker_eq_bot.1 (LinearMap.ker_eq_bot'.2 fun v hv => m p p.2 v ?_)
      rw [← fderiv_gradient]
      exact hv
    set e := (LinearEquiv.ofInjectiveEndo L inj).toContinuousLinearEquiv with he
    have s : HasStrictFDerivAt (gradient ρ) (e : (Fin n → ℝ) →L[ℝ] (Fin n → ℝ)) (p : Fin n → ℝ) := by
      have eq : (e : (Fin n → ℝ) →L[ℝ] (Fin n → ℝ)) = fderiv ℝ (gradient ρ) p := by
        ext v : 1
        rfl
      rw [eq]
      exact ContDiff.hasStrictFDerivAt (contDiff_gradient h) one_ne_zero
    obtain ⟨U, sub, hU, mem⟩ := _root_.mem_nhds_iff.1 s.eventually_left_inverse
    refine ⟨U, hU, mem, fun q hq zero => ?_⟩
    have a := sub hq
    have b := sub mem
    simp only [mem_setOf_eq] at a b
    rw [zero] at a
    rw [p.2.1] at b
    exact a.symm.trans b
  choose U hU mem only using iso
  obtain ⟨C, hC, cover⟩ := TopologicalSpace.isOpen_iUnion_countable U hU
  refine (hC.image Subtype.val).mono fun p hp => ?_
  have : p ∈ ⋃ q ∈ C, U q := by
    rw [cover]
    exact mem_iUnion.2 ⟨⟨p, hp⟩, mem _⟩
  obtain ⟨q, hq, hpq⟩ := mem_iUnion₂.1 this
  exact ⟨q, hq, (only q p hpq hp.1).symm⟩

/-- At a peak of a Morse density the Hessian is negative definite. -/
theorem peak_negDef {ρ : (Fin n → ℝ) → ℝ} (h : ContDiff ℝ 2 ρ) (m : Morse ρ) {p : Fin n → ℝ} (hp : p ∈ peaks ρ)
    {v : Fin n → ℝ} (hv : v ≠ 0) : v ⬝ᵥ hessian ρ p *ᵥ v < 0 := by
  obtain ⟨u, μ, orth, par, diag, ev⟩ := exists_diagonal (hessian ρ p) (hessian_isSymm h p)
  have unit : ∀ j, u j ≠ 0 := fun j z => by
    have := orth j j
    rw [z, zero_dotProduct, if_pos rfl] at this
    exact zero_ne_one this
  have neg : ∀ j, μ j < 0 := by
    intro j
    rcases lt_trichotomy (μ j) 0 with c | c | c
    · exact c
    · refine absurd (m p hp.1 (u j) ?_) (unit j)
      rw [ev, c, zero_smul]
    · refine absurd ⟨u j, ?_⟩ hp.2
      rw [ev, dotProduct_smul, orth, if_pos rfl, smul_eq_mul, mul_one]
      exact c
  have e : v ⬝ᵥ hessian ρ p *ᵥ v = ∑ j, μ j * (u j ⬝ᵥ v) ^ 2 := by
    rw [← par]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [diag]
    ring
  have some_ne : ∃ j, u j ⬝ᵥ v ≠ 0 := by
    by_contra c
    push Not at c
    refine hv (dotProduct_self_eq_zero.1 ?_)
    rw [← par]
    exact Finset.sum_eq_zero fun j _ => by rw [c, zero_mul]
  obtain ⟨j, hj⟩ := some_ne
  rw [e]
  refine Finset.sum_neg' (fun i _ => mul_nonpos_of_nonpos_of_nonneg (neg i).le (sq_nonneg _))
    ⟨j, Finset.mem_univ j, mul_neg_of_neg_of_pos (neg j) (lt_of_le_of_ne (sq_nonneg _) (pow_ne_zero 2 hj).symm)⟩

/-- **S3 for a Morse density**: positive almost everywhere, vanishing at infinity, with nondegenerate critical
points. Almost every point lies in the basin of a critical point with negative definite Hessian. -/
theorem ae_basin_max_of_morse {ρ : (Fin n → ℝ) → ℝ} (h : ContDiff ℝ 2 ρ) (pos : ∀ᵐ x : Fin n → ℝ, 0 < ρ x)
    (dec : Tendsto ρ (cocompact (Fin n → ℝ)) (𝓝 0)) (m : Morse ρ) :
    ∀ᵐ x : Fin n → ℝ, ∃ p, gradient ρ p = 0 ∧ (∀ v, v ≠ 0 → v ⬝ᵥ hessian ρ p *ᵥ v < 0) ∧
      x ∈ basin (gradient ρ) p := by
  refine (ae_basin_peak h pos dec (countable_criticalSet_of_morse h m)).mono ?_
  rintro x ⟨p, hp, mem⟩
  exact ⟨p, hp.1.1, fun v hv => peak_negDef h m hp hv, mem⟩

/-! ### Selectors of `POSTULATES.md` section S -/

/-- A partition in the sense above gives S3 for any selector with that flow and those attractors. -/
theorem partition_of_basinPartition {State G T I : Type*} (sel : Select.Selector State G T I) (s : State)
    (h : BasinPartition (sel.V s) (sel.attractor s)) : sel.Partition s := by
  have e : ∀ i, sel.basin s i = basin (sel.V s) (sel.attractor s i) := fun i => basinOf_eq_basin _ _
  refine ⟨fun i => e i ▸ h.measurable i, fun i j hij => ?_, h.covers.mono fun x ⟨i, hi⟩ => ⟨i, (e i).symm ▸ hi⟩⟩
  change AEDisjoint volume (sel.basin s i) (sel.basin s j)
  rw [e i, e j]
  exact (h.disjoint hij).aedisjoint

/-- **S3 for the J0 selector**, for a state whose `J⁰` is positive almost everywhere, vanishes at infinity, has
countably many critical points where positive, and whose peaks all lie at the (distinct) labelled nuclei. -/
theorem j0_partition {m : ℕ} (s : Select.DiracState m) (pos : ∀ᵐ x : Select.Space, 0 < Select.j0 s x)
    (dec : Tendsto (Select.j0 s) (cocompact Select.Space) (𝓝 0)) (count : (criticalSet (Select.j0 s)).Countable)
    (inj : Function.Injective s.nuclei) (all : peaks (Select.j0 s) ⊆ range s.nuclei) :
    (Select.j0Selector m).Partition s :=
  partition_of_basinPartition (Select.j0Selector m) s
    (basinPartition_of_peaks (Select.contDiff_j0 s) pos dec count inj all)

/-- With the nuclei as attractors, a nucleus at which `∇J⁰` does not vanish has an empty atom. -/
theorem j0_basin_empty_of_not_critical {m : ℕ} (s : Select.DiracState m) (i : Fin m)
    (h : gradient (Select.j0 s) (s.nuclei i) ≠ 0) : (Select.j0Selector m).basin s i = ∅ := by
  change Select.basinOf (gradient (Select.j0 s)) (s.nuclei i) = ∅
  rw [basinOf_eq_basin]
  exact basin_eq_empty (contDiff_gradient (Select.contDiff_j0 s)).continuous.continuousAt h

end AimProofs.Basins
