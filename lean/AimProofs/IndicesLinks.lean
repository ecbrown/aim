/- Copyright (C) 2026 Eric Brown -/
/-
Consistency of the files of `Indices/` with one another and with the selectors of `POSTULATES.md` section S.
-/
import Mathlib.Algebra.Polynomial.Roots
import AimProofs.IndicesNCentre
import AimProofs.IndicesPairDensity

open MeasureTheory Set Matrix Complex ComplexConjugate Finset
open scoped ComplexOrder

namespace AimProofs.Indices

variable {α : Type*} [MeasurableSpace α] {μ : Measure α} [SigmaFinite μ] {N : ℕ} {φ : Fin N → α → ℂ}

/-- **Number distribution of a determinant.** The probability of finding exactly `n` particles in a region is that
of a sum of independent two-valued variables whose chances are the eigenvalues of the region's overlap matrix. -/
theorem number_distribution (hφ : ∀ i, MemLp (φ i) 2 μ) (ho : Orthonormal' μ φ) {A : Set α}
    [DecidablePred (· ∈ A)] (hA : MeasurableSet A) (n : ℕ) (hn : n ≤ N) :
    (detLaw μ φ).real {x | (univ.filter fun j => x j ∈ A).card = n}
      = bernoulliCount (aom_posSemidef hφ A).1.eigenvalues n := by
  have := isProbabilityMeasure_detLaw hφ ho
  set c : (Fin N → α) → ℕ := fun x => (univ.filter fun j => x j ∈ A).card with hc
  have mc : Measurable c := by
    have : c = fun x => ∑ j, if x j ∈ A then 1 else 0 := funext fun x => card_filter _ _
    rw [this]
    exact Finset.measurable_fun_sum _ fun j _ =>
      Measurable.ite (measurable_pi_apply j hA) measurable_const measurable_const
  have ms : ∀ m, MeasurableSet {x | c x = m} := fun m => mc (measurableSet_singleton m)
  have le : ∀ x, c x < N + 1 := fun x =>
    Nat.lt_succ_of_le ((card_filter_le _ _).trans_eq (by simp))
  have expand : ∀ z : ℂ, ∫ x, z ^ c x ∂detLaw μ φ
      = ∑ m ∈ range (N + 1), ((detLaw μ φ).real {x | c x = m} : ℂ) * z ^ m := by
    intro z
    have e : ∀ x, z ^ c x = ∑ m ∈ range (N + 1), {x | c x = m}.indicator (fun _ => z ^ m) x := by
      intro x
      rw [sum_eq_single (c x)]
      · rw [indicator_of_mem (show x ∈ {y | c y = c x} from rfl)]
      · intro m _ hm
        exact indicator_of_notMem (fun h : c x = m => hm h.symm) _
      · exact fun h => absurd (mem_range.2 (le x)) h
    simp_rw [e]
    rw [integral_finsetSum _ fun m _ => (integrable_const _).indicator (ms m)]
    refine sum_congr rfl fun m _ => ?_
    rw [integral_indicator_const _ (ms m), Complex.real_smul]
  set P : Polynomial ℂ := ∑ m ∈ range (N + 1), Polynomial.monomial m ((detLaw μ φ).real {x | c x = m} : ℂ) with hP
  set Q : Polynomial ℂ := ∑ m ∈ range (N + 1),
    Polynomial.monomial m (bernoulliCount (aom_posSemidef hφ A).1.eigenvalues m : ℂ) with hQ
  have eq : P = Q := by
    refine Polynomial.funext fun z => ?_
    simp only [hP, hQ, Polynomial.eval_finsetSum, Polynomial.eval_monomial]
    rw [← expand, hc, generating_function hφ ho hA, det_generating_coeffs (aom_posSemidef hφ A),
      Fintype.card_fin]
  have cf : ∀ f : ℕ → ℂ, (∑ m ∈ range (N + 1), Polynomial.monomial m (f m)).coeff n = f n := by
    intro f
    rw [Polynomial.finsetSum_coeff]
    simp only [Polynomial.coeff_monomial, Finsupp.single_apply]
    rw [sum_ite_eq', if_pos (Finset.mem_range.2 (Nat.lt_succ_of_le hn))]
  have := congrArg (fun R : Polynomial ℂ => R.coeff n) eq
  simp only [hP, hQ] at this
  rw [cf fun m => ((detLaw μ φ).real {x | c x = m} : ℂ),
    cf fun m => (bernoulliCount (aom_posSemidef hφ A).1.eigenvalues m : ℂ)] at this
  exact ofReal_injective this

/-- The first two cumulants built from the overlap matrix are the population and number variance of the
determinant. -/
theorem cumulants_are_statistics (hφ : ∀ i, MemLp (φ i) 2 μ) (ho : Orthonormal' μ φ) {A : Set α}
    (hA : MeasurableSet A) :
    deriv (cgf' (aom_posSemidef hφ A).1.eigenvalues) 0 = pop (detLaw μ φ) A
      ∧ deriv (deriv (cgf' (aom_posSemidef hφ A).1.eigenvalues)) 0 = ncov (detLaw μ φ) A A := by
  obtain ⟨_, c1, c2, _⟩ := region_cumulants (aom_posSemidef hφ A) (one_sub_aom_posSemidef hφ ho hA)
  constructor
  · apply ofReal_injective
    rw [c1, pop_detLaw hφ ho hA]
  · apply ofReal_injective
    rw [c2, ncov_detLaw hφ ho hA hA, inter_self, trace_sub]

/-- The two-centre cumulant of disjoint regions is the number covariance of the determinant. -/
theorem cumulant_two_is_ncov (hφ : ∀ i, MemLp (φ i) 2 μ) (ho : Orthonormal' μ φ) {A B : Set α}
    (hA : MeasurableSet A) (hB : MeasurableSet B) (h : Disjoint A B) :
    deriv (fun s => deriv (fun u => cgf3 (aom μ φ A) (aom μ φ B) 0 s u 0) 0) 0 = ncov (detLaw μ φ) A B := by
  rw [cumulant_two (aom_isHermitian φ A)]
  have := congrArg Complex.re (ncov_detLaw hφ ho hA hB)
  rw [ofReal_re, h.inter_eq] at this
  have z : aom μ φ (∅ : Set α) = 0 := by
    ext i j
    simp [aom]
  rw [this, z, trace_zero, zero_sub, neg_re]

/-- The three-centre cumulant of a determinant in overlap matrices. -/
theorem cumulant_three_detLaw (A B C : Set α) :
    deriv (fun s => deriv (fun u => deriv (fun v => cgf3 (aom μ φ A) (aom μ φ B) (aom μ φ C) s u v) 0) 0) 0
      = 2 * (aom μ φ A * aom μ φ B * aom μ φ C).trace.re := by
  rw [cumulant_three (aom_isHermitian φ A) (aom_isHermitian φ B),
    three_centre_re (aom_isHermitian φ A) (aom_isHermitian φ B) (aom_isHermitian φ C)]

/-- For the basins of any selector for which S3 holds, the sum rule of a determinant follows. -/
theorem sum_rule_selector {State G T I : Type*} [Fintype I] [DecidableEq I]
    (sel : AimProofs.Select.Selector State G T I) {s : State} (h : sel.Partition s)
    {ψ : Fin N → AimProofs.Select.Space → ℂ} (hψ : ∀ i, MemLp (ψ i) 2 volume) (ho : Orthonormal' volume ψ)
    (a : I) : loc (detLaw volume ψ) (sel.basin s a)
        + 1 / 2 * ∑ b ∈ univ.erase a, deloc (detLaw volume ψ) (sel.basin s a) (sel.basin s b)
      = pop (detLaw volume ψ) (sel.basin s a) :=
  sum_rule_detLaw hψ ho (regionPartition_of_selector sel h) a

/-- With square-root weights the pair density keeps the exact contraction `(N - 1) rho`, `N = sum n`. -/
theorem sqrt_contraction {ι : Type*} [Fintype ι] [DecidableEq ι] {χ : ι → α → ℂ} (hχ : ∀ i, MemLp (χ i) 2 μ)
    (ho : Orthonormal' μ χ) {n g : ι → ℝ} (hs : ∀ i, g i ^ 2 = n i) (x : α) :
    ∫ y, pairForm n g χ x y ∂μ = (∑ i, n i - 1) * dens n χ x := by
  rw [contraction_pairForm hχ ho]
  have : (fun i => g i ^ 2) = n := funext hs
  rw [this]
  ring

/-- The hypothesis of a determinant with orthonormal orbitals can be met: one particle on one point. -/
theorem orthonormal_exists :
    ∃ χ : Fin 1 → Unit → ℂ, (∀ i, MemLp (χ i) 2 (Measure.dirac ())) ∧ Orthonormal' (Measure.dirac ()) χ := by
  refine ⟨fun _ _ => 1, fun _ => memLp_const _, ?_⟩
  ext i j
  rw [Subsingleton.elim i j]
  simp [aom]

end AimProofs.Indices
