/- Copyright (C) 2026 Eric Brown -/
/-
The zero set of a real analytic function on `R^n` that is not identically zero has volume zero (induction on the
dimension: Fubini and isolated zeros on the line). Consequence for Gaussian densities: a nonnegative one that is
not identically zero is positive almost everywhere.
-/
import AimProofs.DensitiesModel
import Mathlib.Analysis.Analytic.IsolatedZeros
import Mathlib.MeasureTheory.Measure.Lebesgue.Basic
import Mathlib.MeasureTheory.Constructions.Pi

open Matrix Set Filter MeasureTheory
open scoped Topology

namespace AimProofs.Densities

/-- On the line: the zeros of an analytic function that is somewhere nonzero are countable, hence null. -/
theorem volume_zeros_line {f : ℝ → ℝ} (hf : AnalyticOnNhd ℝ f univ) {x : ℝ} (hx : f x ≠ 0) :
    volume {t | f t = 0} = 0 := by
  rcases hf.eqOn_zero_or_eventually_ne_zero_of_preconnected isPreconnected_univ with h | h
  · exact absurd (h (mem_univ x)) hx
  · have h' : {t | f t = 0}ᶜ ∈ codiscrete ℝ := h
    rw [mem_codiscrete'] at h'
    have d : IsDiscrete {t | f t = 0} := by
      have := h'.2
      rwa [compl_compl] at this
    have := d.to_subtype
    have c : {t | f t = 0}.Countable := countable_coe_iff.1 (TopologicalSpace.separableSpace_iff_countable.1 inferInstance)
    exact c.measure_zero volume

theorem analyticOnNhd_cons {n : ℕ} :
    AnalyticOnNhd ℝ (fun p : ℝ × (Fin n → ℝ) => (Fin.cons p.1 p.2 : Fin (n + 1) → ℝ)) univ := by
  intro p _
  refine analyticAt_pi_iff.2 fun i => ?_
  induction i using Fin.cases with
  | zero => simpa using analyticAt_fst
  | succ j =>
    simp only [Fin.cons_succ]
    exact ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin n => ℝ) j).analyticAt p.2).comp analyticAt_snd

/-- **The zero set of a nonzero real analytic function on `R^n` is null.** -/
theorem volume_zeros_of_analytic : ∀ {n : ℕ} {f : (Fin n → ℝ) → ℝ}, AnalyticOnNhd ℝ f univ → (∃ x, f x ≠ 0) →
    volume {x | f x = 0} = 0 := by
  intro n
  induction n with
  | zero =>
    rintro f - ⟨x, hx⟩
    have : {x : Fin 0 → ℝ | f x = 0} = ∅ :=
      eq_empty_of_forall_notMem fun y hy => hx (by rwa [Subsingleton.elim x y])
    rw [this, measure_empty]
  | succ n ih =>
    rintro f hf ⟨x, hx⟩
    set F : ℝ × (Fin n → ℝ) → ℝ := fun p => f (Fin.cons p.1 p.2) with hF
    have aF : AnalyticOnNhd ℝ F univ := hf.comp analyticOnNhd_cons (mapsTo_univ _ _)
    have cF : Continuous F := continuousOn_univ.1 aF.continuousOn
    have mS : MeasurableSet {p | F p = 0} := (isClosed_eq cF continuous_const).measurableSet
    -- for almost every `y` the function of the first coordinate is somewhere nonzero
    have base : volume {y : Fin n → ℝ | F (x 0, y) = 0} = 0 := by
      refine ih (f := fun y => F (x 0, y)) (fun y _ => ?_) ⟨Fin.tail x, ?_⟩
      · exact (aF (x 0, y) (mem_univ _)).comp (analyticAt_const.prod analyticAt_id)
      · simpa [F, Fin.cons_self_tail] using hx
    have prod0 : (volume.prod volume) {p : ℝ × (Fin n → ℝ) | F p = 0} = 0 := by
      have sw : (volume.prod volume) (Prod.swap ⁻¹' {p : ℝ × (Fin n → ℝ) | F p = 0}) =
          (volume.prod volume) {p : ℝ × (Fin n → ℝ) | F p = 0} :=
        (Measure.measurePreserving_swap (μ := (volume : Measure (Fin n → ℝ))) (ν := (volume : Measure ℝ))
          ).measure_preimage mS.nullMeasurableSet
      rw [← sw]
      refine Measure.measure_prod_null_of_ae_null (measurable_swap mS) ?_
      refine (measure_eq_zero_iff_ae_notMem.1 base).mono fun y hy => ?_
      refine volume_zeros_line (f := fun t => F (t, y)) (fun t _ => ?_) (x := x 0) hy
      have a : AnalyticAt ℝ (fun s : ℝ => (s, y)) t := analyticAt_id.prod analyticAt_const
      exact AnalyticAt.comp (g := F) (f := fun s : ℝ => (s, y)) (x := t) (aF _ (mem_univ _)) a
    have mp := volume_preserving_piFinSuccAbove (fun _ : Fin (n + 1) => ℝ) 0
    have e : {z : Fin (n + 1) → ℝ | f z = 0} =
        (MeasurableEquiv.piFinSuccAbove (fun _ : Fin (n + 1) => ℝ) 0) ⁻¹' {p | F p = 0} := by
      ext z
      have : (Fin.cons (z 0) (fun j => z j.succ) : Fin (n + 1) → ℝ) = z := Fin.cons_self_tail z
      simp [F, MeasurableEquiv.piFinSuccAbove, Fin.insertNthEquiv, Fin.removeNth, this]
    rw [e, mp.measure_preimage mS.nullMeasurableSet]
    exact prod0

namespace Orbitals

variable {n P M : ℕ} (S : Orbitals n P M)

/-- **Positivity almost everywhere**: nonnegative occupations and one point of nonzero density suffice. -/
theorem rho_ae_pos (occ : ∀ i, 0 ≤ S.occ i) (ne : ∃ x, S.rho x ≠ 0) : ∀ᵐ x : Fin n → ℝ, 0 < S.rho x :=
  (measure_eq_zero_iff_ae_notMem.1 (volume_zeros_of_analytic S.rho_analyticOnNhd ne)).mono fun x hx =>
    lt_of_le_of_ne (S.rho_nonneg occ x) (Ne.symm hx)

end Orbitals

/-! ### Occupation matrices -/

variable {n P M : ℕ}

/-- The value of contracted basis function `μ` with contraction coefficients `d`. -/
noncomputable def basisFn (g : Fin P → Prim n) (d : Fin M → Fin P → ℝ) (μ : Fin M) (x : Fin n → ℝ) : ℝ :=
  ∑ p, d μ p * (g p).value 0 x

/-- The density of an occupation matrix `D` in a contracted basis. -/
noncomputable def matrixDensity (g : Fin P → Prim n) (d : Fin M → Fin P → ℝ) (D : Matrix (Fin M) (Fin M) ℝ)
    (x : Fin n → ℝ) : ℝ := ∑ μ, ∑ ν, D μ ν * (basisFn g d μ x * basisFn g d ν x)

/-- **Every symmetric occupation matrix** gives an orbital density (spectral theorem); positive semidefinite ones give
nonnegative occupations. So the theorems of this file's class apply to all of them. -/
theorem exists_orbitals_of_matrix (g : Fin P → Prim n) (d : Fin M → Fin P → ℝ) {D : Matrix (Fin M) (Fin M) ℝ}
    (hD : D.IsHermitian) : ∃ S : Orbitals n P M, S.g = g ∧ S.rho = matrixDensity g d D ∧
      (D.PosSemidef → ∀ i, 0 ≤ S.occ i) := by
  set U : Matrix (Fin M) (Fin M) ℝ := (hD.eigenvectorUnitary : Matrix (Fin M) (Fin M) ℝ) with hU
  refine ⟨⟨g, fun i p => ∑ μ, U μ i * d μ p, hD.eigenvalues⟩, rfl, ?_, fun h => h.eigenvalues_nonneg⟩
  have entry : ∀ μ ν, D μ ν = ∑ i, hD.eigenvalues i * (U μ i * U ν i) := by
    intro μ ν
    have s := hD.spectral_theorem
    rw [Unitary.conjStarAlgAut_apply] at s
    conv_lhs => rw [s]
    rw [Matrix.mul_apply]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Matrix.mul_diagonal, Matrix.star_apply, star_trivial, hU]
    simp only [Function.comp, RCLike.ofReal_real_eq_id, id]
    ring
  funext x
  have orb : ∀ i, (⟨g, fun i p => ∑ μ, U μ i * d μ p, hD.eigenvalues⟩ : Orbitals n P M).orb i 0 x =
      ∑ μ, U μ i * basisFn g d μ x := by
    intro i
    simp only [Orbitals.orb, basisFn, Finset.sum_mul, Finset.mul_sum]
    rw [Finset.sum_comm]
    exact Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => by ring
  simp only [Orbitals.rho, matrixDensity, orb, entry, Finset.sum_mul]
  conv_rhs => arg 2; ext μ; rw [Finset.sum_comm]
  conv_rhs => rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [sq, Finset.sum_mul_sum, Finset.mul_sum]
  refine Finset.sum_congr rfl fun μ _ => ?_
  rw [Finset.mul_sum]
  exact Finset.sum_congr rfl fun ν _ => by ring

end AimProofs.Densities
