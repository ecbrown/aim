/- Copyright (C) 2026 Eric Brown -/
/-
The Andreief identity for the squared modulus of a determinant of orbitals, and what follows for the numbers of
particles in regions. A determinant is the state assumed here (register G1, B3); its squared modulus divided by
`N!` is read as the joint probability of the particle positions (register B2). `α` may be space times spin.
-/
import Mathlib.MeasureTheory.Integral.Pi
import Mathlib.MeasureTheory.Measure.WithDensity
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import AimProofs.IndicesOverlap
import AimProofs.IndicesPerms

open MeasureTheory Set Matrix Complex ComplexConjugate Equiv Finset
open scoped ComplexOrder

namespace AimProofs.Indices

variable {α : Type*} [MeasurableSpace α] {μ : Measure α} {N : ℕ}

/-- The determinant of the orbitals at the points `x`, without the factor `1 / sqrt N!`. -/
noncomputable def slater (φ : Fin N → α → ℂ) (x : Fin N → α) : ℂ :=
  (Matrix.of fun i j => φ i (x j)).det

/-- A weight that is measurable and bounded. -/
structure Weight (μ : Measure α) (w : α → ℂ) : Prop where
  meas : AEStronglyMeasurable w μ
  bound : ∃ C : ℝ, ∀ y, ‖w y‖ ≤ C

/-- The overlap matrix of the orbitals with a weight. -/
noncomputable def wom (μ : Measure α) (φ : Fin N → α → ℂ) (w : α → ℂ) : Matrix (Fin N) (Fin N) ℂ :=
  Matrix.of fun a b => ∫ y, w y * (conj (φ a y) * φ b y) ∂μ

theorem integrable_weight {φ : Fin N → α → ℂ} (hφ : ∀ i, MemLp (φ i) 2 μ) {w : α → ℂ} (hw : Weight μ w)
    (a b : Fin N) : Integrable (fun y => w y * (conj (φ a y) * φ b y)) μ := by
  obtain ⟨C, hC⟩ := hw.bound
  exact (integrable_conj_mul hφ a b).bdd_mul hw.meas (Filter.Eventually.of_forall hC)

theorem weight_const (c : ℂ) : Weight μ (fun _ : α => c) :=
  ⟨aestronglyMeasurable_const, ‖c‖, fun _ => le_rfl⟩

theorem weight_indicator {A : Set α} (hA : MeasurableSet A) : Weight μ (A.indicator fun _ => (1 : ℂ)) := by
  refine ⟨aestronglyMeasurable_const.indicator hA, 1, fun y => ?_⟩
  exact (norm_indicator_le_norm_self _ _).trans (by simp)

theorem wom_one (φ : Fin N → α → ℂ) : wom μ φ (fun _ => 1) = aom μ φ univ := by
  ext a b
  simp [wom, aom]

theorem wom_indicator (φ : Fin N → α → ℂ) {A : Set α} (hA : MeasurableSet A) :
    wom μ φ (A.indicator fun _ => 1) = aom μ φ A := by
  ext a b
  simp only [wom, aom, of_apply]
  rw [← integral_indicator hA]
  congr 1
  funext y
  by_cases h : y ∈ A <;> simp [h]

variable [SigmaFinite μ]

theorem andreief_term {φ : Fin N → α → ℂ} (x : Fin N → α) (w : Fin N → α → ℂ) :
    (∏ j, w j (x j)) * (conj (slater φ x) * slater φ x)
      = ∑ σ : Perm (Fin N), ∑ τ : Perm (Fin N), ((Perm.sign σ : ℤ) : ℂ) * ((Perm.sign τ : ℤ) : ℂ)
          * ∏ j, w j (x j) * (conj (φ (σ j) (x j)) * φ (τ j) (x j)) := by
  simp only [slater, det_apply', of_apply, map_sum, map_mul, map_prod, map_intCast]
  rw [Finset.sum_mul_sum, Finset.mul_sum]
  refine Finset.sum_congr rfl fun σ _ => ?_
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun τ _ => ?_
  rw [Finset.prod_mul_distrib, Finset.prod_mul_distrib]
  ring

theorem integrable_andreief {φ : Fin N → α → ℂ} (hφ : ∀ i, MemLp (φ i) 2 μ) {w : Fin N → α → ℂ}
    (hw : ∀ j, Weight μ (w j)) :
    Integrable (fun x : Fin N → α => (∏ j, w j (x j)) * (conj (slater φ x) * slater φ x))
      (Measure.pi fun _ => μ) := by
  simp_rw [andreief_term]
  refine integrable_finsetSum _ fun σ _ => integrable_finsetSum _ fun τ _ => Integrable.const_mul ?_ _
  exact Integrable.fintype_prod (f := fun j y => w j y * (conj (φ (σ j) y) * φ (τ j) y))
    fun j => integrable_weight hφ (hw j) _ _

/-- **Andreief identity with a separate weight for each particle.** -/
theorem andreief_weights {φ : Fin N → α → ℂ} (hφ : ∀ i, MemLp (φ i) 2 μ) {w : Fin N → α → ℂ}
    (hw : ∀ j, Weight μ (w j)) :
    ∫ x, (∏ j, w j (x j)) * (conj (slater φ x) * slater φ x) ∂(Measure.pi fun _ => μ)
      = ∑ σ : Perm (Fin N), ∑ τ : Perm (Fin N), ((Perm.sign σ : ℤ) : ℂ) * ((Perm.sign τ : ℤ) : ℂ)
          * ∏ j, wom μ φ (w j) (σ j) (τ j) := by
  have hi : ∀ σ τ : Perm (Fin N), Integrable (fun x : Fin N → α => ((Perm.sign σ : ℤ) : ℂ)
      * ((Perm.sign τ : ℤ) : ℂ) * ∏ j, w j (x j) * (conj (φ (σ j) (x j)) * φ (τ j) (x j)))
      (Measure.pi fun _ => μ) := fun σ τ =>
    (Integrable.fintype_prod (f := fun j y => w j y * (conj (φ (σ j) y) * φ (τ j) y))
      fun j => integrable_weight hφ (hw j) _ _).const_mul _
  simp_rw [andreief_term]
  rw [integral_finsetSum _ fun σ _ => integrable_finsetSum _ fun τ _ => hi σ τ]
  refine Finset.sum_congr rfl fun σ _ => ?_
  rw [integral_finsetSum _ fun τ _ => hi σ τ]
  refine Finset.sum_congr rfl fun τ _ => ?_
  rw [integral_const_mul,
    integral_fintype_prod_eq_prod (fun j y => w j y * (conj (φ (σ j) y) * φ (τ j) y))]
  rfl

theorem sum_sign_prod (M : Matrix (Fin N) (Fin N) ℂ) :
    ∑ σ : Perm (Fin N), ∑ τ : Perm (Fin N), ((Perm.sign σ : ℤ) : ℂ) * ((Perm.sign τ : ℤ) : ℂ)
        * ∏ j, M (σ j) (τ j) = (N.factorial : ℂ) * M.det := by
  have : ∀ σ : Perm (Fin N), ∑ τ : Perm (Fin N), ((Perm.sign σ : ℤ) : ℂ) * ((Perm.sign τ : ℤ) : ℂ)
        * ∏ j, M (σ j) (τ j) = M.det := by
    intro σ
    have h : (M.submatrix σ id).det = ∑ τ : Perm (Fin N), ((Perm.sign τ : ℤ) : ℂ) * ∏ j, M (σ j) (τ j) := by
      rw [← det_transpose, det_apply']
      simp
    have h' : ((Perm.sign σ : ℤ) : ℂ) * (M.submatrix σ id).det = M.det := by
      rw [det_permute, ← mul_assoc, ← Int.cast_mul, ← Units.val_mul, Int.units_mul_self]
      simp
    rw [← h', h, Finset.mul_sum]
    exact Finset.sum_congr rfl fun τ _ => by ring
  simp [this, Fintype.card_perm]

/-- **Andreief identity.** The integral of a product of equal one-particle weights against the squared modulus of
the determinant is `N!` times the determinant of the weighted overlap matrix. -/
theorem andreief {φ : Fin N → α → ℂ} (hφ : ∀ i, MemLp (φ i) 2 μ) {w : α → ℂ} (hw : Weight μ w) :
    ∫ x, (∏ j, w (x j)) * (conj (slater φ x) * slater φ x) ∂(Measure.pi fun _ => μ)
      = (N.factorial : ℂ) * (wom μ φ w).det := by
  rw [andreief_weights hφ (w := fun _ => w) fun _ => hw, sum_sign_prod]

/-- The determinant of orthonormal orbitals has squared norm `N!`. -/
theorem integral_normSq_slater {φ : Fin N → α → ℂ} (hφ : ∀ i, MemLp (φ i) 2 μ) (ho : Orthonormal' μ φ) :
    ∫ x, normSq (slater φ x) ∂(Measure.pi fun _ : Fin N => μ) = (N.factorial : ℝ) := by
  have h := andreief hφ (weight_const (μ := μ) 1)
  rw [wom_one, ho, det_one, mul_one] at h
  have e : ∀ x : Fin N → α, (∏ _j : Fin N, (1 : ℂ)) * (conj (slater φ x) * slater φ x)
      = ((normSq (slater φ x) : ℝ) : ℂ) := fun x => by
    rw [Finset.prod_const_one, one_mul, normSq_eq_conj_mul_self]
  simp_rw [e] at h
  rw [integral_complex_ofReal] at h
  exact_mod_cast h

/-- The joint distribution of the particle positions of the determinant: density `|det|^2 / N!`. -/
noncomputable def detLaw (μ : Measure α) (φ : Fin N → α → ℂ) : Measure (Fin N → α) :=
  (Measure.pi fun _ => μ).withDensity fun x => ENNReal.ofReal (normSq (slater φ x) / N.factorial)

theorem integrable_normSq_slater {φ : Fin N → α → ℂ} (hφ : ∀ i, MemLp (φ i) 2 μ) :
    Integrable (fun x => normSq (slater φ x)) (Measure.pi fun _ : Fin N => μ) := by
  refine ((integrable_andreief hφ (w := fun _ _ => 1) fun _ => weight_const 1).re).congr
    (Filter.Eventually.of_forall fun x => ?_)
  dsimp only
  rw [Finset.prod_const_one, one_mul, ← normSq_eq_conj_mul_self]
  rfl

theorem integral_detLaw {φ : Fin N → α → ℂ} (hφ : ∀ i, MemLp (φ i) 2 μ) (f : (Fin N → α) → ℂ) :
    ∫ x, f x ∂detLaw μ φ
      = (N.factorial : ℂ)⁻¹ * ∫ x, f x * (conj (slater φ x) * slater φ x) ∂(Measure.pi fun _ => μ) := by
  have hm : AEMeasurable (fun x => ENNReal.ofReal (normSq (slater φ x) / N.factorial))
      (Measure.pi fun _ : Fin N => μ) :=
    ((integrable_normSq_slater hφ).div_const _).aemeasurable.ennreal_ofReal
  rw [detLaw, integral_withDensity_eq_integral_toReal_smul₀ hm
    (Filter.Eventually.of_forall fun _ => ENNReal.ofReal_lt_top), ← integral_const_mul]
  congr 1
  funext x
  rw [ENNReal.toReal_ofReal (div_nonneg (normSq_nonneg _) (Nat.cast_nonneg _)), ← normSq_eq_conj_mul_self,
    Complex.real_smul]
  push_cast
  ring

/-- The distribution of a determinant of orthonormal orbitals is a probability measure. -/
theorem isProbabilityMeasure_detLaw {φ : Fin N → α → ℂ} (hφ : ∀ i, MemLp (φ i) 2 μ) (ho : Orthonormal' μ φ) :
    IsProbabilityMeasure (detLaw μ φ) := by
  constructor
  rw [detLaw, withDensity_apply _ MeasurableSet.univ, Measure.restrict_univ,
    ← ofReal_integral_eq_lintegral_ofReal ((integrable_normSq_slater hφ).div_const _)
      (Filter.Eventually.of_forall fun _ => div_nonneg (normSq_nonneg _) (Nat.cast_nonneg _)),
    integral_div, integral_normSq_slater hφ ho, div_self (by positivity), ENNReal.ofReal_one]

/-- **Expectation of a product of one-particle weights** in a determinant of orthonormal or other orbitals. -/
theorem integral_prod_detLaw {φ : Fin N → α → ℂ} (hφ : ∀ i, MemLp (φ i) 2 μ) {w : α → ℂ} (hw : Weight μ w) :
    ∫ x, ∏ j, w (x j) ∂detLaw μ φ = (wom μ φ w).det := by
  rw [integral_detLaw hφ, andreief hφ hw, ← mul_assoc, inv_mul_cancel₀, one_mul]
  exact_mod_cast N.factorial_ne_zero

/-- **Joint generating function of region counts.** For any finitely many measurable regions, overlapping or not,
and any complex `c`, the expectation of the product over particles of `1 + sum_a c_a [x_j in A_a]` is
`det (1 + sum_a c_a S^a)`. -/
theorem generating_function_regions {κ : Type*} [Fintype κ] {φ : Fin N → α → ℂ} (hφ : ∀ i, MemLp (φ i) 2 μ)
    (ho : Orthonormal' μ φ) (A : κ → Set α) (hA : ∀ a, MeasurableSet (A a)) (c : κ → ℂ) :
    ∫ x, ∏ j, (1 + ∑ a, c a * (A a).indicator (fun _ => (1 : ℂ)) (x j)) ∂detLaw μ φ
      = (1 + ∑ a, c a • aom μ φ (A a)).det := by
  have hw : Weight μ (fun y => 1 + ∑ a, c a * (A a).indicator (fun _ => (1 : ℂ)) y) := by
    refine ⟨aestronglyMeasurable_const.add (Finset.aestronglyMeasurable_fun_sum _ fun a _ =>
      (aestronglyMeasurable_const.indicator (hA a)).const_mul _), 1 + ∑ a, ‖c a‖, fun y => ?_⟩
    refine (norm_add_le _ _).trans (add_le_add (by simp) ((norm_sum_le _ _).trans
      (Finset.sum_le_sum fun a _ => ?_)))
    rw [norm_mul]
    exact mul_le_of_le_one_right (norm_nonneg _) ((norm_indicator_le_norm_self _ _).trans (by simp))
  rw [integral_prod_detLaw hφ hw]
  congr 1
  ext p q
  rw [Matrix.add_apply, ← ho, Matrix.sum_apply]
  simp only [wom, aom, of_apply, Matrix.smul_apply, smul_eq_mul, Measure.restrict_univ]
  have hi : ∀ a, Integrable (fun y => c a * ((A a).indicator (fun _ => (1 : ℂ)) y * (conj (φ p y) * φ q y))) μ :=
    fun a => (integrable_weight hφ (weight_indicator (hA a)) p q).const_mul _
  simp_rw [add_mul, one_mul, Finset.sum_mul, mul_assoc]
  rw [integral_add (integrable_conj_mul hφ p q) (integrable_finsetSum _ fun a _ => hi a),
    integral_finsetSum _ fun a _ => hi a]
  congr 1
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [integral_const_mul]
  congr 1
  have := congrFun (congrFun (wom_indicator (μ := μ) φ (hA a)) p) q
  simpa [wom, aom] using this

/-- **Generating function of the number of particles in a region**: the expectation of `z` to the power of that
number is `det (1 - S + z S)`. -/
theorem generating_function {φ : Fin N → α → ℂ} (hφ : ∀ i, MemLp (φ i) 2 μ) (ho : Orthonormal' μ φ)
    {A : Set α} [DecidablePred (· ∈ A)] (hA : MeasurableSet A) (z : ℂ) :
    ∫ x, z ^ (univ.filter fun j => x j ∈ A).card ∂detLaw μ φ
      = (1 - aom μ φ A + z • aom μ φ A).det := by
  have h := generating_function_regions hφ ho (fun _ : Unit => A) (fun _ => hA) (fun _ => z - 1)
  have e : ∀ x : Fin N → α, ∏ j, (1 + ∑ _a : Unit, (z - 1) * A.indicator (fun _ => (1 : ℂ)) (x j))
      = z ^ (univ.filter fun j => x j ∈ A).card := by
    intro x
    rw [← Finset.prod_const, Finset.prod_filter]
    refine Finset.prod_congr rfl fun j _ => ?_
    by_cases hj : x j ∈ A <;> simp [hj]
  simp_rw [e] at h
  rw [h]
  congr 1
  rw [Fintype.sum_unique, sub_smul, one_smul]
  abel

/-- Probability-weighted indicator of one particle: the chance that particle `j` is in `A` times `N`. -/
theorem integral_one_particle {φ : Fin N → α → ℂ} (hφ : ∀ i, MemLp (φ i) 2 μ) (ho : Orthonormal' μ φ)
    {A : Set α} (hA : MeasurableSet A) (j : Fin N) :
    (N : ℂ) * ∫ x, A.indicator (fun _ => (1 : ℂ)) (x j) ∂detLaw μ φ = (aom μ φ A).trace := by
  classical
  set w : Fin N → α → ℂ := fun l => if l = j then A.indicator (fun _ => 1) else fun _ => 1 with hw
  have hww : ∀ l, Weight μ (w l) := by
    intro l
    simp only [hw]
    split
    · exact weight_indicator hA
    · exact weight_const 1
  have e : ∀ x : Fin N → α, ∏ l, w l (x l) = A.indicator (fun _ => (1 : ℂ)) (x j) := by
    intro x
    rw [Finset.prod_eq_single j]
    · simp [hw]
    · intro l _ hl
      simp [hw, hl]
    · simp
  have s : ∀ σ : Perm (Fin N), ∑ τ : Perm (Fin N), ((Perm.sign σ : ℤ) : ℂ) * ((Perm.sign τ : ℤ) : ℂ)
      * ∏ l, wom μ φ (w l) (σ l) (τ l) = aom μ φ A (σ j) (σ j) := by
    intro σ
    have other : ∀ l, l ≠ j → ∀ a b, wom μ φ (w l) a b = (1 : Matrix (Fin N) (Fin N) ℂ) a b := by
      intro l hl a b
      rw [show w l = fun _ => 1 by simp [hw, hl], wom_one, ho]
    rw [Finset.sum_eq_single σ]
    · rw [Finset.prod_eq_single j]
      · rw [show w j = A.indicator (fun _ => 1) by simp [hw], wom_indicator φ hA, ← Int.cast_mul,
          ← Units.val_mul, Int.units_mul_self]
        simp
      · intro l _ hl
        rw [other l hl, one_apply_eq]
      · simp
    · intro τ _ hτ
      have : ∃ l, l ≠ j ∧ σ l ≠ τ l := by
        by_contra hc
        push Not at hc
        have h1 : σ⁻¹ * τ = 1 ∨ σ⁻¹ * τ = swap j j := perm_eq_one_or_swap _ fun l hl _ => by
          rw [Perm.mul_apply, ← hc l hl]
          simp
        rw [swap_self] at h1
        exact hτ (inv_mul_eq_one.1 (h1.elim id id)).symm
      obtain ⟨l, hl, hne⟩ := this
      rw [Finset.prod_eq_zero (mem_univ l), mul_zero]
      rw [other l hl, one_apply_ne hne]
    · simp
  simp_rw [← e]
  rw [integral_detLaw hφ, andreief_weights hφ hww, Finset.sum_congr rfl fun σ _ => s σ, mul_left_comm,
    sum_perm_one j fun a => aom μ φ A a a, ← mul_assoc, inv_mul_cancel₀, one_mul]
  · rfl
  · exact_mod_cast N.factorial_ne_zero

/-- Joint indicator of two distinct particles, times `N (N - 1)`. -/
theorem integral_two_particles {φ : Fin N → α → ℂ} (hφ : ∀ i, MemLp (φ i) 2 μ) (ho : Orthonormal' μ φ)
    {A B : Set α} (hA : MeasurableSet A) (hB : MeasurableSet B) {j k : Fin N} (hjk : j ≠ k) :
    ((N : ℂ) * ((N : ℂ) - 1))
        * ∫ x, A.indicator (fun _ => (1 : ℂ)) (x j) * B.indicator (fun _ => (1 : ℂ)) (x k) ∂detLaw μ φ
      = (aom μ φ A).trace * (aom μ φ B).trace - (aom μ φ A * aom μ φ B).trace := by
  classical
  set w : Fin N → α → ℂ := fun l => if l = j then A.indicator (fun _ => 1)
    else if l = k then B.indicator (fun _ => 1) else fun _ => 1 with hw
  have hww : ∀ l, Weight μ (w l) := by
    intro l
    simp only [hw]
    split
    · exact weight_indicator hA
    split
    · exact weight_indicator hB
    · exact weight_const 1
  have wj : w j = A.indicator (fun _ => 1) := by simp [hw]
  have wk : w k = B.indicator (fun _ => 1) := by simp [hw, hjk.symm]
  have e : ∀ x : Fin N → α, ∏ l, w l (x l)
      = A.indicator (fun _ => (1 : ℂ)) (x j) * B.indicator (fun _ => (1 : ℂ)) (x k) := by
    intro x
    rw [Fintype.prod_eq_mul j k hjk, wj, wk]
    intro l hl
    simp [hw, hl.1, hl.2]
  set h : Fin N → Fin N → ℂ := fun a b =>
    aom μ φ A a a * aom μ φ B b b - aom μ φ A a b * aom μ φ B b a with hh
  have s : ∀ σ : Perm (Fin N), ∑ τ : Perm (Fin N), ((Perm.sign σ : ℤ) : ℂ) * ((Perm.sign τ : ℤ) : ℂ)
      * ∏ l, wom μ φ (w l) (σ l) (τ l) = h (σ j) (σ k) := by
    intro σ
    have other : ∀ l, l ≠ j → l ≠ k → ∀ a b, wom μ φ (w l) a b = (1 : Matrix (Fin N) (Fin N) ℂ) a b := by
      intro l h1 h2 a b
      rw [show w l = fun _ => 1 by simp [hw, h1, h2], wom_one, ho]
    have value : ∀ τ : Perm (Fin N), (∀ l, l ≠ j → l ≠ k → τ l = σ l) →
        ∏ l, wom μ φ (w l) (σ l) (τ l) = aom μ φ A (σ j) (τ j) * aom μ φ B (σ k) (τ k) := by
      intro τ ht
      rw [Fintype.prod_eq_mul j k hjk, wj, wk, wom_indicator φ hA, wom_indicator φ hB]
      intro l hl
      rw [other l hl.1 hl.2, ht l hl.1 hl.2, one_apply_eq]
    have ne : σ ≠ σ * swap j k := by
      intro c
      have := congrArg (fun π : Perm (Fin N) => π j) c
      simp only [Perm.mul_apply, swap_apply_left] at this
      exact hjk (σ.injective this)
    rw [Fintype.sum_eq_add σ (σ * swap j k) ne]
    · rw [value σ fun _ _ _ => rfl, value (σ * swap j k) fun l h1 h2 => by
        rw [Perm.mul_apply, swap_apply_of_ne_of_ne h1 h2]]
      have s1 : ((Perm.sign σ : ℤ) : ℂ) * ((Perm.sign σ : ℤ) : ℂ) = 1 := by
        rw [← Int.cast_mul, ← Units.val_mul, Int.units_mul_self]
        simp
      have s2 : ((Perm.sign σ : ℤ) : ℂ) * ((Perm.sign (σ * swap j k) : ℤ) : ℂ) = -1 := by
        rw [Perm.sign_mul, Perm.sign_swap hjk, ← Int.cast_mul, ← Units.val_mul, ← mul_assoc,
          Int.units_mul_self]
        simp
      rw [s1, s2]
      simp only [Perm.mul_apply, swap_apply_left, swap_apply_right, hh]
      ring
    · intro τ hτ
      have : ∃ l, l ≠ j ∧ l ≠ k ∧ σ l ≠ τ l := by
        by_contra hc
        push Not at hc
        have h1 := perm_eq_one_or_swap (j := j) (k := k) (σ⁻¹ * τ) fun l a b => by
          rw [Perm.mul_apply, ← hc l a b]
          simp
        rcases h1 with h1 | h1
        · exact hτ.1 (inv_mul_eq_one.1 h1).symm
        · exact hτ.2 (by rw [← h1, mul_inv_cancel_left])
      obtain ⟨l, h1, h2, hne⟩ := this
      rw [Finset.prod_eq_zero (mem_univ l), mul_zero]
      rw [other l h1 h2, one_apply_ne hne]
  have h0 : ∀ a, h a a = 0 := fun a => by simp [hh]
  have total : ∑ a, ∑ b, h a b
      = (aom μ φ A).trace * (aom μ φ B).trace - (aom μ φ A * aom μ φ B).trace := by
    simp only [hh, Finset.sum_sub_distrib, trace, Matrix.diag, Matrix.mul_apply, Finset.sum_mul_sum]
  simp_rw [← e]
  rw [integral_detLaw hφ, andreief_weights hφ hww, Finset.sum_congr rfl fun σ _ => s σ, mul_left_comm,
    sum_perm_two hjk h h0, ← mul_assoc, inv_mul_cancel₀, one_mul, total]
  exact_mod_cast N.factorial_ne_zero

end AimProofs.Indices
