/- Copyright (C) 2026 Eric Brown -/
/-
One-particle matrices in natural-orbital form and pair densities built from them. With all weights 1 this is the
exact pair density of a determinant. With occupations `n` and exchange weights `g` it covers the approximations
built from natural orbitals: `g = n` (product of occupations, Hartree-Fock-like) and `g^2 = n` (square-root
weights, the Mueller form). Indices of the approximations are in overlap matrices. Matito, Sola, Salvador and
Duran, Faraday Discuss. 135 (2007) 325, equations 10 and 11, give Fulton's index with square-root occupations and
Angyan's with the product of occupations.

`φ` are spin orbitals (register G1); `α` may be space times spin.
-/
import AimProofs.IndicesDeterminant

open MeasureTheory Set Matrix Complex ComplexConjugate Finset
open scoped ComplexOrder

namespace AimProofs.Indices

variable {α ι : Type*} [MeasurableSpace α] {μ : Measure α} [Fintype ι] {φ : ι → α → ℂ}

/-- The density with orbital occupations `n`. -/
noncomputable def dens (n : ι → ℝ) (φ : ι → α → ℂ) (x : α) : ℝ :=
  ∑ i, n i * normSq (φ i x)

/-- The one-particle matrix with orbital weights `g`. -/
noncomputable def gam (g : ι → ℝ) (φ : ι → α → ℂ) (x y : α) : ℂ :=
  ∑ i, (g i : ℂ) * (φ i x * conj (φ i y))

/-- The pair density `rho(x) rho(y) - |gamma_g(x, y)|^2`. -/
noncomputable def pairForm (n g : ι → ℝ) (φ : ι → α → ℂ) (x y : α) : ℝ :=
  dens n φ x * dens n φ y - normSq (gam g φ x y)

theorem normSq_gam (g : ι → ℝ) (x y : α) :
    (normSq (gam g φ x y) : ℂ)
      = ∑ i, ∑ j, ((g i : ℂ) * g j) * ((conj (φ j x) * φ i x) * (conj (φ i y) * φ j y)) := by
  rw [normSq_eq_conj_mul_self, mul_comm, gam, map_sum, sum_mul_sum]
  refine sum_congr rfl fun i _ => sum_congr rfl fun j _ => ?_
  simp only [map_mul, Complex.conj_conj, conj_ofReal]
  ring

theorem dens_complex (n : ι → ℝ) (x : α) :
    (dens n φ x : ℂ) = ∑ i, (n i : ℂ) * (conj (φ i x) * φ i x) := by
  simp [dens, normSq_eq_conj_mul_self]

theorem integrable_dens (hφ : ∀ i, MemLp (φ i) 2 μ) (n : ι → ℝ) : Integrable (dens n φ) μ := by
  refine integrable_finsetSum _ fun i _ => Integrable.const_mul ?_ _
  refine (integrable_conj_mul hφ i i).re.congr (Filter.Eventually.of_forall fun x => ?_)
  dsimp only
  rw [← normSq_eq_conj_mul_self]
  rfl

theorem integral_dens_complex (hφ : ∀ i, MemLp (φ i) 2 μ) (n : ι → ℝ) (A : Set α) :
    ((∫ x in A, dens n φ x ∂μ : ℝ) : ℂ) = ∑ i, (n i : ℂ) * aom μ φ A i i := by
  rw [← integral_complex_ofReal]
  simp_rw [dens_complex]
  rw [integral_finsetSum _ fun i _ => ((integrable_conj_mul hφ i i).restrict).const_mul _]
  exact sum_congr rfl fun i _ => integral_const_mul _ _

theorem integrable_normSq_gam (hφ : ∀ i, MemLp (φ i) 2 μ) (g : ι → ℝ) (x : α) :
    Integrable (fun y => normSq (gam g φ x y)) μ := by
  have : Integrable (fun y => (normSq (gam g φ x y) : ℂ)) μ := by
    simp_rw [normSq_gam]
    exact integrable_finsetSum _ fun i _ => integrable_finsetSum _ fun j _ =>
      ((integrable_conj_mul hφ i j).const_mul _).const_mul _
  exact this.re

theorem integral_normSq_gam [DecidableEq ι] (hφ : ∀ i, MemLp (φ i) 2 μ) (g : ι → ℝ) (x : α) (B : Set α) :
    ((∫ y in B, normSq (gam g φ x y) ∂μ : ℝ) : ℂ)
      = ∑ i, ∑ j, ((g i : ℂ) * g j) * ((conj (φ j x) * φ i x) * aom μ φ B i j) := by
  rw [← integral_complex_ofReal]
  simp_rw [normSq_gam]
  have h : ∀ i j, Integrable (fun y => ((g i : ℂ) * g j) * ((conj (φ j x) * φ i x) * (conj (φ i y) * φ j y)))
      (μ.restrict B) := fun i j => (((integrable_conj_mul hφ i j).restrict).const_mul _).const_mul _
  rw [integral_finsetSum _ fun i _ => integrable_finsetSum _ fun j _ => h i j]
  refine sum_congr rfl fun i _ => ?_
  rw [integral_finsetSum _ fun j _ => h i j]
  refine sum_congr rfl fun j _ => ?_
  rw [integral_const_mul, integral_const_mul]
  rfl

/-- The exchange trace `tr (D S^A D S^B)` with `D` the diagonal matrix of weights. -/
noncomputable def xtr [DecidableEq ι] (g : ι → ℝ) (SA SB : Matrix ι ι ℂ) : ℂ :=
  (diagonal (fun i => (g i : ℂ)) * SA * (diagonal (fun i => (g i : ℂ)) * SB)).trace

theorem xtr_eq_sum [DecidableEq ι] (g : ι → ℝ) (SA SB : Matrix ι ι ℂ) :
    xtr g SA SB = ∑ j, ∑ i, ((g i : ℂ) * g j) * (SA j i * SB i j) := by
  simp only [xtr, trace, Matrix.diag, Matrix.mul_apply (M := diagonal (fun i => (g i : ℂ)) * SA), diagonal_mul]
  exact sum_congr rfl fun j _ => sum_congr rfl fun i _ => by ring

/-- **Integral of a pair density over `A × B`** in overlap matrices. -/
theorem integral_pairForm [DecidableEq ι] (hφ : ∀ i, MemLp (φ i) 2 μ) (n g : ι → ℝ) (A B : Set α) :
    ((∫ x in A, ∫ y in B, pairForm n g φ x y ∂μ ∂μ : ℝ) : ℂ)
      = (∑ i, (n i : ℂ) * aom μ φ A i i) * (∑ i, (n i : ℂ) * aom μ φ B i i)
        - xtr g (aom μ φ A) (aom μ φ B) := by
  have inner : ∀ x, ((∫ y in B, pairForm n g φ x y ∂μ : ℝ) : ℂ)
      = (dens n φ x : ℂ) * (∑ i, (n i : ℂ) * aom μ φ B i i)
        - ∑ i, ∑ j, ((g i : ℂ) * g j) * ((conj (φ j x) * φ i x) * aom μ φ B i j) := by
    intro x
    unfold pairForm
    rw [integral_sub ((integrable_dens hφ n).restrict.const_mul _) (integrable_normSq_gam hφ g x).restrict,
      integral_const_mul, ofReal_sub, ofReal_mul, integral_dens_complex hφ, integral_normSq_gam hφ]
  have h1 : Integrable (fun x => (dens n φ x : ℂ) * (∑ i, (n i : ℂ) * aom μ φ B i i)) (μ.restrict A) :=
    ((integrable_dens hφ n).restrict.ofReal).mul_const _
  have h2 : ∀ i j, Integrable (fun x => ((g i : ℂ) * g j) * ((conj (φ j x) * φ i x) * aom μ φ B i j))
      (μ.restrict A) := fun i j => (((integrable_conj_mul hφ j i).restrict).mul_const _).const_mul _
  rw [← integral_complex_ofReal]
  simp_rw [inner]
  rw [integral_sub h1 (integrable_finsetSum _ fun i _ => integrable_finsetSum _ fun j _ => h2 i j),
    integral_mul_const, integral_complex_ofReal, integral_dens_complex hφ,
    integral_finsetSum _ fun i _ => integrable_finsetSum _ fun j _ => h2 i j, xtr_eq_sum]
  congr 1
  rw [sum_comm]
  refine sum_congr rfl fun i _ => ?_
  rw [integral_finsetSum _ fun j _ => h2 i j]
  refine sum_congr rfl fun j _ => ?_
  rw [integral_const_mul, integral_mul_const]
  rfl

/-- **Contraction of a pair density.** For orthonormal orbitals the integral over the second point is
`rho(x) (sum n) - sum g^2 |phi(x)|^2`. -/
theorem contraction_pairForm [DecidableEq ι] (hφ : ∀ i, MemLp (φ i) 2 μ) (ho : Orthonormal' μ φ)
    (n g : ι → ℝ) (x : α) :
    ∫ y, pairForm n g φ x y ∂μ = dens n φ x * ∑ i, n i - dens (fun i => g i ^ 2) φ x := by
  have h1 : ∫ y, dens n φ y ∂μ = ∑ i, n i := by
    have := integral_dens_complex hφ n univ
    rw [Measure.restrict_univ, ho] at this
    simp only [one_apply_eq, mul_one] at this
    exact_mod_cast this
  have h2 : ∫ y, normSq (gam g φ x y) ∂μ = dens (fun i => g i ^ 2) φ x := by
    have := integral_normSq_gam hφ g x univ
    rw [Measure.restrict_univ, ho] at this
    simp only [Matrix.one_apply, mul_ite, mul_one, mul_zero, Finset.sum_ite_eq, Finset.mem_univ, if_true] at this
    have e : ∑ i, (g i : ℂ) * g i * (conj (φ i x) * φ i x) = (dens (fun i => g i ^ 2) φ x : ℂ) := by
      rw [dens_complex]
      exact sum_congr rfl fun i _ => by
        push_cast
        ring
    rw [e] at this
    exact_mod_cast this
  unfold pairForm
  rw [integral_sub ((integrable_dens hφ n).const_mul _) (integrable_normSq_gam hφ g x), integral_const_mul,
    h1, h2]

/-- **Value at coincident points.** -/
theorem pairForm_self (n g : ι → ℝ) (x : α) :
    pairForm n g φ x x = dens n φ x ^ 2 - dens g φ x ^ 2 := by
  have : gam g φ x x = (dens g φ x : ℂ) := by
    simp [gam, dens, mul_conj]
  rw [pairForm, this, normSq_ofReal]
  ring

/-- With exchange weights equal to the occupations, and occupations not negative, the pair density is not
negative. -/
theorem pairForm_product_nonneg {n : ι → ℝ} (hn : ∀ i, 0 ≤ n i) (x y : α) : 0 ≤ pairForm n n φ x y := by
  have h : ‖gam n φ x y‖ ≤ ∑ i, n i * (‖φ i x‖ * ‖φ i y‖) := by
    refine (norm_sum_le _ _).trans_eq (sum_congr rfl fun i _ => ?_)
    rw [norm_mul, norm_mul, RCLike.norm_conj, norm_real, Real.norm_of_nonneg (hn i)]
  have cs : (∑ i, n i * (‖φ i x‖ * ‖φ i y‖)) ^ 2 ≤ dens n φ x * dens n φ y := by
    refine sum_sq_le_sum_mul_sum_of_sq_le_mul univ (fun i _ => mul_nonneg (hn i) (normSq_nonneg _))
      (fun i _ => mul_nonneg (hn i) (normSq_nonneg _)) fun i _ => le_of_eq ?_
    rw [normSq_eq_norm_sq, normSq_eq_norm_sq]
    ring
  rw [pairForm, sub_nonneg, normSq_eq_norm_sq]
  exact (pow_le_pow_left₀ (norm_nonneg _) h 2).trans cs

/-- **Square-root weights give a negative on-top value.** If `g^2 = n` with `0 <= g` and all `n <= 1`, and some
orbital with `0 < n < 1` does not vanish at `x`, then the pair density at `(x, x)` is negative. -/
theorem pairForm_sqrt_self_neg {n g : ι → ℝ} (hg : ∀ i, 0 ≤ g i) (hs : ∀ i, g i ^ 2 = n i) (h1 : ∀ i, n i ≤ 1)
    {x : α} {k : ι} (hk0 : 0 < n k) (hk1 : n k < 1) (hx : φ k x ≠ 0) : pairForm n g φ x x < 0 := by
  have le : ∀ i, n i ≤ g i := fun i => by
    have : g i ≤ 1 := by nlinarith [h1 i, hs i, hg i]
    nlinarith [hs i, hg i]
  have lt : n k < g k := by
    have a : 0 < g k := by nlinarith [hs k, hg k]
    have b : g k < 1 := by nlinarith [hs k, hg k]
    nlinarith [hs k]
  have hd : dens n φ x < dens g φ x :=
    sum_lt_sum (fun i _ => mul_le_mul_of_nonneg_right (le i) (normSq_nonneg _))
      ⟨k, mem_univ k, mul_lt_mul_of_pos_right lt (normSq_pos.2 hx)⟩
  have h0 : 0 ≤ dens n φ x :=
    sum_nonneg fun i _ => mul_nonneg (by nlinarith [hs i]) (normSq_nonneg _)
  rw [pairForm_self, sub_neg]
  exact pow_lt_pow_left₀ hd h0 two_ne_zero

section Determinant

variable [SigmaFinite μ] {N : ℕ} {ψ : Fin N → α → ℂ}

/-- The mean number of ordered pairs of a determinant is the integral of `rho rho - |gamma|^2`. -/
theorem pairs_detLaw_eq_integral (hψ : ∀ i, MemLp (ψ i) 2 μ) (ho : Orthonormal' μ ψ) {A B : Set α}
    (hA : MeasurableSet A) (hB : MeasurableSet B) :
    pairs (detLaw μ ψ) A B = ∫ x in A, ∫ y in B, pairForm 1 1 ψ x y ∂μ ∂μ := by
  apply ofReal_injective
  rw [pairs_detLaw hψ ho hA hB, integral_pairForm hψ, xtr]
  simp [trace, Matrix.diag]

/-- The population of a determinant is the integral of its density. -/
theorem pop_detLaw_eq_integral (hψ : ∀ i, MemLp (ψ i) 2 μ) (ho : Orthonormal' μ ψ) {A : Set α}
    (hA : MeasurableSet A) : pop (detLaw μ ψ) A = ∫ x in A, dens 1 ψ x ∂μ := by
  apply ofReal_injective
  rw [pop_detLaw hψ ho hA, integral_dens_complex hψ]
  simp [trace, Matrix.diag]

/-- **Exchange-correlation hole of a determinant.** Where the density does not vanish, the hole
`pair(x, y) / rho(x) - rho(y)` equals `-|gamma(x, y)|^2 / rho(x)`, is nowhere positive and integrates to -1. -/
theorem determinant_hole (hψ : ∀ i, MemLp (ψ i) 2 μ) (ho : Orthonormal' μ ψ) {x : α} (hx : dens 1 ψ x ≠ 0) :
    (∀ y, pairForm 1 1 ψ x y / dens 1 ψ x - dens 1 ψ y = -normSq (gam 1 ψ x y) / dens 1 ψ x)
      ∧ (∀ y, pairForm 1 1 ψ x y / dens 1 ψ x - dens 1 ψ y ≤ 0)
      ∧ ∫ y, (pairForm 1 1 ψ x y / dens 1 ψ x - dens 1 ψ y) ∂μ = -1 := by
  have e : ∀ y, pairForm 1 1 ψ x y / dens 1 ψ x - dens 1 ψ y = -normSq (gam 1 ψ x y) / dens 1 ψ x := by
    intro y
    rw [pairForm]
    field_simp
    ring
  have pos : 0 ≤ dens 1 ψ x := sum_nonneg fun i _ => mul_nonneg zero_le_one (normSq_nonneg _)
  refine ⟨e, fun y => ?_, ?_⟩
  · rw [e, neg_div]
    exact neg_nonpos.2 (div_nonneg (normSq_nonneg _) pos)
  have c := contraction_pairForm hψ ho 1 1 x
  have g : ∫ y, normSq (gam 1 ψ x y) ∂μ = dens 1 ψ x := by
    have h1 : ∫ y, dens 1 ψ y ∂μ = N := by
      have := integral_dens_complex hψ 1 univ
      rw [Measure.restrict_univ, ho] at this
      simp at this
      exact_mod_cast this
    unfold pairForm at c
    rw [integral_sub ((integrable_dens hψ 1).const_mul _) (integrable_normSq_gam hψ 1 x), integral_const_mul,
      h1] at c
    have : dens (fun i => (1 : Fin N → ℝ) i ^ 2) ψ x = dens 1 ψ x := by simp [dens]
    rw [this] at c
    simp at c
    linarith
  simp_rw [e]
  rw [integral_div, integral_neg, g, neg_div, div_self hx]

end Determinant

section Approximations

variable [DecidableEq ι] {κ : Type*} [Fintype κ] {S : κ → Matrix ι ι ℂ}

/-- Over a partition the exchange traces with one region add to `sum_i g_i^2 S^a_ii`. -/
theorem sum_xtr (hS : ∑ a, S a = 1) (g : ι → ℝ) (a : κ) :
    ∑ b, xtr g (S a) (S b) = ∑ i, (g i : ℂ) ^ 2 * S a i i := by
  unfold xtr
  rw [← trace_sum, ← mul_sum, ← mul_sum, hS, mul_one, trace]
  refine sum_congr rfl fun i _ => ?_
  rw [Matrix.diag, mul_diagonal, diagonal_mul]
  ring

/-- **Square-root (Mueller) weights obey the exchange sum rule** for all occupations: the exchange traces of a
region with all regions add to its population `sum n_i S^a_ii`. -/
theorem sqrt_sum_rule (hS : ∑ a, S a = 1) {n g : ι → ℝ} (hs : ∀ i, g i ^ 2 = n i) (a : κ) :
    ∑ b, xtr g (S a) (S b) = ∑ i, (n i : ℂ) * S a i i := by
  rw [sum_xtr hS]
  exact sum_congr rfl fun i _ => by rw [← hs i, ofReal_pow]

/-- **Product weights miss the sum rule** by `sum_i n_i (1 - n_i) S^a_ii`. -/
theorem product_sum_rule_deficit (hS : ∑ a, S a = 1) (n : ι → ℝ) (a : κ) :
    (∑ i, (n i : ℂ) * S a i i) - ∑ b, xtr n (S a) (S b) = ∑ i, ((n i * (1 - n i) : ℝ) : ℂ) * S a i i := by
  rw [sum_xtr hS, ← sum_sub_distrib]
  refine sum_congr rfl fun i _ => ?_
  push_cast
  ring

/-- With occupations in `[0, 1]` product weights satisfy the sum rule of a region exactly when every orbital with
a fractional occupation has `S^a_ii = 0`. -/
theorem product_sum_rule_iff (hS : ∑ a, S a = 1) (hp : ∀ a, (S a).PosSemidef) {n : ι → ℝ}
    (h0 : ∀ i, 0 ≤ n i) (h1 : ∀ i, n i ≤ 1) (a : κ) :
    ∑ b, xtr n (S a) (S b) = ∑ i, (n i : ℂ) * S a i i ↔ ∀ i, n i = 0 ∨ n i = 1 ∨ S a i i = 0 := by
  have nn : ∀ i ∈ (univ : Finset ι), 0 ≤ ((n i * (1 - n i) : ℝ) : ℂ) * S a i i := fun i _ =>
    mul_nonneg (by exact_mod_cast mul_nonneg (h0 i) (sub_nonneg.2 (h1 i))) (hp a).diag_nonneg
  rw [eq_comm, ← sub_eq_zero, product_sum_rule_deficit hS, sum_eq_zero_iff_of_nonneg nn]
  simp only [mem_univ, true_implies, mul_eq_zero, ofReal_eq_zero, sub_eq_zero, eq_comm (a := (1 : ℝ)), or_assoc]
  exact ⟨fun h i => h i (Finset.mem_univ i), fun h i _ => h i⟩

/-- Both approximations give an exchange trace that is not negative, for any real weights. -/
theorem xtr_nonneg {g : ι → ℝ} {SA SB : Matrix ι ι ℂ} (hA : SA.PosSemidef)
    (hB : SB.PosSemidef) : 0 ≤ xtr g SA SB := by
  have d : (diagonal fun i => (g i : ℂ))ᴴ = diagonal fun i => (g i : ℂ) := by
    rw [diagonal_conjTranspose]
    exact congrArg _ (funext fun i => conj_ofReal _)
  have h := trace_mul_nonneg (hA.mul_mul_conjTranspose_same (diagonal fun i => (g i : ℂ))) hB
  rw [d] at h
  have : xtr g SA SB = (diagonal (fun i => (g i : ℂ)) * SA * diagonal (fun i => (g i : ℂ)) * SB).trace := by
    unfold xtr
    simp only [Matrix.mul_assoc]
  rwa [this]

/-- **Counterexample for product weights.** One orbital with occupation one half, one region covering all space:
the exchange trace is 1/4 while the population is 1/2. -/
theorem product_counterexample :
    xtr (fun _ : Unit => (1 / 2 : ℝ)) 1 1 = 1 / 4 ∧ ∑ _i : Unit, ((1 / 2 : ℝ) : ℂ) * (1 : Matrix Unit Unit ℂ) () () = 1 / 2 := by
  constructor
  · rw [xtr_eq_sum]
    norm_num
  · norm_num

end Approximations

end AimProofs.Indices
