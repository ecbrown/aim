/- Copyright (C) 2026 Eric Brown -/
/-
Square matrices ("dyadics") inside a Clifford algebra of split signature, through a Witt basis.

`ι` indexes `n` modes. The quadratic space is a pair of coordinate vectors `(x, y)` with
`Q (x, y) = 2 * Σ x_i y_i`, so that the generators `w i` and `wUp j` satisfy
`w i * wUp j + wUp j * w i = 2 δ_ij`, `w i * w i = 0`: the normalisation `w_i · w^j = δ_ij`
of `src/aim_ga44_plugin.c` and `CONVENTIONS.md` section 6, there with n = 3.
The map is `B M = (1/2) Σ M_ij (w_i ∧ w^j)`, and the commutator is `a * b - b * a` (no factor 1/2),
as in `aim_mv44_commutator`.

Only exact algebra over a field in which 2 is invertible. Nothing here is a statement about floating-point code,
about a bosonic (Weyl) factor, or about fields depending on position.
-/
import Mathlib.LinearAlgebra.CliffordAlgebra.Contraction
import Mathlib.LinearAlgebra.CliffordAlgebra.Even
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Data.Matrix.Basis
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.NoncommRing

open CliffordAlgebra Matrix

namespace AimProofs.Dyadic

variable {K : Type*} [Field K] {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- The bilinear form whose quadratic form is `Q (x, y) = 2 Σ x_i y_i`. -/
def wittBilin : LinearMap.BilinForm K ((ι → K) × (ι → K)) :=
  LinearMap.mk₂ K (fun a b => 2 * ∑ i, a.1 i * b.2 i)
    (fun a a' b => by simp [add_mul, Finset.sum_add_distrib, mul_add])
    (fun c a b => by simp [mul_assoc, ← Finset.mul_sum, mul_left_comm])
    (fun a b b' => by simp [mul_add, Finset.sum_add_distrib])
    (fun c a b => by simp [← Finset.mul_sum, mul_left_comm])

/-- The split quadratic form on `n` Witt pairs. -/
def wittForm : QuadraticForm K ((ι → K) × (ι → K)) :=
  LinearMap.BilinMap.toQuadraticMap wittBilin

theorem wittForm_apply (a : (ι → K) × (ι → K)) : wittForm a = 2 * ∑ i, a.1 i * a.2 i := rfl

/-- The null vector `w_i` of the Witt basis. -/
def w (i : ι) : CliffordAlgebra (wittForm (K := K) (ι := ι)) :=
  CliffordAlgebra.ι (wittForm (K := K) (ι := ι)) (Pi.single i 1, 0)

/-- The dual null vector `w^j`. -/
def wUp (j : ι) : CliffordAlgebra (wittForm (K := K) (ι := ι)) :=
  CliffordAlgebra.ι (wittForm (K := K) (ι := ι)) (0, Pi.single j 1)

theorem polar_wittForm (a b : (ι → K) × (ι → K)) :
    QuadraticMap.polar wittForm a b = 2 * ∑ i, a.1 i * b.2 i + 2 * ∑ i, b.1 i * a.2 i := by
  unfold wittForm
  rw [LinearMap.BilinMap.polar_toQuadraticMap]
  rfl

theorem anticomm_w_wUp (i j : ι) :
    w (K := K) i * wUp j + wUp j * w i = algebraMap K _ (if i = j then 2 else 0) := by
  unfold w wUp
  rw [ι_mul_ι_add_swap, polar_wittForm]
  congr 1
  simp [Pi.single_apply, eq_comm]

theorem anticomm_w_w (i j : ι) : w (K := K) i * w j + w j * w i = 0 := by
  unfold w
  rw [ι_mul_ι_add_swap, polar_wittForm]
  simp

theorem anticomm_wUp_wUp (i j : ι) : wUp (K := K) i * wUp j + wUp j * wUp i = 0 := by
  unfold wUp
  rw [ι_mul_ι_add_swap, polar_wittForm]
  simp

theorem w_mul_self (i : ι) : w (K := K) i * w i = 0 := by
  unfold w
  rw [ι_sq_scalar, wittForm_apply]
  simp

theorem wUp_mul_self (i : ι) : wUp (K := K) i * wUp i = 0 := by
  unfold wUp
  rw [ι_sq_scalar, wittForm_apply]
  simp

theorem wUp_mul_w (i j : ι) :
    wUp (K := K) j * w i = algebraMap K _ (if i = j then 2 else 0) - w i * wUp j := by
  rw [← anticomm_w_wUp, add_sub_cancel_left]

variable [Invertible (2 : K)]

/-- The wedge `w_i ∧ w^j`, the antisymmetrised half product. -/
def wedge (i j : ι) : CliffordAlgebra (wittForm (K := K) (ι := ι)) :=
  (⅟2 : K) • (w i * wUp j - wUp j * w i)

/-- The bivector of a matrix, `B M = (1/2) Σ M_ij (w_i ∧ w^j)`. -/
def bivector : Matrix ι ι K →ₗ[K] CliffordAlgebra (wittForm (K := K) (ι := ι)) where
  toFun M := (⅟2 : K) • ∑ i, ∑ j, M i j • wedge i j
  map_add' M N := by
    simp only [Matrix.add_apply, add_smul, Finset.sum_add_distrib, smul_add]
  map_smul' c M := by
    simp only [Matrix.smul_apply, smul_eq_mul, mul_smul, ← Finset.smul_sum, RingHom.id_apply]
    rw [smul_comm]

theorem bivector_apply (M : Matrix ι ι K) :
    bivector M = (⅟2 : K) • ∑ i, ∑ j, M i j • wedge i j := rfl

theorem wedge_eq (i j : ι) :
    wedge (K := K) i j = w i * wUp j - algebraMap K _ (if i = j then 1 else 0) := by
  unfold wedge
  have h : algebraMap K (CliffordAlgebra (wittForm (K := K) (ι := ι))) (if i = j then 2 else 0)
      = (2 : K) • algebraMap K _ (if i = j then 1 else 0) := by
    rw [Algebra.smul_def, ← map_mul]
    simp [mul_ite]
  rw [wUp_mul_w, h]
  have h2 : w (K := K) i * wUp j - ((2 : K) • algebraMap K _ (if i = j then 1 else 0) - w i * wUp j)
      = (2 : K) • (w i * wUp j - algebraMap K _ (if i = j then 1 else 0)) := by
    rw [two_smul, two_smul]
    abel
  rw [h2, smul_smul, invOf_mul_self, one_smul]

/-- `B M` as the ordered product minus half the trace. -/
theorem bivector_eq_ordered (M : Matrix ι ι K) :
    bivector M = (⅟2 : K) • (∑ i, ∑ j, M i j • (w i * wUp j))
      - algebraMap K _ (⅟2 * M.trace) := by
  rw [bivector_apply]
  have h : ∑ i, ∑ j, M i j • wedge (K := K) i j
      = (∑ i, ∑ j, M i j • (w i * wUp j)) - algebraMap K _ M.trace := by
    simp only [wedge_eq, smul_sub, Finset.sum_sub_distrib]
    congr 1
    simp only [Matrix.trace, Matrix.diag, map_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Finset.sum_eq_single i]
    · simp [Algebra.algebraMap_eq_smul_one]
    · intro j _ hj
      simp [Ne.symm hj]
    · simp
  rw [h, smul_sub, Algebra.smul_def (⅟2 : K) (algebraMap K _ M.trace), ← map_mul]

theorem ordered_comm_w (i j k : ι) :
    (w (K := K) i * wUp j) * w k - w k * (w i * wUp j) = (if k = j then (2 : K) else 0) • w i := by
  have h1 : (w (K := K) i * wUp j) * w k
      = (if k = j then (2 : K) else 0) • w i - w i * (w k * wUp j) := by
    rw [mul_assoc, wUp_mul_w, mul_sub, ← Algebra.commutes, ← Algebra.smul_def]
  have h2 : w (K := K) k * (w i * wUp j) = -(w i * (w k * wUp j)) := by
    rw [← mul_assoc, eq_neg_of_add_eq_zero_left (anticomm_w_w (K := K) k i), neg_mul, mul_assoc]
  rw [h1, h2]
  abel

theorem ordered_comm_wUp (i j k : ι) :
    (w (K := K) i * wUp j) * wUp k - wUp k * (w i * wUp j) = -((if i = k then (2 : K) else 0) • wUp j) := by
  have h1 : wUp (K := K) k * (w i * wUp j)
      = (if i = k then (2 : K) else 0) • wUp j - w i * (wUp k * wUp j) := by
    rw [← mul_assoc, wUp_mul_w, sub_mul, ← Algebra.smul_def, mul_assoc]
  have h2 : (w (K := K) i * wUp j) * wUp k = -(w i * (wUp k * wUp j)) := by
    rw [mul_assoc, eq_neg_of_add_eq_zero_left (anticomm_wUp_wUp (K := K) j k), mul_neg]
  rw [h1, h2]
  abel

/-- The commutator of `B M` with any element, in terms of the ordered products. -/
theorem bivector_comm (M : Matrix ι ι K) (z : CliffordAlgebra (wittForm (K := K) (ι := ι))) :
    bivector M * z - z * bivector M
      = (⅟2 : K) • ∑ i, ∑ j, M i j • ((w i * wUp j) * z - z * (w i * wUp j)) := by
  rw [bivector_eq_ordered, sub_mul, mul_sub, Algebra.commutes (⅟2 * M.trace) z, sub_sub_sub_cancel_right,
    smul_mul_assoc, mul_smul_comm, ← smul_sub]
  simp only [Finset.sum_mul, Finset.mul_sum, smul_mul_assoc, mul_smul_comm, ← Finset.sum_sub_distrib, ← smul_sub]

/-- Action on a vector of the Witt basis: `[B M, w_k] = Σ_i M_ik w_i`. -/
theorem bivector_comm_w (M : Matrix ι ι K) (k : ι) :
    bivector M * w k - w k * bivector M = ∑ i, M i k • w i := by
  have inner : ∀ i, ∑ j, M i j • ((w (K := K) i * wUp j) * w k - w k * (w i * wUp j))
      = (2 : K) • (M i k • w i) := by
    intro i
    simp only [ordered_comm_w]
    rw [Finset.sum_eq_single k]
    · rw [if_pos rfl, smul_comm]
    · intro j _ hj
      rw [if_neg (Ne.symm hj), zero_smul, smul_zero]
    · simp
  rw [bivector_comm]
  simp only [inner, ← Finset.smul_sum]
  rw [smul_smul, invOf_mul_self, one_smul]

/-- Action on a dual vector: `[B M, w^k] = -Σ_j M_kj w^j`, the matrix `-Mᵀ`. -/
theorem bivector_comm_wUp (M : Matrix ι ι K) (k : ι) :
    bivector M * wUp k - wUp k * bivector M = -∑ j, M k j • wUp j := by
  have inner : ∑ i, ∑ j, M i j • ((w (K := K) i * wUp j) * wUp k - wUp k * (w i * wUp j))
      = (2 : K) • -∑ j, M k j • wUp j := by
    simp only [ordered_comm_wUp]
    rw [Finset.sum_eq_single k]
    · simp only [if_true, smul_neg, Finset.sum_neg_distrib, Finset.smul_sum]
      congr 1
      exact Finset.sum_congr rfl fun j _ => smul_comm _ _ _
    · intro i _ hi
      exact Finset.sum_eq_zero fun j _ => by rw [if_neg hi, zero_smul, neg_zero, smul_zero]
    · simp
  rw [bivector_comm, inner, smul_smul, invOf_mul_self, one_smul]

/-- The commutator of two bivectors is the bivector of the matrix commutator: `[B A, B C] = B [A, C]`. -/
theorem bivector_commutator (A C : Matrix ι ι K) :
    bivector A * bivector C - bivector C * bivector A = bivector (A * C - C * A) := by
  have der : ∀ a b c : CliffordAlgebra (wittForm (K := K) (ι := ι)),
      a * (b * c) - (b * c) * a = (a * b - b * a) * c + b * (a * c - c * a) := by
    intro a b c
    noncomm_ring
  have key : ∀ k l, bivector A * (w k * wUp l) - (w k * wUp l) * bivector A
      = (∑ i, A i k • (w i * wUp l)) - ∑ j, A l j • (w k * wUp j) := by
    intro k l
    rw [der, bivector_comm_w, bivector_comm_wUp, mul_neg, ← sub_eq_add_neg]
    simp only [Finset.sum_mul, Finset.mul_sum, smul_mul_assoc, mul_smul_comm]
  have flip : ∀ k l, (w (K := K) k * wUp l) * bivector A - bivector A * (w k * wUp l)
      = (∑ j, A l j • (w k * wUp j)) - ∑ i, A i k • (w i * wUp l) := by
    intro k l
    rw [← neg_sub, key, neg_sub]
  rw [← neg_sub (bivector C * bivector A), bivector_comm C (bivector A)]
  simp only [flip]
  rw [bivector_eq_ordered, Matrix.trace_sub, Matrix.trace_mul_comm A C, sub_self, mul_zero, map_zero,
    sub_zero, ← smul_neg]
  congr 1
  have e1 : ∑ i, ∑ j, (A * C) i j • (w (K := K) i * wUp j)
      = ∑ k, ∑ l, C k l • ∑ i, A i k • (w i * wUp l) := by
    simp only [Matrix.mul_apply, Finset.sum_smul, Finset.smul_sum, smul_smul]
    rw [Finset.sum_comm]
    conv_rhs => rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun l _ => ?_
    rw [Finset.sum_comm]
    exact Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun i _ => by rw [mul_comm]
  have e2 : ∑ i, ∑ j, (C * A) i j • (w (K := K) i * wUp j)
      = ∑ k, ∑ l, C k l • ∑ j, A l j • (w k * wUp j) := by
    simp only [Matrix.mul_apply, Finset.sum_smul, Finset.smul_sum, smul_smul]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [Finset.sum_comm]
  simp only [Matrix.sub_apply, sub_smul, Finset.sum_sub_distrib, smul_sub]
  rw [e1, e2, neg_sub]

/-- Recovery of a matrix element, the formula of `aim_witt44_to_dyadic3x3`:
`(1/2) {w^i, [B M, w_k]} = M_ik`. -/
theorem recover_entry (M : Matrix ι ι K) (i k : ι) :
    (⅟2 : K) • (wUp i * (bivector M * w k - w k * bivector M)
        + (bivector M * w k - w k * bivector M) * wUp i) = algebraMap K _ (M i k) := by
  rw [bivector_comm_w]
  simp only [Finset.mul_sum, Finset.sum_mul, mul_smul_comm, smul_mul_assoc, ← Finset.sum_add_distrib,
    ← smul_add]
  have h : ∀ x, wUp (K := K) i * w x + w x * wUp i = algebraMap K _ (if x = i then 2 else 0) := by
    intro x
    rw [add_comm, anticomm_w_wUp]
  simp only [h]
  rw [Finset.sum_eq_single i]
  · rw [if_pos rfl, smul_smul, Algebra.smul_def, ← map_mul, mul_comm (⅟2 : K), mul_assoc, invOf_mul_self,
      mul_one]
  · intro x _ hx
    simp [hx]
  · simp

/-- The trace as the contraction `Σ_i (1/2) {w^i, [B M, w_i]}`. -/
theorem recover_trace (M : Matrix ι ι K) :
    ∑ i, (⅟2 : K) • (wUp i * (bivector M * w i - w i * bivector M)
        + (bivector M * w i - w i * bivector M) * wUp i) = algebraMap K _ M.trace := by
  simp only [recover_entry, Matrix.trace, Matrix.diag, map_sum]

/-- `B M` lies in the even subalgebra. -/
theorem bivector_mem_even (M : Matrix ι ι K) : bivector M ∈ CliffordAlgebra.even (wittForm (K := K) (ι := ι)) := by
  rw [bivector_apply]
  refine Subalgebra.smul_mem _ (Subalgebra.sum_mem _ fun i _ => Subalgebra.sum_mem _ fun j _ =>
    Subalgebra.smul_mem _ ?_ _) _
  rw [wedge_eq]
  refine Subalgebra.sub_mem _ ?_ (Subalgebra.algebraMap_mem _ _)
  exact ((CliffordAlgebra.even.ι (wittForm (K := K) (ι := ι))).bilin (Pi.single i 1, 0) (0, Pi.single j 1)).2

/-! A representation on an exterior algebra, used to show that elements are not zero. -/

/-- The linear form `x ↦ 2 Σ y_i x_i`. -/
def dualOf : (ι → K) →ₗ[K] Module.Dual K (ι → K) :=
  LinearMap.mk₂ K (fun y x => 2 * ∑ i, x i * y i)
    (fun a a' b => by simp [mul_add, Finset.sum_add_distrib])
    (fun c a b => by simp [← Finset.mul_sum, mul_left_comm])
    (fun a b b' => by simp [add_mul, Finset.sum_add_distrib, mul_add])
    (fun c a b => by simp [mul_assoc, ← Finset.mul_sum, mul_left_comm])

/-- Vectors act by exterior multiplication plus contraction. -/
def fockGen : ((ι → K) × (ι → K)) →ₗ[K] Module.End K (ExteriorAlgebra K (ι → K)) :=
  (LinearMap.mul K (ExteriorAlgebra K (ι → K))) ∘ₗ (ExteriorAlgebra.ι K) ∘ₗ LinearMap.fst K _ _
    + (CliffordAlgebra.contractLeft (Q := (0 : QuadraticForm K (ι → K)))) ∘ₗ dualOf ∘ₗ LinearMap.snd K _ _

theorem fockGen_apply (a : (ι → K) × (ι → K)) (z : ExteriorAlgebra K (ι → K)) :
    fockGen a z = ExteriorAlgebra.ι K a.1 * z
      + CliffordAlgebra.contractLeft (Q := (0 : QuadraticForm K (ι → K))) (dualOf a.2) z := rfl

theorem fockGen_sq (a : (ι → K) × (ι → K)) :
    fockGen a * fockGen a = algebraMap K _ (wittForm a) := by
  refine LinearMap.ext fun z => ?_
  rw [Module.End.mul_apply, Module.algebraMap_end_apply, fockGen_apply, fockGen_apply, mul_add, map_add,
    CliffordAlgebra.contractLeft_contractLeft, add_zero]
  have h := CliffordAlgebra.contractLeft_ι_mul (Q := (0 : QuadraticForm K (ι → K))) (d := dualOf a.2) a.1 z
  rw [show ExteriorAlgebra.ι K a.1 = CliffordAlgebra.ι (0 : QuadraticForm K (ι → K)) a.1 from rfl, h,
    ← mul_assoc, CliffordAlgebra.ι_sq_scalar]
  simp only [QuadraticMap.zero_apply, map_zero, zero_mul, zero_add]
  rw [add_sub_cancel]
  rfl

/-- The representation of the Clifford algebra on the exterior algebra of `n` modes. -/
def fock : CliffordAlgebra (wittForm (K := K) (ι := ι)) →ₐ[K] Module.End K (ExteriorAlgebra K (ι → K)) :=
  CliffordAlgebra.lift (wittForm (K := K) (ι := ι)) ⟨fockGen, fockGen_sq⟩

theorem fock_ι (a : (ι → K) × (ι → K)) :
    fock (CliffordAlgebra.ι (wittForm (K := K) (ι := ι)) a) = fockGen a := by
  simp only [fock, CliffordAlgebra.lift_ι_apply]

theorem w_ne_zero (i : ι) : w (K := K) i ≠ 0 := by
  intro h
  have := congrArg (fun z => fock (K := K) (ι := ι) z 1) h
  simp only [w, fock_ι, map_zero, LinearMap.zero_apply, fockGen_apply, mul_one,
    CliffordAlgebra.contractLeft_one, add_zero] at this
  rw [ExteriorAlgebra.ι_eq_zero_iff] at this
  have h4 := this
  simpa using congrFun h4 i

/-- `B` is injective: different matrices give different bivectors. -/
theorem bivector_injective : Function.Injective (bivector (K := K) (ι := ι)) := by
  refine (injective_iff_map_eq_zero _).2 fun M hM => ?_
  ext i k
  have h := recover_entry M i k
  rw [hM] at h
  simp only [zero_mul, mul_zero, sub_self, add_zero, smul_zero] at h
  exact (algebraMap K (CliffordAlgebra (wittForm (K := K) (ι := ι)))).injective (by rw [Matrix.zero_apply, map_zero]; exact h.symm)

/-- Action on an arbitrary vector: `[B M, (x, y)] = (M x, -Mᵀ y)`. -/
theorem bivector_comm_ι (M : Matrix ι ι K) (x y : ι → K) :
    bivector M * CliffordAlgebra.ι wittForm (x, y) - CliffordAlgebra.ι wittForm (x, y) * bivector M
      = CliffordAlgebra.ι wittForm (M *ᵥ x, -(Mᵀ *ᵥ y)) := by
  have hdec : ∀ a b : ι → K, CliffordAlgebra.ι (wittForm (K := K) (ι := ι)) (a, b)
      = (∑ k, a k • w k) + ∑ k, b k • wUp k := by
    intro a b
    have : (a, b) = (∑ k, a k • ((Pi.single k 1, 0) : (ι → K) × (ι → K)))
        + ∑ k, b k • ((0, Pi.single k 1) : (ι → K) × (ι → K)) := by
      ext j <;> simp [Prod.fst_sum, Prod.snd_sum, Finset.sum_apply, Pi.single_apply]
    conv_lhs => rw [this]
    simp only [map_add, map_sum, map_smul, w, wUp]
  have lin : ∀ (t : ι → K) (g : ι → CliffordAlgebra (wittForm (K := K) (ι := ι))),
      bivector M * (∑ k, t k • g k) - (∑ k, t k • g k) * bivector M
        = ∑ k, t k • (bivector M * g k - g k * bivector M) := by
    intro t g
    simp only [Finset.mul_sum, Finset.sum_mul, mul_smul_comm, smul_mul_assoc, ← Finset.sum_sub_distrib, ← smul_sub]
  rw [hdec, hdec, mul_add, add_mul, add_sub_add_comm, lin, lin]
  simp only [bivector_comm_w, bivector_comm_wUp]
  congr 1
  · simp only [Finset.smul_sum, smul_smul]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun i _ => ?_
    simp only [Matrix.mulVec, dotProduct, Finset.sum_smul]
    exact Finset.sum_congr rfl fun k _ => by rw [mul_comm]
  · simp only [smul_neg, Finset.sum_neg_distrib, Finset.smul_sum, smul_smul, Pi.neg_apply, neg_smul]
    congr 1
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun j _ => ?_
    simp only [Matrix.mulVec, dotProduct, Matrix.transpose_apply, Finset.sum_smul]
    exact Finset.sum_congr rfl fun k _ => by rw [mul_comm]

/-! What is not preserved: the geometric product. -/

/-- The square of the bivector of the matrix unit `E_ii` is the number 1/4. -/
theorem bivector_single_mul_self (i : ι) :
    bivector (Matrix.single i i (1 : K)) * bivector (Matrix.single i i 1)
      = algebraMap K _ (⅟2 * ⅟2) := by
  have hB : bivector (Matrix.single i i (1 : K))
      = (⅟2 : K) • (w i * wUp i) - algebraMap K _ (⅟2) := by
    rw [bivector_eq_ordered, Matrix.trace_single_eq_same, mul_one]
    congr 2
    rw [Finset.sum_eq_single i, Finset.sum_eq_single i]
    · simp
    · intro j _ hj
      simp [Matrix.single, Ne.symm hj]
    · simp
    · intro a _ ha
      refine Finset.sum_eq_zero fun j _ => ?_
      simp [Matrix.single, Ne.symm ha]
    · simp
  have hsq : (w (K := K) i * wUp i) * (w i * wUp i) = (2 : K) • (w i * wUp i) := by
    rw [mul_assoc, ← mul_assoc (wUp i), wUp_mul_w, if_pos rfl, sub_mul, mul_sub, ← Algebra.smul_def,
      mul_smul_comm, mul_assoc, ← mul_assoc (w i) (w i), w_mul_self, zero_mul, sub_zero]
  rw [hB, sub_mul, mul_sub, mul_sub, smul_mul_assoc, mul_smul_comm, hsq]
  simp only [Algebra.algebraMap_eq_smul_one, smul_mul_assoc, mul_smul_comm, one_mul, mul_one, smul_smul]
  have h2 : (⅟2 : K) * (⅟2 * 2) = ⅟2 := by
    rw [invOf_mul_self, mul_one]
  rw [h2]
  have h3 : (⅟2 : K) • (w (K := K) i * wUp i)
      = (⅟2 * ⅟2 : K) • (w i * wUp i) + (⅟2 * ⅟2 : K) • (w i * wUp i) := by
    rw [← add_smul]
    congr 1
    rw [← two_mul, ← mul_assoc, mul_invOf_self, one_mul]
  rw [h3]
  abel

/-- The geometric product does not represent the matrix product: `(B E_ii)(B E_ii) ≠ B (E_ii E_ii)`. -/
theorem bivector_not_multiplicative (i : ι) :
    bivector (Matrix.single i i (1 : K)) * bivector (Matrix.single i i 1)
      ≠ bivector (Matrix.single i i (1 : K) * Matrix.single i i 1) := by
  rw [bivector_single_mul_self, Matrix.single_mul_single_same, mul_one]
  intro h
  have hc := bivector_comm_w (Matrix.single i i (1 : K)) i
  rw [← h, Algebra.commutes, sub_self] at hc
  rw [Finset.sum_eq_single i] at hc
  · rw [Matrix.single_apply_same, one_smul] at hc
    exact w_ne_zero i hc.symm
  · intro j _ hj
    simp [Matrix.single, Ne.symm hj]
  · simp

/-- For two different modes the matrix product `E_ii E_jj` is zero but the geometric product is not. -/
theorem bivector_single_mul_single_ne_zero {i j : ι} (hij : i ≠ j) :
    Matrix.single i i (1 : K) * Matrix.single j j 1 = 0 ∧
      bivector (Matrix.single i i (1 : K)) * bivector (Matrix.single j j 1) ≠ 0 := by
  refine ⟨Matrix.single_mul_single_of_ne _ _ _ _ hij _, fun h => ?_⟩
  have hc : Commute (bivector (Matrix.single i i (1 : K))) (bivector (Matrix.single j j 1)) := by
    have := bivector_commutator (Matrix.single i i (1 : K)) (Matrix.single j j 1)
    rw [Matrix.single_mul_single_of_ne _ _ _ _ hij, Matrix.single_mul_single_of_ne _ _ _ _ hij.symm,
      sub_zero, map_zero] at this
    exact sub_eq_zero.1 this
  have h4 : (bivector (Matrix.single i i (1 : K)) * bivector (Matrix.single j j 1))
      * (bivector (Matrix.single i i (1 : K)) * bivector (Matrix.single j j 1))
      = algebraMap K _ ((⅟2 * ⅟2) * (⅟2 * ⅟2)) := by
    rw [mul_assoc, ← mul_assoc (bivector (Matrix.single j j 1)), ← hc.eq,
      mul_assoc (bivector (Matrix.single i i 1)), ← mul_assoc, bivector_single_mul_self,
      bivector_single_mul_self, ← map_mul]
  rw [h, zero_mul, eq_comm, map_eq_zero] at h4
  have : (⅟2 : K) ≠ 0 := (isUnit_of_invertible (⅟2 : K)).ne_zero
  exact (mul_ne_zero (mul_ne_zero this this) (mul_ne_zero this this)) h4

/-- The recovery formula does not see the other bivectors: `w_i w_j` commutes with every `w_k`, so it is
recovered as the zero matrix although it is not zero. -/
theorem recover_loses_ww {i j : ι} (hij : i ≠ j) :
    (∀ k, (w (K := K) i * w j) * w k - w k * (w i * w j) = 0) ∧ w (K := K) i * w j ≠ 0 := by
  constructor
  · intro k
    have a : ∀ a b : ι, w (K := K) a * w b = -(w b * w a) := fun a b =>
      eq_neg_of_add_eq_zero_left (anticomm_w_w a b)
    rw [sub_eq_zero, mul_assoc, a j k, mul_neg, ← mul_assoc, a i k, neg_mul, neg_neg, mul_assoc]
  · intro h
    have := congrArg (fun z => fock (K := K) (ι := ι) z 1) h
    simp only [w, map_mul, fock_ι, Module.End.mul_apply, map_zero, LinearMap.zero_apply, fockGen_apply,
      CliffordAlgebra.contractLeft_one, mul_one, add_zero] at this
    have h2 := congrArg (CliffordAlgebra.contractLeft (Q := (0 : QuadraticForm K (ι → K)))
      (dualOf (Pi.single i (1 : K)))) this
    rw [show ExteriorAlgebra.ι K (Pi.single i (1 : K))
        = CliffordAlgebra.ι (0 : QuadraticForm K (ι → K)) (Pi.single i 1) from rfl,
      CliffordAlgebra.contractLeft_ι_mul, map_zero] at h2
    rw [show ExteriorAlgebra.ι K (Pi.single j (1 : K))
        = CliffordAlgebra.ι (0 : QuadraticForm K (ι → K)) (Pi.single j 1) from rfl,
      CliffordAlgebra.contractLeft_ι] at h2
    have d1 : dualOf (Pi.single i (1 : K)) (Pi.single i (1 : K)) = 2 := by
      simp [dualOf, Pi.single_apply]
    have d2 : dualOf (Pi.single i (1 : K)) (Pi.single j (1 : K)) = 0 := by
      simp [dualOf, Pi.single_apply, hij]
    rw [d1, d2, map_zero, mul_zero, sub_zero, two_smul, ← two_smul K] at h2
    have h3 := (smul_eq_zero.1 h2).resolve_left (isUnit_of_invertible (2 : K)).ne_zero
    have h4 : (Pi.single j (1 : K) : ι → K) = 0 := (ExteriorAlgebra.ι_eq_zero_iff (R := K) _).1 h3
    simpa using congrFun h4 j

/-- The linear identification of the Clifford algebra with the exterior algebra sends a product of four mutually
polar-orthogonal vectors to their wedge product. -/
theorem equivExterior_four (a b c d : (ι → K) × (ι → K))
    (hab : QuadraticMap.polar wittForm a b = 0) (hac : QuadraticMap.polar wittForm a c = 0)
    (had : QuadraticMap.polar wittForm a d = 0) (hbc : QuadraticMap.polar wittForm b c = 0)
    (hbd : QuadraticMap.polar wittForm b d = 0) (hcd : QuadraticMap.polar wittForm c d = 0) :
    CliffordAlgebra.equivExterior (wittForm (K := K) (ι := ι))
        (CliffordAlgebra.ι wittForm a * CliffordAlgebra.ι wittForm b * CliffordAlgebra.ι wittForm c
          * CliffordAlgebra.ι wittForm d)
      = ExteriorAlgebra.ι K a * ExteriorAlgebra.ι K b * ExteriorAlgebra.ι K c * ExteriorAlgebra.ι K d := by
  have z : ∀ x y : (ι → K) × (ι → K), QuadraticMap.polar wittForm x y = 0 →
      QuadraticMap.associated (R := K) (-(wittForm (K := K) (ι := ι))) x y = 0 := by
    intro x y h
    have : QuadraticMap.polar (⇑(wittForm (K := K) (ι := ι))) x y = 0 := h
    rw [QuadraticMap.associated_apply]
    simp only [QuadraticMap.polar, QuadraticMap.neg_apply] at this ⊢
    have e : -wittForm (K := K) (ι := ι) (x + y) - -wittForm x - -wittForm y = 0 := by
      rw [← neg_eq_zero, ← this]
      ring
    rw [e, smul_zero]
  change CliffordAlgebra.changeForm CliffordAlgebra.changeForm.associated_neg_proof _ = _
  rw [mul_assoc, mul_assoc, CliffordAlgebra.changeForm_ι_mul, CliffordAlgebra.changeForm_ι_mul,
    CliffordAlgebra.changeForm_ι_mul_ι, z c d hcd, map_zero, sub_zero]
  have cd : ∀ x : (ι → K) × (ι → K), QuadraticMap.polar wittForm x c = 0 → QuadraticMap.polar wittForm x d = 0 →
      CliffordAlgebra.contractLeft (QuadraticMap.associated (R := K) (-(wittForm (K := K) (ι := ι))) x)
        (CliffordAlgebra.ι (0 : QuadraticForm K ((ι → K) × (ι → K))) c * CliffordAlgebra.ι 0 d) = 0 := by
    intro x hc hd
    rw [CliffordAlgebra.contractLeft_ι_mul, CliffordAlgebra.contractLeft_ι, z x c hc, z x d hd, zero_smul,
      map_zero, mul_zero, sub_zero]
  rw [cd b hbc hbd, sub_zero, CliffordAlgebra.contractLeft_ι_mul, cd a hac had, z a b hab, zero_smul,
    mul_zero, sub_zero, sub_zero, ← mul_assoc, ← mul_assoc]

/-- For two different modes the geometric product `(B E_ii)(B E_jj)` is a pure product of four mutually
orthogonal vectors: a grade-four element, one sixteenth of `p_i m_i p_j m_j` with `p = w + w^`, `m = w - w^`. -/
theorem bivector_single_mul_single_eq_four {i j : ι} (hij : i ≠ j) :
    CliffordAlgebra.equivExterior (wittForm (K := K) (ι := ι))
        (bivector (Matrix.single i i (1 : K)) * bivector (Matrix.single j j 1))
      = ((⅟2 : K) * ⅟2 * (⅟2 * ⅟2)) •
        (ExteriorAlgebra.ι K ((Pi.single i 1, Pi.single i 1) : (ι → K) × (ι → K))
          * ExteriorAlgebra.ι K (Pi.single i 1, -Pi.single i 1)
          * ExteriorAlgebra.ι K (Pi.single j 1, Pi.single j 1)
          * ExteriorAlgebra.ι K (Pi.single j 1, -Pi.single j 1)) := by
  have pm : ∀ k : ι, CliffordAlgebra.ι (wittForm (K := K) (ι := ι)) (Pi.single k 1, Pi.single k 1)
      * CliffordAlgebra.ι wittForm (Pi.single k 1, -Pi.single k 1) = -((2 : K) • wedge k k) := by
    intro k
    have e1 : ((Pi.single k 1, Pi.single k 1) : (ι → K) × (ι → K))
        = (Pi.single k 1, 0) + (0, Pi.single k 1) := by simp
    have e2 : ((Pi.single k 1, -Pi.single k 1) : (ι → K) × (ι → K))
        = (Pi.single k 1, 0) - (0, Pi.single k 1) := by simp
    rw [e1, e2, map_add, map_sub]
    change (w k + wUp k) * (w k - wUp k) = _
    unfold wedge
    rw [smul_smul, mul_invOf_self, one_smul, add_mul, mul_sub, mul_sub, w_mul_self, wUp_mul_self]
    abel
  have single : ∀ k : ι, bivector (Matrix.single k k (1 : K)) = (⅟2 : K) • wedge k k := by
    intro k
    rw [bivector_apply, Finset.sum_eq_single k, Finset.sum_eq_single k]
    · rw [Matrix.single_apply_same, one_smul]
    · intro b _ hb
      simp [Matrix.single, Ne.symm hb]
    · simp
    · intro a _ ha
      refine Finset.sum_eq_zero fun b _ => ?_
      simp [Matrix.single, Ne.symm ha]
    · simp
  have wk : ∀ k : ι, wedge (K := K) k k = -((⅟2 : K) •
      (CliffordAlgebra.ι (wittForm (K := K) (ι := ι)) (Pi.single k 1, Pi.single k 1)
        * CliffordAlgebra.ι wittForm (Pi.single k 1, -Pi.single k 1))) := by
    intro k
    rw [pm, smul_neg, neg_neg, smul_smul, invOf_mul_self, one_smul]
  have prod : bivector (Matrix.single i i (1 : K)) * bivector (Matrix.single j j 1)
      = ((⅟2 : K) * ⅟2 * (⅟2 * ⅟2)) •
        (CliffordAlgebra.ι (wittForm (K := K) (ι := ι)) (Pi.single i 1, Pi.single i 1)
          * CliffordAlgebra.ι wittForm (Pi.single i 1, -Pi.single i 1)
          * CliffordAlgebra.ι wittForm (Pi.single j 1, Pi.single j 1)
          * CliffordAlgebra.ι wittForm (Pi.single j 1, -Pi.single j 1)) := by
    rw [single, single, wk, wk]
    simp only [smul_neg, neg_mul, mul_neg, neg_neg, smul_mul_assoc, mul_smul_comm, smul_smul, ← mul_assoc]
  rw [prod, map_smul, equivExterior_four]
  all_goals
    rw [polar_wittForm]
    simp [Pi.single_apply, hij, hij.symm]

/-! The associative matrix product does embed, through the vacuum idempotent. -/

/-- Annihilator normalised so that `f j * w k + w k * f j = δ_jk`. -/
def f (j : ι) : CliffordAlgebra (wittForm (K := K) (ι := ι)) :=
  (⅟2 : K) • wUp j

theorem anticomm_f_w (j k : ι) : f (K := K) j * w k + w k * f j = if k = j then 1 else 0 := by
  unfold f
  rw [smul_mul_assoc, mul_smul_comm, ← smul_add, add_comm, anticomm_w_wUp]
  split
  · rw [Algebra.smul_def, ← map_mul, invOf_mul_self, map_one]
  · rw [map_zero, smul_zero]

theorem f_mul_self (j : ι) : f (K := K) j * f j = 0 := by
  unfold f
  rw [smul_mul_assoc, mul_smul_comm, wUp_mul_self, smul_zero, smul_zero]

theorem anticomm_f_f (i j : ι) : f (K := K) i * f j = -(f j * f i) := by
  unfold f
  rw [smul_mul_assoc, mul_smul_comm, smul_mul_assoc, mul_smul_comm,
    eq_neg_of_add_eq_zero_left (anticomm_wUp_wUp (K := K) i j), smul_neg, smul_neg]

/-- The projector `f_k w_k` on "mode k empty". -/
def emptyMode (k : ι) : CliffordAlgebra (wittForm (K := K) (ι := ι)) :=
  f k * w k

theorem commute_emptyMode_w {i k : ι} (hik : i ≠ k) : Commute (emptyMode (K := K) i) (w k) := by
  have h1 : f (K := K) i * w k = -(w k * f i) := by
    refine eq_neg_of_add_eq_zero_left ?_
    rw [anticomm_f_w, if_neg hik.symm]
  have h2 : w (K := K) i * w k = -(w k * w i) := eq_neg_of_add_eq_zero_left (anticomm_w_w i k)
  unfold Commute SemiconjBy emptyMode
  rw [mul_assoc, h2, mul_neg, ← mul_assoc, h1, neg_mul, neg_neg, mul_assoc]

theorem commute_emptyMode_f {i k : ι} (hik : i ≠ k) : Commute (emptyMode (K := K) i) (f k) := by
  have h1 : w (K := K) i * f k = -(f k * w i) := by
    refine eq_neg_of_add_eq_zero_right ?_
    rw [anticomm_f_w, if_neg hik]
  unfold Commute SemiconjBy emptyMode
  rw [mul_assoc, h1, mul_neg, ← mul_assoc, anticomm_f_f, neg_mul, neg_neg, mul_assoc]

theorem commute_emptyMode (i k : ι) : Commute (emptyMode (K := K) i) (emptyMode k) := by
  rcases eq_or_ne i k with rfl | h
  · exact Commute.refl _
  · exact (commute_emptyMode_f h).mul_right (commute_emptyMode_w h)

/-- The vacuum idempotent `P = Π_k f_k w_k`. -/
def vacuum : CliffordAlgebra (wittForm (K := K) (ι := ι)) :=
  Finset.univ.noncommProd emptyMode (fun i _ k _ _ => commute_emptyMode i k)

theorem emptyMode_idem (k : ι) : emptyMode (K := K) k * emptyMode k = emptyMode k := by
  unfold emptyMode
  have h : w (K := K) k * f k = 1 - f k * w k := by
    rw [eq_sub_iff_add_eq, add_comm, anticomm_f_w, if_pos rfl]
  rw [mul_assoc, ← mul_assoc (w k), h, sub_mul, one_mul, mul_sub, mul_assoc, w_mul_self, mul_zero, mul_zero,
    sub_zero]

theorem vacuum_mul_w (k : ι) : vacuum (K := K) * w k = 0 := by
  unfold vacuum
  rw [← Finset.noncommProd_erase_mul Finset.univ (Finset.mem_univ k) (emptyMode (K := K))
      (fun i _ k _ _ => commute_emptyMode i k), mul_assoc]
  unfold emptyMode
  rw [mul_assoc, w_mul_self, mul_zero, mul_zero]

theorem f_mul_vacuum (k : ι) : f (K := K) k * vacuum = 0 := by
  unfold vacuum
  rw [← Finset.mul_noncommProd_erase Finset.univ (Finset.mem_univ k) (emptyMode (K := K))
      (fun i _ k _ _ => commute_emptyMode i k), ← mul_assoc]
  unfold emptyMode
  rw [← mul_assoc (f k) (f k), f_mul_self, zero_mul, zero_mul]

theorem vacuum_mul_emptyMode (k : ι) : vacuum (K := K) * emptyMode k = vacuum := by
  unfold vacuum
  rw [← Finset.noncommProd_erase_mul Finset.univ (Finset.mem_univ k) (emptyMode (K := K))
      (fun i _ k _ _ => commute_emptyMode i k), mul_assoc, emptyMode_idem]

theorem vacuum_idem : vacuum (K := K) (ι := ι) * vacuum = vacuum := by
  have h : ∀ (s : Finset ι) (hs : (s : Set ι).Pairwise (Function.onFun Commute (emptyMode (K := K)))),
      vacuum * s.noncommProd emptyMode hs = vacuum := by
    intro s
    induction s using Finset.induction with
    | empty => intro _; rw [Finset.noncommProd_empty, mul_one]
    | insert a s ha ih =>
      intro hs
      rw [Finset.noncommProd_insert_of_notMem _ _ _ _ ha, ← mul_assoc, vacuum_mul_emptyMode]
      exact ih _
  exact h Finset.univ _

/-- The matrix units `w_i P f_j`. -/
def unit (i j : ι) : CliffordAlgebra (wittForm (K := K) (ι := ι)) :=
  w i * vacuum * f j

theorem unit_mul_unit (i j k l : ι) :
    unit (K := K) i j * unit k l = if j = k then unit i l else 0 := by
  have mid : vacuum (K := K) * (f j * w k) * vacuum = if j = k then vacuum else 0 := by
    have h : f (K := K) j * w k = (if k = j then 1 else 0) - w k * f j := by
      rw [eq_sub_iff_add_eq, anticomm_f_w]
    rw [h, mul_sub, sub_mul, ← mul_assoc vacuum (w k), vacuum_mul_w, zero_mul, zero_mul, sub_zero]
    by_cases hjk : j = k
    · rw [if_pos hjk, if_pos hjk.symm, mul_one, vacuum_idem]
    · rw [if_neg hjk, if_neg (Ne.symm hjk), mul_zero, zero_mul]
  have assoc : unit (K := K) i j * unit k l = w i * (vacuum * (f j * w k) * vacuum) * f l := by
    unfold unit
    simp only [mul_assoc]
  rw [assoc, mid]
  split
  · rfl
  · rw [mul_zero, zero_mul]

/-- The embedding `Φ M = Σ M_ij w_i P f_j`. -/
def embed : Matrix ι ι K →ₗ[K] CliffordAlgebra (wittForm (K := K) (ι := ι)) where
  toFun M := ∑ i, ∑ j, M i j • unit i j
  map_add' M N := by simp only [Matrix.add_apply, add_smul, Finset.sum_add_distrib]
  map_smul' c M := by simp only [Matrix.smul_apply, smul_eq_mul, mul_smul, ← Finset.smul_sum, RingHom.id_apply]

theorem embed_apply (M : Matrix ι ι K) : embed M = ∑ i, ∑ j, M i j • unit i j := rfl

/-- The associative matrix product is represented: `Φ (M N) = Φ M Φ N`. The unit matrix does not go to 1. -/
theorem embed_mul (M N : Matrix ι ι K) : embed (M * N) = embed M * embed N := by
  have inner : ∀ i j, unit (K := K) i j * embed N = ∑ l, N j l • unit i l := by
    intro i j
    rw [embed_apply]
    simp only [Finset.mul_sum, mul_smul_comm, unit_mul_unit, smul_ite, smul_zero]
    rw [Finset.sum_eq_single j]
    · simp
    · intro k _ hk
      exact Finset.sum_eq_zero fun l _ => if_neg (Ne.symm hk)
    · simp
  rw [embed_apply M, embed_apply (M * N)]
  simp only [Finset.sum_mul, smul_mul_assoc, inner, Finset.smul_sum, smul_smul]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun l _ => ?_
  rw [Matrix.mul_apply, Finset.sum_smul]

theorem vacuum_ne_zero : vacuum (K := K) (ι := ι) ≠ 0 := by
  have hf : ∀ k, fock (K := K) (ι := ι) (emptyMode k) 1 = 1 := by
    intro k
    have e : fock (K := K) (ι := ι) (emptyMode k)
        = (⅟2 : K) • (fockGen (0, Pi.single k 1) * fockGen (Pi.single k 1, 0)) := by
      unfold emptyMode f w wUp
      rw [smul_mul_assoc, map_smul, map_mul, fock_ι, fock_ι]
    rw [e, LinearMap.smul_apply, Module.End.mul_apply]
    simp only [fockGen_apply, map_zero, zero_mul, zero_add, mul_one, LinearMap.zero_apply,
      CliffordAlgebra.contractLeft_one, add_zero]
    rw [show ExteriorAlgebra.ι K (Pi.single k (1 : K))
        = CliffordAlgebra.ι (0 : QuadraticForm K (ι → K)) (Pi.single k 1) from rfl,
      CliffordAlgebra.contractLeft_ι]
    have d : dualOf (Pi.single k (1 : K)) (Pi.single k (1 : K)) = 2 := by
      simp [dualOf, Pi.single_apply]
    rw [d, Algebra.smul_def, ← map_mul, invOf_mul_self, map_one]
  have h : ∀ (s : Finset ι) (hs : (s : Set ι).Pairwise (Function.onFun Commute (emptyMode (K := K)))),
      fock (K := K) (ι := ι) (s.noncommProd emptyMode hs) 1 = 1 := by
    intro s
    induction s using Finset.induction with
    | empty => intro _; rw [Finset.noncommProd_empty, map_one (fock (K := K) (ι := ι))]; rfl
    | insert a s ha ih =>
      intro hs
      rw [Finset.noncommProd_insert_of_notMem _ _ _ _ ha, map_mul, Module.End.mul_apply, ih, hf]
  intro hv
  have h1 := h Finset.univ (fun i _ k _ _ => commute_emptyMode i k)
  change fock (vacuum (K := K) (ι := ι)) 1 = 1 at h1
  rw [hv, map_zero, LinearMap.zero_apply] at h1
  exact zero_ne_one h1

/-- The embedding is injective. -/
theorem embed_injective : Function.Injective (embed (K := K) (ι := ι)) := by
  refine (injective_iff_map_eq_zero _).2 fun M hM => ?_
  ext a b
  have h : unit (K := K) a a * embed M * unit b b = M a b • unit a b := by
    rw [embed_apply]
    simp only [Finset.mul_sum, Finset.sum_mul, mul_smul_comm, smul_mul_assoc, unit_mul_unit, ite_mul,
      zero_mul, smul_ite, smul_zero]
    rw [Finset.sum_eq_single a]
    · rw [Finset.sum_eq_single b]
      · simp
      · intro j _ hj
        simp [hj]
      · simp
    · intro i _ hi
      exact Finset.sum_eq_zero fun j _ => by simp [Ne.symm hi]
    · simp
  rw [hM, mul_zero, zero_mul, eq_comm] at h
  have hu : unit (K := K) a b ≠ 0 := by
    intro h0
    have : f a * unit (K := K) a b * w b = vacuum := by
      have e1 : f a * w a * vacuum = vacuum (K := K) (ι := ι) := by
        have : w (K := K) a * vacuum = w a * vacuum := rfl
        have h' : f (K := K) a * w a = 1 - w a * f a := by
          rw [eq_sub_iff_add_eq, anticomm_f_w, if_pos rfl]
        rw [h', sub_mul, one_mul, mul_assoc, f_mul_vacuum, mul_zero, sub_zero]
      have e2 : vacuum (K := K) (ι := ι) * (f b * w b) = vacuum := vacuum_mul_emptyMode b
      unfold unit
      calc f a * (w a * vacuum * f b) * w b = (f a * w a * vacuum) * (f b * w b) := by simp only [mul_assoc]
        _ = vacuum := by rw [e1, e2]
    rw [h0, mul_zero, zero_mul] at this
    exact vacuum_ne_zero this.symm
  exact (smul_eq_zero.1 h).resolve_right hu

/-- How the two representations are related: `B M Φ N = Φ (M N) - (tr M / 2) Φ N`. -/
theorem bivector_mul_embed (M N : Matrix ι ι K) :
    bivector M * embed N = embed (M * N) - (⅟2 * M.trace) • embed N := by
  have key : ∀ k l, bivector M * unit (K := K) k l
      = (∑ i, M i k • unit i l) - (⅟2 * M.trace) • unit k l := by
    intro k l
    have h0 : bivector M * vacuum = -((⅟2 * M.trace) • vacuum (K := K) (ι := ι)) := by
      rw [bivector_eq_ordered, sub_mul, smul_mul_assoc, ← Algebra.smul_def]
      have : (∑ i, ∑ j, M i j • (w (K := K) i * wUp j)) * vacuum (K := K) (ι := ι) = 0 := by
        have z : ∀ j, wUp (K := K) j * vacuum (K := K) (ι := ι) = 0 := by
          intro j
          have : wUp (K := K) (ι := ι) j = (2 : K) • f (K := K) (ι := ι) j := by
            unfold f
            rw [smul_smul, mul_invOf_self, one_smul]
          rw [this, smul_mul_assoc, f_mul_vacuum, smul_zero]
        simp only [Finset.sum_mul, smul_mul_assoc, mul_assoc, z, mul_zero, smul_zero, Finset.sum_const_zero]
      rw [this, smul_zero, zero_sub]
    have h1 : bivector M * w k = w k * bivector M + ∑ i, M i k • w i := by
      rw [← bivector_comm_w]
      abel
    unfold unit
    rw [← mul_assoc, ← mul_assoc, h1, add_mul, add_mul, mul_assoc (w k), h0]
    simp only [mul_neg, neg_mul, mul_smul_comm, smul_mul_assoc, Finset.sum_mul]
    abel
  rw [embed_apply N, embed_apply (M * N)]
  simp only [Finset.mul_sum, mul_smul_comm, key, smul_sub, Finset.sum_sub_distrib, Finset.smul_sum]
  congr 1
  · simp only [smul_smul, Matrix.mul_apply, Finset.sum_smul]
    conv_rhs => rw [Finset.sum_comm]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun l _ => ?_
    rw [Finset.sum_comm]
    exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun k _ => by rw [mul_comm]
  · exact Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun l _ => by rw [smul_comm]

/-- The elements `w_i P w^j`, written without the factor 1/2 on `w^j`, multiply as matrix units up to a factor 2. -/
theorem wPw_mul (i j k l : ι) :
    (w (K := K) (ι := ι) i * vacuum (K := K) (ι := ι) * wUp (K := K) (ι := ι) j)
        * (w k * vacuum (K := K) (ι := ι) * wUp l)
      = (if j = k then (2 : K) else 0) • (w i * vacuum (K := K) (ι := ι) * wUp l) := by
  have e : ∀ a b : ι, w (K := K) (ι := ι) a * vacuum (K := K) (ι := ι) * wUp (K := K) (ι := ι) b
      = (2 : K) • unit (K := K) (ι := ι) a b := by
    intro a b
    have h : wUp (K := K) (ι := ι) b = (2 : K) • f (K := K) (ι := ι) b := by
      unfold f
      rw [smul_smul, mul_invOf_self, one_smul]
    rw [h, mul_smul_comm]
    rfl
  rw [e, e, e, smul_mul_assoc, mul_smul_comm, unit_mul_unit]
  split
  · rfl
  · rw [smul_zero, smul_zero, zero_smul]

/-- For two different modes the matrix product vanishes while the geometric product of the bivectors does not:
it is the stated nonzero grade-four element. -/
theorem bivector_grade_four_counterexample {i j : ι} (hij : i ≠ j) :
    Matrix.single i i (1 : K) * Matrix.single j j 1 = 0
      ∧ bivector (Matrix.single i i (1 : K)) * bivector (Matrix.single j j 1) ≠ 0
      ∧ CliffordAlgebra.equivExterior (wittForm (K := K) (ι := ι))
          (bivector (Matrix.single i i (1 : K)) * bivector (Matrix.single j j 1))
        = ((⅟2 : K) * ⅟2 * (⅟2 * ⅟2)) •
          (ExteriorAlgebra.ι K ((Pi.single i 1, Pi.single i 1) : (ι → K) × (ι → K))
            * ExteriorAlgebra.ι K (Pi.single i 1, -Pi.single i 1)
            * ExteriorAlgebra.ι K (Pi.single j 1, Pi.single j 1)
            * ExteriorAlgebra.ι K (Pi.single j 1, -Pi.single j 1)) :=
  ⟨(bivector_single_mul_single_ne_zero hij).1, (bivector_single_mul_single_ne_zero hij).2,
    bivector_single_mul_single_eq_four hij⟩

/-- The vacuum element `P` is a nonzero idempotent, and the `w_i P w^j` multiply as matrix units up to a
factor 2. -/
theorem vacuum_matrix_units :
    vacuum (K := K) (ι := ι) ≠ 0
      ∧ vacuum (K := K) (ι := ι) * vacuum (K := K) (ι := ι) = vacuum (K := K) (ι := ι)
      ∧ ∀ i j k l : ι,
        (w (K := K) (ι := ι) i * vacuum (K := K) (ι := ι) * wUp (K := K) (ι := ι) j)
            * (w k * vacuum (K := K) (ι := ι) * wUp l)
          = (if j = k then (2 : K) else 0) • (w i * vacuum (K := K) (ι := ι) * wUp l) :=
  ⟨vacuum_ne_zero, vacuum_idem, wPw_mul⟩

/-! Equivariance. -/

/-- The change of Witt basis `x ↦ g x`, `y ↦ hᵀ y` with `h g = 1` preserves the quadratic form. -/
def basisChange (g h : Matrix ι ι K) (hg : h * g = 1) :
    (wittForm (K := K) (ι := ι)) →qᵢ (wittForm (K := K) (ι := ι)) where
  toLinearMap := (Matrix.mulVecLin g).prodMap (Matrix.mulVecLin hᵀ)
  map_app' a := by
    have key : (g *ᵥ a.1) ⬝ᵥ (hᵀ *ᵥ a.2) = a.1 ⬝ᵥ a.2 := by
      rw [Matrix.dotProduct_mulVec, Matrix.vecMul_transpose, Matrix.mulVec_mulVec, hg, Matrix.one_mulVec]
    exact congrArg (fun t => 2 * t) key

/-- `B` is equivariant: the automorphism induced by a change of basis sends `B M` to `B (g M h)`, with `h = g⁻¹`.
For an orthogonal `g`, `h = gᵀ`, and the same `g` acts on both halves of every Witt pair. -/
theorem bivector_equivariant (g h : Matrix ι ι K) (hg : h * g = 1) (M : Matrix ι ι K) :
    CliffordAlgebra.map (basisChange g h hg) (bivector M) = bivector (g * M * h) := by
  have hw : ∀ k, CliffordAlgebra.map (basisChange g h hg) (w k) = ∑ i, g i k • w i := by
    intro k
    unfold w
    rw [CliffordAlgebra.map_apply_ι]
    have : basisChange g h hg (Pi.single k 1, 0)
        = ∑ i, g i k • ((Pi.single i 1, 0) : (ι → K) × (ι → K)) := by
      change ((g *ᵥ Pi.single k 1, hᵀ *ᵥ 0) : (ι → K) × (ι → K)) = _
      ext j <;> simp [Prod.fst_sum, Prod.snd_sum, Finset.sum_apply, Pi.single_apply, Matrix.mulVec, dotProduct]
    rw [this]
    simp only [map_sum, map_smul]
  have hu : ∀ l, CliffordAlgebra.map (basisChange g h hg) (wUp l) = ∑ j, h l j • wUp j := by
    intro l
    unfold wUp
    rw [CliffordAlgebra.map_apply_ι]
    have : basisChange g h hg (0, Pi.single l 1)
        = ∑ j, h l j • ((0, Pi.single j 1) : (ι → K) × (ι → K)) := by
      change ((g *ᵥ 0, hᵀ *ᵥ Pi.single l 1) : (ι → K) × (ι → K)) = _
      ext j <;> simp [Prod.fst_sum, Prod.snd_sum, Finset.sum_apply, Pi.single_apply, Matrix.mulVec, dotProduct]
    rw [this]
    simp only [map_sum, map_smul]
  have htr : (g * M * h).trace = M.trace := by
    rw [Matrix.trace_mul_cycle, hg, Matrix.one_mul]
  have sum4 : ∀ F : ι → ι → ι → ι → CliffordAlgebra (wittForm (K := K) (ι := ι)),
      ∑ i, ∑ j, ∑ k, ∑ l, F i j k l = ∑ k, ∑ l, ∑ i, ∑ j, F i j k l := by
    intro F
    calc ∑ i, ∑ j, ∑ k, ∑ l, F i j k l = ∑ i, ∑ k, ∑ j, ∑ l, F i j k l :=
          Finset.sum_congr rfl fun i _ => Finset.sum_comm
      _ = ∑ k, ∑ i, ∑ j, ∑ l, F i j k l := Finset.sum_comm
      _ = ∑ k, ∑ i, ∑ l, ∑ j, F i j k l :=
          Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun i _ => Finset.sum_comm
      _ = ∑ k, ∑ l, ∑ i, ∑ j, F i j k l := Finset.sum_congr rfl fun k _ => Finset.sum_comm
  have main : ∑ k, ∑ l, M k l • ((∑ i, g i k • w (K := K) i) * (∑ j, h l j • wUp j))
      = ∑ i, ∑ j, (g * M * h) i j • (w i * wUp j) := by
    have expand : ∀ a b, (g * M * h) a b = ∑ k, ∑ l, g a k * M k l * h l b := by
      intro a b
      simp only [Matrix.mul_apply, Finset.sum_mul]
      rw [Finset.sum_comm]
    simp only [expand, Finset.sum_smul]
    rw [sum4]
    refine Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun l _ => ?_
    rw [Finset.sum_mul, Finset.smul_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Finset.mul_sum, Finset.smul_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [smul_mul_assoc, mul_smul_comm, smul_smul, smul_smul]
    congr 1
    ring
  rw [bivector_eq_ordered, bivector_eq_ordered, map_sub, map_smul, AlgHom.commutes, htr, ← main]
  congr 2
  simp only [map_sum, map_smul, map_mul, hw, hu]

/-! The split of a matrix into trace, antisymmetric and symmetric traceless parts. -/

/-- The three parts of `M` give three parts of `B M`. -/
theorem bivector_split (M : Matrix ι ι K) [Invertible (Fintype.card ι : K)] :
    bivector M = bivector ((⅟(Fintype.card ι : K) * M.trace) • (1 : Matrix ι ι K))
      + bivector ((⅟2 : K) • (M - Mᵀ))
      + bivector ((⅟2 : K) • (M + Mᵀ) - (⅟(Fintype.card ι : K) * M.trace) • (1 : Matrix ι ι K)) := by
  rw [← map_add, ← map_add]
  congr 1
  have : (⅟2 : K) • (M - Mᵀ) + (⅟2 : K) • (M + Mᵀ) = M := by
    rw [← smul_add, sub_add_add_cancel, ← two_smul K M, smul_smul, invOf_mul_self, one_smul]
  conv_lhs => rw [← this]
  abel

/-- For an orthogonal change of basis (`gᵀ g = 1`) the antisymmetric and symmetric parts are carried separately,
and the trace is unchanged. -/
theorem bivector_split_equivariant (g M : Matrix ι ι K) (hg : gᵀ * g = 1) :
    CliffordAlgebra.map (basisChange g gᵀ hg) (bivector (M - Mᵀ)) = bivector (g * M * gᵀ - (g * M * gᵀ)ᵀ)
      ∧ CliffordAlgebra.map (basisChange g gᵀ hg) (bivector (M + Mᵀ)) = bivector (g * M * gᵀ + (g * M * gᵀ)ᵀ)
      ∧ (g * M * gᵀ).trace = M.trace := by
  have t : (g * M * gᵀ)ᵀ = g * Mᵀ * gᵀ := by
    rw [Matrix.transpose_mul, Matrix.transpose_mul, Matrix.transpose_transpose, Matrix.mul_assoc]
  refine ⟨?_, ?_, ?_⟩
  · rw [bivector_equivariant, t, Matrix.mul_sub, Matrix.sub_mul]
  · rw [bivector_equivariant, t, Matrix.mul_add, Matrix.add_mul]
  · rw [Matrix.trace_mul_cycle, hg, Matrix.one_mul]

/-- The three matrices of the split are antisymmetric, symmetric and symmetric traceless. -/
theorem split_parts (M : Matrix ι ι K) [Invertible (Fintype.card ι : K)] :
    ((⅟2 : K) • (M - Mᵀ))ᵀ = -((⅟2 : K) • (M - Mᵀ))
      ∧ ((⅟2 : K) • (M + Mᵀ) - (⅟(Fintype.card ι : K) * M.trace) • (1 : Matrix ι ι K))ᵀ
          = (⅟2 : K) • (M + Mᵀ) - (⅟(Fintype.card ι : K) * M.trace) • (1 : Matrix ι ι K)
      ∧ ((⅟2 : K) • (M + Mᵀ) - (⅟(Fintype.card ι : K) * M.trace) • (1 : Matrix ι ι K)).trace = 0 := by
  refine ⟨?_, ?_, ?_⟩
  · rw [Matrix.transpose_smul, Matrix.transpose_sub, Matrix.transpose_transpose, ← smul_neg, neg_sub]
  · rw [Matrix.transpose_sub, Matrix.transpose_smul, Matrix.transpose_smul, Matrix.transpose_add,
      Matrix.transpose_transpose, Matrix.transpose_one, add_comm Mᵀ]
  · have h : (⅟2 : K) * (M.trace + M.trace) = M.trace := by
      rw [← two_mul, ← mul_assoc, invOf_mul_self, one_mul]
    rw [Matrix.trace_sub, Matrix.trace_smul, Matrix.trace_smul, Matrix.trace_add, Matrix.trace_transpose,
      Matrix.trace_one, smul_eq_mul, smul_eq_mul, h, mul_comm (⅟(Fintype.card ι : K)), mul_assoc,
      invOf_mul_self, mul_one, sub_self]

/-- The bivector of the unit matrix commutes with every `B M`. -/
theorem bivector_one_commutes (M : Matrix ι ι K) : Commute (bivector (1 : Matrix ι ι K)) (bivector M) := by
  have h := bivector_commutator (1 : Matrix ι ι K) M
  rw [one_mul, mul_one, sub_self, map_zero] at h
  exact sub_eq_zero.1 h

end AimProofs.Dyadic

namespace AimProofs.Dyadic

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- The signature (n, n) form in an orthonormal basis `(m, p)`: `Σ p_i² - Σ m_i²`. -/
def splitForm : QuadraticForm ℝ ((ι → ℝ) × (ι → ℝ)) :=
  (QuadraticMap.weightedSumSquares ℝ (fun _ : ι => (-1 : ℝ))).comp (LinearMap.fst ℝ (ι → ℝ) (ι → ℝ))
    + (QuadraticMap.weightedSumSquares ℝ (fun _ : ι => (1 : ℝ))).comp (LinearMap.snd ℝ (ι → ℝ) (ι → ℝ))

/-- The Witt pairs of the C code, `w = (p + m)/√2`, `w^ = (p - m)/√2`, give an isometry between the split form
in the orthonormal basis and the Witt form. -/
theorem witt_pairs_isometry (x y : ι → ℝ) :
    splitForm ((√2)⁻¹ • (x - y), (√2)⁻¹ • (x + y)) = wittForm (x, y) := by
  have h2 : (√2)⁻¹ * (√2)⁻¹ = (2 : ℝ)⁻¹ := by
    rw [← mul_inv, Real.mul_self_sqrt (by norm_num)]
  rw [wittForm_apply]
  simp only [splitForm, QuadraticMap.add_apply, QuadraticMap.comp_apply, QuadraticMap.weightedSumSquares_apply,
    LinearMap.fst_apply, LinearMap.snd_apply, Pi.smul_apply, Pi.sub_apply, Pi.add_apply, smul_eq_mul, neg_mul,
    one_mul, Finset.sum_neg_distrib, Finset.mul_sum]
  rw [← sub_eq_neg_add, ← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  have : (√2)⁻¹ * (x i + y i) * ((√2)⁻¹ * (x i + y i)) - (√2)⁻¹ * (x i - y i) * ((√2)⁻¹ * (x i - y i))
      = ((√2)⁻¹ * (√2)⁻¹) * (4 * (x i * y i)) := by ring
  rw [this, h2]
  ring

end AimProofs.Dyadic
