/- Copyright (C) 2026 Eric Brown -/
/-
Certifying the numbers of positive and negative eigenvalues of every symmetric matrix in an interval matrix: a
congruence that makes all of them strictly diagonally dominant fixes the signs.
-/
import AimProofs.Inertia
import Mathlib.LinearAlgebra.Matrix.Gershgorin
import Mathlib.LinearAlgebra.Matrix.Rank

open Matrix QuadraticMap QuadraticForm

namespace AimProofs.Certify

variable {n : ℕ}

/-- A symmetric matrix is positive definite on the coordinates whose diagonal entry exceeds the sum of the other
absolute values of its row; so its positive index is at least the number of positive diagonal entries. -/
theorem ncard_pos_diag_le_sigPos {B : Matrix (Fin n) (Fin n) ℝ} (hs : Bᵀ = B)
    (hd : ∀ i, ∑ j ∈ Finset.univ.erase i, |B i j| < |B i i|) :
    {i | 0 < B i i}.ncard ≤ sigPos B.toQuadraticForm' := by
  set S : Set (Fin n) := {i | 0 < B i i} with hS
  have hsym : ∀ i j, B j i = B i j := fun i j => congrFun (congrFun hs i) j
  have key : (B.toQuadraticForm'.restrict (Pi.spanSubset ℝ S)).PosDef := by
    rintro ⟨v, hv⟩ hv0
    have hz : ∀ i, i ∉ S → v i = 0 := fun i hi => Pi.mem_spanSubset_iff.mp hv i hi
    have hq : B.toQuadraticForm' v = ∑ i, ∑ j, v i * (B i j * v j) := by
      simp only [Matrix.toQuadraticForm', LinearMap.BilinMap.toQuadraticMap_apply, Matrix.toLinearMap₂'_apply',
        dotProduct, Matrix.mulVec, Finset.mul_sum]
    rw [restrict_apply, hq]
    set R : Fin n → ℝ := fun i => ∑ j ∈ Finset.univ.erase i, |B i j| with hR
    have hsplit : ∀ i, ∑ j, v i * (B i j * v j) = B i i * v i ^ 2 + ∑ j ∈ Finset.univ.erase i, v i * (B i j * v j) := by
      intro i
      rw [← Finset.add_sum_erase _ _ (Finset.mem_univ i)]
      ring
    have hlow : ∀ i, B i i * v i ^ 2 - (∑ j ∈ Finset.univ.erase i, |B i j| * (v i ^ 2 + v j ^ 2) / 2) ≤
        ∑ j, v i * (B i j * v j) := by
      intro i
      rw [hsplit i, sub_eq_add_neg, ← Finset.sum_neg_distrib]
      refine add_le_add le_rfl (Finset.sum_le_sum fun j _ => ?_)
      have h1 : |v i * (B i j * v j)| ≤ |B i j| * (v i ^ 2 + v j ^ 2) / 2 := by
        have h2 : |v i| * |v j| ≤ (v i ^ 2 + v j ^ 2) / 2 := by
          have := two_mul_le_add_sq |v i| |v j|
          rw [sq_abs, sq_abs] at this
          linarith
        have e : |v i * (B i j * v j)| = |B i j| * (|v i| * |v j|) := by
          rw [abs_mul, abs_mul]
          ring
        rw [e, mul_div_assoc]
        exact mul_le_mul_of_nonneg_left h2 (abs_nonneg _)
      exact (neg_le_neg h1).trans (neg_abs_le _)
    have hswap : ∑ i, ∑ j ∈ Finset.univ.erase i, |B i j| * v j ^ 2 = ∑ i, R i * v i ^ 2 := by
      rw [Finset.sum_comm' (s' := fun j => Finset.univ.erase j) (t' := Finset.univ)]
      · refine Finset.sum_congr rfl fun j _ => ?_
        simp only [hR, Finset.sum_mul]
        exact Finset.sum_congr rfl fun i _ => by rw [hsym]
      · intro i j
        simp [ne_comm]
    have htot : ∑ i, (B i i - R i) * v i ^ 2 =
        ∑ i, (B i i * v i ^ 2 - ∑ j ∈ Finset.univ.erase i, |B i j| * (v i ^ 2 + v j ^ 2) / 2) := by
      have e : ∀ i, ∑ j ∈ Finset.univ.erase i, |B i j| * (v i ^ 2 + v j ^ 2) / 2 =
          R i * v i ^ 2 / 2 + (∑ j ∈ Finset.univ.erase i, |B i j| * v j ^ 2) / 2 := by
        intro i
        simp only [hR, Finset.sum_mul, Finset.sum_div, ← Finset.sum_add_distrib]
        exact Finset.sum_congr rfl fun j _ => by ring
      simp only [e, sub_mul, Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.sum_div, hswap]
      ring
    have hpos : 0 < ∑ i, (B i i - R i) * v i ^ 2 := by
      have hterm : ∀ i, v i ≠ 0 → 0 < (B i i - R i) * v i ^ 2 := by
        intro i hi
        have hiS : i ∈ S := by
          by_contra h
          exact hi (hz i h)
        have : R i < B i i := by
          have := hd i
          rwa [abs_of_pos (show 0 < B i i from hiS)] at this
        exact mul_pos (sub_pos.2 this) (by positivity)
      have hne : ∃ i, v i ≠ 0 := by
        by_contra h
        exact hv0 (Subtype.ext (funext fun i => not_not.1 fun hi => h ⟨i, hi⟩))
      obtain ⟨i, hi⟩ := hne
      refine Finset.sum_pos' (fun j _ => ?_) ⟨i, Finset.mem_univ _, hterm i hi⟩
      rcases eq_or_ne (v j) 0 with h | h
      · simp [h]
      · exact (hterm j h).le
    rw [htot] at hpos
    exact hpos.trans_le (Finset.sum_le_sum fun i _ => hlow i)
  have h := le_sigPos_of_posDef B.toQuadraticForm' key
  rwa [Pi.dim_spanSubset] at h

/-- The positive and negative indices of a quadratic form on `R^n` add to at most `n`. -/
theorem sigPos_add_sigNeg_le (Q : QuadraticForm ℝ (Fin n → ℝ)) : sigPos Q + sigNeg Q ≤ n := by
  obtain ⟨V, hr, hV⟩ := exists_finrank_eq_sigNeg_and_negDef Q
  have h := sigPos_add_finrank_le_of_nonpos (Q := Q) (V := V) fun x hx => by
    rcases eq_or_ne x 0 with h | h
    · simp [h]
    · have := hV ⟨x, hx⟩ (by simpa using h)
      simp only [restrict_apply, QuadraticMap.neg_apply] at this
      linarith
  rwa [hr, Module.finrank_fin_fun] at h

/-- **Inertia from one congruence.** If `H` is symmetric and every row of `Pᵀ H P` is strictly diagonally dominant,
then `P` and `H` are invertible and the numbers of positive and negative eigenvalues of `H` are the numbers of
positive and negative diagonal entries of `Pᵀ H P`. -/
theorem inertia_of_diagonally_dominant {H P : Matrix (Fin n) (Fin n) ℝ} (hH : H.IsHermitian)
    (hd : ∀ i, ∑ j ∈ Finset.univ.erase i, |(Pᵀ * H * P) i j| < |(Pᵀ * H * P) i i|) :
    P.det ≠ 0 ∧ H.det ≠ 0 ∧ numPos hH = {i | 0 < (Pᵀ * H * P) i i}.ncard ∧
      numNeg hH = {i | (Pᵀ * H * P) i i < 0}.ncard := by
  set B := Pᵀ * H * P with hB
  have hHs : Hᵀ = H := by
    rw [← Matrix.conjTranspose_eq_transpose_of_trivial]
    exact hH
  have hs : Bᵀ = B := by
    rw [hB, Matrix.transpose_mul, Matrix.transpose_mul, Matrix.transpose_transpose, hHs, Matrix.mul_assoc]
  have hdet : B.det ≠ 0 := det_ne_zero_of_sum_row_lt_diag (by simpa only [Real.norm_eq_abs] using hd)
  have e : B.det = P.det * H.det * P.det := by rw [hB, Matrix.det_mul, Matrix.det_mul, Matrix.det_transpose]
  rw [e] at hdet
  have hP : P.det ≠ 0 := right_ne_zero_of_mul hdet
  have hHd : H.det ≠ 0 := right_ne_zero_of_mul (left_ne_zero_of_mul hdet)
  have h1 := ncard_pos_diag_le_sigPos hs hd
  have h2 : {i | B i i < 0}.ncard ≤ sigNeg B.toQuadraticForm' := by
    have hs' : (-B)ᵀ = -B := by rw [Matrix.transpose_neg, hs]
    have h := ncard_pos_diag_le_sigPos hs' (by simpa only [Matrix.neg_apply, abs_neg] using hd)
    have eq : (-B).toQuadraticForm' = -B.toQuadraticForm' := by
      ext x
      simp [Matrix.toQuadraticForm', LinearMap.BilinMap.toQuadraticMap_apply, Matrix.toLinearMap₂'_apply',
        Matrix.neg_mulVec]
    rw [eq, sigPos_neg] at h
    simpa only [Matrix.neg_apply, neg_pos] using h
  have h3 := sigPos_add_sigNeg_le B.toQuadraticForm'
  have h4 : {i | 0 < B i i}.ncard + {i | B i i < 0}.ncard = n := by
    have hc : {i | B i i < 0} = {i | 0 < B i i}ᶜ := by
      ext i
      have hne : B i i ≠ 0 := by
        have := (Finset.sum_nonneg fun j _ => abs_nonneg (B i j)).trans_lt (hd i)
        exact abs_pos.1 this
      simp only [Set.mem_compl_iff, Set.mem_ofPred_eq, not_lt]
      exact ⟨le_of_lt, fun h => lt_of_le_of_ne h hne⟩
    rw [hc, Set.ncard_add_ncard_compl, Nat.card_eq_fintype_card, Fintype.card_fin]
  have heq := equivalent_congruence H P (isUnit_iff_ne_zero.2 hP)
  rw [← hB] at heq
  refine ⟨hP, hHd, ?_, ?_⟩
  · rw [← sigPos_eq_numPos, heq.sigPos_eq]
    omega
  · rw [← sigNeg_eq_numNeg, heq.sigNeg_eq]
    omega

/-- **Inertia of an interval matrix.** Let `H0` be a midpoint, `E` a radius, `P` any matrix, `B = Pᵀ H0 P` and
`R = |P|ᵀ E |P|`. If `Σ_(j ≠ i) (|B i j| + R i j) < |B i i| - R i i` for every row, then every symmetric `H` with
`|H - H0| ≤ E` entrywise is invertible and has as many positive and negative eigenvalues as `B` has positive and
negative diagonal entries. -/
theorem inertia_interval {H H0 E P : Matrix (Fin n) (Fin n) ℝ} (hH : H.IsHermitian)
    (hE : ∀ i j, |H i j - H0 i j| ≤ E i j)
    (hd : ∀ i, ∑ j ∈ Finset.univ.erase i, (|(Pᵀ * H0 * P) i j| + (∑ k, ∑ l, |P k i| * E k l * |P l j|)) <
      |(Pᵀ * H0 * P) i i| - ∑ k, ∑ l, |P k i| * E k l * |P l i|) :
    H.det ≠ 0 ∧ numPos hH = {i | 0 < (Pᵀ * H0 * P) i i}.ncard ∧
      numNeg hH = {i | (Pᵀ * H0 * P) i i < 0}.ncard := by
  set B := Pᵀ * H * P with hB
  set B0 := Pᵀ * H0 * P with hB0
  set R : Fin n → Fin n → ℝ := fun i j => ∑ k, ∑ l, |P k i| * E k l * |P l j| with hR
  have ent : ∀ (M : Matrix (Fin n) (Fin n) ℝ) i j, (Pᵀ * M * P) i j = ∑ k, ∑ l, P k i * M k l * P l j := by
    intro M i j
    simp only [Matrix.mul_apply, Matrix.transpose_apply, Finset.sum_mul]
    exact Finset.sum_comm
  have close : ∀ i j, |B i j - B0 i j| ≤ R i j := by
    intro i j
    rw [hB, hB0, ent, ent, ← Finset.sum_sub_distrib]
    refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun k _ => ?_)
    rw [← Finset.sum_sub_distrib]
    refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun l _ => ?_)
    have e : P k i * H k l * P l j - P k i * H0 k l * P l j = P k i * (H k l - H0 k l) * P l j := by ring
    rw [e, abs_mul, abs_mul]
    exact mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left (hE k l) (abs_nonneg _)) (abs_nonneg _)
  have hR0 : ∀ i j, 0 ≤ R i j := fun i j => (abs_nonneg _).trans (close i j)
  have up : ∀ i j, |B i j| ≤ |B0 i j| + R i j := by
    intro i j
    have := abs_sub_abs_le_abs_sub (B i j) (B0 i j)
    linarith [close i j]
  have dom : ∀ i, ∑ j ∈ Finset.univ.erase i, |B i j| < |B i i| := by
    intro i
    refine (Finset.sum_le_sum fun j _ => up i j).trans_lt ((hd i).trans_le ?_)
    have := abs_sub_abs_le_abs_sub (B0 i i) (B i i)
    rw [abs_sub_comm] at this
    show |B0 i i| - R i i ≤ |B i i|
    linarith [close i i]
  have big : ∀ i, R i i < |B0 i i| := by
    intro i
    have h0 : 0 ≤ ∑ j ∈ Finset.univ.erase i, (|B0 i j| + R i j) :=
      Finset.sum_nonneg fun j _ => add_nonneg (abs_nonneg _) (hR0 i j)
    exact sub_pos.1 (h0.trans_lt (hd i))
  have sign : ∀ i, (0 < B i i ↔ 0 < B0 i i) ∧ (B i i < 0 ↔ B0 i i < 0) := by
    intro i
    have h1 := abs_le.1 (close i i)
    have h2 := big i
    rcases le_or_gt 0 (B0 i i) with h | h
    · rw [abs_of_nonneg h] at h2
      have := hR0 i i
      exact ⟨⟨fun _ => by linarith, fun _ => by linarith [h1.1]⟩,
        ⟨fun _ => by linarith [h1.1], fun _ => by linarith⟩⟩
    · rw [abs_of_neg h] at h2
      have := hR0 i i
      exact ⟨⟨fun _ => by linarith [h1.2], fun _ => by linarith⟩,
        ⟨fun _ => h, fun _ => by linarith [h1.2]⟩⟩
  obtain ⟨-, h2, h3, h4⟩ := inertia_of_diagonally_dominant hH dom
  refine ⟨h2, ?_, ?_⟩
  · rw [h3]
    exact congrArg Set.ncard (Set.ext fun i => (sign i).1)
  · rw [h4]
    exact congrArg Set.ncard (Set.ext fun i => (sign i).2)

end AimProofs.Certify
