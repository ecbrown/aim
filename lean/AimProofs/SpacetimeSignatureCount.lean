/- Copyright (C) 2026 Eric Brown -/
import AimProofs.Inertia
import Mathlib.Tactic.FinCases

open Matrix QuadraticMap

namespace AimProofs.SpacetimeSignature

/-- The abstract four-dimensional inertia pairs `(n₊, n₋)`, allowing zero eigenvalues. -/
abbrev InertiaPair4 := {p : Fin 5 × Fin 5 // p.1.val + p.2.val ≤ 4}

/-- Rank and signed signature associated with an inertia pair. -/
def rankSignature (p : InertiaPair4) : ℕ × ℤ :=
  (p.1.1.val + p.1.2.val, (p.1.1.val : ℤ) - p.1.2.val)

/-- There are fifteen possible four-dimensional inertia pairs, including the zero Hessian. -/
theorem inertiaPair4_card : Fintype.card InertiaPair4 = 15 := by decide

/-- The five full-rank classes have signatures `-4, -2, 0, 2, 4`. -/
abbrev FullRankPair4 := {p : InertiaPair4 // p.1.1.val + p.1.2.val = 4}

theorem fullRankPair4_card : Fintype.card FullRankPair4 = 5 := by decide

/-- Fourteen inertia pairs have positive rank. -/
abbrev ProperPair4 := {p : InertiaPair4 // 0 < p.1.1.val + p.1.2.val}

theorem properPair4_card : Fintype.card ProperPair4 = 14 := by decide

/-- At rank `r`, the number of inertia pairs is `r + 1`. -/
abbrev RankFiber4 (r : Fin 5) := {p : InertiaPair4 // p.1.1.val + p.1.2.val = r.val}

theorem rankFiber4_card (r : Fin 5) : Fintype.card (RankFiber4 r) = r.val + 1 := by
  fin_cases r <;> decide

/-- The rank and signed signature distinguish all admissible inertia pairs. -/
theorem rankSignature_injective : Function.Injective rankSignature := by
  intro x y h
  rcases x with ⟨⟨p, q⟩, hpq⟩
  rcases y with ⟨⟨u, v⟩, huv⟩
  change (p.val + q.val, (p.val : ℤ) - q.val) = (u.val + v.val, (u.val : ℤ) - v.val) at h
  simp only [Prod.mk.injEq] at h
  rcases h with ⟨hr, hs⟩
  have hp : p.val = u.val := by omega
  have hq : q.val = v.val := by omega
  apply Subtype.ext
  apply Prod.ext
  · exact Fin.ext hp
  · exact Fin.ext hq

/-- The real symmetric Hessian's inertia gives one of the admissible pairs. -/
noncomputable def matrixInertia (H : Matrix (Fin 4) (Fin 4) ℝ) (hH : H.IsHermitian) :
    InertiaPair4 := by
  have rankBound : H.rank ≤ 4 := Matrix.rank_le_width H
  have bound : AimProofs.numPos hH + AimProofs.numNeg hH ≤ 4 :=
    AimProofs.rank_eq_numPos_add_numNeg hH ▸ rankBound
  exact ⟨⟨⟨AimProofs.numPos hH, by omega⟩, ⟨AimProofs.numNeg hH, by omega⟩⟩, bound⟩

/-- The enumerated pair gives the Hessian's actual rank and signed inertia. -/
theorem matrixInertia_rankSignature (H : Matrix (Fin 4) (Fin 4) ℝ) (hH : H.IsHermitian) :
    rankSignature (matrixInertia H hH) =
      (H.rank, (AimProofs.numPos hH : ℤ) - AimProofs.numNeg hH) := by
  change (AimProofs.numPos hH + AimProofs.numNeg hH,
    (AimProofs.numPos hH : ℤ) - AimProofs.numNeg hH) = _
  rw [← AimProofs.rank_eq_numPos_add_numNeg hH]

/-- A four-dimensional coordinate type split into positive, negative, and null directions. -/
abbrev Coord4 (p q : Fin 5) := Fin p.val ⊕ (Fin q.val ⊕ Fin (4 - (p.val + q.val)))

def diagWeight4 (p q : Fin 5) : Coord4 p q → ℝ
  | Sum.inl _ => 1
  | Sum.inr (Sum.inl _) => -1
  | Sum.inr (Sum.inr _) => 0

/-- A diagonal real symmetric form with the prescribed positive, negative, and null coordinate blocks. -/
noncomputable def diagonalHessian4 (p q : Fin 5) : Matrix (Coord4 p q) (Coord4 p q) ℝ :=
  Matrix.diagonal (diagWeight4 p q)

lemma diagonalHessian4_isHermitian (p q : Fin 5) : (diagonalHessian4 p q).IsHermitian := by
  rw [diagonalHessian4, Matrix.isHermitian_diagonal_iff]
  intro i
  cases i with
  | inl i => simp [IsSelfAdjoint, diagWeight4]
  | inr i =>
    cases i with
    | inl i => simp [IsSelfAdjoint, diagWeight4]
    | inr i => simp [IsSelfAdjoint, diagWeight4]

def positiveIndex4Equiv (p q : Fin 5) :
    {i : Coord4 p q // 0 < diagWeight4 p q i} ≃ Fin p.val where
  toFun i := by
    cases i with
    | mk i hi =>
      cases i with
      | inl j => exact j
      | inr j =>
        cases j with
        | inl j => norm_num [diagWeight4] at hi
        | inr j => norm_num [diagWeight4] at hi
  invFun j := ⟨Sum.inl j, by simp [diagWeight4]⟩
  left_inv := by
    intro i
    cases i with
    | mk i hi =>
      cases i with
      | inl j => rfl
      | inr i =>
        cases i with
        | inl j => norm_num [diagWeight4] at hi
        | inr j => norm_num [diagWeight4] at hi
  right_inv := by
    intro j
    rfl

def negativeIndex4Equiv (p q : Fin 5) :
    {i : Coord4 p q // diagWeight4 p q i < 0} ≃ Fin q.val where
  toFun i := by
    cases i with
    | mk i hi =>
      cases i with
      | inl j => norm_num [diagWeight4] at hi
      | inr j =>
        cases j with
        | inl j => exact j
        | inr j => norm_num [diagWeight4] at hi
  invFun j := ⟨Sum.inr (Sum.inl j), by simp [diagWeight4]⟩
  left_inv := by
    intro i
    cases i with
    | mk i hi =>
      cases i with
      | inl j => norm_num [diagWeight4] at hi
      | inr j =>
        cases j with
        | inl j => apply Subtype.ext; rfl
        | inr j => norm_num [diagWeight4] at hi
  right_inv := by
    intro j
    rfl

theorem coord4_card (p q : Fin 5) (hpq : p.val + q.val ≤ 4) : Fintype.card (Coord4 p q) = 4 := by
  simp [Coord4]
  omega

theorem diagonalHessian4_numPos (p q : Fin 5) :
    AimProofs.numPos (diagonalHessian4_isHermitian p q) = p.val := by
  rw [← AimProofs.sigPos_eq_numPos, diagonalHessian4,
    AimProofs.toQuadraticForm_diagonal, QuadraticForm.sigPos_weightedSumSquares,
    Set.ncard_ofPred]
  rw [Nat.card_congr (positiveIndex4Equiv p q)]
  simp

theorem diagonalHessian4_numNeg (p q : Fin 5) :
    AimProofs.numNeg (diagonalHessian4_isHermitian p q) = q.val := by
  rw [← AimProofs.sigNeg_eq_numNeg, diagonalHessian4,
    AimProofs.toQuadraticForm_diagonal, QuadraticForm.sigNeg_weightedSumSquares,
    Set.ncard_ofPred]
  rw [Nat.card_congr (negativeIndex4Equiv p q)]
  simp

theorem diagonalHessian4_rank (p q : Fin 5) (_hpq : p.val + q.val ≤ 4) :
    (diagonalHessian4 p q).rank = p.val + q.val := by
  rw [AimProofs.rank_eq_numPos_add_numNeg (diagonalHessian4_isHermitian p q),
    diagonalHessian4_numPos, diagonalHessian4_numNeg]

/-- Every admissible inertia pair has a diagonal symmetric representative on a four-dimensional space. -/
theorem every_inertiaPair4_has_diagonalRepresentative (x : InertiaPair4) :
    Fintype.card (Coord4 x.1.1 x.1.2) = 4
      ∧ AimProofs.numPos (diagonalHessian4_isHermitian x.1.1 x.1.2) = x.1.1.val
      ∧ AimProofs.numNeg (diagonalHessian4_isHermitian x.1.1 x.1.2) = x.1.2.val := by
  refine ⟨coord4_card x.1.1 x.1.2 x.2, diagonalHessian4_numPos x.1.1 x.1.2,
    diagonalHessian4_numNeg x.1.1 x.1.2⟩

end AimProofs.SpacetimeSignature
