/- Copyright (C) 2026 Eric Brown -/
/-
Contraction identities of the one- and two-particle reduced density matrices of a wave function on a finite
spin-orbital basis (register G1, B3). `X` labels the basis; `Psi x` is the coefficient of the ordered tuple `x`.
-/
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Analysis.Complex.Order
import Mathlib.Analysis.Matrix.PosDef
import Mathlib.Tactic.LinearCombination

open Finset Complex ComplexConjugate Matrix
open scoped ComplexOrder

namespace AimProofs.Indices

variable {X : Type*} [Fintype X] {n : ℕ}

/-- The squared norm of a wave function. -/
noncomputable def norm2 (Ψ : (Fin n → X) → ℂ) : ℂ :=
  ∑ x, Ψ x * conj (Ψ x)

/-- The one-particle reduced density matrix of `n + 1` particles, trace normalised to `n + 1`. -/
noncomputable def rdm1 (Ψ : (Fin (n + 1) → X) → ℂ) : Matrix X X ℂ :=
  Matrix.of fun p q => (n + 1 : ℂ) * ∑ r : Fin n → X, Ψ (Fin.cons p r) * conj (Ψ (Fin.cons q r))

/-- The two-particle reduced density matrix of `n + 2` particles, trace normalised to `(n + 2) (n + 1)`. -/
noncomputable def rdm2 (Ψ : (Fin (n + 2) → X) → ℂ) : Matrix (X × X) (X × X) ℂ :=
  Matrix.of fun a b => ((n + 2 : ℂ) * (n + 1)) *
    ∑ t : Fin n → X, Ψ (Fin.cons a.1 (Fin.cons a.2 t)) * conj (Ψ (Fin.cons b.1 (Fin.cons b.2 t)))

theorem sum_cons (f : (Fin (n + 1) → X) → ℂ) : ∑ p, ∑ r : Fin n → X, f (Fin.cons p r) = ∑ x, f x := by
  rw [← Fintype.sum_prod_type']
  exact (Fin.consEquiv fun _ : Fin (n + 1) => X).sum_comp f

/-- The trace of the one-particle matrix is the number of particles times the squared norm. -/
theorem trace_rdm1 (Ψ : (Fin (n + 1) → X) → ℂ) : (rdm1 Ψ).trace = (n + 1) * norm2 Ψ := by
  simp only [Matrix.trace, Matrix.diag, rdm1, of_apply, ← mul_sum, norm2]
  rw [sum_cons fun x => Ψ x * conj (Ψ x)]

/-- **Contraction**: the partial trace of the two-particle matrix is `N - 1` times the one-particle matrix. -/
theorem rdm2_contraction (Ψ : (Fin (n + 2) → X) → ℂ) (p q : X) :
    ∑ r, rdm2 Ψ (p, r) (q, r) = (n + 1) * rdm1 Ψ p q := by
  simp only [rdm2, rdm1, of_apply, ← mul_sum]
  rw [sum_cons fun u => Ψ (Fin.cons p u) * conj (Ψ (Fin.cons q u))]
  push_cast
  ring

/-- The trace of the two-particle matrix is `N (N - 1)` times the squared norm. -/
theorem trace_rdm2 (Ψ : (Fin (n + 2) → X) → ℂ) : (rdm2 Ψ).trace = ((n + 2) * (n + 1)) * norm2 Ψ := by
  rw [Matrix.trace, Fintype.sum_prod_type]
  simp only [Matrix.diag, rdm2_contraction]
  rw [← mul_sum, show ∑ p, rdm1 Ψ p p = (rdm1 Ψ).trace from rfl, trace_rdm1]
  push_cast
  ring

/-- The one-particle matrix is positive semidefinite. -/
theorem rdm1_posSemidef (Ψ : (Fin (n + 1) → X) → ℂ) : (rdm1 Ψ).PosSemidef := by
  set B : Matrix X (Fin n → X) ℂ := Matrix.of fun p r => Ψ (Fin.cons p r) with hB
  have : rdm1 Ψ = ((n + 1 : ℕ) : ℂ) • (B * Bᴴ) := by
    ext p q
    simp [rdm1, hB, Matrix.mul_apply]
  rw [this]
  exact (posSemidef_self_mul_conjTranspose B).smul (Nat.cast_nonneg _)

/-- The two-particle matrix is positive semidefinite. -/
theorem rdm2_posSemidef (Ψ : (Fin (n + 2) → X) → ℂ) : (rdm2 Ψ).PosSemidef := by
  set B : Matrix (X × X) (Fin n → X) ℂ := Matrix.of fun a t => Ψ (Fin.cons a.1 (Fin.cons a.2 t)) with hB
  have : rdm2 Ψ = (((n + 2) * (n + 1) : ℕ) : ℂ) • (B * Bᴴ) := by
    ext a b
    simp [rdm2, hB, Matrix.mul_apply]
  rw [this]
  exact (posSemidef_self_mul_conjTranspose B).smul (Nat.cast_nonneg _)

/-- For a wave function antisymmetric in its first two arguments the two-particle matrix changes sign when the two
particles of an index pair are exchanged, and vanishes on equal spin orbitals. -/
theorem rdm2_antisymm (Ψ : (Fin (n + 2) → X) → ℂ)
    (h : ∀ p r t, Ψ (Fin.cons p (Fin.cons r t)) = -Ψ (Fin.cons r (Fin.cons p t))) (p r : X) (b : X × X) :
    rdm2 Ψ (p, r) b = -rdm2 Ψ (r, p) b ∧ rdm2 Ψ (p, p) b = 0 := by
  have s : ∀ p r, rdm2 Ψ (p, r) b = -rdm2 Ψ (r, p) b := by
    intro p r
    simp only [rdm2, of_apply]
    rw [← mul_neg, ← sum_neg_distrib]
    refine congrArg _ (sum_congr rfl fun t _ => ?_)
    rw [h p r t, neg_mul]
  refine ⟨s p r, ?_⟩
  have := s p p
  linear_combination this / 2

end AimProofs.Indices
