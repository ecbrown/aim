/- Copyright (C) 2026 Eric Brown -/
/-
Counting lemmas for sums over permutations, used in the determinant statistics.
-/
import Mathlib.GroupTheory.Perm.Basic
import Mathlib.GroupTheory.Perm.Sign
import Mathlib.Data.Fintype.Perm
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Data.Complex.Basic

open Equiv Finset

namespace AimProofs.Indices

variable {N : ℕ}

/-- A permutation that fixes everything but two points is the identity or their transposition. -/
theorem perm_eq_one_or_swap {j k : Fin N} (π : Perm (Fin N)) (h : ∀ l, l ≠ j → l ≠ k → π l = l) :
    π = 1 ∨ π = swap j k := by
  have key : ∀ m, (m = j ∨ m = k) → π m = j ∨ π m = k := by
    intro m hm
    by_contra hc
    push Not at hc
    have h1 := h (π m) hc.1 hc.2
    have h2 := π.injective h1
    rw [h2] at hc
    rcases hm with rfl | rfl
    · exact hc.1 rfl
    · exact hc.2 rfl
  by_cases hj : π j = j
  · left
    ext1 l
    by_cases hlj : l = j
    · simp [hlj, hj]
    by_cases hlk : l = k
    · subst hlk
      rcases key l (Or.inr rfl) with h1 | h1
      · exact absurd (π.injective (h1.trans hj.symm)) hlj
      · simpa using h1
    · simpa using h l hlj hlk
  · right
    have hjk : π j = k := (key j (Or.inl rfl)).resolve_left hj
    have hne : j ≠ k := fun e => hj (hjk.trans e.symm)
    ext1 l
    by_cases hlj : l = j
    · subst hlj
      rw [swap_apply_left, hjk]
    by_cases hlk : l = k
    · subst hlk
      rw [swap_apply_right]
      rcases key l (Or.inr rfl) with h1 | h1
      · exact h1
      · exact absurd (π.injective (h1.trans hjk.symm)) (Ne.symm hne)
    · rw [swap_apply_of_ne_of_ne hlj hlk, h l hlj hlk]

theorem exists_perm_two {a b a' b' : Fin N} (h : a ≠ b) (h' : a' ≠ b') :
    ∃ π : Perm (Fin N), π a = a' ∧ π b = b' := by
  set π₁ := swap a a' with hπ
  have hb : π₁ b ≠ a' := by
    intro e
    have : π₁ a = a' := by rw [hπ, swap_apply_left]
    exact h (π₁.injective (this.trans e.symm))
  refine ⟨swap (π₁ b) b' * π₁, ?_, ?_⟩
  · have : π₁ a = a' := by rw [hπ, swap_apply_left]
    rw [Perm.mul_apply, this, swap_apply_of_ne_of_ne hb.symm h']
  · rw [Perm.mul_apply, swap_apply_left]

/-- The sum over permutations of a function of the images of two distinct points. -/
theorem sum_perm_two {j k : Fin N} (hjk : j ≠ k) (h : Fin N → Fin N → ℂ) (h0 : ∀ a, h a a = 0) :
    ((N : ℂ) * ((N : ℂ) - 1)) * ∑ σ : Perm (Fin N), h (σ j) (σ k)
      = (N.factorial : ℂ) * ∑ a, ∑ b, h a b := by
  classical
  set c : Fin N → Fin N → ℕ := fun a b => (univ.filter fun σ : Perm (Fin N) => σ j = a ∧ σ k = b).card with hc
  have expand : ∀ g : Fin N → Fin N → ℂ, ∑ σ : Perm (Fin N), g (σ j) (σ k) = ∑ a, ∑ b, (c a b : ℂ) * g a b := by
    intro g
    rw [← Fintype.sum_prod_type' fun a b => (c a b : ℂ) * g a b,
      ← sum_fiberwise_of_maps_to (g := fun σ : Perm (Fin N) => (σ j, σ k)) (t := univ) (fun _ _ => mem_univ _)]
    refine sum_congr rfl fun p _ => ?_
    have e : (univ.filter fun σ : Perm (Fin N) => (σ j, σ k) = p)
        = univ.filter fun σ : Perm (Fin N) => σ j = p.1 ∧ σ k = p.2 := by
      ext σ
      simp [Prod.ext_iff]
    rw [e, sum_congr rfl (g := fun _ => g p.1 p.2), sum_const, nsmul_eq_mul]
    intro σ hσ
    simp only [mem_filter, mem_univ, true_and] at hσ
    rw [hσ.1, hσ.2]
  have diag : ∀ a, c a a = 0 := by
    intro a
    rw [hc]
    refine card_eq_zero.2 (filter_eq_empty_iff.2 fun σ _ hσ => ?_)
    exact hjk (σ.injective (hσ.1.trans hσ.2.symm))
  have le : ∀ a b a' b', a ≠ b → a' ≠ b' → c a b ≤ c a' b' := by
    intro a b a' b' hab hab'
    obtain ⟨π, h1, h2⟩ := exists_perm_two hab hab'
    refine card_le_card_of_injOn (fun σ => π * σ) (fun σ hσ => ?_) (mul_right_injective π).injOn
    simp only [coe_filter, mem_univ, true_and, Set.mem_setOf_eq] at hσ ⊢
    simp [Perm.mul_apply, hσ.1, hσ.2, h1, h2]
  have const : ∀ a b, a ≠ b → c a b = c j k := fun a b hab =>
    le_antisymm (le a b j k hab hjk) (le j k a b hjk hab)
  have factor : ∀ g : Fin N → Fin N → ℂ, (∀ a, g a a = 0) →
      ∑ σ : Perm (Fin N), g (σ j) (σ k) = (c j k : ℂ) * ∑ a, ∑ b, g a b := by
    intro g g0
    rw [expand, mul_sum]
    refine sum_congr rfl fun a _ => ?_
    rw [mul_sum]
    refine sum_congr rfl fun b _ => ?_
    by_cases hab : a = b
    · simp [hab, g0]
    · rw [const a b hab]
  have total := factor (fun a b => if a = b then 0 else 1) (fun a => if_pos rfl)
  have l : ∑ σ : Perm (Fin N), (if σ j = σ k then (0 : ℂ) else 1) = (N.factorial : ℂ) := by
    rw [sum_congr rfl (g := fun _ => (1 : ℂ))]
    · simp [Fintype.card_perm]
    · exact fun σ _ => if_neg fun e => hjk (σ.injective e)
  have r : ∑ a : Fin N, ∑ b : Fin N, (if a = b then (0 : ℂ) else 1) = (N : ℂ) * ((N : ℂ) - 1) := by
    have : ∀ a : Fin N, ∑ b : Fin N, (if a = b then (0 : ℂ) else 1) = (N : ℂ) - 1 := by
      intro a
      have : ∀ b : Fin N, (if a = b then (0 : ℂ) else 1) = 1 - if a = b then 1 else 0 := by
        intro b
        split <;> simp
      simp [this, sum_sub_distrib]
    simp [this]
    ring
  rw [factor h h0, ← l, total, r]
  ring

/-- The sum over permutations of a function of the image of one point. -/
theorem sum_perm_one (j : Fin N) (h : Fin N → ℂ) :
    (N : ℂ) * ∑ σ : Perm (Fin N), h (σ j) = (N.factorial : ℂ) * ∑ a, h a := by
  classical
  have inv : ∀ l : Fin N, ∑ σ : Perm (Fin N), h (σ l) = ∑ σ : Perm (Fin N), h (σ j) := by
    intro l
    refine Fintype.sum_equiv (Equiv.mulRight (swap l j)) _ _ fun σ => ?_
    simp [Perm.mul_apply]
  have : ∑ l : Fin N, ∑ σ : Perm (Fin N), h (σ l) = (N : ℂ) * ∑ σ : Perm (Fin N), h (σ j) := by
    simp [inv]
  rw [← this, sum_comm]
  simp [Equiv.sum_comp, Fintype.card_perm]

end AimProofs.Indices
