/- Copyright (C) 2026 Eric Brown -/
/-
N particles in a finite spin-orbital basis `X`. `Ψ x` is the coefficient of the ordered tuple `x : Fin N → X`.
The Hamiltonian is a one-body matrix `h` for each particle plus a two-body matrix `W` for each pair. In a no-pair
treatment `X` labels positive-energy orbitals and `h`, `W` are the projected matrices (Dirac-Coulomb-Breit: any
Hermitian `h` and `W`). The first equation of the reduced-density-matrix hierarchy.
-/
import Mathlib.Analysis.Calculus.Deriv.Star
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.LinearAlgebra.Matrix.Hermitian
import Mathlib.GroupTheory.Perm.Sign
import Mathlib.Logic.Equiv.Fin.Basic
import AimProofs.IndicesRdm

open Finset Complex ComplexConjugate Matrix Function
open AimProofs.Indices
open scoped ComplexOrder

namespace AimProofs.ManyBody

variable {X : Type*} [Fintype X] [DecidableEq X] {n : ℕ}

/-- The interaction of particle 0 with each of the others. -/
def pair0 (W : Matrix (X × X) (X × X) ℂ) (Ψ : (Fin (n + 1) → X) → ℂ) (x : Fin (n + 1) → X) : ℂ :=
  ∑ j : Fin n, ∑ s, ∑ t, W (x 0, x j.succ) (s, t) * Ψ (Fin.cons s (update (Fin.tail x) j t))

/-- The many-particle Hamiltonian `∑ᵢ h(i) + ∑_{i<j} W(i,j)` on coefficients, built particle by particle. -/
def manyH (h : Matrix X X ℂ) (W : Matrix (X × X) (X × X) ℂ) :
    (n : ℕ) → ((Fin n → X) → ℂ) → (Fin n → X) → ℂ
  | 0, _, _ => 0
  | n + 1, Ψ, x => ∑ s, h (x 0) s * Ψ (Fin.cons s (Fin.tail x)) + pair0 W Ψ x
      + manyH h W n (fun u => Ψ (Fin.cons (x 0) u)) (Fin.tail x)

/-- The Hermitian pairing of coefficient functions. -/
def ip {Y : Type*} [Fintype Y] (Φ Ψ : Y → ℂ) : ℂ :=
  ∑ x, conj (Φ x) * Ψ x

/-- Antisymmetry under every exchange of two particles. -/
def Antisym (Ψ : (Fin n → X) → ℂ) : Prop :=
  ∀ (i j : Fin n), i ≠ j → ∀ x, Ψ (x ∘ Equiv.swap i j) = -Ψ x

theorem sum_split (f : (Fin (n + 1) → X) → ℂ) : ∑ x, f x = ∑ p, ∑ u : Fin n → X, f (Fin.cons p u) :=
  (sum_cons f).symm

/-- Swapping the pair `(p, u j)` with `(s, t)`: an involution of the summation variables. -/
def swapEquiv (j : Fin n) : X × (Fin n → X) × X × X ≃ X × (Fin n → X) × X × X :=
  Involutive.toPerm (fun a => (a.2.2.1, update a.2.1 j a.2.2.2, a.1, a.2.1 j)) fun a => by
    simp [update_self, update_idem, update_eq_self]

theorem swapEquiv_apply (j : Fin n) (p : X) (u : Fin n → X) (s t : X) :
    swapEquiv j (p, u, s, t) = (s, update u j t, p, u j) :=
  rfl

theorem ip_pair0 {W : Matrix (X × X) (X × X) ℂ} (hW : W.IsHermitian) (Φ Ψ : (Fin (n + 1) → X) → ℂ) :
    ip Φ (pair0 W Ψ) = ip (pair0 W Φ) Ψ := by
  have e : ∀ j : Fin n,
      ∑ a : X × (Fin n → X) × X × X, conj (Φ (Fin.cons a.1 a.2.1))
          * (W (a.1, a.2.1 j) (a.2.2.1, a.2.2.2) * Ψ (Fin.cons a.2.2.1 (update a.2.1 j a.2.2.2)))
        = ∑ a : X × (Fin n → X) × X × X, conj (W (a.1, a.2.1 j) (a.2.2.1, a.2.2.2)
          * Φ (Fin.cons a.2.2.1 (update a.2.1 j a.2.2.2))) * Ψ (Fin.cons a.1 a.2.1) := by
    intro j
    refine Fintype.sum_equiv (swapEquiv j) _ _ fun a => ?_
    obtain ⟨p, u, s, t⟩ := a
    rw [swapEquiv_apply]
    simp only [update_self, update_idem, update_eq_self]
    have k : conj (W (s, t) (p, u j)) = W (p, u j) (s, t) := hW.apply (p, u j) (s, t)
    rw [map_mul, k]
    ring
  have l : ip Φ (pair0 W Ψ) = ∑ j : Fin n, ∑ a : X × (Fin n → X) × X × X, conj (Φ (Fin.cons a.1 a.2.1))
      * (W (a.1, a.2.1 j) (a.2.2.1, a.2.2.2) * Ψ (Fin.cons a.2.2.1 (update a.2.1 j a.2.2.2))) := by
    unfold ip pair0
    rw [sum_split]
    simp only [Fin.cons_zero, Fin.cons_succ, Fin.tail_cons, Fintype.sum_prod_type, mul_sum]
    symm
    rw [sum_comm]
    refine sum_congr rfl fun p _ => ?_
    rw [sum_comm]
  have r : ip (pair0 W Φ) Ψ = ∑ j : Fin n, ∑ a : X × (Fin n → X) × X × X,
      conj (W (a.1, a.2.1 j) (a.2.2.1, a.2.2.2) * Φ (Fin.cons a.2.2.1 (update a.2.1 j a.2.2.2)))
        * Ψ (Fin.cons a.1 a.2.1) := by
    unfold ip pair0
    rw [sum_split]
    simp only [Fin.cons_zero, Fin.cons_succ, Fin.tail_cons, Fintype.sum_prod_type, map_sum, sum_mul]
    symm
    rw [sum_comm]
    refine sum_congr rfl fun p _ => ?_
    rw [sum_comm]
  rw [l, r]
  exact sum_congr rfl fun j _ => e j

theorem ip_oneBody0 {h : Matrix X X ℂ} (hh : h.IsHermitian) (Φ Ψ : (Fin (n + 1) → X) → ℂ) :
    ip Φ (fun x => ∑ s, h (x 0) s * Ψ (Fin.cons s (Fin.tail x)))
      = ip (fun x => ∑ s, h (x 0) s * Φ (Fin.cons s (Fin.tail x))) Ψ := by
  unfold ip
  rw [sum_split, sum_split (fun x => conj (∑ s, h (x 0) s * Φ (Fin.cons s (Fin.tail x))) * Ψ x)]
  simp only [Fin.cons_zero, Fin.tail_cons, map_sum, mul_sum, sum_mul]
  have l : ∑ p, ∑ u : Fin n → X, ∑ s, conj (Φ (Fin.cons p u)) * (h p s * Ψ (Fin.cons s u))
      = ∑ u : Fin n → X, ∑ p, ∑ s, conj (Φ (Fin.cons p u)) * (h p s * Ψ (Fin.cons s u)) := sum_comm
  have r : ∑ p, ∑ u : Fin n → X, ∑ s, conj (h p s * Φ (Fin.cons s u)) * Ψ (Fin.cons p u)
      = ∑ u : Fin n → X, ∑ s, ∑ p, conj (h p s * Φ (Fin.cons s u)) * Ψ (Fin.cons p u) := by
    rw [sum_comm]
    exact sum_congr rfl fun u _ => sum_comm
  rw [l, r]
  refine sum_congr rfl fun u _ => sum_congr rfl fun p _ => sum_congr rfl fun s _ => ?_
  have k : conj (h s p) = h p s := hh.apply p s
  rw [map_mul, k]
  ring

/-- With Hermitian `h` and `W` the many-particle Hamiltonian is Hermitian. -/
theorem manyH_hermitian {h : Matrix X X ℂ} {W : Matrix (X × X) (X × X) ℂ} (hh : h.IsHermitian) (hW : W.IsHermitian) :
    ∀ (n : ℕ) (Φ Ψ : (Fin n → X) → ℂ), ip Φ (manyH h W n Ψ) = ip (manyH h W n Φ) Ψ := by
  intro n
  induction n with
  | zero => intro Φ Ψ; simp [ip, manyH]
  | succ n ih =>
    intro Φ Ψ
    have split : ∀ A B C : (Fin (n + 1) → X) → ℂ, ip Φ (fun x => A x + B x + C x) = ip Φ A + ip Φ B + ip Φ C := by
      intro A B C
      simp only [ip, mul_add, sum_add_distrib]
    have split' : ∀ A B C : (Fin (n + 1) → X) → ℂ, ip (fun x => A x + B x + C x) Ψ = ip A Ψ + ip B Ψ + ip C Ψ := by
      intro A B C
      simp only [ip, map_add, add_mul, sum_add_distrib]
    have rest : ip Φ (fun x => manyH h W n (fun u => Ψ (Fin.cons (x 0) u)) (Fin.tail x))
        = ip (fun x => manyH h W n (fun u => Φ (Fin.cons (x 0) u)) (Fin.tail x)) Ψ := by
      unfold ip
      rw [sum_split, sum_split (fun x => conj (manyH h W n (fun u => Φ (Fin.cons (x 0) u)) (Fin.tail x)) * Ψ x)]
      refine sum_congr rfl fun p _ => ?_
      simp only [Fin.cons_zero, Fin.tail_cons]
      exact ih (fun u => Φ (Fin.cons p u)) (fun u => Ψ (Fin.cons p u))
    change ip Φ (fun x => _ + pair0 W Ψ x + _) = ip (fun x => _ + pair0 W Φ x + _) Ψ
    rw [split, split', ip_oneBody0 hh, ip_pair0 hW, rest]

/-- Exchanging the arguments `0` and `j` among those after the first changes the sign of an antisymmetric `Ψ`. -/
theorem antisym_tail {Ψ : (Fin (n + 2) → X) → ℂ} (hA : Antisym Ψ) (s : X) (v : Fin (n + 1) → X) {j : Fin (n + 1)}
    (hj : j ≠ 0) : Ψ (Fin.cons s (v ∘ Equiv.swap 0 j)) = -Ψ (Fin.cons s v) := by
  have e : (Fin.cons s (v ∘ Equiv.swap 0 j) : Fin (n + 2) → X)
      = (Fin.cons s v : Fin (n + 2) → X) ∘ Equiv.swap (Fin.succ 0) j.succ := by
    funext k
    refine Fin.cases ?_ (fun i => ?_) k
    · rw [Function.comp_apply, Equiv.swap_apply_of_ne_of_ne (Fin.succ_ne_zero _).symm (Fin.succ_ne_zero _).symm]
      rfl
    · rw [Function.comp_apply, show Equiv.swap (Fin.succ 0) j.succ i.succ = (Equiv.swap 0 j i).succ from
        (Fin.succ_injective _).swap_apply _ _ _, Fin.cons_succ, Fin.cons_succ, Function.comp_apply]
  rw [e]
  exact hA _ _ (fun h => hj (Fin.succ_injective _ h).symm) _

/-- The interaction of particle 0 with the others, paired with the same antisymmetric state, is `n + 1` times the
interaction with particle 1 alone. -/
theorem sum_pair0_antisym {W : Matrix (X × X) (X × X) ℂ} {Ψ : (Fin (n + 2) → X) → ℂ} (hA : Antisym Ψ) (p q : X) :
    ∑ u : Fin (n + 1) → X, pair0 W Ψ (Fin.cons p u) * conj (Ψ (Fin.cons q u))
      = (n + 1) * ∑ r, ∑ s, ∑ t, W (p, r) (s, t)
          * ∑ w : Fin n → X, Ψ (Fin.cons s (Fin.cons t w)) * conj (Ψ (Fin.cons q (Fin.cons r w))) := by
  set T : Fin (n + 1) → ℂ := fun j => ∑ u : Fin (n + 1) → X, ∑ s, ∑ t,
    W (p, u j) (s, t) * Ψ (Fin.cons s (update u j t)) * conj (Ψ (Fin.cons q u)) with hT
  have l : ∑ u : Fin (n + 1) → X, pair0 W Ψ (Fin.cons p u) * conj (Ψ (Fin.cons q u)) = ∑ j, T j := by
    simp only [pair0, Fin.cons_zero, Fin.cons_succ, Fin.tail_cons, sum_mul, hT]
    exact sum_comm
  have same : ∀ j, T j = T 0 := by
    intro j
    by_cases hj : j = 0
    · rw [hj]
    simp only [hT]
    refine Fintype.sum_equiv (Equiv.arrowCongr (Equiv.swap 0 j) (Equiv.refl X)) _ _ fun u => ?_
    have ev : (Equiv.arrowCongr (Equiv.swap 0 j) (Equiv.refl X)) u = u ∘ Equiv.swap 0 j := by
      funext k
      simp [Equiv.arrowCongr]
    rw [ev]
    refine sum_congr rfl fun s _ => sum_congr rfl fun t _ => ?_
    have u0 : (u ∘ Equiv.swap 0 j) 0 = u j := by simp
    have up : update (u ∘ Equiv.swap 0 j) 0 t = update u j t ∘ Equiv.swap 0 j := by
      rw [update_comp_equiv]
      simp
    rw [u0, up, antisym_tail hA s _ hj, antisym_tail hA q _ hj, map_neg]
    ring
  have first : T 0 = ∑ r, ∑ s, ∑ t, W (p, r) (s, t)
      * ∑ w : Fin n → X, Ψ (Fin.cons s (Fin.cons t w)) * conj (Ψ (Fin.cons q (Fin.cons r w))) := by
    simp only [hT]
    rw [sum_split]
    refine sum_congr rfl fun r _ => ?_
    rw [sum_comm]
    refine sum_congr rfl fun s _ => ?_
    rw [sum_comm]
    refine sum_congr rfl fun t _ => ?_
    rw [mul_sum]
    refine sum_congr rfl fun w _ => ?_
    simp only [Fin.cons_zero, Fin.update_cons_zero]
    ring
  rw [l, sum_congr rfl fun j _ => same j, sum_const, card_univ, Fintype.card_fin, nsmul_eq_mul, first]
  push_cast
  ring

/-- The two-body term of the first hierarchy equation. -/
def pairTerm (W Γ : Matrix (X × X) (X × X) ℂ) (p q : X) : ℂ :=
  ∑ r, ∑ s, ∑ t, (W (p, r) (s, t) * Γ (s, t) (q, r) - Γ (p, r) (s, t) * W (s, t) (q, r))

/-- **First equation of the hierarchy** for `n + 2` particles: if `i ∂_t Ψ = H Ψ` and `Ψ` is antisymmetric at the
time considered, then `∂_t γ = -i ([h, γ] + two-body term of the two-particle matrix)`. -/
theorem hasDerivAt_rdm1 {h : Matrix X X ℂ} {W : Matrix (X × X) (X × X) ℂ} (hh : h.IsHermitian) (hW : W.IsHermitian)
    (Ψ : ℝ → (Fin (n + 2) → X) → ℂ) (t : ℝ) (hA : Antisym (Ψ t))
    (heq : ∀ x, HasDerivAt (fun τ => Ψ τ x) (-I * manyH h W (n + 2) (Ψ t) x) t) (p q : X) :
    HasDerivAt (fun τ => rdm1 (Ψ τ) p q)
      (-I * ((h * rdm1 (Ψ t) - rdm1 (Ψ t) * h) p q + pairTerm W (rdm2 (Ψ t)) p q)) t := by
  set Φ := Ψ t with hΦ
  have d : HasDerivAt (fun τ => rdm1 (Ψ τ) p q) (((n + 1 : ℕ) + 1 : ℂ) * ∑ u : Fin (n + 1) → X,
      (-I * manyH h W (n + 2) Φ (Fin.cons p u) * conj (Φ (Fin.cons q u))
        + Φ (Fin.cons p u) * conj (-I * manyH h W (n + 2) Φ (Fin.cons q u)))) t := by
    simp only [rdm1, of_apply]
    refine HasDerivAt.const_mul _ (HasDerivAt.fun_sum fun u _ => ?_)
    exact (heq _).mul (heq _).star
  refine d.congr_deriv ?_
  -- split the Hamiltonian
  set A : X → X → ℂ := fun p q => ∑ u : Fin (n + 1) → X,
    (∑ s, h p s * Φ (Fin.cons s u)) * conj (Φ (Fin.cons q u)) with hAd
  set B : X → X → ℂ := fun p q => ∑ u : Fin (n + 1) → X, pair0 W Φ (Fin.cons p u) * conj (Φ (Fin.cons q u)) with hBd
  set C : X → X → ℂ := fun p q => ∑ u : Fin (n + 1) → X,
    manyH h W (n + 1) (fun v => Φ (Fin.cons p v)) u * conj (Φ (Fin.cons q u)) with hCd
  have H : ∀ p u, manyH h W (n + 2) Φ (Fin.cons p u) = ∑ s, h p s * Φ (Fin.cons s u) + pair0 W Φ (Fin.cons p u)
      + manyH h W (n + 1) (fun v => Φ (Fin.cons p v)) u := fun p u => by
    conv_lhs => unfold manyH
    simp only [Fin.cons_zero, Fin.tail_cons]
  have e1 : ∑ u : Fin (n + 1) → X, (-I * manyH h W (n + 2) Φ (Fin.cons p u) * conj (Φ (Fin.cons q u))
        + Φ (Fin.cons p u) * conj (-I * manyH h W (n + 2) Φ (Fin.cons q u)))
      = -I * ((A p q + B p q + C p q) - conj (A q p + B q p + C q p)) := by
    simp only [hAd, hBd, hCd, ← sum_add_distrib, map_sum, ← sum_sub_distrib, mul_sum]
    refine sum_congr rfl fun u _ => ?_
    rw [H p u, H q u]
    simp only [map_mul, map_neg, map_add, conj_I, conj_conj]
    ring
  have eC : C p q = conj (C q p) := by
    have k := manyH_hermitian hh hW (n + 1) (fun v => Φ (Fin.cons q v)) (fun v => Φ (Fin.cons p v))
    unfold ip at k
    have l : C p q = ∑ u : Fin (n + 1) → X, conj (Φ (Fin.cons q u)) * manyH h W (n + 1) (fun v => Φ (Fin.cons p v)) u :=
      sum_congr rfl fun u _ => mul_comm _ _
    have r : conj (C q p)
        = ∑ u : Fin (n + 1) → X, conj (manyH h W (n + 1) (fun v => Φ (Fin.cons q v)) u) * Φ (Fin.cons p u) := by
      simp only [hCd, map_sum, map_mul, conj_conj]
    rw [l, r, k]
  have eA : ∀ p q, ((n + 1 : ℕ) + 1 : ℂ) * A p q = (h * rdm1 Φ) p q := by
    intro p q
    simp only [hAd, Matrix.mul_apply, rdm1, of_apply, sum_mul, mul_sum]
    rw [sum_comm]
    exact sum_congr rfl fun s _ => sum_congr rfl fun u _ => by ring
  have eA' : ((n + 1 : ℕ) + 1 : ℂ) * conj (A q p) = (rdm1 Φ * h) p q := by
    have k := congrArg conj (eA q p)
    rw [map_mul] at k
    have c : conj (((n + 1 : ℕ) + 1 : ℂ)) = ((n + 1 : ℕ) + 1 : ℂ) := by simp [map_add]
    rw [c] at k
    rw [k]
    simp only [Matrix.mul_apply, map_sum, map_mul, rdm1, of_apply, map_natCast, map_add, map_one, conj_conj]
    refine sum_congr rfl fun s _ => ?_
    have hs : conj (h q s) = h s q := hh.apply s q
    rw [hs, mul_comm]
    congr 2
    exact sum_congr rfl fun u _ => mul_comm _ _
  have eB : ∀ p q, ((n + 1 : ℕ) + 1 : ℂ) * B p q = ∑ r, ∑ s, ∑ t, W (p, r) (s, t) * rdm2 Φ (s, t) (q, r) := by
    intro p q
    simp only [hBd]
    rw [sum_pair0_antisym hA]
    simp only [rdm2, of_apply, mul_sum]
    refine sum_congr rfl fun r _ => sum_congr rfl fun s _ => sum_congr rfl fun t _ => sum_congr rfl fun w _ => ?_
    push_cast
    ring
  have eB' : ((n + 1 : ℕ) + 1 : ℂ) * conj (B q p) = ∑ r, ∑ s, ∑ t, rdm2 Φ (p, r) (s, t) * W (s, t) (q, r) := by
    have k := congrArg conj (eB q p)
    rw [map_mul] at k
    have c : conj (((n + 1 : ℕ) + 1 : ℂ)) = ((n + 1 : ℕ) + 1 : ℂ) := by simp [map_add]
    rw [c] at k
    rw [k]
    simp only [map_sum, map_mul]
    refine sum_congr rfl fun r _ => sum_congr rfl fun s _ => sum_congr rfl fun t _ => ?_
    have w : conj (W (q, r) (s, t)) = W (s, t) (q, r) := hW.apply (s, t) (q, r)
    have g : conj (rdm2 Φ (s, t) (q, r)) = rdm2 Φ (q, r) (s, t) := (rdm2_posSemidef Φ).isHermitian.apply (q, r) (s, t)
    have g' : conj (rdm2 Φ (s, t) (p, r)) = rdm2 Φ (p, r) (s, t) := (rdm2_posSemidef Φ).isHermitian.apply (p, r) (s, t)
    rw [w, mul_comm]
    congr 1
    try exact g'
  rw [e1, eC]
  simp only [pairTerm, sum_sub_distrib, Matrix.sub_apply]
  rw [← eA p q, ← eA', ← eB p q, ← eB']
  simp only [map_add]
  ring

end AimProofs.ManyBody
