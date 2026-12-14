/- Copyright (C) 2026 Eric Brown -/
/-
The squared Dirac operator for a charge -1 particle in static fields: the algebraic core.

Everything is an identity in a ring over ℂ. The hypotheses are the multiplication table of the matrices and the
commutators of the operators. `AimProofs/SquaredDiracFields.lean` proves those commutators for the differential
operator `π = -i ∇ + A/c`, which is where the two signs in the result come from.
-/
import Mathlib.Analysis.Complex.Basic
import Mathlib.Tactic.Abel

open Complex

namespace AimProofs.Squared

variable {R : Type*} [Ring R] [Algebra ℂ R]

/-- The multiplication table of the Dirac matrices `α_k`, `β` and `Σ_k`. -/
structure DiracMatrices (α : Fin 3 → R) (β : R) (S : Fin 3 → R) : Prop where
  sq : ∀ k, α k * α k = 1
  m01 : α 0 * α 1 = I • S 2
  m10 : α 1 * α 0 = -(I • S 2)
  m12 : α 1 * α 2 = I • S 0
  m21 : α 2 * α 1 = -(I • S 0)
  m20 : α 2 * α 0 = I • S 1
  m02 : α 0 * α 2 = -(I • S 1)
  beta_sq : β * β = 1
  anti : ∀ k, α k * β + β * α k = 0

/-- Commutators of the kinetic momenta `π_k` and of the potential energy `V` in static fields, for charge -1:
`[π_j, π_k] = -(i/c) ε_jkl B_l` and `[π_k, V] = -i E_k`, with the matrices commuting with all of these. -/
structure StaticFields (α : Fin 3 → R) (β : R) (π : Fin 3 → R) (V : R) (B E : Fin 3 → R) (c : ℂ) : Prop where
  alpha_pi : ∀ j k, Commute (α j) (π k)
  beta_pi : ∀ k, Commute β (π k)
  alpha_V : ∀ k, Commute (α k) V
  beta_V : Commute β V
  pi01 : π 0 * π 1 - π 1 * π 0 = (-I / c) • B 2
  pi12 : π 1 * π 2 - π 2 * π 1 = (-I / c) • B 0
  pi20 : π 2 * π 0 - π 0 * π 2 = (-I / c) • B 1
  pi_V : ∀ k, π k * V - V * π k = (-I) • E k

/-- The field-free part of the Dirac Hamiltonian, `c α·π + c² β`. -/
def kinetic (α : Fin 3 → R) (β : R) (π : Fin 3 → R) (c : ℂ) : R :=
  c • (∑ k, α k * π k) + c ^ 2 • β

variable {α : Fin 3 → R} {β : R} {S π : Fin 3 → R} {V : R} {B E : Fin 3 → R} {c : ℂ}

/-- `(α·π)² = π² + Σ·B/c`. -/
theorem alpha_pi_sq (hD : DiracMatrices α β S) (hF : StaticFields α β π V B E c) :
    (∑ k, α k * π k) * (∑ k, α k * π k) = (∑ k, π k * π k) + c⁻¹ • ∑ k, S k * B k := by
  have move : ∀ j k, α j * π j * (α k * π k) = (α j * α k) * (π j * π k) := by
    intro j k
    rw [mul_assoc, ← mul_assoc (π j), ← (hF.alpha_pi k j).eq, mul_assoc, ← mul_assoc]
  have pair : ∀ j k l : Fin 3, α j * α k = I • S l → α k * α j = -(I • S l) →
      π j * π k - π k * π j = (-I / c) • B l →
      (α j * α k) * (π j * π k) + (α k * α j) * (π k * π j) = c⁻¹ • (S l * B l) := by
    intro j k l h1 h2 h3
    rw [h2, ← h1, neg_mul, ← sub_eq_add_neg, ← mul_sub, h3, h1, smul_mul_assoc, mul_smul_comm, smul_smul]
    congr 1
    rw [mul_div_assoc', mul_neg, I_mul_I, neg_neg, one_div]
  have p01 := pair 0 1 2 hD.m01 hD.m10 hF.pi01
  have p12 := pair 1 2 0 hD.m12 hD.m21 hF.pi12
  have p20 := pair 2 0 1 hD.m20 hD.m02 hF.pi20
  simp only [Fin.sum_univ_three, add_mul, mul_add, move, hD.sq, one_mul, smul_add]
  rw [← p01, ← p12, ← p20]
  abel

/-- `(c α·π + c² β)² = c² (π² + Σ·B/c) + c⁴`. -/
theorem kinetic_sq (hD : DiracMatrices α β S) (hF : StaticFields α β π V B E c) :
    kinetic α β π c * kinetic α β π c
      = c ^ 2 • ((∑ k, π k * π k) + c⁻¹ • ∑ k, S k * B k) + c ^ 4 • (1 : R) := by
  have cross : (∑ k, α k * π k) * β + β * (∑ k, α k * π k) = 0 := by
    rw [Finset.sum_mul, Finset.mul_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_eq_zero fun k _ => ?_
    rw [mul_assoc, ← (hF.beta_pi k).eq, ← mul_assoc, ← mul_assoc β, ← add_mul, hD.anti, zero_mul]
  unfold kinetic
  rw [← alpha_pi_sq hD hF]
  set D := ∑ k, α k * π k
  have e : D * β = -(β * D) := eq_neg_of_add_eq_zero_left cross
  simp only [add_mul, mul_add, smul_mul_assoc, mul_smul_comm, smul_smul, hD.beta_sq, e, smul_neg]
  simp only [smul_add, smul_neg, smul_smul]
  rw [show c ^ 2 * c = c * c ^ 2 by ring, show c ^ 2 * c ^ 2 = c ^ 4 by ring, show c * c = c ^ 2 by ring]
  abel

/-- `[c α·π + c² β, V] = -i c α·E`. -/
theorem kinetic_comm_potential (hF : StaticFields α β π V B E c) :
    kinetic α β π c * V - V * kinetic α β π c = (-(I * c)) • ∑ k, α k * E k := by
  have h : (∑ k, α k * π k) * V - V * (∑ k, α k * π k) = (-I) • ∑ k, α k * E k := by
    rw [Finset.sum_mul, Finset.mul_sum, ← Finset.sum_sub_distrib, Finset.smul_sum]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [mul_assoc, ← mul_assoc V, ← (hF.alpha_V k).eq, mul_assoc, ← mul_sub, hF.pi_V, mul_smul_comm]
  unfold kinetic
  rw [add_mul, mul_add, smul_mul_assoc, smul_mul_assoc, mul_smul_comm, mul_smul_comm, hF.beta_V.eq,
    add_sub_add_right_eq_sub, ← smul_sub, h, smul_smul]
  congr 1
  ring

/-- A solution of `(c α·π + c² β + V) ψ = ε ψ` obeys
`(π² + Σ·B/c - (i/c) α·E) ψ = ((ε - V)² / c² - c²) ψ`. -/
theorem squared_equation {W : Type*} [AddCommGroup W] [Module ℂ W]
    {α : Fin 3 → Module.End ℂ W} {β : Module.End ℂ W} {S π : Fin 3 → Module.End ℂ W} {V : Module.End ℂ W}
    {B E : Fin 3 → Module.End ℂ W} {c ε : ℂ} (hc : c ≠ 0)
    (hD : DiracMatrices α β S) (hF : StaticFields α β π V B E c)
    (ψ : W) (hψ : (kinetic α β π c + V) ψ = ε • ψ) :
    ((∑ k, π k * π k) + c⁻¹ • (∑ k, S k * B k) - (I / c) • ∑ k, α k * E k) ψ
      = (c ^ 2)⁻¹ • (ε • (ε • ψ - V ψ) - V (ε • ψ - V ψ)) - c ^ 2 • ψ := by
  set M := kinetic α β π c with hM
  have h1 : M ψ = ε • ψ - V ψ := by
    rw [eq_sub_iff_add_eq, ← LinearMap.add_apply]
    exact hψ
  have h2 : M (M ψ) = ε • (M ψ) - V (M ψ) + (I * c) • (∑ k, α k * E k) ψ := by
    have comm : M (V ψ) = V (M ψ) + (-(I * c)) • (∑ k, α k * E k) ψ := by
      have := congrArg (fun T : Module.End ℂ W => T ψ) (kinetic_comm_potential hF)
      simp only [LinearMap.sub_apply, Module.End.mul_apply, LinearMap.smul_apply] at this
      rw [← this]
      abel
    conv_lhs => rw [h1]
    rw [map_sub, map_smul, comm, neg_smul]
    abel
  have h3 : M (M ψ) = c ^ 2 • ((∑ k, π k * π k) + c⁻¹ • ∑ k, S k * B k) ψ + c ^ 4 • ψ := by
    have := congrArg (fun T : Module.End ℂ W => T ψ) (kinetic_sq hD hF)
    simpa only [Module.End.mul_apply, LinearMap.add_apply, LinearMap.smul_apply, Module.End.one_apply] using this
  rw [h3, h1] at h2
  rw [← h1] at h2 ⊢
  have h4 : c ^ 2 • ((∑ k, π k * π k) + c⁻¹ • ∑ k, S k * B k) ψ - (I * c) • (∑ k, α k * E k) ψ
      = ε • (M ψ) - V (M ψ) - c ^ 4 • ψ := by
    rw [eq_sub_iff_add_eq, sub_add_eq_add_sub, h2, add_sub_cancel_right]
  have h5 := congrArg (fun v => (c ^ 2)⁻¹ • v) h4
  simp only [smul_sub, smul_smul] at h5
  have c2 : c ^ 2 ≠ 0 := pow_ne_zero _ hc
  rw [inv_mul_cancel₀ c2, one_smul, show (c ^ 2)⁻¹ * (I * c) = I / c by field_simp,
    show (c ^ 2)⁻¹ * c ^ 4 = c ^ 2 by field_simp] at h5
  rw [LinearMap.sub_apply, LinearMap.smul_apply, smul_sub, smul_smul]
  exact h5

end AimProofs.Squared
