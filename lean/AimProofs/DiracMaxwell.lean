/- Copyright (C) 2026 Eric Brown -/
/-
Maxwell's equations with a charge density and current density as sources: charge continuity, Poynting's theorem,
the momentum balance with the Maxwell stress, and their forms on a rectangular box.

Gaussian units, as used with atomic units elsewhere in this library (`c = 1/α`):
`div E = 4πρ`, `div B = 0`, `curl E = -∂_t B / c`, `curl B = (4π/c) J + ∂_t E / c`.
Spacetime is `ℝ × (Fin 3 → ℝ)`. `ρ` and `J` are charge and charge current: an electron density `n` with current `j`
enters as `ρ = -n`, `J = -j`.
-/
import Mathlib.Analysis.Calculus.FDeriv.Symmetric
import Mathlib.Analysis.Real.Pi.Bounds
import AimProofs.OpenRegion

open MeasureTheory Set Real Filter
open AimProofs.Open
open scoped Topology

namespace AimProofs.Maxwell

/-- Spacetime. -/
abbrev ST := ℝ × (Fin 3 → ℝ)

/-- A vector field on spacetime, by components. -/
abbrev VF := Fin 3 → ST → ℝ

/-- Divergence. -/
noncomputable def dvg (F : VF) (p : ST) : ℝ := dx 0 (F 0) p + dx 1 (F 1) p + dx 2 (F 2) p

/-- Curl. -/
noncomputable def curl (F : VF) : VF :=
  ![fun p => dx 1 (F 2) p - dx 2 (F 1) p,
    fun p => dx 2 (F 0) p - dx 0 (F 2) p,
    fun p => dx 0 (F 1) p - dx 1 (F 0) p]

/-- Cross product of vector fields. -/
def cross (F G : VF) : VF :=
  ![fun p => F 1 p * G 2 p - F 2 p * G 1 p,
    fun p => F 2 p * G 0 p - F 0 p * G 2 p,
    fun p => F 0 p * G 1 p - F 1 p * G 0 p]

/-- Maxwell's equations at a spacetime point. -/
structure MaxwellAt (c : ℝ) (E B : VF) (ρ : ST → ℝ) (J : VF) (p : ST) : Prop where
  gauss : dvg E p = 4 * π * ρ p
  noMonopole : dvg B p = 0
  faraday : ∀ i, curl E i p = -dt (B i) p / c
  ampere : ∀ i, curl B i p = 4 * π / c * J i p + dt (E i) p / c

/-- Energy density `(E² + B²)/8π`. -/
noncomputable def energy (E B : VF) (p : ST) : ℝ := (∑ k, (E k p ^ 2 + B k p ^ 2)) / (8 * π)

/-- Poynting vector `(c/4π) E × B`. -/
noncomputable def poynting (c : ℝ) (E B : VF) : VF := fun i p => c / (4 * π) * cross E B i p

/-- Field momentum density `E × B / (4πc)`. -/
noncomputable def momentum (c : ℝ) (E B : VF) : VF := fun i p => cross E B i p / (4 * π * c)

/-- Maxwell stress `T_ij = (E_iE_j + B_iB_j - δ_ij (E² + B²)/2) / 4π`. -/
noncomputable def stress (E B : VF) (i j : Fin 3) (p : ST) : ℝ :=
  (E i p * E j p + B i p * B j p - (if i = j then (∑ k, (E k p ^ 2 + B k p ^ 2)) / 2 else 0)) / (4 * π)

/-- Lorentz force density `ρE + J × B / c`. -/
noncomputable def lorentz (c : ℝ) (E B : VF) (ρ : ST → ℝ) (J : VF) : VF :=
  fun i p => ρ p * E i p + cross J B i p / c

section Derivatives

variable {f g : ST → ℝ} {p : ST}

theorem d_mul (hf : DifferentiableAt ℝ f p) (hg : DifferentiableAt ℝ g p) (w : ST) :
    fderiv ℝ (fun q => f q * g q) p w = f p * fderiv ℝ g p w + g p * fderiv ℝ f p w := by
  rw [fderiv_fun_mul hf hg]
  rfl

theorem d_sub (hf : DifferentiableAt ℝ f p) (hg : DifferentiableAt ℝ g p) (w : ST) :
    fderiv ℝ (fun q => f q - g q) p w = fderiv ℝ f p w - fderiv ℝ g p w := by
  rw [fderiv_fun_sub hf hg]
  rfl

theorem d_add (hf : DifferentiableAt ℝ f p) (hg : DifferentiableAt ℝ g p) (w : ST) :
    fderiv ℝ (fun q => f q + g q) p w = fderiv ℝ f p w + fderiv ℝ g p w := by
  rw [fderiv_fun_add hf hg]
  rfl

theorem d_const_mul (hf : DifferentiableAt ℝ f p) (a : ℝ) (w : ST) :
    fderiv ℝ (fun q => a * f q) p w = a * fderiv ℝ f p w := by
  rw [fderiv_const_mul hf]
  rfl

theorem d_sq (hf : DifferentiableAt ℝ f p) (w : ST) :
    fderiv ℝ (fun q => f q ^ 2) p w = 2 * f p * fderiv ℝ f p w := by
  have e : (fun q => f q ^ 2) = fun q => f q * f q := by
    funext q
    ring
  rw [e, d_mul hf hf]
  ring

end Derivatives

section Pointwise

variable (c : ℝ) (E B : VF) (ρ : ST → ℝ) (J : VF) (p : ST)

/-- The derivative of the energy sum. -/
theorem d_sumsq (hE : ∀ k, DifferentiableAt ℝ (E k) p) (hB : ∀ k, DifferentiableAt ℝ (B k) p) (w : ST) :
    fderiv ℝ (fun q => ∑ k, (E k q ^ 2 + B k q ^ 2)) p w
      = ∑ k, (2 * E k p * fderiv ℝ (E k) p w + 2 * B k p * fderiv ℝ (B k) p w) := by
  rw [fderiv_fun_sum (A := fun k q => E k q ^ 2 + B k q ^ 2) fun k _ => ((hE k).fun_pow 2).add ((hB k).fun_pow 2),
    _root_.sum_apply]
  exact Finset.sum_congr rfl fun k _ => by rw [d_add ((hE k).fun_pow 2) ((hB k).fun_pow 2), d_sq (hE k), d_sq (hB k)]

theorem d_cross (hE : ∀ k, DifferentiableAt ℝ (E k) p) (hB : ∀ k, DifferentiableAt ℝ (B k) p)
    (a b : Fin 3) (w : ST) :
    fderiv ℝ (fun q => E a q * B b q - E b q * B a q) p w
      = E a p * fderiv ℝ (B b) p w + B b p * fderiv ℝ (E a) p w
        - (E b p * fderiv ℝ (B a) p w + B a p * fderiv ℝ (E b) p w) := by
  rw [d_sub (f := fun q => E a q * B b q) (g := fun q => E b q * B a q) ((hE a).mul (hB b)) ((hE b).mul (hB a)),
    d_mul (hE a) (hB b), d_mul (hE b) (hB a)]

theorem differentiableAt_cross (hE : ∀ k, DifferentiableAt ℝ (E k) p) (hB : ∀ k, DifferentiableAt ℝ (B k) p)
    (i : Fin 3) : DifferentiableAt ℝ (cross E B i) p := by
  fin_cases i <;> exact ((hE _).mul (hB _)).sub ((hE _).mul (hB _))

/-- **Poynting's theorem**: `∂_t u + div S = -J·E`. -/
theorem poynting_theorem (A3_c : c ≠ 0) (F1_E : ∀ k, DifferentiableAt ℝ (E k) p)
    (F1_B : ∀ k, DifferentiableAt ℝ (B k) p) (D1_maxwell : MaxwellAt c E B ρ J p) :
    dt (energy E B) p + dvg (poynting c E B) p = -∑ k, J k p * E k p := by
  have hπ : π ≠ 0 := pi_ne_zero
  have t : dt (energy E B) p = (∑ k, (2 * E k p * dt (E k) p + 2 * B k p * dt (B k) p)) / (8 * π) := by
    have e : energy E B = fun q => (8 * π)⁻¹ * ∑ k, (E k q ^ 2 + B k q ^ 2) := by
      funext q
      unfold energy
      ring
    have ds : DifferentiableAt ℝ (fun q => ∑ k, (E k q ^ 2 + B k q ^ 2)) p :=
      DifferentiableAt.fun_sum fun k _ => ((F1_E k).fun_pow 2).add ((F1_B k).fun_pow 2)
    unfold dt
    rw [e, d_const_mul ds, d_sumsq E B p F1_E F1_B]
    ring
  have s : ∀ i a b : Fin 3, poynting c E B i = (fun q => c / (4 * π) * (E a q * B b q - E b q * B a q)) →
      ∀ j, dx j (poynting c E B i) p = c / (4 * π) * (E a p * dx j (B b) p + B b p * dx j (E a) p
        - (E b p * dx j (B a) p + B a p * dx j (E b) p)) := by
    intro i a b h j
    unfold dx
    rw [h, d_const_mul (f := fun q => E a q * B b q - E b q * B a q)
      (((F1_E a).mul (F1_B b)).sub ((F1_E b).mul (F1_B a))), d_cross E B p F1_E F1_B]
  have f0 := D1_maxwell.faraday 0
  have f1 := D1_maxwell.faraday 1
  have f2 := D1_maxwell.faraday 2
  have a0 := D1_maxwell.ampere 0
  have a1 := D1_maxwell.ampere 1
  have a2 := D1_maxwell.ampere 2
  simp only [curl, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val] at f0 f1 f2 a0 a1 a2
  unfold dvg
  rw [t, s 0 1 2 rfl, s 1 2 0 rfl, s 2 0 1 rfl]
  have g : ∀ i, dt (B i) p / c = dt (B i) p * c⁻¹ := fun i => rfl
  have eB : ∀ (x y : ℝ), x = -y / c → y = -c * x := fun x y h => by rw [h]; field_simp
  have eE : ∀ (x j y : ℝ), x = 4 * π / c * j + y / c → y = c * x - 4 * π * j := fun x j y h => by
    rw [h]
    field_simp
    ring
  rw [Fin.sum_univ_three, Fin.sum_univ_three, eB _ _ f0, eB _ _ f1, eB _ _ f2, eE _ _ _ a0, eE _ _ _ a1,
    eE _ _ _ a2]
  field_simp
  ring

/-- **Momentum balance**: `∂_t g_i - Σ_j ∂_j T_ij = -(ρE + J×B/c)_i`. -/
theorem momentum_balance (A3_c : c ≠ 0) (F1_E : ∀ k, DifferentiableAt ℝ (E k) p)
    (F1_B : ∀ k, DifferentiableAt ℝ (B k) p) (D1_maxwell : MaxwellAt c E B ρ J p) (i : Fin 3) :
    dt (momentum c E B i) p - ∑ j, dx j (stress E B i j) p = -lorentz c E B ρ J i p := by
  have hπ : π ≠ 0 := pi_ne_zero
  have ds : DifferentiableAt ℝ (fun q => ∑ k, (E k q ^ 2 + B k q ^ 2)) p :=
    DifferentiableAt.fun_sum fun k _ => ((F1_E k).fun_pow 2).add ((F1_B k).fun_pow 2)
  have t : ∀ n a b : Fin 3, momentum c E B n = (fun q => (E a q * B b q - E b q * B a q) / (4 * π * c)) →
      dt (momentum c E B n) p = (4 * π * c)⁻¹ * (E a p * dt (B b) p + B b p * dt (E a) p
        - (E b p * dt (B a) p + B a p * dt (E b) p)) := by
    intro n a b h
    have e : momentum c E B n = fun q => (4 * π * c)⁻¹ * (E a q * B b q - E b q * B a q) := by
      rw [h]
      funext q
      ring
    unfold dt
    rw [e, d_const_mul (f := fun q => E a q * B b q - E b q * B a q)
      (((F1_E a).mul (F1_B b)).sub ((F1_E b).mul (F1_B a))), d_cross E B p F1_E F1_B]
  have sd : ∀ n j : Fin 3, dx j (stress E B n j) p
      = (4 * π)⁻¹ * (E n p * dx j (E j) p + E j p * dx j (E n) p + (B n p * dx j (B j) p + B j p * dx j (B n) p)
        - (if n = j then (∑ k, (E k p * dx j (E k) p + B k p * dx j (B k) p)) else 0)) := by
    intro n j
    have d1 : DifferentiableAt ℝ (fun q => E n q * E j q + B n q * B j q) p :=
      ((F1_E n).mul (F1_E j)).add ((F1_B n).mul (F1_B j))
    have base : fderiv ℝ (fun q => E n q * E j q + B n q * B j q) p (0, Pi.single j 1)
        = E n p * dx j (E j) p + E j p * dx j (E n) p + (B n p * dx j (B j) p + B j p * dx j (B n) p) := by
      rw [d_add (f := fun q => E n q * E j q) (g := fun q => B n q * B j q) ((F1_E n).mul (F1_E j))
        ((F1_B n).mul (F1_B j)), d_mul (F1_E n) (F1_E j), d_mul (F1_B n) (F1_B j)]
      rfl
    by_cases h : n = j
    · have e : stress E B n j = fun q => (4 * π)⁻¹ * ((E n q * E j q + B n q * B j q)
          - 2⁻¹ * ∑ k, (E k q ^ 2 + B k q ^ 2)) := by
        funext q
        unfold stress
        rw [if_pos h]
        ring
      unfold dx at base ⊢
      rw [e, d_const_mul (f := fun q => E n q * E j q + B n q * B j q - 2⁻¹ * ∑ k, (E k q ^ 2 + B k q ^ 2))
          (d1.sub (ds.const_mul _)),
        d_sub (f := fun q => E n q * E j q + B n q * B j q) (g := fun q => 2⁻¹ * ∑ k, (E k q ^ 2 + B k q ^ 2))
          d1 (ds.const_mul _), d_const_mul ds, d_sumsq E B p F1_E F1_B, base, if_pos h, Finset.mul_sum]
      congr 2
      exact Finset.sum_congr rfl fun k _ => by ring
    · have e : stress E B n j = fun q => (4 * π)⁻¹ * (E n q * E j q + B n q * B j q) := by
        funext q
        unfold stress
        rw [if_neg h]
        ring
      unfold dx at base ⊢
      rw [e, d_const_mul d1, base, if_neg h, sub_zero]
  have gE := D1_maxwell.gauss
  have gB := D1_maxwell.noMonopole
  unfold dvg at gE gB
  have f0 := D1_maxwell.faraday 0
  have f1 := D1_maxwell.faraday 1
  have f2 := D1_maxwell.faraday 2
  have a0 := D1_maxwell.ampere 0
  have a1 := D1_maxwell.ampere 1
  have a2 := D1_maxwell.ampere 2
  simp only [curl, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val] at f0 f1 f2 a0 a1 a2
  have eB : ∀ (x y : ℝ), x = -y / c → y = -c * x := fun x y h => by rw [h]; field_simp
  have eE : ∀ (x j y : ℝ), x = 4 * π / c * j + y / c → y = c * x - 4 * π * j := fun x j y h => by
    rw [h]
    field_simp
    ring
  have hρ : ρ p = (dx 0 (E 0) p + dx 1 (E 1) p + dx 2 (E 2) p) / (4 * π) := by
    rw [gE]
    field_simp
  have gB' : dx 2 (B 2) p = -(dx 0 (B 0) p + dx 1 (B 1) p) := by linear_combination gB
  fin_cases i
  · simp only [Fin.zero_eta, Fin.isValue]
    rw [t 0 1 2 rfl, Fin.sum_univ_three, sd, sd, sd]
    simp only [lorentz, cross, Fin.sum_univ_three, Fin.isValue, Fin.reduceEq, if_true, if_false,
      Matrix.cons_val_zero]
    simp only [eB _ _ f0, eB _ _ f1, eB _ _ f2, eE _ _ _ a0, eE _ _ _ a1, eE _ _ _ a2, hρ, gB']
    field_simp
    ring
  · simp only [Fin.mk_one, Fin.isValue]
    rw [t 1 2 0 rfl, Fin.sum_univ_three, sd, sd, sd]
    simp only [lorentz, cross, Fin.sum_univ_three, Fin.isValue, Fin.reduceEq, if_true, if_false,
      Matrix.cons_val_one, Matrix.cons_val_zero]
    simp only [eB _ _ f0, eB _ _ f1, eB _ _ f2, eE _ _ _ a0, eE _ _ _ a1, eE _ _ _ a2, hρ, gB']
    field_simp
    ring
  · simp only [Fin.reduceFinMk, Fin.isValue]
    rw [t 2 0 1 rfl, Fin.sum_univ_three, sd, sd, sd]
    simp only [lorentz, cross, Fin.sum_univ_three, Fin.isValue, Fin.reduceEq, if_true, if_false,
      Matrix.cons_val]
    simp only [eB _ _ f0, eB _ _ f1, eB _ _ f2, eE _ _ _ a0, eE _ _ _ a1, eE _ _ _ a2, hρ, gB']
    field_simp
    ring

end Pointwise

/-! Charge continuity as a consequence of Maxwell's equations. -/

theorem differentiable_d {f : ST → ℝ} {p : ST} (hf : ContDiffAt ℝ 2 f p) (w : ST) :
    DifferentiableAt ℝ (fun q => fderiv ℝ f q w) p :=
  ((hf.fderiv_right (m := 1) (by norm_num)).clm_apply contDiffAt_const).differentiableAt one_ne_zero

theorem d_comm {f : ST → ℝ} {p : ST} (hf : ContDiffAt ℝ 2 f p) (v w : ST) :
    fderiv ℝ (fun q => fderiv ℝ f q w) p v = fderiv ℝ (fun q => fderiv ℝ f q v) p w := by
  have hd : DifferentiableAt ℝ (fderiv ℝ f) p :=
    (hf.fderiv_right (m := 1) (by norm_num)).differentiableAt one_ne_zero
  have e : ∀ a b : ST, fderiv ℝ (fun q => fderiv ℝ f q b) p a = fderiv ℝ (fderiv ℝ f) p a b := by
    intro a b
    rw [fderiv_clm_apply hd (differentiableAt_const _)]
    simp
  rw [e, e]
  exact (hf.isSymmSndFDerivAt (by simp)).eq _ _

/-- **Continuity of the sources**: if the fields are twice continuously differentiable at `p` and Maxwell's equations
hold near `p`, then `∂_t ρ + div J = 0` at `p`. -/
theorem source_continuity (c : ℝ) (A3_c : c ≠ 0) (E B : VF) (ρ : ST → ℝ) (J : VF) (p : ST)
    (F1_E : ∀ k, ContDiffAt ℝ 2 (E k) p) (F1_B : ∀ k, ContDiffAt ℝ 2 (B k) p)
    (D1_maxwell : ∀ᶠ q in 𝓝 p, MaxwellAt c E B ρ J q) :
    dt ρ p + dvg J p = 0 := by
  have hπ : π ≠ 0 := pi_ne_zero
  have dE : ∀ (k : Fin 3) (w : ST), DifferentiableAt ℝ (fun q => fderiv ℝ (E k) q w) p := fun k w =>
    differentiable_d (F1_E k) w
  have dB : ∀ (k : Fin 3) (w : ST), DifferentiableAt ℝ (fun q => fderiv ℝ (B k) q w) p := fun k w =>
    differentiable_d (F1_B k) w
  have hρ : ρ =ᶠ[𝓝 p] fun q => (4 * π)⁻¹ * (fderiv ℝ (E 0) q (0, Pi.single 0 1)
      + fderiv ℝ (E 1) q (0, Pi.single 1 1) + fderiv ℝ (E 2) q (0, Pi.single 2 1)) := by
    refine D1_maxwell.mono fun q h => ?_
    have g := h.gauss
    unfold dvg dx at g
    change ρ q = (4 * π)⁻¹ * _
    rw [g]
    field_simp
  have hJ : ∀ i a b : Fin 3, (∀ q, curl B i q = dx a (B b) q - dx b (B a) q) →
      J i =ᶠ[𝓝 p] fun q => (4 * π)⁻¹ * (c * (fderiv ℝ (B b) q (0, Pi.single a 1)
        - fderiv ℝ (B a) q (0, Pi.single b 1)) - fderiv ℝ (E i) q (1, 0)) := by
    intro i a b h
    refine D1_maxwell.mono fun q m => ?_
    have g := m.ampere i
    rw [h] at g
    unfold dx dt at g
    change J i q = (4 * π)⁻¹ * _
    rw [g]
    field_simp
    ring
  have dJ : ∀ i a b : Fin 3, (∀ q, curl B i q = dx a (B b) q - dx b (B a) q) → ∀ w,
      fderiv ℝ (J i) p w = (4 * π)⁻¹ * (c * (fderiv ℝ (fun q => fderiv ℝ (B b) q (0, Pi.single a 1)) p w
        - fderiv ℝ (fun q => fderiv ℝ (B a) q (0, Pi.single b 1)) p w)
        - fderiv ℝ (fun q => fderiv ℝ (E i) q (1, 0)) p w) := by
    intro i a b h w
    have d1 := (dB b (0, Pi.single a 1)).fun_sub (dB a (0, Pi.single b 1))
    rw [(hJ i a b h).fderiv_eq,
      d_const_mul (f := fun q => c * (fderiv ℝ (B b) q (0, Pi.single a 1) - fderiv ℝ (B a) q (0, Pi.single b 1))
        - fderiv ℝ (E i) q (1, 0)) ((d1.const_mul c).fun_sub (dE i _)),
      d_sub (f := fun q => c * (fderiv ℝ (B b) q (0, Pi.single a 1) - fderiv ℝ (B a) q (0, Pi.single b 1)))
        (g := fun q => fderiv ℝ (E i) q (1, 0)) (d1.const_mul c) (dE i _),
      d_const_mul d1, d_sub (dB b _) (dB a _)]
  have dρ : dt ρ p = (4 * π)⁻¹ * (fderiv ℝ (fun q => fderiv ℝ (E 0) q (0, Pi.single 0 1)) p (1, 0)
      + fderiv ℝ (fun q => fderiv ℝ (E 1) q (0, Pi.single 1 1)) p (1, 0)
      + fderiv ℝ (fun q => fderiv ℝ (E 2) q (0, Pi.single 2 1)) p (1, 0)) := by
    unfold dt
    have d01 := (dE 0 (0, Pi.single 0 1)).fun_add (dE 1 (0, Pi.single 1 1))
    rw [hρ.fderiv_eq,
      d_const_mul (f := fun q => fderiv ℝ (E 0) q (0, Pi.single 0 1) + fderiv ℝ (E 1) q (0, Pi.single 1 1)
        + fderiv ℝ (E 2) q (0, Pi.single 2 1)) (d01.fun_add (dE 2 _)),
      d_add (f := fun q => fderiv ℝ (E 0) q (0, Pi.single 0 1) + fderiv ℝ (E 1) q (0, Pi.single 1 1))
        (g := fun q => fderiv ℝ (E 2) q (0, Pi.single 2 1)) d01 (dE 2 _),
      d_add (dE 0 _) (dE 1 _)]
  unfold dvg
  rw [dρ]
  unfold dx
  rw [dJ 0 1 2 (fun _ => rfl), dJ 1 2 0 (fun _ => rfl), dJ 2 0 1 (fun _ => rfl),
    d_comm (F1_E 0) (1, 0) (0, Pi.single 0 1), d_comm (F1_E 1) (1, 0) (0, Pi.single 1 1),
    d_comm (F1_E 2) (1, 0) (0, Pi.single 2 1),
    d_comm (F1_B 2) (0, Pi.single 0 1) (0, Pi.single 1 1), d_comm (F1_B 1) (0, Pi.single 0 1) (0, Pi.single 2 1),
    d_comm (F1_B 0) (0, Pi.single 1 1) (0, Pi.single 2 1)]
  ring

/-! Box forms. -/

/-- A balance with a source: if `∂_t u + div S = w` in the box at time `t`, the content of the box changes at the
rate `∫ w` minus the outward flux of `S`. -/
theorem balance_box_source (u : ST → ℝ) (S : VF) (w : (Fin 3 → ℝ) → ℝ) (hu : ContDiff ℝ 1 u)
    (hS : ∀ i, ContDiff ℝ 1 (S i)) (a b : Fin 3 → ℝ) (hab : a ≤ b) (t : ℝ)
    (h : ∀ x ∈ Icc a b, dt u (t, x) + ∑ i, dx i (S i) (t, x) = w x) :
    HasDerivAt (fun τ => ∫ x in Icc a b, u (τ, x))
      ((∫ x in Icc a b, w x) - boxFlux a b (fun i x => S i (t, x))) t := by
  have d := hasDerivAt_regionIntegral u hu (Icc a b) isCompact_Icc t
  have i1 : IntegrableOn (fun x => dt u (t, x)) (Icc a b) :=
    ((continuous_dt hu).comp (Continuous.prodMk_right t)).integrableOn_Icc
  have i2 : IntegrableOn (fun x => ∑ i, dx i (S i) (t, x)) (Icc a b) :=
    (continuous_finsetSum _ fun i _ => (continuous_dx (hS i) i).comp (Continuous.prodMk_right t)).integrableOn_Icc
  have e : ∫ x in Icc a b, w x = (∫ x in Icc a b, dt u (t, x)) + ∫ x in Icc a b, ∑ i, dx i (S i) (t, x) := by
    rw [← integral_add i1 i2]
    exact setIntegral_congr_fun measurableSet_Icc fun x hx => (h x hx).symm
  rw [e, integral_divergence_slice S hS a b hab t, add_sub_cancel_right]
  exact d

theorem dvg_eq_sum (F : VF) (p : ST) : dvg F p = ∑ i, dx i (F i) p := by
  rw [Fin.sum_univ_three]
  rfl

theorem contDiff_energy (E B : VF) (hE : ∀ k, ContDiff ℝ 1 (E k)) (hB : ∀ k, ContDiff ℝ 1 (B k)) :
    ContDiff ℝ 1 (energy E B) :=
  (ContDiff.sum fun k _ => ((hE k).pow 2).add ((hB k).pow 2)).div_const _

theorem contDiff_cross (E B : VF) (hE : ∀ k, ContDiff ℝ 1 (E k)) (hB : ∀ k, ContDiff ℝ 1 (B k)) (i : Fin 3) :
    ContDiff ℝ 1 (cross E B i) := by
  fin_cases i <;> exact ((hE _).mul (hB _)).sub ((hE _).mul (hB _))

theorem contDiff_stress (E B : VF) (hE : ∀ k, ContDiff ℝ 1 (E k)) (hB : ∀ k, ContDiff ℝ 1 (B k)) (i j : Fin 3) :
    ContDiff ℝ 1 (stress E B i j) := by
  have s : ContDiff ℝ 1 (fun q => (∑ k, (E k q ^ 2 + B k q ^ 2)) / 2) :=
    (ContDiff.sum fun k _ => ((hE k).pow 2).add ((hB k).pow 2)).div_const _
  unfold stress
  by_cases h : i = j
  · simp only [if_pos h]
    exact ((((hE i).mul (hE j)).add ((hB i).mul (hB j))).sub s).div_const _
  · simp only [if_neg h]
    exact ((((hE i).mul (hE j)).add ((hB i).mul (hB j))).sub contDiff_const).div_const _

/-- **Poynting's theorem on a box at rest**: `d/dt ∫ u = -∮ S·n - ∫ J·E`. -/
theorem poynting_box (c : ℝ) (A3_c : c ≠ 0) (E B : VF) (ρ : ST → ℝ) (J : VF)
    (F1_E : ∀ k, ContDiff ℝ 1 (E k)) (F1_B : ∀ k, ContDiff ℝ 1 (B k)) (a b : Fin 3 → ℝ) (hab : a ≤ b) (t : ℝ)
    (D1_maxwell : ∀ x ∈ Icc a b, MaxwellAt c E B ρ J (t, x)) :
    HasDerivAt (fun τ => ∫ x in Icc a b, energy E B (τ, x))
      ((∫ x in Icc a b, -∑ k, J k (t, x) * E k (t, x)) - boxFlux a b (fun i x => poynting c E B i (t, x))) t := by
  refine balance_box_source _ (poynting c E B) _ (contDiff_energy E B F1_E F1_B)
    (fun i => contDiff_const.mul (contDiff_cross E B F1_E F1_B i)) a b hab t fun x hx => ?_
  rw [← dvg_eq_sum]
  exact poynting_theorem c E B ρ J _ A3_c (fun k => (F1_E k).differentiable one_ne_zero _)
    (fun k => (F1_B k).differentiable one_ne_zero _) (D1_maxwell x hx)

/-- **Force balance on a box at rest**: `d/dt ∫ g_i = ∮ T_ij n_j - ∫ (ρE + J×B/c)_i`. -/
theorem force_balance_box (c : ℝ) (A3_c : c ≠ 0) (E B : VF) (ρ : ST → ℝ) (J : VF)
    (F1_E : ∀ k, ContDiff ℝ 1 (E k)) (F1_B : ∀ k, ContDiff ℝ 1 (B k)) (a b : Fin 3 → ℝ) (hab : a ≤ b) (t : ℝ)
    (D1_maxwell : ∀ x ∈ Icc a b, MaxwellAt c E B ρ J (t, x)) (i : Fin 3) :
    HasDerivAt (fun τ => ∫ x in Icc a b, momentum c E B i (τ, x))
      (boxFlux a b (fun j x => stress E B i j (t, x)) - ∫ x in Icc a b, lorentz c E B ρ J i (t, x)) t := by
  have h := balance_box_source (momentum c E B i) (fun j q => -stress E B i j q)
    (fun x => -lorentz c E B ρ J i (t, x)) ((contDiff_cross E B F1_E F1_B i).div_const _)
    (fun j => (contDiff_stress E B F1_E F1_B i j).neg) a b hab t fun x hx => by
      have m := momentum_balance c E B ρ J (t, x) A3_c (fun k => (F1_E k).differentiable one_ne_zero _)
        (fun k => (F1_B k).differentiable one_ne_zero _) (D1_maxwell x hx) i
      rw [← m, sub_eq_add_neg, ← Finset.sum_neg_distrib]
      refine congrArg _ (Finset.sum_congr rfl fun j _ => ?_)
      unfold dx
      rw [fderiv_fun_neg]
      rfl
  have f : boxFlux a b (fun j x => -stress E B i j (t, x)) = -boxFlux a b (fun j x => stress E B i j (t, x)) := by
    unfold boxFlux
    rw [← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [integral_neg, integral_neg]
    ring
  rw [integral_neg, f, sub_neg_eq_add, neg_add_eq_sub] at h
  exact h

/-- **Static force balance**: where nothing depends on time in the box, the integral of the Lorentz force over the
box is the flux of the Maxwell stress through its faces. -/
theorem static_force_box (c : ℝ) (A3_c : c ≠ 0) (E B : VF) (ρ : ST → ℝ) (J : VF)
    (F1_E : ∀ k, ContDiff ℝ 1 (E k)) (F1_B : ∀ k, ContDiff ℝ 1 (B k)) (a b : Fin 3 → ℝ) (hab : a ≤ b) (t : ℝ)
    (D1_maxwell : ∀ x ∈ Icc a b, MaxwellAt c E B ρ J (t, x)) (i : Fin 3)
    (static : ∀ τ, ∀ x ∈ Icc a b, momentum c E B i (τ, x) = momentum c E B i (t, x)) :
    ∫ x in Icc a b, lorentz c E B ρ J i (t, x) = boxFlux a b (fun j x => stress E B i j (t, x)) := by
  have h := force_balance_box c A3_c E B ρ J F1_E F1_B a b hab t D1_maxwell i
  have z : HasDerivAt (fun τ => ∫ x in Icc a b, momentum c E B i (τ, x)) 0 t := by
    have e : (fun τ => ∫ x in Icc a b, momentum c E B i (τ, x))
        = fun _ => ∫ x in Icc a b, momentum c E B i (t, x) := by
      funext τ
      exact setIntegral_congr_fun measurableSet_Icc fun x hx => static τ x hx
    rw [e]
    exact hasDerivAt_const _ _
  have u := h.unique z
  linarith

/-- The electron four-current of a Dirac solution, `ρ = -ψ†ψ`, `J = -c ψ†αψ`, satisfies the continuity that
Maxwell's equations require of their sources. -/
theorem electron_source_continuity {s : Type*} [Fintype s] [DecidableEq s] (c : ℝ)
    (α : Fin 3 → Matrix s s ℂ) (β : Matrix s s ℂ) (C1_alpha : ∀ k, (α k).conjTranspose = α k)
    (C1_beta : β.conjTranspose = β) (A : Fin 3 → ST → ℝ) (φ : ST → ℝ) (ψ : ST → s → ℂ) (p : ST)
    (F1_psi : DifferentiableAt ℝ ψ p) (C1_dirac : DiracAt (n := 2) c α β A φ ψ p) :
    dt (fun q => -density (n := 2) ψ q) p + dvg (fun k q => -current (n := 2) c α ψ k q) p = 0 := by
  have h := dirac_continuity (n := 2) c α β C1_alpha C1_beta A φ ψ p F1_psi C1_dirac
  have neg : ∀ (f : ST → ℝ) (w : ST), fderiv ℝ (fun q => -f q) p w = -fderiv ℝ f p w := by
    intro f w
    rw [fderiv_fun_neg]
    rfl
  rw [dvg_eq_sum]
  unfold dt dx
  simp only [neg, Finset.sum_neg_distrib]
  unfold dt dx at h
  linear_combination -h

end AimProofs.Maxwell
