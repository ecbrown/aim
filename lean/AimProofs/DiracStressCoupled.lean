/- Copyright (C) 2026 Eric Brown -/
/-
The Dirac field together with the classical Maxwell field it sources, with prescribed external sources `ρx`, `Jx`
(for example a smooth nuclear charge distribution), and the integrated forms on a rectangular box at rest.

One c-number spinor: no projector (register C2 is departed from), the field of the electron acts on itself, the
nuclei enter only as the prescribed sources, and smooth fields exclude point nuclei. A box is not an atomic basin.
-/
import AimProofs.DiracStressSpin

open MeasureTheory Set Matrix Complex ComplexConjugate
open AimProofs.Open AimProofs.Maxwell AimProofs.Squared
open scoped Topology

namespace AimProofs.DiracStress

variable {s : Type*} [Fintype s] [DecidableEq s]

/-- Maxwell's equations at a point for the potentials' fields, sourced by the electron field (charge `-ψ†ψ`,
current `-c ψ†αψ`) and the external sources. -/
def CoupledAt (c : ℝ) (α : Fin 3 → Matrix s s ℂ) (A : Fin 3 → ST → ℝ) (φ : ST → ℝ) (ψ : ST → s → ℂ)
    (ρx : ST → ℝ) (Jx : VF) (p : ST) : Prop :=
  MaxwellAt c (elec c A φ) (mag A) (fun q => -density (n := 2) ψ q + ρx q)
    (fun k q => -current (n := 2) c α ψ k q + Jx k q) p

theorem lorentz_add (c : ℝ) (E B : VF) (ρ1 ρ2 : ST → ℝ) (J1 J2 : VF) (i : Fin 3) (p : ST) :
    lorentz c E B (fun q => ρ1 q + ρ2 q) (fun k q => J1 k q + J2 k q) i p
      = lorentz c E B ρ1 J1 i p + lorentz c E B ρ2 J2 i p := by
  unfold lorentz
  fin_cases i <;> simp [cross] <;> ring

theorem trace_stress (E B : VF) (p : ST) : ∑ i, stress E B i i p = -energy E B p := by
  unfold stress energy
  simp only [if_true, Fin.sum_univ_three]
  ring

theorem stress_symm (E B : VF) (i j : Fin 3) (p : ST) : stress E B i j p = stress E B j i p := by
  unfold stress
  rw [mul_comm (E i p), mul_comm (B i p)]
  simp only [eq_comm]

section Local

variable (c : ℝ) (α : Fin 3 → Matrix s s ℂ) (β : Matrix s s ℂ) (A : Fin 3 → ST → ℝ) (φ : ST → ℝ)
  (ψ : ST → s → ℂ) (ρx : ST → ℝ) (Jx : VF) (p : ST) (A3_c : c ≠ 0) (C1_herm : ∀ k, (α k)ᴴ = α k)
  (C1_herm_beta : βᴴ = β) (F1_psi : ContDiffAt ℝ 2 ψ p) (F1_A : ∀ k, DifferentiableAt ℝ (A k) p)
  (F1_phi : DifferentiableAt ℝ φ p) (F1_E : ∀ k, DifferentiableAt ℝ (elec c A φ k) p)
  (F1_B : ∀ k, DifferentiableAt ℝ (mag A k) p) (C1_dirac : ∀ᶠ q in 𝓝 p, DiracAt (n := 2) c α β A φ ψ q)
  (D1_maxwell : CoupledAt c α A φ ψ ρx Jx p)

include F1_psi F1_A in
theorem differentiableAt_momFlux (i j : Fin 3) : DifferentiableAt ℝ (momFlux c α A ψ i j) p :=
  (differentiableAt_im (hasFDerivAt_br (α j) (F1_psi.differentiableAt two_ne_zero)
    (differentiableAt_Dk c A ψ p F1_psi F1_A i)).1).const_mul _

include F1_psi F1_A in
theorem differentiableAt_mom (i : Fin 3) : DifferentiableAt ℝ (mom c A ψ i) p :=
  differentiableAt_im (hasFDerivAt_br 1 (F1_psi.differentiableAt two_ne_zero)
    (differentiableAt_Dk c A ψ p F1_psi F1_A i)).1

include F1_E F1_B in
omit [Fintype s] [DecidableEq s] in
theorem differentiableAt_fieldMomentum (i : Fin 3) :
    DifferentiableAt ℝ (momentum c (elec c A φ) (mag A) i) p := by
  have h := (differentiableAt_cross (elec c A φ) (mag A) p F1_E F1_B i).mul_const (4 * Real.pi * c)⁻¹
  exact h

include F1_E F1_B in
omit [Fintype s] [DecidableEq s] in
theorem differentiableAt_stress (i j : Fin 3) : DifferentiableAt ℝ (stress (elec c A φ) (mag A) i j) p := by
  have sq : DifferentiableAt ℝ (fun q => ∑ k, (elec c A φ k q ^ 2 + mag A k q ^ 2)) p :=
    DifferentiableAt.fun_sum fun k _ => ((F1_E k).fun_pow 2).fun_add ((F1_B k).fun_pow 2)
  have ds : DifferentiableAt ℝ (fun q => (∑ k, (elec c A φ k q ^ 2 + mag A k q ^ 2)) / 2) p :=
    sq.mul_const (2 : ℝ)⁻¹
  have d : DifferentiableAt ℝ (fun q => elec c A φ i q * elec c A φ j q + mag A i q * mag A j q) p :=
    ((F1_E i).mul (F1_E j)).add ((F1_B i).mul (F1_B j))
  unfold stress
  by_cases h : i = j
  · simp only [if_pos h]
    exact (d.sub ds).mul_const (4 * Real.pi)⁻¹
  · simp only [if_neg h]
    exact (d.sub (differentiableAt_const _)).mul_const (4 * Real.pi)⁻¹

include A3_c F1_E F1_B D1_maxwell in
/-- The field side of the momentum balance, split into the electron force and the force on the external sources. -/
theorem field_momentum (i : Fin 3) :
    dt (momentum c (elec c A φ) (mag A) i) p - ∑ j, dx j (stress (elec c A φ) (mag A) i j) p
      = -eForce c α A φ ψ i p - lorentz c (elec c A φ) (mag A) ρx Jx i p := by
  rw [momentum_balance c (elec c A φ) (mag A) _ _ p A3_c F1_E F1_B D1_maxwell i, lorentz_add]
  unfold eForce
  ring

include A3_c F1_psi F1_A F1_E F1_B D1_maxwell in
/-- Adding the field to any matter momentum balance. -/
theorem total_balance (g : VF) (P : Fin 3 → VF) (F1_g : ∀ i, DifferentiableAt ℝ (g i) p)
    (F1_P : ∀ i j, DifferentiableAt ℝ (P i j) p) (i : Fin 3)
    (matter : dt (g i) p + ∑ j, dx j (P i j) p = eForce c α A φ ψ i p) :
    dt (fun q => g i q + momentum c (elec c A φ) (mag A) i q) p
      + ∑ j, dx j (fun q => P i j q - stress (elec c A φ) (mag A) i j q) p
      = -lorentz c (elec c A φ) (mag A) ρx Jx i p := by
  have f := field_momentum c α A φ ψ ρx Jx p A3_c F1_E F1_B D1_maxwell i
  have t : dt (fun q => g i q + momentum c (elec c A φ) (mag A) i q) p
      = dt (g i) p + dt (momentum c (elec c A φ) (mag A) i) p := by
    unfold dt
    rw [d_add (F1_g i) (differentiableAt_fieldMomentum c A φ p F1_E F1_B i)]
  have x : ∀ j, dx j (fun q => P i j q - stress (elec c A φ) (mag A) i j q) p
      = dx j (P i j) p - dx j (stress (elec c A φ) (mag A) i j) p := by
    intro j
    unfold dx
    rw [d_sub (F1_P i j) (differentiableAt_stress c A φ p F1_E F1_B i j)]
  simp only [x]
  rw [t, Finset.sum_sub_distrib]
  linear_combination matter + f

include A3_c C1_herm C1_herm_beta F1_psi F1_A F1_phi F1_E F1_B C1_dirac D1_maxwell in
/-- **Total momentum balance, canonical matter tensor**: `∂_t (g_i + g^F_i) + Σ_j ∂_j (Π_ij - T_ij)` is minus the
Lorentz force density on the external sources. -/
theorem total_momentum_canonical (i : Fin 3) :
    dt (fun q => mom c A ψ i q + momentum c (elec c A φ) (mag A) i q) p
      + ∑ j, dx j (fun q => momFlux c α A ψ i j q - stress (elec c A φ) (mag A) i j q) p
      = -lorentz c (elec c A φ) (mag A) ρx Jx i p :=
  total_balance c α A φ ψ ρx Jx p A3_c F1_psi F1_A F1_E F1_B D1_maxwell (mom c A ψ) (momFlux c α A ψ)
    (differentiableAt_mom c A ψ p F1_psi F1_A) (differentiableAt_momFlux c α A ψ p F1_psi F1_A) i
    (momentum_balance_canonical c α β A φ ψ p A3_c C1_herm C1_herm_beta F1_psi F1_A F1_phi C1_dirac i)

include A3_c C1_herm C1_herm_beta F1_psi F1_A F1_phi F1_E F1_B C1_dirac D1_maxwell in
/-- **Total momentum balance, symmetrised matter tensor.** -/
theorem total_momentum_symmetric (S : Fin 3 → Matrix s s ℂ) (C1_matrices : DiracMatrices α β S) (i : Fin 3) :
    dt (fun q => symMom c α A φ ψ i q + momentum c (elec c A φ) (mag A) i q) p
      + ∑ j, dx j (fun q => symFlux c α A ψ i j q - stress (elec c A φ) (mag A) i j q) p
      = -lorentz c (elec c A φ) (mag A) ρx Jx i p :=
  total_balance c α A φ ψ ρx Jx p A3_c F1_psi F1_A F1_E F1_B D1_maxwell (symMom c α A φ ψ) (symFlux c α A ψ)
    (differentiableAt_symMom c α A φ ψ p F1_psi F1_A F1_phi) (differentiableAt_symFlux c α A ψ p F1_psi F1_A) i
    (momentum_balance_symmetric c α β A φ ψ p S A3_c C1_herm C1_herm_beta C1_matrices F1_psi F1_A F1_phi C1_dirac i)

include A3_c C1_herm C1_herm_beta F1_psi F1_A F1_phi F1_E F1_B C1_dirac D1_maxwell in
/-- **Total energy balance, canonical matter energy flux**: `∂_t (u + u^F) + div (S + S^F) = -Jx·E`. -/
theorem total_energy_canonical :
    dt (fun q => en φ ψ q + energy (elec c A φ) (mag A) q) p
      + ∑ j, dx j (fun q => enFlux c α φ ψ j q + poynting c (elec c A φ) (mag A) j q) p
      = -∑ k, Jx k p * elec c A φ k p := by
  have dψ : DifferentiableAt ℝ ψ p := F1_psi.differentiableAt two_ne_zero
  have dT := differentiableAt_Dt φ ψ p F1_psi F1_phi
  have du : DifferentiableAt ℝ (en φ ψ) p := (differentiableAt_im (hasFDerivAt_br 1 dψ dT).1).neg
  have dS : ∀ j, DifferentiableAt ℝ (enFlux c α φ ψ j) p := fun j =>
    (differentiableAt_im (hasFDerivAt_br (α j) dψ dT).1).const_mul _
  have sq : DifferentiableAt ℝ (fun q => ∑ k, (elec c A φ k q ^ 2 + mag A k q ^ 2)) p :=
    DifferentiableAt.fun_sum fun k _ => ((F1_E k).fun_pow 2).fun_add ((F1_B k).fun_pow 2)
  have duf : DifferentiableAt ℝ (energy (elec c A φ) (mag A)) p := sq.mul_const (8 * Real.pi)⁻¹
  have dSf : ∀ j, DifferentiableAt ℝ (poynting c (elec c A φ) (mag A) j) p := fun j =>
    (differentiableAt_cross (elec c A φ) (mag A) p F1_E F1_B j).const_mul _
  have m := energy_balance c α β A φ ψ p A3_c C1_herm C1_herm_beta F1_psi F1_A F1_phi C1_dirac
  have f := poynting_theorem c (elec c A φ) (mag A) _ _ p A3_c F1_E F1_B D1_maxwell
  rw [dvg_eq_sum] at f
  have split : ∑ k, (-current (n := 2) c α ψ k p + Jx k p) * elec c A φ k p
      = -(∑ k, current (n := 2) c α ψ k p * elec c A φ k p) + ∑ k, Jx k p * elec c A φ k p := by
    rw [← Finset.sum_neg_distrib, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun _ _ => by ring
  rw [split] at f
  have t : dt (fun q => en φ ψ q + energy (elec c A φ) (mag A) q) p
      = dt (en φ ψ) p + dt (energy (elec c A φ) (mag A)) p := by
    unfold dt
    rw [d_add du duf]
  have x : ∀ j, dx j (fun q => enFlux c α φ ψ j q + poynting c (elec c A φ) (mag A) j q) p
      = dx j (enFlux c α φ ψ j) p + dx j (poynting c (elec c A φ) (mag A) j) p := by
    intro j
    unfold dx
    rw [d_add (dS j) (dSf j)]
  simp only [x]
  rw [t, Finset.sum_add_distrib]
  linear_combination m + f

include A3_c C1_herm C1_herm_beta F1_psi F1_A F1_phi F1_E F1_B C1_dirac D1_maxwell in
/-- **Total energy balance with the symmetrised energy flux** `c² (G + g^F)`: the mixed components of the total
symmetrised tensor are the total momentum density times `c²`. -/
theorem total_energy_symmetric (S : Fin 3 → Matrix s s ℂ) (C1_matrices : DiracMatrices α β S) :
    dt (fun q => en φ ψ q + energy (elec c A φ) (mag A) q) p
      + ∑ j, dx j (fun q => c ^ 2 * (symMom c α A φ ψ j q + momentum c (elec c A φ) (mag A) j q)) p
      = -∑ k, Jx k p * elec c A φ k p := by
  have dψ : DifferentiableAt ℝ ψ p := F1_psi.differentiableAt two_ne_zero
  have dT := differentiableAt_Dt φ ψ p F1_psi F1_phi
  have du : DifferentiableAt ℝ (en φ ψ) p := (differentiableAt_im (hasFDerivAt_br 1 dψ dT).1).neg
  have sq : DifferentiableAt ℝ (fun q => ∑ k, (elec c A φ k q ^ 2 + mag A k q ^ 2)) p :=
    DifferentiableAt.fun_sum fun k _ => ((F1_E k).fun_pow 2).fun_add ((F1_B k).fun_pow 2)
  have duf : DifferentiableAt ℝ (energy (elec c A φ) (mag A)) p := sq.mul_const (8 * Real.pi)⁻¹
  have dG : ∀ j, DifferentiableAt ℝ (fun q => c ^ 2 * symMom c α A φ ψ j q) p := fun j =>
    (differentiableAt_symMom c α A φ ψ p F1_psi F1_A F1_phi j).const_mul _
  have dSf : ∀ j, DifferentiableAt ℝ (poynting c (elec c A φ) (mag A) j) p := fun j =>
    (differentiableAt_cross (elec c A φ) (mag A) p F1_E F1_B j).const_mul _
  have m := energy_balance_symmetric α β S C1_matrices c A φ ψ p A3_c C1_herm C1_herm_beta F1_psi F1_A F1_phi C1_dirac
  have f := poynting_theorem c (elec c A φ) (mag A) _ _ p A3_c F1_E F1_B D1_maxwell
  rw [dvg_eq_sum] at f
  have split : ∑ k, (-current (n := 2) c α ψ k p + Jx k p) * elec c A φ k p
      = -(∑ k, current (n := 2) c α ψ k p * elec c A φ k p) + ∑ k, Jx k p * elec c A φ k p := by
    rw [← Finset.sum_neg_distrib, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun _ _ => by ring
  rw [split] at f
  have t : dt (fun q => en φ ψ q + energy (elec c A φ) (mag A) q) p
      = dt (en φ ψ) p + dt (energy (elec c A φ) (mag A)) p := by
    unfold dt
    rw [d_add du duf]
  have x : ∀ j, dx j (fun q => c ^ 2 * (symMom c α A φ ψ j q + momentum c (elec c A φ) (mag A) j q)) p
      = dx j (fun q => c ^ 2 * symMom c α A φ ψ j q) p + dx j (poynting c (elec c A φ) (mag A) j) p := by
    intro j
    have e : (fun q => c ^ 2 * (symMom c α A φ ψ j q + momentum c (elec c A φ) (mag A) j q))
        = fun q => c ^ 2 * symMom c α A φ ψ j q + poynting c (elec c A φ) (mag A) j q := by
      funext q
      unfold momentum poynting
      field_simp
    unfold dx
    rw [e, d_add (dG j) (dSf j)]
  simp only [x]
  rw [t, Finset.sum_add_distrib]
  linear_combination m + f

include A3_c C1_herm C1_herm_beta F1_psi F1_A F1_phi F1_E F1_B C1_dirac D1_maxwell in
/-- **Conservation of the closed system**: where the external sources vanish, the total symmetrised momentum and the
total energy obey local conservation laws. -/
theorem closed_conservation (S : Fin 3 → Matrix s s ℂ) (C1_matrices : DiracMatrices α β S) (no_rho : ρx p = 0)
    (no_J : ∀ k, Jx k p = 0) :
    (∀ i, dt (fun q => symMom c α A φ ψ i q + momentum c (elec c A φ) (mag A) i q) p
        + ∑ j, dx j (fun q => symFlux c α A ψ i j q - stress (elec c A φ) (mag A) i j q) p = 0)
      ∧ dt (fun q => en φ ψ q + energy (elec c A φ) (mag A) q) p
        + ∑ j, dx j (fun q => c ^ 2 * (symMom c α A φ ψ j q + momentum c (elec c A φ) (mag A) j q)) p = 0 := by
  refine ⟨fun i => ?_, ?_⟩
  · rw [total_momentum_symmetric c α β A φ ψ ρx Jx p A3_c C1_herm C1_herm_beta F1_psi F1_A F1_phi F1_E F1_B C1_dirac
      D1_maxwell S C1_matrices i]
    unfold lorentz
    fin_cases i <;> simp [cross, no_rho, no_J]
  · rw [total_energy_symmetric c α β A φ ψ ρx Jx p A3_c C1_herm C1_herm_beta F1_psi F1_A F1_phi F1_E F1_B C1_dirac
      D1_maxwell S C1_matrices]
    simp [no_J]

end Local

/-! Smoothness on all of spacetime, for the box forms. -/

section Smooth

variable (c : ℝ) (α : Fin 3 → Matrix s s ℂ) (A : Fin 3 → ST → ℝ) (φ : ST → ℝ) (ψ : ST → s → ℂ)
  (F1_psi : ContDiff ℝ 2 ψ)

include F1_psi

omit [DecidableEq s] in
theorem contDiff_Dk (F1_A : ∀ k, ContDiff ℝ 1 (A k)) (k : Fin 3) : ContDiff ℝ 1 (Dk c A k ψ) :=
  contDiff_cov F1_psi (contDiff_const.mul (F1_A k)) _

omit [DecidableEq s] in
theorem contDiff_Dt (F1_phi : ContDiff ℝ 1 φ) : ContDiff ℝ 1 (Dt φ ψ) :=
  contDiff_cov F1_psi F1_phi.neg _

theorem contDiff_mom (F1_A : ∀ k, ContDiff ℝ 1 (A k)) (i : Fin 3) : ContDiff ℝ 1 (mom c A ψ i) :=
  imCLM.contDiff.comp (contDiff_br 1 (F1_psi.of_le (by norm_num)) (contDiff_Dk c A ψ F1_psi F1_A i))

omit [DecidableEq s] in
theorem contDiff_momFlux (F1_A : ∀ k, ContDiff ℝ 1 (A k)) (i j : Fin 3) : ContDiff ℝ 1 (momFlux c α A ψ i j) :=
  contDiff_const.mul (imCLM.contDiff.comp
    (contDiff_br (α j) (F1_psi.of_le (by norm_num)) (contDiff_Dk c A ψ F1_psi F1_A i)))

theorem contDiff_en (F1_phi : ContDiff ℝ 1 φ) : ContDiff ℝ 1 (en φ ψ) :=
  (imCLM.contDiff.comp (contDiff_br 1 (F1_psi.of_le (by norm_num)) (contDiff_Dt φ ψ F1_psi F1_phi))).neg

omit [DecidableEq s] in
theorem contDiff_enFlux (F1_phi : ContDiff ℝ 1 φ) (j : Fin 3) : ContDiff ℝ 1 (enFlux c α φ ψ j) :=
  contDiff_const.mul (imCLM.contDiff.comp
    (contDiff_br (α j) (F1_psi.of_le (by norm_num)) (contDiff_Dt φ ψ F1_psi F1_phi)))

theorem contDiff_symMom (F1_A : ∀ k, ContDiff ℝ 1 (A k)) (F1_phi : ContDiff ℝ 1 φ) (i : Fin 3) :
    ContDiff ℝ 1 (symMom c α A φ ψ i) :=
  ((contDiff_mom c A ψ F1_psi F1_A i).add ((contDiff_enFlux c α φ ψ F1_psi F1_phi i).div_const _)).div_const _

omit [DecidableEq s] in
theorem contDiff_symFlux (F1_A : ∀ k, ContDiff ℝ 1 (A k)) (i j : Fin 3) : ContDiff ℝ 1 (symFlux c α A ψ i j) :=
  ((contDiff_momFlux c α A ψ F1_psi F1_A i j).add (contDiff_momFlux c α A ψ F1_psi F1_A j i)).div_const _

omit [DecidableEq s] in
theorem contDiff_spin (i j : Fin 3) : ContDiff ℝ 1 (spin α ψ i j) :=
  reCLM.contDiff.comp (contDiff_br _ (F1_psi.of_le (by norm_num)) (F1_psi.of_le (by norm_num)))

omit [DecidableEq s] in
theorem contDiff_spinFlux (i j k : Fin 3) : ContDiff ℝ 1 (spinFlux c α ψ i j k) :=
  contDiff_const.mul (reCLM.contDiff.comp
    (contDiff_br _ (F1_psi.of_le (by norm_num)) (F1_psi.of_le (by norm_num))))

end Smooth

theorem contDiff_dv {f : ST → ℝ} (hf : ContDiff ℝ 2 f) (w : ST) : ContDiff ℝ 1 (fun q => fderiv ℝ f q w) :=
  (hf.fderiv_right (m := 1) (by norm_num)).clm_apply contDiff_const

theorem contDiff_elec (c : ℝ) (A : Fin 3 → ST → ℝ) (φ : ST → ℝ) (F1_A : ∀ k, ContDiff ℝ 2 (A k))
    (F1_phi : ContDiff ℝ 2 φ) (i : Fin 3) : ContDiff ℝ 1 (elec c A φ i) :=
  ((contDiff_dv F1_phi _).neg).sub ((contDiff_dv (F1_A i) _).div_const _)

theorem contDiff_mag (A : Fin 3 → ST → ℝ) (F1_A : ∀ k, ContDiff ℝ 2 (A k)) (i : Fin 3) :
    ContDiff ℝ 1 (mag A i) := by
  fin_cases i <;> exact (contDiff_dv (F1_A _) _).sub (contDiff_dv (F1_A _) _)

/-! Boxes at rest. The Dirac equation is assumed near every point of the box at time `t`. -/

section Box

variable (c : ℝ) (α : Fin 3 → Matrix s s ℂ) (β : Matrix s s ℂ) (A : Fin 3 → ST → ℝ) (φ : ST → ℝ)
  (ψ : ST → s → ℂ) (A3_c : c ≠ 0) (C1_herm : ∀ k, (α k)ᴴ = α k) (C1_herm_beta : βᴴ = β)
  (F1_psi : ContDiff ℝ 2 ψ) (F1_A : ∀ k, ContDiff ℝ 2 (A k)) (F1_phi : ContDiff ℝ 2 φ)
  (a b : Fin 3 → ℝ) (hab : a ≤ b) (t : ℝ)
  (C1_dirac : ∀ x ∈ Icc a b, ∀ᶠ q in 𝓝 ((t, x) : ST), DiracAt (n := 2) c α β A φ ψ q)

include A3_c C1_herm C1_herm_beta F1_psi F1_A F1_phi hab C1_dirac

/-- **Force on the matter in a box, canonical tensor**: `d/dt ∫ g_i = ∫ f_i - ∮ Π_ij n_j`. -/
theorem matter_force_box (i : Fin 3) :
    HasDerivAt (fun τ => ∫ x in Icc a b, mom c A ψ i (τ, x))
      ((∫ x in Icc a b, eForce c α A φ ψ i (t, x)) - boxFlux a b (fun j x => momFlux c α A ψ i j (t, x))) t := by
  have hA : ∀ k, ContDiff ℝ 1 (A k) := fun k => (F1_A k).of_le (by norm_num)
  exact balance_box_momentum (mom c A ψ) (momFlux c α A ψ) (eForce c α A φ ψ) (contDiff_mom c A ψ F1_psi hA)
    (contDiff_momFlux c α A ψ F1_psi hA) a b hab t (fun x hx n =>
      momentum_balance_canonical c α β A φ ψ (t, x) A3_c C1_herm C1_herm_beta F1_psi.contDiffAt
        (fun k => (hA k).differentiable one_ne_zero _) (F1_phi.differentiable two_ne_zero _) (C1_dirac x hx) n) i

/-- **Static surface traction**: if the momentum density in the box does not change in time, the integrated Lorentz
force equals the flux of the canonical momentum flux through the faces. -/
theorem matter_static_traction (i : Fin 3)
    (static : ∀ τ, ∀ x ∈ Icc a b, mom c A ψ i (τ, x) = mom c A ψ i (t, x)) :
    ∫ x in Icc a b, eForce c α A φ ψ i (t, x) = boxFlux a b (fun j x => momFlux c α A ψ i j (t, x)) := by
  have h := matter_force_box c α β A φ ψ A3_c C1_herm C1_herm_beta F1_psi F1_A F1_phi a b hab t C1_dirac i
  have z : HasDerivAt (fun τ => ∫ x in Icc a b, mom c A ψ i (τ, x)) 0 t := by
    have e : (fun τ => ∫ x in Icc a b, mom c A ψ i (τ, x)) = fun _ => ∫ x in Icc a b, mom c A ψ i (t, x) := by
      funext τ
      exact setIntegral_congr_fun measurableSet_Icc fun x hx => static τ x hx
    rw [e]
    exact hasDerivAt_const _ _
  have u := h.unique z
  linarith

/-- **Energy in a box**: `d/dt ∫ u = -∫ j·E - ∮ S·n`. -/
theorem matter_energy_box :
    HasDerivAt (fun τ => ∫ x in Icc a b, en φ ψ (τ, x))
      ((∫ x in Icc a b, -∑ j, current (n := 2) c α ψ j (t, x) * elec c A φ j (t, x))
        - boxFlux a b (fun j x => enFlux c α φ ψ j (t, x))) t := by
  have hA : ∀ k, ContDiff ℝ 1 (A k) := fun k => (F1_A k).of_le (by norm_num)
  have hφ : ContDiff ℝ 1 φ := F1_phi.of_le (by norm_num)
  exact balance_box_source (en φ ψ) (enFlux c α φ ψ) _ (contDiff_en φ ψ F1_psi hφ)
    (contDiff_enFlux c α φ ψ F1_psi hφ) a b hab t fun x hx =>
      energy_balance c α β A φ ψ (t, x) A3_c C1_herm C1_herm_beta F1_psi.contDiffAt
        (fun k => (hA k).differentiable one_ne_zero _) (hφ.differentiable one_ne_zero _) (C1_dirac x hx)

/-- **Virial of the matter in a box, canonical tensor**: `d/dt ∫ x·g = ∫ (x·f + u - c² ψ†βψ) - ∮ x_i Π_ij n_j`. -/
theorem matter_virial_box :
    HasDerivAt (fun τ => ∫ x in Icc a b, virDensity (mom c A ψ) (τ, x))
      ((∫ x in Icc a b, ((∑ i, x i * eForce c α A φ ψ i (t, x))
          + (en φ ψ (t, x) - c ^ 2 * (br β (ψ (t, x)) (ψ (t, x))).re)))
        - boxFlux a b (fun j x => virFlux (momFlux c α A ψ) j (t, x))) t := by
  have hA : ∀ k, ContDiff ℝ 1 (A k) := fun k => (F1_A k).of_le (by norm_num)
  have h := virial_box (mom c A ψ) (momFlux c α A ψ) (eForce c α A φ ψ) (contDiff_mom c A ψ F1_psi hA)
    (contDiff_momFlux c α A ψ F1_psi hA) a b hab t (fun x hx n =>
      momentum_balance_canonical c α β A φ ψ (t, x) A3_c C1_herm C1_herm_beta F1_psi.contDiffAt
        (fun k => (hA k).differentiable one_ne_zero _) (F1_phi.differentiable two_ne_zero _) (C1_dirac x hx) n)
  have e : ∫ x in Icc a b, ((∑ i, x i * eForce c α A φ ψ i (t, x)) + ∑ i, momFlux c α A ψ i i (t, x))
      = ∫ x in Icc a b, ((∑ i, x i * eForce c α A φ ψ i (t, x))
          + (en φ ψ (t, x) - c ^ 2 * (br β (ψ (t, x)) (ψ (t, x))).re)) :=
    setIntegral_congr_fun measurableSet_Icc fun x hx => by
      change _ + _ = _ + _
      rw [trace_momFlux α β c A φ ψ (t, x) A3_c C1_herm C1_herm_beta (C1_dirac x hx).self_of_nhds]
  rwa [e] at h

variable (S : Fin 3 → Matrix s s ℂ) (C1_matrices : DiracMatrices α β S)

include C1_matrices

/-- **Force on the matter in a box, symmetrised tensor.** -/
theorem matter_force_box_symmetric (i : Fin 3) :
    HasDerivAt (fun τ => ∫ x in Icc a b, symMom c α A φ ψ i (τ, x))
      ((∫ x in Icc a b, eForce c α A φ ψ i (t, x)) - boxFlux a b (fun j x => symFlux c α A ψ i j (t, x))) t := by
  have hA : ∀ k, ContDiff ℝ 1 (A k) := fun k => (F1_A k).of_le (by norm_num)
  have hφ : ContDiff ℝ 1 φ := F1_phi.of_le (by norm_num)
  exact balance_box_momentum (symMom c α A φ ψ) (symFlux c α A ψ) (eForce c α A φ ψ)
    (contDiff_symMom c α A φ ψ F1_psi hA hφ) (contDiff_symFlux c α A ψ F1_psi hA) a b hab t (fun x hx n =>
      momentum_balance_symmetric c α β A φ ψ (t, x) S A3_c C1_herm C1_herm_beta C1_matrices F1_psi.contDiffAt
        (fun k => (hA k).differentiable one_ne_zero _) (hφ.differentiable one_ne_zero _) (C1_dirac x hx) n) i

/-- **The two momenta of a box differ by a surface term**: `∫ G_i - ∫ g_i = ½ ∮ s_ik n_k`. -/
theorem box_momentum_difference (i : Fin 3) :
    (∫ x in Icc a b, symMom c α A φ ψ i (t, x)) - ∫ x in Icc a b, mom c A ψ i (t, x)
      = boxFlux a b (fun k x => spin α ψ i k (t, x)) / 2 := by
  have hA : ∀ k, ContDiff ℝ 1 (A k) := fun k => (F1_A k).of_le (by norm_num)
  have hφ : ContDiff ℝ 1 φ := F1_phi.of_le (by norm_num)
  have iG : IntegrableOn (fun x => symMom c α A φ ψ i (t, x)) (Icc a b) :=
    ((contDiff_symMom c α A φ ψ F1_psi hA hφ i).continuous.comp (Continuous.prodMk_right t)).integrableOn_Icc
  have ig : IntegrableOn (fun x => mom c A ψ i (t, x)) (Icc a b) :=
    ((contDiff_mom c A ψ F1_psi hA i).continuous.comp (Continuous.prodMk_right t)).integrableOn_Icc
  rw [← integral_sub iG ig, ← integral_divergence_slice (spin α ψ i) (contDiff_spin α ψ F1_psi i) a b hab t,
    ← integral_div]
  refine setIntegral_congr_fun measurableSet_Icc fun x hx => ?_
  change symMom c α A φ ψ i (t, x) - mom c A ψ i (t, x) = (∑ k, dx k (spin α ψ i k) (t, x)) / 2
  rw [symMom_eq α β S C1_matrices c A φ ψ (t, x) A3_c C1_herm C1_herm_beta
    (F1_psi.differentiable two_ne_zero _) (C1_dirac x hx).self_of_nhds]
  ring

/-- **Torque on an open box, orbital plus spin, canonical tensor.** -/
theorem matter_torque_box_canonical (i j : Fin 3) :
    HasDerivAt (fun τ => ∫ x in Icc a b, (angDensity (mom c A ψ) i j (τ, x) + spin α ψ i j (τ, x)))
      ((∫ x in Icc a b, (x i * eForce c α A φ ψ j (t, x) - x j * eForce c α A φ ψ i (t, x)))
        - boxFlux a b (fun k x => angFlux (momFlux c α A ψ) i j k (t, x) + spinFlux c α ψ i j k (t, x))) t := by
  have hA : ∀ k, ContDiff ℝ 1 (A k) := fun k => (F1_A k).of_le (by norm_num)
  exact balance_box_source (fun q => angDensity (mom c A ψ) i j q + spin α ψ i j q)
    (fun k q => angFlux (momFlux c α A ψ) i j k q + spinFlux c α ψ i j k q) _
    ((contDiff_angDensity _ (contDiff_mom c A ψ F1_psi hA) i j).add (contDiff_spin α ψ F1_psi i j))
    (fun k => (contDiff_angFlux _ (contDiff_momFlux c α A ψ F1_psi hA) i j k).add
      (contDiff_spinFlux c α ψ F1_psi i j k)) a b hab t fun x hx =>
      angular_balance_canonical α β S C1_matrices c A φ ψ (t, x) A3_c C1_herm C1_herm_beta F1_psi.contDiffAt
        (fun k => (hA k).differentiable one_ne_zero _) (F1_phi.differentiable two_ne_zero _) (C1_dirac x hx) i j

/-- **Torque on an open box, symmetrised tensor.** -/
theorem matter_torque_box_symmetric (i j : Fin 3) :
    HasDerivAt (fun τ => ∫ x in Icc a b, angDensity (symMom c α A φ ψ) i j (τ, x))
      ((∫ x in Icc a b, (x i * eForce c α A φ ψ j (t, x) - x j * eForce c α A φ ψ i (t, x)))
        - boxFlux a b (fun k x => angFlux (symFlux c α A ψ) i j k (t, x))) t := by
  have hA : ∀ k, ContDiff ℝ 1 (A k) := fun k => (F1_A k).of_le (by norm_num)
  have hφ : ContDiff ℝ 1 φ := F1_phi.of_le (by norm_num)
  exact balance_box_source (angDensity (symMom c α A φ ψ) i j) (angFlux (symFlux c α A ψ) i j) _
    (contDiff_angDensity _ (contDiff_symMom c α A φ ψ F1_psi hA hφ) i j)
    (contDiff_angFlux _ (contDiff_symFlux c α A ψ F1_psi hA) i j) a b hab t fun x hx =>
      angular_balance_symmetric α β S C1_matrices c A φ ψ (t, x) A3_c C1_herm C1_herm_beta F1_psi.contDiffAt
        (fun k => (hA k).differentiable one_ne_zero _) (hφ.differentiable one_ne_zero _) (C1_dirac x hx) i j

end Box

/-! Matter and field together in a box. -/

section TotalBox

variable (c : ℝ) (α : Fin 3 → Matrix s s ℂ) (β : Matrix s s ℂ) (A : Fin 3 → ST → ℝ) (φ : ST → ℝ)
  (ψ : ST → s → ℂ) (ρx : ST → ℝ) (Jx : VF) (A3_c : c ≠ 0) (C1_herm : ∀ k, (α k)ᴴ = α k) (C1_herm_beta : βᴴ = β)
  (S : Fin 3 → Matrix s s ℂ) (C1_matrices : DiracMatrices α β S)
  (F1_psi : ContDiff ℝ 2 ψ) (F1_A : ∀ k, ContDiff ℝ 2 (A k)) (F1_phi : ContDiff ℝ 2 φ)
  (a b : Fin 3 → ℝ) (hab : a ≤ b) (t : ℝ)
  (C1_dirac : ∀ x ∈ Icc a b, ∀ᶠ q in 𝓝 ((t, x) : ST), DiracAt (n := 2) c α β A φ ψ q)
  (D1_maxwell : ∀ x ∈ Icc a b, CoupledAt c α A φ ψ ρx Jx (t, x))

/-- Total symmetrised momentum density. -/
noncomputable def totMom : VF := fun i q => symMom c α A φ ψ i q + momentum c (elec c A φ) (mag A) i q

/-- Total symmetrised momentum flux, matter minus the Maxwell stress. -/
noncomputable def totFlux (i : Fin 3) : VF := fun j q => symFlux c α A ψ i j q - stress (elec c A φ) (mag A) i j q

theorem totFlux_symm (i j : Fin 3) (q : ST) : totFlux c α A φ ψ i j q = totFlux c α A φ ψ j i q := by
  unfold totFlux
  rw [symFlux_symm c α A ψ i j, stress_symm (elec c A φ) (mag A) i j]

include F1_psi F1_A F1_phi in
theorem contDiff_totMom (i : Fin 3) : ContDiff ℝ 1 (totMom c α A φ ψ i) := by
  have hA : ∀ k, ContDiff ℝ 1 (A k) := fun k => (F1_A k).of_le (by norm_num)
  exact (contDiff_symMom c α A φ ψ F1_psi hA (F1_phi.of_le (by norm_num)) i).add
    ((contDiff_cross _ _ (contDiff_elec c A φ F1_A F1_phi) (contDiff_mag A F1_A) i).div_const _)

include F1_psi F1_A F1_phi in
omit [DecidableEq s] in
theorem contDiff_totFlux (i j : Fin 3) : ContDiff ℝ 1 (totFlux c α A φ ψ i j) := by
  have hA : ∀ k, ContDiff ℝ 1 (A k) := fun k => (F1_A k).of_le (by norm_num)
  exact (contDiff_symFlux c α A ψ F1_psi hA i j).sub
    (contDiff_stress _ _ (contDiff_elec c A φ F1_A F1_phi) (contDiff_mag A F1_A) i j)

include A3_c C1_herm C1_herm_beta C1_matrices F1_psi F1_A F1_phi C1_dirac D1_maxwell in
theorem total_balanceAt : ∀ x ∈ Icc a b, BalanceAt (totMom c α A φ ψ) (totFlux c α A φ ψ)
    (fun i q => -lorentz c (elec c A φ) (mag A) ρx Jx i q) (t, x) := by
  intro x hx i
  have hA : ∀ k, ContDiff ℝ 1 (A k) := fun k => (F1_A k).of_le (by norm_num)
  exact total_momentum_symmetric c α β A φ ψ ρx Jx (t, x) A3_c C1_herm C1_herm_beta F1_psi.contDiffAt
    (fun k => (hA k).differentiable one_ne_zero _) (F1_phi.differentiable two_ne_zero _)
    (fun k => (contDiff_elec c A φ F1_A F1_phi k).differentiable one_ne_zero _)
    (fun k => (contDiff_mag A F1_A k).differentiable one_ne_zero _) (C1_dirac x hx) (D1_maxwell x hx) S
    C1_matrices i

include A3_c F1_A F1_phi hab D1_maxwell in
omit [DecidableEq s] in
/-- **Force balance of the field in a box**: `d/dt ∫ g^F_i = ∮ T_ij n_j - ∫ (f_i + f^ext_i)`. -/
theorem field_force_box (i : Fin 3) :
    HasDerivAt (fun τ => ∫ x in Icc a b, momentum c (elec c A φ) (mag A) i (τ, x))
      (boxFlux a b (fun j x => stress (elec c A φ) (mag A) i j (t, x))
        - ∫ x in Icc a b, (eForce c α A φ ψ i (t, x) + lorentz c (elec c A φ) (mag A) ρx Jx i (t, x))) t := by
  have h := force_balance_box c A3_c (elec c A φ) (mag A) _ _ (contDiff_elec c A φ F1_A F1_phi) (contDiff_mag A F1_A)
    a b hab t D1_maxwell i
  have e : ∫ x in Icc a b, lorentz c (elec c A φ) (mag A) (fun q => -density (n := 2) ψ q + ρx q)
        (fun k q => -current (n := 2) c α ψ k q + Jx k q) i (t, x)
      = ∫ x in Icc a b, (eForce c α A φ ψ i (t, x) + lorentz c (elec c A φ) (mag A) ρx Jx i (t, x)) :=
    setIntegral_congr_fun measurableSet_Icc fun x _ =>
      lorentz_add c (elec c A φ) (mag A) (fun q => -density (n := 2) ψ q) ρx
        (fun k q => -current (n := 2) c α ψ k q) Jx i (t, x)
  rwa [e] at h

include A3_c C1_herm C1_herm_beta C1_matrices F1_psi F1_A F1_phi hab C1_dirac D1_maxwell

/-- **Total force balance on a box**: the total momentum in the box changes by minus the force on the external
sources and minus the flux of `Π^sym - T` through the faces. -/
theorem total_force_box (i : Fin 3) :
    HasDerivAt (fun τ => ∫ x in Icc a b, totMom c α A φ ψ i (τ, x))
      ((∫ x in Icc a b, -lorentz c (elec c A φ) (mag A) ρx Jx i (t, x))
        - boxFlux a b (fun j x => totFlux c α A φ ψ i j (t, x))) t :=
  balance_box_momentum _ _ _ (contDiff_totMom c α A φ ψ F1_psi F1_A F1_phi)
    (contDiff_totFlux c α A φ ψ F1_psi F1_A F1_phi) a b hab t
    (total_balanceAt c α β A φ ψ ρx Jx A3_c C1_herm C1_herm_beta S C1_matrices F1_psi F1_A F1_phi a b t C1_dirac
      D1_maxwell) i

/-- **Total torque balance on a box**, with the moment of the total symmetrised momentum. -/
theorem total_torque_box (i j : Fin 3) :
    HasDerivAt (fun τ => ∫ x in Icc a b, angDensity (totMom c α A φ ψ) i j (τ, x))
      ((∫ x in Icc a b, -(x i * lorentz c (elec c A φ) (mag A) ρx Jx j (t, x)
          - x j * lorentz c (elec c A φ) (mag A) ρx Jx i (t, x)))
        - boxFlux a b (fun k x => angFlux (totFlux c α A φ ψ) i j k (t, x))) t := by
  have h := torque_box _ _ _ (contDiff_totMom c α A φ ψ F1_psi F1_A F1_phi)
    (contDiff_totFlux c α A φ ψ F1_psi F1_A F1_phi) a b hab t
    (total_balanceAt c α β A φ ψ ρx Jx A3_c C1_herm C1_herm_beta S C1_matrices F1_psi F1_A F1_phi a b t C1_dirac
      D1_maxwell) i j
  have e : (fun x : Fin 3 → ℝ => (x i * -lorentz c (elec c A φ) (mag A) ρx Jx j (t, x)
        - x j * -lorentz c (elec c A φ) (mag A) ρx Jx i (t, x))
        + (totFlux c α A φ ψ j i (t, x) - totFlux c α A φ ψ i j (t, x)))
      = fun x => -(x i * lorentz c (elec c A φ) (mag A) ρx Jx j (t, x)
          - x j * lorentz c (elec c A φ) (mag A) ρx Jx i (t, x)) := by
    funext x
    rw [totFlux_symm c α A φ ψ j i]
    ring
  rwa [e] at h

/-- **Total virial on a box**: the source is `-x·f_ext + u - c² ψ†βψ + u^F`. -/
theorem total_virial_box :
    HasDerivAt (fun τ => ∫ x in Icc a b, virDensity (totMom c α A φ ψ) (τ, x))
      ((∫ x in Icc a b, (-(∑ i, x i * lorentz c (elec c A φ) (mag A) ρx Jx i (t, x))
          + (en φ ψ (t, x) - c ^ 2 * (br β (ψ (t, x)) (ψ (t, x))).re) + energy (elec c A φ) (mag A) (t, x)))
        - boxFlux a b (fun k x => virFlux (totFlux c α A φ ψ) k (t, x))) t := by
  have h := virial_box _ _ _ (contDiff_totMom c α A φ ψ F1_psi F1_A F1_phi)
    (contDiff_totFlux c α A φ ψ F1_psi F1_A F1_phi) a b hab t
    (total_balanceAt c α β A φ ψ ρx Jx A3_c C1_herm C1_herm_beta S C1_matrices F1_psi F1_A F1_phi a b t C1_dirac
      D1_maxwell)
  have e : ∫ x in Icc a b, ((∑ i, x i * -lorentz c (elec c A φ) (mag A) ρx Jx i (t, x))
        + ∑ i, totFlux c α A φ ψ i i (t, x))
      = ∫ x in Icc a b, (-(∑ i, x i * lorentz c (elec c A φ) (mag A) ρx Jx i (t, x))
          + (en φ ψ (t, x) - c ^ 2 * (br β (ψ (t, x)) (ψ (t, x))).re) + energy (elec c A φ) (mag A) (t, x)) :=
    setIntegral_congr_fun measurableSet_Icc fun x hx => by
      have tr : ∑ i, totFlux c α A φ ψ i i (t, x)
          = (en φ ψ (t, x) - c ^ 2 * (br β (ψ (t, x)) (ψ (t, x))).re) + energy (elec c A φ) (mag A) (t, x) := by
        have d : ∀ i, symFlux c α A ψ i i (t, x) = momFlux c α A ψ i i (t, x) := fun i => by
          unfold symFlux
          ring
        unfold totFlux
        rw [Finset.sum_sub_distrib, trace_stress]
        simp only [d]
        rw [trace_momFlux α β c A φ ψ (t, x) A3_c C1_herm C1_herm_beta (C1_dirac x hx).self_of_nhds]
        ring
      change _ + _ = _
      rw [tr]
      simp only [mul_neg, Finset.sum_neg_distrib]
      ring
  rwa [e] at h

end TotalBox

end AimProofs.DiracStress
