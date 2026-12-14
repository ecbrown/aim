/- Copyright (C) 2026 Eric Brown -/
/-
Local balance laws of one c-number Dirac field in given potentials, electron charge -1, atomic units.

The tensor used is chosen, not derived (register E4; B4 leaves the representative open):
* canonical, gauge covariant: energy density `en`, energy flux `enFlux`, momentum density `mom i`, momentum flux
  `momFlux i j` (momentum component `i`, direction `j`; the Dirac matrix carries the direction);
* symmetrised: momentum density `symMom i`, the mean of `mom i` and `enFlux i / c²`, and momentum flux `symFlux i j`,
  the mean of `momFlux i j` and `momFlux j i`.

Neither is singled out by the conservation laws.
-/
import AimProofs.DiracStressCalculus
import AimProofs.SquaredDiracFields

open Matrix Complex ComplexConjugate
open AimProofs.Open AimProofs.Maxwell AimProofs.Squared
open scoped Topology

namespace AimProofs.DiracStress

variable {s : Type*} [Fintype s]

/-- The electric field of the potentials, `-∇φ - ∂_t A / c`. -/
noncomputable def elec (c : ℝ) (A : Fin 3 → ST → ℝ) (φ : ST → ℝ) : VF := fun i q => -dx i φ q - dt (A i) q / c

/-- The magnetic field `curl A`. -/
noncomputable def mag (A : Fin 3 → ST → ℝ) : VF := curl A

/-- `F_ji = ∂_j A_i - ∂_i A_j`. -/
noncomputable def fieldF (A : Fin 3 → ST → ℝ) (j i : Fin 3) (q : ST) : ℝ := dx j (A i) q - dx i (A j) q

/-- Momentum density `Im ψ† D_i ψ`, the real part of `ψ† (-i ∂_i + A_i/c) ψ`. -/
noncomputable def mom (c : ℝ) (A : Fin 3 → ST → ℝ) (ψ : ST → s → ℂ) [DecidableEq s] : VF :=
  fun i q => (br 1 (ψ q) (Dk c A i ψ q)).im

/-- Canonical flux of momentum component `i` in direction `j`, `c Im ψ† α_j D_i ψ`. -/
noncomputable def momFlux (c : ℝ) (α : Fin 3 → Matrix s s ℂ) (A : Fin 3 → ST → ℝ) (ψ : ST → s → ℂ)
    (i : Fin 3) : VF :=
  fun j q => c * (br (α j) (ψ q) (Dk c A i ψ q)).im

/-- Energy density, rest energy included and potential energy excluded: `-Im ψ† D_t ψ`. -/
noncomputable def en (φ : ST → ℝ) (ψ : ST → s → ℂ) [DecidableEq s] (q : ST) : ℝ := -(br 1 (ψ q) (Dt φ ψ q)).im

/-- Canonical energy flux `-c Im ψ† α_j D_t ψ`. -/
noncomputable def enFlux (c : ℝ) (α : Fin 3 → Matrix s s ℂ) (φ : ST → ℝ) (ψ : ST → s → ℂ) : VF :=
  fun j q => (-c) * (br (α j) (ψ q) (Dt φ ψ q)).im

/-- Symmetrised momentum density. -/
noncomputable def symMom (c : ℝ) (α : Fin 3 → Matrix s s ℂ) (A : Fin 3 → ST → ℝ) (φ : ST → ℝ)
    (ψ : ST → s → ℂ) [DecidableEq s] : VF :=
  fun i q => (mom c A ψ i q + enFlux c α φ ψ i q / c ^ 2) / 2

/-- Symmetrised momentum flux. -/
noncomputable def symFlux (c : ℝ) (α : Fin 3 → Matrix s s ℂ) (A : Fin 3 → ST → ℝ) (ψ : ST → s → ℂ)
    (i : Fin 3) : VF :=
  fun j q => (momFlux c α A ψ i j q + momFlux c α A ψ j i q) / 2

/-- The Lorentz force density on the electron field: charge density `-ψ†ψ`, current density `-c ψ†αψ`. -/
noncomputable def eForce (c : ℝ) (α : Fin 3 → Matrix s s ℂ) (A : Fin 3 → ST → ℝ) (φ : ST → ℝ)
    (ψ : ST → s → ℂ) : VF :=
  lorentz c (elec c A φ) (mag A) (fun q => -density (n := 2) ψ q) (fun k q => -current (n := 2) c α ψ k q)

theorem symFlux_symm (c : ℝ) (α : Fin 3 → Matrix s s ℂ) (A : Fin 3 → ST → ℝ) (ψ : ST → s → ℂ)
    (i j : Fin 3) (q : ST) : symFlux c α A ψ i j q = symFlux c α A ψ j i q := by
  unfold symFlux
  rw [add_comm]

variable [DecidableEq s]

theorem density_br (ψ : ST → s → ℂ) (q : ST) : density (n := 2) ψ q = (br 1 (ψ q) (ψ q)).re := by
  unfold density br
  rw [one_mulVec]

theorem current_br (c : ℝ) (α : Fin 3 → Matrix s s ℂ) (ψ : ST → s → ℂ) (k : Fin 3) (q : ST) :
    current (n := 2) c α ψ k q = c * (br (α k) (ψ q) (ψ q)).re := by
  unfold current br
  rw [re_ofReal_mul]

theorem eForce_eq (c : ℝ) (A3_c : c ≠ 0) (α : Fin 3 → Matrix s s ℂ) (A : Fin 3 → ST → ℝ) (φ : ST → ℝ)
    (ψ : ST → s → ℂ) (i : Fin 3) (q : ST) :
    eForce c α A φ ψ i q = -(elec c A φ i q * (br 1 (ψ q) (ψ q)).re)
      + ∑ j, fieldF A j i q * (br (α j) (ψ q) (ψ q)).re := by
  unfold eForce lorentz
  rw [Fin.sum_univ_three]
  simp only [density_br]
  fin_cases i <;>
    simp [cross, mag, curl, current_br, fieldF] <;> field_simp <;> ring

/-! Matrix identities. -/

theorem clifford (α : Fin 3 → Matrix s s ℂ) (β : Matrix s s ℂ) (S : Fin 3 → Matrix s s ℂ)
    (h : DiracMatrices α β S) (k l : Fin 3) :
    α k * α l + α l * α k = (if k = l then (2 : ℂ) else 0) • (1 : Matrix s s ℂ) := by
  fin_cases k <;> fin_cases l <;> simp [h.sq, h.m01, h.m10, h.m12, h.m21, h.m20, h.m02, two_smul]

theorem alpha_sq (α : Fin 3 → Matrix s s ℂ) (β : Matrix s s ℂ) (S : Fin 3 → Matrix s s ℂ)
    (h : DiracMatrices α β S) (k : Fin 3) : α k * α k = 1 := h.sq k

/-- `Σ_k E_k Re ψ†α_iα_kψ = E_i ψ†ψ`. -/
theorem sum_electric (α : Fin 3 → Matrix s s ℂ) (β : Matrix s s ℂ) (S : Fin 3 → Matrix s s ℂ)
    (C1_herm : ∀ k, (α k)ᴴ = α k) (C1_matrices : DiracMatrices α β S) (E : Fin 3 → ℝ) (v : s → ℂ) (i : Fin 3) :
    ∑ k, E k * (br (α i * α k) v v).re = E i * (br 1 v v).re := by
  have h : ∀ k, (br (α i * α k) v v).re = if i = k then (br 1 v v).re else 0 := by
    intro k
    have a := br_re_adjoint (α i * α k) v
    rw [conjTranspose_mul, C1_herm, C1_herm] at a
    have b := congrArg (fun M => (br M v v).re) (clifford α β S C1_matrices i k)
    simp only [br_matrix_add, br_matrix_smul, add_re, a] at b
    split_ifs at b ⊢ with e
    · simp [mul_re] at b
      linarith
    · simp at b
      linarith
  simp [h]

/-- For an antisymmetric `F`: `Σ_kl F_kl Re ψ†α_iα_kα_lψ = 2 Σ_l F_il Re ψ†α_lψ`. -/
theorem sum_magnetic (α : Fin 3 → Matrix s s ℂ) (β : Matrix s s ℂ) (S : Fin 3 → Matrix s s ℂ)
    (C1_herm : ∀ k, (α k)ᴴ = α k) (C1_matrices : DiracMatrices α β S) (F : Fin 3 → Fin 3 → ℝ)
    (hF : ∀ k l, F k l = -F l k) (v : s → ℂ) (i : Fin 3) :
    ∑ k, ∑ l, F k l * (br (α i * α k * α l) v v).re = 2 * ∑ l, F i l * (br (α l) v v).re := by
  have adj : ∀ k l, (br (α i * α k * α l) v v).re = (br (α l * α k * α i) v v).re := by
    intro k l
    have a := br_re_adjoint (α i * α k * α l) v
    rw [conjTranspose_mul, conjTranspose_mul, C1_herm, C1_herm, C1_herm, ← Matrix.mul_assoc] at a
    exact a.symm
  have swap : ∑ k, ∑ l, F k l * (br (α i * α k * α l) v v).re
      = -∑ k, ∑ l, F k l * (br (α k * α l * α i) v v).re := by
    simp only [adj]
    rw [Finset.sum_comm, ← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun l _ => ?_
    rw [hF l k]
    ring
  have move : ∀ k l, (br (α i * α k * α l) v v).re - (br (α k * α l * α i) v v).re
      = (if i = k then 2 * (br (α l) v v).re else 0) - (if i = l then 2 * (br (α k) v v).re else 0) := by
    intro k l
    have m : α i * α k * α l - α k * α l * α i
        = (α i * α k + α k * α i) * α l - α k * (α i * α l + α l * α i) := by
      noncomm_ring
    rw [clifford α β S C1_matrices, clifford α β S C1_matrices] at m
    have b := congrArg (fun M => (br M v v).re) m
    simp only [br_matrix_sub, Matrix.smul_mul, Matrix.mul_smul, Matrix.one_mul, Matrix.mul_one, br_matrix_smul,
      sub_re] at b
    rw [b]
    split_ifs <;> simp [mul_re]
  have total : 2 * ∑ k, ∑ l, F k l * (br (α i * α k * α l) v v).re
      = ∑ k, ∑ l, F k l * ((br (α i * α k * α l) v v).re - (br (α k * α l * α i) v v).re) := by
    simp only [mul_sub, Finset.sum_sub_distrib]
    linear_combination swap
  have other : ∑ k, F k i * (br (α k) v v).re = -∑ l, F i l * (br (α l) v v).re := by
    rw [← Finset.sum_neg_distrib]
    exact Finset.sum_congr rfl fun k _ => by rw [hF k i]; ring
  have eval1 : ∑ k, ∑ l, F k l * ((if i = k then 2 * (br (α l) v v).re else 0)
      - (if i = l then 2 * (br (α k) v v).re else 0)) = 4 * ∑ l, F i l * (br (α l) v v).re := by
    simp only [mul_sub, Finset.sum_sub_distrib, mul_ite, mul_zero]
    rw [Finset.sum_comm (f := fun k l => if i = k then F k l * (2 * (br (α l) v v).re) else 0)]
    simp only [Finset.sum_ite_eq, Finset.mem_univ, ite_true]
    have a : ∑ l, F i l * (2 * (br (α l) v v).re) = 2 * ∑ l, F i l * (br (α l) v v).re := by
      rw [Finset.mul_sum]
      exact Finset.sum_congr rfl fun _ _ => by ring
    have b : ∑ k, F k i * (2 * (br (α k) v v).re) = 2 * ∑ k, F k i * (br (α k) v v).re := by
      rw [Finset.mul_sum]
      exact Finset.sum_congr rfl fun _ _ => by ring
    rw [a, b, other]
    ring
  simp only [move] at total
  rw [eval1] at total
  linarith

/-! Local balance laws. The equation must hold in a neighbourhood, because it is differentiated. -/

section Local

variable (c : ℝ) (α : Fin 3 → Matrix s s ℂ) (β : Matrix s s ℂ) (A : Fin 3 → ST → ℝ) (φ : ST → ℝ)
  (ψ : ST → s → ℂ) (p : ST)

theorem differentiableAt_Dk (F1_psi : ContDiffAt ℝ 2 ψ p) (F1_A : ∀ k, DifferentiableAt ℝ (A k) p) (k : Fin 3) :
    DifferentiableAt ℝ (Dk c A k ψ) p :=
  differentiableAt_cov F1_psi ((F1_A k).const_mul _) _

theorem differentiableAt_Dt (F1_psi : ContDiffAt ℝ 2 ψ p) (F1_phi : DifferentiableAt ℝ φ p) :
    DifferentiableAt ℝ (Dt φ ψ) p :=
  differentiableAt_cov F1_psi F1_phi.fun_neg _

/-- `[D_t, D_i] = -i E_i`. -/
theorem comm_time_space (F1_psi : ContDiffAt ℝ 2 ψ p) (F1_A : ∀ k, DifferentiableAt ℝ (A k) p)
    (F1_phi : DifferentiableAt ℝ φ p) (i : Fin 3) :
    cov (1, 0) (fun q => -φ q) (Dk c A i ψ) p
      = cov (0, Pi.single i 1) (fun q => c⁻¹ * A i q) (Dt φ ψ) p - (I * (elec c A φ i p : ℂ)) • ψ p := by
  unfold Dk Dt
  rw [cov_comm F1_psi F1_phi.fun_neg ((F1_A i).const_mul _)]
  have e : fderiv ℝ (fun q => c⁻¹ * A i q) p (1, 0) - fderiv ℝ (fun q => -φ q) p (0, Pi.single i 1)
      = -elec c A φ i p := by
    rw [d_const_mul (F1_A i), fderiv_fun_neg]
    unfold elec dx dt
    rw [_root_.neg_apply]
    ring
  rw [e, ofReal_neg, mul_neg, neg_smul, ← sub_eq_add_neg]

/-- `[D_j, D_i] = i F_ji / c`. -/
theorem comm_space (F1_psi : ContDiffAt ℝ 2 ψ p) (F1_A : ∀ k, DifferentiableAt ℝ (A k) p) (j i : Fin 3) :
    cov (0, Pi.single j 1) (fun q => c⁻¹ * A j q) (Dk c A i ψ) p
      = cov (0, Pi.single i 1) (fun q => c⁻¹ * A i q) (Dk c A j ψ) p
        + (I * ((c⁻¹ * fieldF A j i p : ℝ) : ℂ)) • ψ p := by
  unfold Dk
  rw [cov_comm F1_psi ((F1_A j).const_mul _) ((F1_A i).const_mul _)]
  congr 4
  rw [d_const_mul (F1_A i), d_const_mul (F1_A j)]
  unfold fieldF dx
  ring

theorem differentiableAt_symMom (F1_psi : ContDiffAt ℝ 2 ψ p) (F1_A : ∀ k, DifferentiableAt ℝ (A k) p)
    (F1_phi : DifferentiableAt ℝ φ p) (i : Fin 3) : DifferentiableAt ℝ (symMom c α A φ ψ i) p := by
  have dψ : DifferentiableAt ℝ ψ p := F1_psi.differentiableAt two_ne_zero
  have m : DifferentiableAt ℝ (mom c A ψ i) p :=
    differentiableAt_im (hasFDerivAt_br 1 dψ (differentiableAt_Dk c A ψ p F1_psi F1_A i)).1
  have e : DifferentiableAt ℝ (enFlux c α φ ψ i) p :=
    (differentiableAt_im (hasFDerivAt_br (α i) dψ (differentiableAt_Dt φ ψ p F1_psi F1_phi)).1).const_mul _
  have h := (m.add (e.mul_const (c ^ 2)⁻¹)).mul_const (2 : ℝ)⁻¹
  exact h

theorem differentiableAt_symFlux (F1_psi : ContDiffAt ℝ 2 ψ p) (F1_A : ∀ k, DifferentiableAt ℝ (A k) p)
    (i j : Fin 3) : DifferentiableAt ℝ (symFlux c α A ψ i j) p := by
  have dψ : DifferentiableAt ℝ ψ p := F1_psi.differentiableAt two_ne_zero
  have P : ∀ k l, DifferentiableAt ℝ (momFlux c α A ψ k l) p := fun k l =>
    (differentiableAt_im (hasFDerivAt_br (α l) dψ (differentiableAt_Dk c A ψ p F1_psi F1_A k)).1).const_mul _
  exact ((P i j).add (P j i)).mul_const (2 : ℝ)⁻¹

variable (S : Fin 3 → Matrix s s ℂ) (A3_c : c ≠ 0) (C1_herm : ∀ k, (α k)ᴴ = α k) (C1_herm_beta : βᴴ = β)
  (C1_matrices : DiracMatrices α β S) (F1_psi : ContDiffAt ℝ 2 ψ p) (F1_A : ∀ k, DifferentiableAt ℝ (A k) p)
  (F1_phi : DifferentiableAt ℝ φ p) (C1_dirac : ∀ᶠ q in 𝓝 p, DiracAt (n := 2) c α β A φ ψ q)

include A3_c C1_herm C1_herm_beta F1_psi F1_A F1_phi C1_dirac in
/-- **Energy balance of the matter field**: `∂_t u + div S = -j·E`, with `j` the number current. -/
theorem energy_balance :
    dt (en φ ψ) p + ∑ j, dx j (enFlux c α φ ψ j) p = -∑ j, current (n := 2) c α ψ j p * elec c A φ j p := by
  have dψ : DifferentiableAt ℝ ψ p := F1_psi.differentiableAt two_ne_zero
  have dT := differentiableAt_Dt φ ψ p F1_psi F1_phi
  have eq0 := dirac_cov c A3_c α β A φ ψ p C1_dirac.self_of_nhds
  set X : Fin 3 → s → ℂ := fun j => Dk c A j ψ p with hX
  set T : s → ℂ := Dt φ ψ p with hT
  set Y : Fin 3 → s → ℂ := fun j => cov (0, Pi.single j 1) (fun q => c⁻¹ * A j q) (Dt φ ψ) p with hY
  have comm : ∀ j, cov (1, 0) (fun q => -φ q) (Dk c A j ψ) p = Y j - (I * (elec c A φ j p : ℂ)) • ψ p :=
    fun j => comm_time_space c A φ ψ p F1_psi F1_A F1_phi j
  have tt : cov (1, 0) (fun q => -φ q) (Dt φ ψ) p
      = rhsVec c α β (fun j => Y j - (I * (elec c A φ j p : ℂ)) • ψ p) T := by
    rw [cov_dirac c A3_c α β A φ ψ p F1_psi F1_A C1_dirac]
    simp only [comm]
    rfl
  have time : dt (en φ ψ) p = -(br 1 T T + br 1 (ψ p) (cov (1, 0) (fun q => -φ q) (Dt φ ψ) p)).im := by
    unfold dt en
    rw [fderiv_fun_neg, _root_.neg_apply, d_im_br 1 dψ dT (1, 0) (fun q => -φ q)]
    rfl
  have space : ∀ j, dx j (enFlux c α φ ψ j) p = (-c) * (br (α j) (X j) T + br (α j) (ψ p) (Y j)).im := by
    intro j
    unfold dx enFlux
    rw [d_const_mul (differentiableAt_im (hasFDerivAt_br (α j) dψ dT).1),
      d_im_br (α j) dψ dT (0, Pi.single j 1) (fun q => c⁻¹ * A j q)]
    rfl
  have flux : (c : ℂ) * ∑ j, br (α j) (X j) T = -br 1 T T + I * (c : ℂ) ^ 2 * br β (ψ p) T := by
    have h : br 1 T T = br 1 (rhsVec c α β X (ψ p)) T := by rw [← eq0]
    rw [br_rhs_left c α β 1 C1_herm C1_herm_beta] at h
    simp only [Matrix.mul_one] at h
    linear_combination h
  have second : br 1 (ψ p) (cov (1, 0) (fun q => -φ q) (Dt φ ψ) p)
      = -(c : ℂ) * (∑ j, br (α j) (ψ p) (Y j))
        + I * (c : ℂ) * (∑ j, (elec c A φ j p : ℂ) * br (α j) (ψ p) (ψ p))
        - I * (c : ℂ) ^ 2 * br β (ψ p) T := by
    rw [tt, br_rhs_right]
    simp only [Matrix.one_mul, br_sub_right, br_smul_right, Finset.sum_sub_distrib]
    have : ∑ j, I * (elec c A φ j p : ℂ) * br (α j) (ψ p) (ψ p)
        = I * ∑ j, (elec c A φ j p : ℂ) * br (α j) (ψ p) (ψ p) := by
      rw [Finset.mul_sum]
      exact Finset.sum_congr rfl fun _ _ => by ring
    rw [this]
    ring
  have total : br 1 T T + br 1 (ψ p) (cov (1, 0) (fun q => -φ q) (Dt φ ψ) p)
        + (c : ℂ) * (∑ j, (br (α j) (X j) T + br (α j) (ψ p) (Y j)))
      = I * (c : ℂ) * ∑ j, (elec c A φ j p : ℂ) * br (α j) (ψ p) (ψ p) := by
    rw [Finset.sum_add_distrib]
    linear_combination second + flux
  have im := congrArg Complex.im total
  have rr : (I * (c : ℂ) * ∑ j, (elec c A φ j p : ℂ) * br (α j) (ψ p) (ψ p)).im
      = ∑ j, current (n := 2) c α ψ j p * elec c A φ j p := by
    rw [mul_assoc, I_mul_im, re_ofReal_mul, re_sum, Finset.mul_sum]
    exact Finset.sum_congr rfl fun j _ => by
      rw [current_br, re_ofReal_mul]
      ring
  rw [rr, add_im, im_ofReal_mul, im_sum] at im
  rw [time]
  simp only [space]
  rw [← Finset.mul_sum]
  linear_combination -im

include A3_c C1_herm C1_herm_beta F1_psi F1_A F1_phi C1_dirac in
/-- **Momentum balance of the matter field, canonical tensor**: `∂_t g_i + Σ_j ∂_j Π_ij` is the Lorentz force
density on the electron field. -/
theorem momentum_balance_canonical (i : Fin 3) :
    dt (mom c A ψ i) p + ∑ j, dx j (momFlux c α A ψ i j) p = eForce c α A φ ψ i p := by
  have dψ : DifferentiableAt ℝ ψ p := F1_psi.differentiableAt two_ne_zero
  have dD := differentiableAt_Dk c A ψ p F1_psi F1_A
  have eq0 := dirac_cov c A3_c α β A φ ψ p C1_dirac.self_of_nhds
  set X : Fin 3 → s → ℂ := fun j => Dk c A j ψ p with hX
  set T : s → ℂ := Dt φ ψ p with hT
  set Z : Fin 3 → Fin 3 → s → ℂ := fun j k => cov (0, Pi.single j 1) (fun q => c⁻¹ * A j q) (Dk c A k ψ) p with hZ
  have time : dt (mom c A ψ i) p = (br 1 T (X i) + br 1 (ψ p) (cov (1, 0) (fun q => -φ q) (Dk c A i ψ) p)).im := by
    unfold dt mom
    rw [d_im_br 1 dψ (dD i) (1, 0) (fun q => -φ q)]
    rfl
  have space : ∀ j, dx j (momFlux c α A ψ i j) p = c * (br (α j) (X j) (X i) + br (α j) (ψ p) (Z j i)).im := by
    intro j
    unfold dx momFlux
    rw [d_const_mul (differentiableAt_im (hasFDerivAt_br (α j) dψ (dD i)).1),
      d_im_br (α j) dψ (dD i) (0, Pi.single j 1) (fun q => c⁻¹ * A j q)]
    rfl
  have tx : cov (1, 0) (fun q => -φ q) (Dk c A i ψ) p
      = rhsVec c α β (fun j => Z i j) (X i) - (I * (elec c A φ i p : ℂ)) • ψ p := by
    rw [comm_time_space c A φ ψ p F1_psi F1_A F1_phi i, cov_dirac c A3_c α β A φ ψ p F1_psi F1_A C1_dirac]
    rfl
  have first : br 1 T (X i) = -(c : ℂ) * (∑ j, br (α j) (X j) (X i)) + I * (c : ℂ) ^ 2 * br β (ψ p) (X i) := by
    rw [eq0, br_rhs_left c α β 1 C1_herm C1_herm_beta]
    simp only [Matrix.mul_one]
  have second : br 1 (ψ p) (cov (1, 0) (fun q => -φ q) (Dk c A i ψ) p)
      = -(c : ℂ) * (∑ j, br (α j) (ψ p) (Z i j)) - I * (c : ℂ) ^ 2 * br β (ψ p) (X i)
        - I * (elec c A φ i p : ℂ) * br 1 (ψ p) (ψ p) := by
    rw [tx, br_sub_right, br_smul_right, br_rhs_right]
    simp only [Matrix.one_mul]
  have swap : ∀ j, br (α j) (ψ p) (Z j i)
      = br (α j) (ψ p) (Z i j) + I * ((c⁻¹ * fieldF A j i p : ℝ) : ℂ) * br (α j) (ψ p) (ψ p) := by
    intro j
    rw [hZ]
    dsimp only
    rw [comm_space c A ψ p F1_psi F1_A j i, br_add_right, br_smul_right]
  have total : br 1 T (X i) + br 1 (ψ p) (cov (1, 0) (fun q => -φ q) (Dk c A i ψ) p)
        + (c : ℂ) * (∑ j, (br (α j) (X j) (X i) + br (α j) (ψ p) (Z j i)))
      = I * (-((elec c A φ i p : ℂ) * br 1 (ψ p) (ψ p))
          + ∑ j, (fieldF A j i p : ℂ) * br (α j) (ψ p) (ψ p)) := by
    have e : (c : ℂ) * ∑ j, br (α j) (ψ p) (Z j i)
        = (c : ℂ) * (∑ j, br (α j) (ψ p) (Z i j)) + I * ∑ j, (fieldF A j i p : ℂ) * br (α j) (ψ p) (ψ p) := by
      rw [Finset.mul_sum, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun j _ => ?_
      have hc : (c : ℂ) ≠ 0 := ofReal_ne_zero.2 A3_c
      rw [swap]
      push_cast
      field_simp
    rw [Finset.sum_add_distrib]
    linear_combination first + second + e
  have im := congrArg Complex.im total
  have rr : (I * (-((elec c A φ i p : ℂ) * br 1 (ψ p) (ψ p))
        + ∑ j, (fieldF A j i p : ℂ) * br (α j) (ψ p) (ψ p))).im = eForce c α A φ ψ i p := by
    rw [I_mul_im, add_re, neg_re, re_ofReal_mul, re_sum, eForce_eq c A3_c]
    simp only [re_ofReal_mul]
  rw [rr, add_im, im_ofReal_mul, im_sum] at im
  rw [time]
  simp only [space]
  rw [← Finset.mul_sum]
  exact im

include A3_c C1_herm C1_matrices F1_psi F1_A F1_phi C1_dirac in
/-- **The transposed balance**: the canonical energy flux over `c²` and the transposed canonical momentum flux obey
the same momentum balance, `∂_t (S_i/c²) + Σ_j ∂_j Π_ji = f_i`. -/
theorem momentum_balance_transposed (i : Fin 3) :
    dt (fun q => enFlux c α φ ψ i q / c ^ 2) p + ∑ j, dx j (momFlux c α A ψ j i) p = eForce c α A φ ψ i p := by
  have hc : (c : ℂ) ≠ 0 := ofReal_ne_zero.2 A3_c
  have dψ : DifferentiableAt ℝ ψ p := F1_psi.differentiableAt two_ne_zero
  have dD := differentiableAt_Dk c A ψ p F1_psi F1_A
  have dT := differentiableAt_Dt φ ψ p F1_psi F1_phi
  have eq0 := dirac_cov c A3_c α β A φ ψ p C1_dirac.self_of_nhds
  set v : s → ℂ := ψ p with hv
  set X : Fin 3 → s → ℂ := fun j => Dk c A j ψ p with hX
  set T : s → ℂ := Dt φ ψ p with hT
  set Z : Fin 3 → Fin 3 → s → ℂ := fun j k => cov (0, Pi.single j 1) (fun q => c⁻¹ * A j q) (Dk c A k ψ) p with hZ
  set U : s → ℂ := cov (1, 0) (fun q => -φ q) (Dt φ ψ) p with hU
  have time : dt (fun q => enFlux c α φ ψ i q / c ^ 2) p = -c⁻¹ * (br (α i) T T + br (α i) v U).im := by
    have e : (fun q => enFlux c α φ ψ i q / c ^ 2) = fun q => (-c⁻¹) * (br (α i) (ψ q) (Dt φ ψ q)).im := by
      funext q
      unfold enFlux
      field_simp
    unfold dt
    rw [e, d_const_mul (differentiableAt_im (hasFDerivAt_br (α i) dψ dT).1),
      d_im_br (α i) dψ dT (1, 0) (fun q => -φ q)]
    rfl
  have space : ∀ j, dx j (momFlux c α A ψ j i) p = c * (br (α i) (X j) (X j) + br (α i) v (Z j j)).im := by
    intro j
    unfold dx momFlux
    rw [d_const_mul (differentiableAt_im (hasFDerivAt_br (α i) dψ (dD j)).1),
      d_im_br (α i) dψ (dD j) (0, Pi.single j 1) (fun q => c⁻¹ * A j q)]
    rfl
  -- the second time derivative, from the equation differentiated in `t` and then in space
  have ux : U = rhsVec c α β (fun k => cov (1, 0) (fun q => -φ q) (Dk c A k ψ) p) T :=
    cov_dirac c A3_c α β A φ ψ p F1_psi F1_A C1_dirac _ _
  have tx : ∀ k, cov (1, 0) (fun q => -φ q) (Dk c A k ψ) p
      = rhsVec c α β (fun l => Z k l) (X k) - (I * (elec c A φ k p : ℂ)) • v := by
    intro k
    rw [comm_time_space c A φ ψ p F1_psi F1_A F1_phi k, cov_dirac c A3_c α β A φ ψ p F1_psi F1_A C1_dirac]
    rfl
  have a1 : br (α i) v U = -(c : ℂ) * (∑ k, br (α i * α k) v (cov (1, 0) (fun q => -φ q) (Dk c A k ψ) p))
      - I * (c : ℂ) ^ 2 * br (α i * β) v T := by
    rw [ux, br_rhs_right]
  have a2 : ∀ k, br (α i * α k) v (cov (1, 0) (fun q => -φ q) (Dk c A k ψ) p)
      = -(c : ℂ) * (∑ l, br (α i * α k * α l) v (Z k l)) - I * (c : ℂ) ^ 2 * br (α i * α k * β) v (X k)
        - I * (elec c A φ k p : ℂ) * br (α i * α k) v v := by
    intro k
    rw [tx, br_sub_right, br_smul_right, br_rhs_right]
  have a3 : br (α i * β) v T = -(c : ℂ) * (∑ k, br (α i * β * α k) v (X k))
      - I * (c : ℂ) ^ 2 * br (α i) v v := by
    rw [eq0, br_rhs_right, Matrix.mul_assoc (α i) β β, C1_matrices.beta_sq, Matrix.mul_one]
  have mass : ∀ k, br (α i * α k * β) v (X k) + br (α i * β * α k) v (X k) = 0 := by
    intro k
    rw [← br_matrix_add, Matrix.mul_assoc, Matrix.mul_assoc, ← Matrix.mul_add, C1_matrices.anti, Matrix.mul_zero,
      br_matrix_zero]
  have order : (∑ k, ∑ l, br (α i * α k * α l) v (Z k l))
      = (∑ k, br (α i) v (Z k k))
        + (I / (2 * (c : ℂ))) * ∑ k, ∑ l, (fieldF A k l p : ℂ) * br (α i * α k * α l) v v := by
    have sw : ∀ k l, br (α i * α k * α l) v (Z k l) = br (α i * α k * α l) v (Z l k)
        + I * ((c⁻¹ * fieldF A k l p : ℝ) : ℂ) * br (α i * α k * α l) v v := by
      intro k l
      rw [hZ]
      dsimp only
      rw [comm_space c A ψ p F1_psi F1_A k l, br_add_right, br_smul_right]
    have cl : ∀ k l, br (α i * α k * α l) v (Z l k) + br (α i * α l * α k) v (Z l k)
        = (if k = l then (2 : ℂ) else 0) * br (α i) v (Z l k) := by
      intro k l
      rw [← br_matrix_add, Matrix.mul_assoc, Matrix.mul_assoc, ← Matrix.mul_add,
        clifford α β S C1_matrices k l, Matrix.mul_smul, Matrix.mul_one, br_matrix_smul]
    have flip : (∑ k, ∑ l, br (α i * α k * α l) v (Z k l)) = ∑ k, ∑ l, br (α i * α l * α k) v (Z l k) :=
      Finset.sum_comm
    have two : (∑ k, ∑ l, br (α i * α k * α l) v (Z k l)) + (∑ k, ∑ l, br (α i * α k * α l) v (Z k l))
        = 2 * (∑ k, br (α i) v (Z k k))
          + (I / (c : ℂ)) * ∑ k, ∑ l, (fieldF A k l p : ℂ) * br (α i * α k * α l) v v := by
      nth_rewrite 2 [flip]
      have e : ∀ k l, br (α i * α k * α l) v (Z k l) + br (α i * α l * α k) v (Z l k)
          = (if k = l then (2 : ℂ) else 0) * br (α i) v (Z l k)
            + (I / (c : ℂ)) * ((fieldF A k l p : ℂ) * br (α i * α k * α l) v v) := by
        intro k l
        rw [sw k l, ← cl k l]
        push_cast
        ring
      simp only [← Finset.sum_add_distrib, e]
      simp only [Finset.sum_add_distrib, ← Finset.mul_sum, ite_mul, zero_mul, Finset.sum_ite_eq, Finset.mem_univ,
        ite_true]
    have e2 : (I / (2 * (c : ℂ))) * ∑ k, ∑ l, (fieldF A k l p : ℂ) * br (α i * α k * α l) v v
        = ((I / (c : ℂ)) * ∑ k, ∑ l, (fieldF A k l p : ℂ) * br (α i * α k * α l) v v) / 2 := by
      ring
    rw [e2]
    linear_combination (1 / 2 : ℂ) * two
  have second : br (α i) v U
      = (c : ℂ) ^ 2 * (∑ k, br (α i) v (Z k k))
        + (I * (c : ℂ) / 2) * (∑ k, ∑ l, (fieldF A k l p : ℂ) * br (α i * α k * α l) v v)
        + I * (c : ℂ) * (∑ k, (elec c A φ k p : ℂ) * br (α i * α k) v v)
        - (c : ℂ) ^ 4 * br (α i) v v := by
    have m : (∑ k, br (α i * α k * β) v (X k)) + (∑ k, br (α i * β * α k) v (X k)) = 0 := by
      rw [← Finset.sum_add_distrib]
      exact Finset.sum_eq_zero fun k _ => mass k
    have el : ∑ k, I * (elec c A φ k p : ℂ) * br (α i * α k) v v
        = I * ∑ k, (elec c A φ k p : ℂ) * br (α i * α k) v v := by
      rw [Finset.mul_sum]
      exact Finset.sum_congr rfl fun _ _ => by ring
    have a4 : ∑ k, br (α i * α k) v (cov (1, 0) (fun q => -φ q) (Dk c A k ψ) p)
        = -(c : ℂ) * (∑ k, ∑ l, br (α i * α k * α l) v (Z k l))
          - I * (c : ℂ) ^ 2 * (∑ k, br (α i * α k * β) v (X k))
          - I * ∑ k, (elec c A φ k p : ℂ) * br (α i * α k) v v := by
      simp only [a2, Finset.sum_sub_distrib, ← Finset.mul_sum]
      rw [el]
    rw [a1, a4, a3, order]
    linear_combination (norm := (field_simp; ring_nf; simp only [I_sq]; ring))
      (I * (c : ℂ) ^ 3) * m + (0 : ℂ) * I_sq
  have total : -(c : ℂ)⁻¹ * br (α i) v U + (c : ℂ) * (∑ j, br (α i) v (Z j j))
      = -(I / 2) * (∑ k, ∑ l, (fieldF A k l p : ℂ) * br (α i * α k * α l) v v)
        - I * (∑ k, (elec c A φ k p : ℂ) * br (α i * α k) v v) + (c : ℂ) ^ 3 * br (α i) v v := by
    rw [second]
    field_simp
    ring
  have real : ∀ x : s → ℂ, (br (α i) x x).im = 0 := fun x => br_self_im (C1_herm i) x
  have im := congrArg Complex.im total
  have lhs : (-(c : ℂ)⁻¹ * br (α i) v U + (c : ℂ) * (∑ j, br (α i) v (Z j j))).im
      = -c⁻¹ * (br (α i) v U).im + c * ∑ j, (br (α i) v (Z j j)).im := by
    rw [add_im, ← ofReal_inv, ← ofReal_neg, im_ofReal_mul, im_ofReal_mul, im_sum]
  have rhs : (-(I / 2) * (∑ k, ∑ l, (fieldF A k l p : ℂ) * br (α i * α k * α l) v v)
        - I * (∑ k, (elec c A φ k p : ℂ) * br (α i * α k) v v) + (c : ℂ) ^ 3 * br (α i) v v).im
      = -(1 / 2) * (∑ k, ∑ l, fieldF A k l p * (br (α i * α k * α l) v v).re)
        - ∑ k, elec c A φ k p * (br (α i * α k) v v).re := by
    have h1 : ∀ z : ℂ, (-(I / 2) * z).im = -(1 / 2) * z.re := by
      intro z
      rw [show -(I / 2) * z = ((-(1 / 2) : ℝ) : ℂ) * (I * z) by push_cast; ring, im_ofReal_mul, I_mul_im]
    rw [add_im, sub_im, h1, I_mul_im, ← ofReal_pow, im_ofReal_mul, real, mul_zero, add_zero, re_sum, re_sum]
    simp only [re_sum, re_ofReal_mul]
  have mag := sum_magnetic α β S C1_herm C1_matrices (fun k l => fieldF A k l p)
    (fun k l => by unfold fieldF; ring) v i
  have el := sum_electric α β S C1_herm C1_matrices (fun k => elec c A φ k p) v i
  rw [lhs, rhs, mag, el] at im
  have force : eForce c α A φ ψ i p = -(1 / 2) * (2 * ∑ l, fieldF A i l p * (br (α l) v v).re)
      - elec c A φ i p * (br 1 v v).re := by
    rw [eForce_eq c A3_c, ← hv]
    have : ∑ j, fieldF A j i p * (br (α j) v v).re = -∑ l, fieldF A i l p * (br (α l) v v).re := by
      rw [← Finset.sum_neg_distrib]
      exact Finset.sum_congr rfl fun k _ => by unfold fieldF; ring
    rw [this]
    ring
  rw [time, force, ← im]
  simp only [space]
  have z : ∀ j, (br (α i) (X j) (X j) + br (α i) v (Z j j)).im = (br (α i) v (Z j j)).im := by
    intro j
    rw [add_im, real, zero_add]
  simp only [z, ← Finset.mul_sum]
  rw [add_im, real, zero_add]

include A3_c C1_herm C1_herm_beta C1_matrices F1_psi F1_A F1_phi C1_dirac in
/-- **Momentum balance of the matter field, symmetrised tensor**: its divergence is the Lorentz force density. -/
theorem momentum_balance_symmetric (i : Fin 3) :
    dt (symMom c α A φ ψ i) p + ∑ j, dx j (symFlux c α A ψ i j) p = eForce c α A φ ψ i p := by
  have dψ : DifferentiableAt ℝ ψ p := F1_psi.differentiableAt two_ne_zero
  have dD := differentiableAt_Dk c A ψ p F1_psi F1_A
  have dT := differentiableAt_Dt φ ψ p F1_psi F1_phi
  have dm : ∀ k, DifferentiableAt ℝ (mom c A ψ k) p := fun k => differentiableAt_im (hasFDerivAt_br 1 dψ (dD k)).1
  have dS : DifferentiableAt ℝ (fun q => enFlux c α φ ψ i q / c ^ 2) p := by
    have h : DifferentiableAt ℝ (enFlux c α φ ψ i) p :=
      (differentiableAt_im (hasFDerivAt_br (α i) dψ dT).1).const_mul _
    simpa only [div_eq_mul_inv] using h.mul_const (c ^ 2)⁻¹
  have dP : ∀ k l, DifferentiableAt ℝ (momFlux c α A ψ k l) p := fun k l =>
    (differentiableAt_im (hasFDerivAt_br (α l) dψ (dD k)).1).const_mul _
  have t : dt (symMom c α A φ ψ i) p
      = (dt (mom c A ψ i) p + dt (fun q => enFlux c α φ ψ i q / c ^ 2) p) / 2 := by
    have e : symMom c α A φ ψ i = fun q => 2⁻¹ * (mom c A ψ i q + enFlux c α φ ψ i q / c ^ 2) := by
      funext q
      unfold symMom
      ring
    unfold dt
    rw [e, d_const_mul (f := fun q => mom c A ψ i q + enFlux c α φ ψ i q / c ^ 2) ((dm i).fun_add dS),
      d_add (dm i) dS]
    ring
  have x : ∀ j, dx j (symFlux c α A ψ i j) p = (dx j (momFlux c α A ψ i j) p + dx j (momFlux c α A ψ j i) p) / 2 := by
    intro j
    have e : symFlux c α A ψ i j = fun q => 2⁻¹ * (momFlux c α A ψ i j q + momFlux c α A ψ j i q) := by
      funext q
      unfold symFlux
      ring
    unfold dx
    rw [e, d_const_mul (f := fun q => momFlux c α A ψ i j q + momFlux c α A ψ j i q) ((dP i j).fun_add (dP j i)),
      d_add (dP i j) (dP j i)]
    ring
  have h1 := momentum_balance_canonical c α β A φ ψ p A3_c C1_herm C1_herm_beta F1_psi F1_A F1_phi C1_dirac i
  have h2 := momentum_balance_transposed c α β A φ ψ p S A3_c C1_herm C1_matrices F1_psi F1_A F1_phi C1_dirac i
  simp only [x]
  rw [t, ← Finset.sum_div, Finset.sum_add_distrib]
  linear_combination (h1 + h2) / 2

end Local

/-- The standard representation satisfies the matrix hypotheses. -/
example : (∀ k, (stdAlpha k)ᴴ = stdAlpha k) ∧ stdBetaᴴ = stdBeta ∧ DiracMatrices stdAlpha stdBeta stdSigma := by
  refine ⟨fun k => ?_, ?_, stdDiracMatrices⟩
  · ext i j
    fin_cases k <;> fin_cases i <;> fin_cases j <;> simp [stdAlpha]
  · ext i j
    fin_cases i <;> fin_cases j <;> simp [stdBeta]

end AimProofs.DiracStress
