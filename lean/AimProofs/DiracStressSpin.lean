/- Copyright (C) 2026 Eric Brown -/
/-
Spin, the difference between the canonical and the symmetrised tensor, angular momentum split into orbital and spin
parts, and the virial trace, for one c-number Dirac field in given potentials.
-/
import AimProofs.DiracStressMatter
import AimProofs.DiracStressMoments

open Matrix Complex ComplexConjugate
open AimProofs.Open AimProofs.Maxwell AimProofs.Squared
open scoped Topology

namespace AimProofs.DiracStress

variable {s : Type*} [Fintype s]

/-- The spin matrix `-(i/4)[α_i, α_j]`; for `(i, j)` cyclic it is half of `Σ_k`. -/
noncomputable def spinMat (α : Fin 3 → Matrix s s ℂ) (i j : Fin 3) : Matrix s s ℂ :=
  (-(I / 4)) • (α i * α j - α j * α i)

/-- Spin density `ψ† s_ij ψ`. -/
noncomputable def spin (α : Fin 3 → Matrix s s ℂ) (ψ : ST → s → ℂ) (i j : Fin 3) (q : ST) : ℝ :=
  (br (spinMat α i j) (ψ q) (ψ q)).re

/-- Spin flux `c ψ† {α_k, s_ij}/2 ψ` in direction `k`. -/
noncomputable def spinFlux (c : ℝ) (α : Fin 3 → Matrix s s ℂ) (ψ : ST → s → ℂ) (i j k : Fin 3) (q : ST) : ℝ :=
  c * (br ((1 / 2 : ℂ) • (α k * spinMat α i j + spinMat α i j * α k)) (ψ q) (ψ q)).re

theorem spinMat_antisymm (α : Fin 3 → Matrix s s ℂ) (i j : Fin 3) : spinMat α i j = -spinMat α j i := by
  unfold spinMat
  rw [← smul_neg, neg_sub]

theorem spin_antisymm (α : Fin 3 → Matrix s s ℂ) (ψ : ST → s → ℂ) (i j : Fin 3) (q : ST) :
    spin α ψ i j q = -spin α ψ j i q := by
  unfold spin
  rw [spinMat_antisymm, br_matrix_neg, neg_re]

theorem spinMat_herm (α : Fin 3 → Matrix s s ℂ) (C1_herm : ∀ k, (α k)ᴴ = α k) (i j : Fin 3) :
    (spinMat α i j)ᴴ = spinMat α i j := by
  unfold spinMat
  rw [conjTranspose_smul, conjTranspose_sub, conjTranspose_mul, conjTranspose_mul, C1_herm, C1_herm,
    show star (-(I / 4) : ℂ) = I / 4 by simp [neg_div], neg_smul, ← smul_neg, neg_sub]

variable [DecidableEq s]
variable (α : Fin 3 → Matrix s s ℂ) (β : Matrix s s ℂ) (S : Fin 3 → Matrix s s ℂ)
  (C1_matrices : DiracMatrices α β S)
include C1_matrices

theorem alpha_beta (k : Fin 3) : α k * β = -(β * α k) :=
  eq_neg_of_add_eq_zero_left (C1_matrices.anti k)

theorem beta_spinMat (i j : Fin 3) : β * spinMat α i j = spinMat α i j * β := by
  have h : ∀ a b : Fin 3, β * (α a * α b) = α a * α b * β := by
    intro a b
    rw [Matrix.mul_assoc (α a) (α b) β, alpha_beta α β S C1_matrices b, Matrix.mul_neg, ← Matrix.mul_assoc (α a),
      alpha_beta α β S C1_matrices a, Matrix.neg_mul, neg_neg, Matrix.mul_assoc]
  unfold spinMat
  rw [Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_sub, Matrix.sub_mul, h, h]

theorem spinMat_commutator (i j k : Fin 3) :
    spinMat α i j * α k - α k * spinMat α i j
      = (-I) • ((if j = k then α i else 0) - (if i = k then α j else 0)) := by
  have h : ∀ a b : Fin 3, α a * α b * α k - α k * (α a * α b)
      = (if b = k then (2 : ℂ) • α a else 0) - (if a = k then (2 : ℂ) • α b else 0) := by
    intro a b
    have m : α a * α b * α k - α k * (α a * α b)
        = α a * (α b * α k + α k * α b) - (α a * α k + α k * α a) * α b := by
      noncomm_ring
    rw [m, clifford α β S C1_matrices, clifford α β S C1_matrices]
    split_ifs <;> simp
  have t : spinMat α i j * α k - α k * spinMat α i j
      = (-(I / 4)) • ((α i * α j * α k - α k * (α i * α j)) - (α j * α i * α k - α k * (α j * α i))) := by
    unfold spinMat
    rw [Matrix.smul_mul, Matrix.mul_smul, ← smul_sub, Matrix.sub_mul, Matrix.mul_sub]
    congr 1
    abel
  rw [t, h, h]
  split_ifs <;> module

theorem alpha_alpha (i k : Fin 3) :
    α i * α k = (if i = k then (1 : Matrix s s ℂ) else 0) + (2 * I) • spinMat α i k := by
  have h := clifford α β S C1_matrices i k
  have e : α k * α i = (if i = k then (2 : ℂ) else 0) • (1 : Matrix s s ℂ) - α i * α k := by
    rw [← h]
    abel
  unfold spinMat
  rw [e, smul_smul, show 2 * I * -(I / 4) = 1 / 2 by linear_combination (-(1 / 2) : ℂ) * I_mul_I]
  split_ifs <;> module

theorem br_alpha_beta_re (C1_herm : ∀ k, (α k)ᴴ = α k) (C1_herm_beta : βᴴ = β) (i : Fin 3) (v : s → ℂ) :
    (br (α i * β) v v).re = 0 := by
  have a := br_re_adjoint (α i * β) v
  rw [conjTranspose_mul, C1_herm, C1_herm_beta, show β * α i = -(α i * β) by
    rw [alpha_beta α β S C1_matrices, neg_neg], br_matrix_neg, neg_re] at a
  linarith

variable (c : ℝ) (A : Fin 3 → ST → ℝ) (φ : ST → ℝ) (ψ : ST → s → ℂ) (p : ST)
  (A3_c : c ≠ 0) (C1_herm : ∀ k, (α k)ᴴ = α k) (C1_herm_beta : βᴴ = β)
  (F1_psi : DifferentiableAt ℝ ψ p) (C1_dirac : DiracAt (n := 2) c α β A φ ψ p)

include A3_c C1_herm C1_herm_beta F1_psi C1_dirac in
/-- **Spin balance**: `∂_t s_ij + Σ_k ∂_k σ_ijk = Π_ij - Π_ji`, the antisymmetric part of the canonical momentum
flux. -/
theorem spin_balance (i j : Fin 3) :
    dt (spin α ψ i j) p + ∑ k, dx k (spinFlux c α ψ i j k) p
      = momFlux c α A ψ i j p - momFlux c α A ψ j i p := by
  have eq0 := dirac_cov c A3_c α β A φ ψ p C1_dirac
  set v : s → ℂ := ψ p with hv
  set X : Fin 3 → s → ℂ := fun k => Dk c A k ψ p with hX
  set T : s → ℂ := Dt φ ψ p with hT
  set M : Matrix s s ℂ := spinMat α i j with hM
  set N : Fin 3 → Matrix s s ℂ := fun k => (1 / 2 : ℂ) • (α k * M + M * α k) with hN
  have time : dt (spin α ψ i j) p = (br M T v + br M v T).re := by
    unfold dt spin
    rw [d_re_br _ F1_psi F1_psi (1, 0) (fun q => -φ q)]
    rfl
  have space : ∀ k, dx k (spinFlux c α ψ i j k) p = c * (br (N k) (X k) v + br (N k) v (X k)).re := by
    intro k
    unfold dx spinFlux
    rw [d_const_mul (differentiableAt_re (hasFDerivAt_br _ F1_psi F1_psi).1),
      d_re_br _ F1_psi F1_psi (0, Pi.single k 1) (fun q => c⁻¹ * A k q)]
    rfl
  have t1 : br M T v = -(c : ℂ) * (∑ k, br (α k * M) (X k) v) + I * (c : ℂ) ^ 2 * br (β * M) v v := by
    rw [eq0, br_rhs_left c α β M C1_herm C1_herm_beta]
  have t2 : br M v T = -(c : ℂ) * (∑ k, br (M * α k) v (X k)) - I * (c : ℂ) ^ 2 * br (M * β) v v := by
    rw [eq0, br_rhs_right]
  have com : β * M = M * β := beta_spinMat α β S C1_matrices i j
  have n1 : ∀ k, br (N k) (X k) v = br (α k * M) (X k) v + (1 / 2) * br (M * α k - α k * M) (X k) v := by
    intro k
    rw [hN]
    dsimp only
    rw [br_matrix_smul, br_matrix_add, br_matrix_sub]
    ring
  have n2 : ∀ k, br (N k) v (X k) = br (M * α k) v (X k) - (1 / 2) * br (M * α k - α k * M) v (X k) := by
    intro k
    rw [hN]
    dsimp only
    rw [br_matrix_smul, br_matrix_add, br_matrix_sub]
    ring
  have cm : ∀ u w : Fin 3 → s → ℂ, ∑ k, br (M * α k - α k * M) (u k) (w k)
      = -I * (br (α i) (u j) (w j) - br (α j) (u i) (w i)) := by
    intro u w
    have h : ∀ k, br (M * α k - α k * M) (u k) (w k)
        = -I * ((if j = k then br (α i) (u k) (w k) else 0) - (if i = k then br (α j) (u k) (w k) else 0)) := by
      intro k
      rw [hM, spinMat_commutator α β S C1_matrices, br_matrix_smul, br_matrix_sub]
      split_ifs <;> simp [br_matrix_zero]
    simp only [h, ← Finset.mul_sum, Finset.sum_sub_distrib, Finset.sum_ite_eq, Finset.mem_univ, ite_true]
  have total : br M T v + br M v T + (c : ℂ) * ∑ k, (br (N k) (X k) v + br (N k) v (X k))
      = ((c / 2 : ℝ) : ℂ) * (-I * ((br (α i) (X j) v - br (α j) (X i) v) - (br (α i) v (X j) - br (α j) v (X i)))) := by
    have e : ∑ k, (br (N k) (X k) v + br (N k) v (X k))
        = (∑ k, br (α k * M) (X k) v) + (∑ k, br (M * α k) v (X k))
          + (1 / 2) * ((∑ k, br (M * α k - α k * M) (X k) v) - ∑ k, br (M * α k - α k * M) v (X k)) := by
      rw [← Finset.sum_sub_distrib, Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun k _ => ?_
      rw [n1, n2]
      ring
    rw [e, cm X (fun _ => v), cm (fun _ => v) X, t1, t2, com]
    push_cast
    ring
  have conjX : ∀ a b : Fin 3, br (α a) (X b) v = conj (br (α a) v (X b)) := by
    intro a b
    rw [br_conj, C1_herm]
  have re := congrArg Complex.re total
  rw [add_re (br M T v + br M v T), re_ofReal_mul, re_ofReal_mul, re_sum, neg_mul, neg_re, I_mul_re, neg_neg, conjX,
    conjX] at re
  simp only [sub_im, conj_im] at re
  rw [time]
  simp only [space]
  rw [← Finset.mul_sum, re]
  unfold momFlux
  rw [← hv]
  change _ = c * (br (α j) v (X i)).im - c * (br (α i) v (X j)).im
  ring

include A3_c C1_herm C1_herm_beta F1_psi C1_dirac in
/-- **The canonical energy flux and the canonical momentum density differ by the divergence of the spin density**:
`S_i/c² = g_i + Σ_k ∂_k s_ik`. -/
theorem energy_flux_eq (i : Fin 3) :
    enFlux c α φ ψ i p / c ^ 2 = mom c A ψ i p + ∑ k, dx k (spin α ψ i k) p := by
  have eq0 := dirac_cov c A3_c α β A φ ψ p C1_dirac
  set v : s → ℂ := ψ p with hv
  set X : Fin 3 → s → ℂ := fun k => Dk c A k ψ p with hX
  have herm : ∀ k : Fin 3, br (spinMat α i k) (X k) v = conj (br (spinMat α i k) v (X k)) := by
    intro k
    rw [br_conj, spinMat_herm α C1_herm]
  have space : ∀ k, dx k (spin α ψ i k) p = 2 * (br (spinMat α i k) v (X k)).re := by
    intro k
    unfold dx spin
    rw [d_re_br _ F1_psi F1_psi (0, Pi.single k 1) (fun q => c⁻¹ * A k q)]
    change (br (spinMat α i k) (X k) v + br (spinMat α i k) v (X k)).re = _
    rw [add_re, herm, conj_re, two_mul]
  have t : br (α i) v (Dt φ ψ p)
      = -(c : ℂ) * (∑ k, br (α i * α k) v (X k)) - I * (c : ℂ) ^ 2 * br (α i * β) v v := by
    rw [eq0, br_rhs_right]
  have term : ∀ k, (br (α i * α k) v (X k)).im
      = (if i = k then (br 1 v (X k)).im else 0) + 2 * (br (spinMat α i k) v (X k)).re := by
    intro k
    rw [alpha_alpha α β S C1_matrices, br_matrix_add, br_matrix_smul, add_im, mul_assoc,
      show (2 : ℂ) = ((2 : ℝ) : ℂ) by norm_num, im_ofReal_mul, I_mul_im]
    split_ifs <;> simp [br_matrix_zero]
  have im : (br (α i) v (Dt φ ψ p)).im = -c * ∑ k, (br (α i * α k) v (X k)).im := by
    have z : (I * (c : ℂ) ^ 2 * br (α i * β) v v).im = 0 := by
      rw [mul_assoc, I_mul_im, ← ofReal_pow, re_ofReal_mul,
        br_alpha_beta_re α β S C1_matrices C1_herm C1_herm_beta, mul_zero]
    rw [t, sub_im, z, sub_zero, ← ofReal_neg, im_ofReal_mul, im_sum]
  unfold enFlux mom
  rw [← hv, im]
  simp only [term, space, Finset.sum_add_distrib, Finset.sum_ite_eq, Finset.mem_univ, ite_true]
  change _ = (br 1 v (X i)).im + _
  rw [← Finset.mul_sum]
  field_simp

include A3_c C1_herm C1_herm_beta F1_psi C1_dirac in
/-- **Symmetrised minus canonical momentum density**: half the divergence of the spin density. -/
theorem symMom_eq (i : Fin 3) :
    symMom c α A φ ψ i p = mom c A ψ i p + (∑ k, dx k (spin α ψ i k) p) / 2 := by
  unfold symMom
  rw [energy_flux_eq α β S C1_matrices c A φ ψ p A3_c C1_herm C1_herm_beta F1_psi C1_dirac]
  ring

include A3_c C1_herm C1_herm_beta F1_psi C1_dirac in
/-- **Symmetrised minus canonical momentum flux**: minus half of the spin balance's left side. -/
theorem symFlux_eq (i j : Fin 3) :
    symFlux c α A ψ i j p
      = momFlux c α A ψ i j p - (dt (spin α ψ i j) p + ∑ k, dx k (spinFlux c α ψ i j k) p) / 2 := by
  rw [spin_balance α β S C1_matrices c A φ ψ p A3_c C1_herm C1_herm_beta F1_psi C1_dirac]
  unfold symFlux
  ring

include A3_c C1_herm C1_herm_beta C1_dirac in
omit C1_matrices in
/-- **Trace of the momentum flux**: `Σ_i Π_ii = u - c² ψ†βψ`. -/
theorem trace_momFlux :
    ∑ i, momFlux c α A ψ i i p = en φ ψ p - c ^ 2 * (br β (ψ p) (ψ p)).re := by
  have eq0 := dirac_cov c A3_c α β A φ ψ p C1_dirac
  have t : br 1 (ψ p) (Dt φ ψ p) = -(c : ℂ) * (∑ k, br (α k) (ψ p) (Dk c A k ψ p))
      - I * (c : ℂ) ^ 2 * br β (ψ p) (ψ p) := by
    rw [eq0, br_rhs_right]
    simp only [Matrix.one_mul]
  have im : (br 1 (ψ p) (Dt φ ψ p)).im = -c * (∑ k, (br (α k) (ψ p) (Dk c A k ψ p)).im)
      - c ^ 2 * (br β (ψ p) (ψ p)).re := by
    rw [t, sub_im, ← ofReal_neg, im_ofReal_mul, im_sum, mul_assoc, I_mul_im, ← ofReal_pow, re_ofReal_mul]
  unfold momFlux en
  rw [im, ← Finset.mul_sum]
  ring

/-! The symmetrised energy flux `c² G`, and angular momentum. -/

variable (F1_psi2 : ContDiffAt ℝ 2 ψ p) (F1_A : ∀ k, DifferentiableAt ℝ (A k) p)
  (F1_phi : DifferentiableAt ℝ φ p) (C1_near : ∀ᶠ q in 𝓝 p, DiracAt (n := 2) c α β A φ ψ q)

include A3_c C1_herm C1_herm_beta F1_psi2 F1_A F1_phi C1_near in
/-- **Energy balance with the symmetrised energy flux** `c² G`, which makes the symmetrised tensor's mixed
components equal: `∂_t u + Σ_j ∂_j (c² G_j) = -j·E`. -/
theorem energy_balance_symmetric :
    dt (en φ ψ) p + ∑ j, dx j (fun q => c ^ 2 * symMom c α A φ ψ j q) p
      = -∑ j, current (n := 2) c α ψ j p * elec c A φ j p := by
  have dψ : DifferentiableAt ℝ ψ p := F1_psi2.differentiableAt two_ne_zero
  have dT := differentiableAt_Dt φ ψ p F1_psi2 F1_phi
  have cs : ∀ i k, ContDiffAt ℝ 2 (spin α ψ i k) p := fun i k =>
    reCLM.contDiff.contDiffAt.comp p (contDiffAt_br (spinMat α i k) F1_psi2 F1_psi2)
  have ds : ∀ i k, DifferentiableAt ℝ (fun q => fderiv ℝ (spin α ψ i k) q (0, Pi.single k 1)) p := fun i k =>
    differentiable_d (cs i k) _
  have near : ∀ j, (fun q => c ^ 2 * symMom c α A φ ψ j q)
      =ᶠ[𝓝 p] fun q => enFlux c α φ ψ j q
        - (c ^ 2 / 2) * ∑ k, fderiv ℝ (spin α ψ j k) q (0, Pi.single k 1) := by
    intro j
    filter_upwards [C1_near, F1_psi2.eventually (by simp)] with q hq hc
    have e := energy_flux_eq α β S C1_matrices c A φ ψ q A3_c C1_herm C1_herm_beta (hc.differentiableAt two_ne_zero)
      hq j
    unfold dx at e
    have e' : enFlux c α φ ψ j q = c ^ 2 * (mom c A ψ j q + ∑ k, fderiv ℝ (spin α ψ j k) q (0, Pi.single k 1)) := by
      rw [← e]
      field_simp
    unfold symMom
    rw [e']
    field_simp
    ring
  have dF : ∀ j, DifferentiableAt ℝ (enFlux c α φ ψ j) p := fun j =>
    (differentiableAt_im (hasFDerivAt_br (α j) dψ dT).1).const_mul _
  have x : ∀ j, dx j (fun q => c ^ 2 * symMom c α A φ ψ j q) p
      = dx j (enFlux c α φ ψ j) p
        - (c ^ 2 / 2) * ∑ k, fderiv ℝ (fun q => fderiv ℝ (spin α ψ j k) q (0, Pi.single k 1)) p (0, Pi.single j 1) := by
    intro j
    have d2 : DifferentiableAt ℝ (fun q => ∑ k, fderiv ℝ (spin α ψ j k) q (0, Pi.single k 1)) p :=
      DifferentiableAt.fun_sum fun k _ => ds j k
    unfold dx
    rw [(near j).fderiv_eq,
      d_sub (f := enFlux c α φ ψ j) (g := fun q => (c ^ 2 / 2) * ∑ k, fderiv ℝ (spin α ψ j k) q (0, Pi.single k 1))
        (dF j) (d2.const_mul _), d_const_mul d2,
      fderiv_fun_sum (A := fun k q => fderiv ℝ (spin α ψ j k) q (0, Pi.single k 1)) fun k _ => ds j k,
      _root_.sum_apply]
  have anti : ∀ j k, fderiv ℝ (fun q => fderiv ℝ (spin α ψ j k) q (0, Pi.single k 1)) p (0, Pi.single j 1)
      = -fderiv ℝ (fun q => fderiv ℝ (spin α ψ k j) q (0, Pi.single j 1)) p (0, Pi.single k 1) := by
    intro j k
    have e : (fun q => fderiv ℝ (spin α ψ j k) q (0, Pi.single k 1))
        = fun q => -fderiv ℝ (spin α ψ k j) q (0, Pi.single k 1) := by
      funext q
      rw [show spin α ψ j k = fun r => -spin α ψ k j r from funext fun r => spin_antisymm α ψ j k r,
        fderiv_fun_neg, _root_.neg_apply]
    rw [e, fderiv_fun_neg, _root_.neg_apply, dv_comm (cs k j)]
  have zero : ∑ j, ∑ k, fderiv ℝ (fun q => fderiv ℝ (spin α ψ j k) q (0, Pi.single k 1)) p (0, Pi.single j 1)
      = 0 := by
    have h : ∑ j, ∑ k, fderiv ℝ (fun q => fderiv ℝ (spin α ψ j k) q (0, Pi.single k 1)) p (0, Pi.single j 1)
        = -∑ j, ∑ k, fderiv ℝ (fun q => fderiv ℝ (spin α ψ j k) q (0, Pi.single k 1)) p (0, Pi.single j 1) := by
      conv_rhs => rw [Finset.sum_comm]
      simp only [← Finset.sum_neg_distrib]
      exact Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun k _ => anti j k
    linarith
  have h := energy_balance c α β A φ ψ p A3_c C1_herm C1_herm_beta F1_psi2 F1_A F1_phi C1_near
  simp only [x]
  rw [Finset.sum_sub_distrib, ← Finset.mul_sum, zero, mul_zero, sub_zero]
  exact h

include A3_c C1_herm C1_herm_beta F1_psi2 F1_A F1_phi C1_near in
/-- **Angular momentum, orbital and spin parts**: with the canonical tensor,
`∂_t (L_ij + s_ij) + Σ_k ∂_k (x_i Π_jk - x_j Π_ik + σ_ijk) = x_i f_j - x_j f_i`. -/
theorem angular_balance_canonical (i j : Fin 3) :
    dt (fun q => angDensity (mom c A ψ) i j q + spin α ψ i j q) p
      + ∑ k, dx k (fun q => angFlux (momFlux c α A ψ) i j k q + spinFlux c α ψ i j k q) p
      = p.2 i * eForce c α A φ ψ j p - p.2 j * eForce c α A φ ψ i p := by
  have dψ : DifferentiableAt ℝ ψ p := F1_psi2.differentiableAt two_ne_zero
  have dD := differentiableAt_Dk c A ψ p F1_psi2 F1_A
  have dm : ∀ k, DifferentiableAt ℝ (mom c A ψ k) p := fun k => differentiableAt_im (hasFDerivAt_br 1 dψ (dD k)).1
  have dP : ∀ k l, DifferentiableAt ℝ (momFlux c α A ψ k l) p := fun k l =>
    (differentiableAt_im (hasFDerivAt_br (α l) dψ (dD k)).1).const_mul _
  have ds : DifferentiableAt ℝ (spin α ψ i j) p := differentiableAt_re (hasFDerivAt_br _ dψ dψ).1
  have dsf : ∀ k, DifferentiableAt ℝ (spinFlux c α ψ i j k) p := fun k =>
    (differentiableAt_re (hasFDerivAt_br _ dψ dψ).1).const_mul _
  have dL : DifferentiableAt ℝ (angDensity (mom c A ψ) i j) p :=
    ((hasFDerivAt_coord i p).differentiableAt.mul (dm j)).sub ((hasFDerivAt_coord j p).differentiableAt.mul (dm i))
  have dLF : ∀ k, DifferentiableAt ℝ (angFlux (momFlux c α A ψ) i j k) p := fun k =>
    ((hasFDerivAt_coord i p).differentiableAt.mul (dP j k)).sub
      ((hasFDerivAt_coord j p).differentiableAt.mul (dP i k))
  have orb := torque_at (mom c A ψ) (momFlux c α A ψ) (eForce c α A φ ψ) p dm dP
    (fun n => momentum_balance_canonical c α β A φ ψ p A3_c C1_herm C1_herm_beta F1_psi2 F1_A F1_phi C1_near n) i j
  have sp := spin_balance α β S C1_matrices c A φ ψ p A3_c C1_herm C1_herm_beta dψ C1_near.self_of_nhds i j
  have t : dt (fun q => angDensity (mom c A ψ) i j q + spin α ψ i j q) p
      = dt (angDensity (mom c A ψ) i j) p + dt (spin α ψ i j) p := by
    unfold dt
    rw [d_add dL ds]
  have x : ∀ k, dx k (fun q => angFlux (momFlux c α A ψ) i j k q + spinFlux c α ψ i j k q) p
      = dx k (angFlux (momFlux c α A ψ) i j k) p + dx k (spinFlux c α ψ i j k) p := by
    intro k
    unfold dx
    rw [d_add (dLF k) (dsf k)]
  simp only [x]
  rw [t, Finset.sum_add_distrib]
  linear_combination orb + sp

include A3_c C1_herm C1_herm_beta C1_matrices F1_psi2 F1_A F1_phi C1_near in
/-- **Angular momentum with the symmetrised tensor**: the moment of `G` alone is balanced by the moment of the
force. -/
theorem angular_balance_symmetric (i j : Fin 3) :
    dt (angDensity (symMom c α A φ ψ) i j) p + ∑ k, dx k (angFlux (symFlux c α A ψ) i j k) p
      = p.2 i * eForce c α A φ ψ j p - p.2 j * eForce c α A φ ψ i p := by
  have dψ : DifferentiableAt ℝ ψ p := F1_psi2.differentiableAt two_ne_zero
  have h := torque_at (symMom c α A φ ψ) (symFlux c α A ψ) (eForce c α A φ ψ) p
    (differentiableAt_symMom c α A φ ψ p F1_psi2 F1_A F1_phi) (differentiableAt_symFlux c α A ψ p F1_psi2 F1_A)
    (fun n => momentum_balance_symmetric c α β A φ ψ p S A3_c C1_herm C1_herm_beta C1_matrices F1_psi2 F1_A F1_phi
      C1_near n) i j
  rw [h, symFlux_symm c α A ψ j i, sub_self, add_zero]

end AimProofs.DiracStress
