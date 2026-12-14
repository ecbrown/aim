/- Copyright (C) 2026 Eric Brown -/
/-
The hypotheses of the coupled statements can be met together by a spinor that is not zero: a Dirac field at rest,
uniform in space, with no electromagnetic field, its charge cancelled by a uniform external charge. Its spin density
is not zero; it is uniform. A second, polynomial, free solution has different canonical and symmetrised momentum
densities at a point.
-/
import AimProofs.DiracStressCoupled

open Matrix Complex
open AimProofs.Open AimProofs.Maxwell AimProofs.Squared

namespace AimProofs.DiracStress

example (c : ℝ) : ∃ ψ : ST → Fin 4 → ℂ, ContDiff ℝ 2 ψ
    ∧ (∀ q, DiracAt (n := 2) c stdAlpha stdBeta 0 0 ψ q)
    ∧ (∀ q, CoupledAt c stdAlpha 0 0 ψ (fun _ => 1) 0 q)
    ∧ ∀ q, density (n := 2) ψ q = 1 := by
  set L : ST →L[ℝ] ℂ := (-(I * (c : ℂ) ^ 2)) • ofRealCLM.comp (ContinuousLinearMap.fst ℝ ℝ (Fin 3 → ℝ)) with hL
  set e : Fin 4 → ℂ := Pi.single 0 1 with he
  refine ⟨fun q => exp (L q) • e, ?_, ?_, ?_, ?_⟩
  all_goals have nrm : ∀ q : ST, starRingEnd ℂ (exp (L q)) * exp (L q) = 1 := by
              intro q
              rw [← Complex.exp_conj, ← Complex.exp_add]
              have : starRingEnd ℂ (L q) + L q = 0 := by
                simp [hL, ← Complex.ofReal_pow]
              rw [this, Complex.exp_zero]
  all_goals have den : ∀ q : ST, density (n := 2) (fun q => exp (L q) • e) q = 1 := by
              intro q
              unfold density
              rw [star_smul, smul_dotProduct, dotProduct_smul, smul_smul]
              rw [show star (exp (L q)) = starRingEnd ℂ (exp (L q)) from rfl, nrm]
              simp [he]
  all_goals have cur : ∀ k q, current (n := 2) c stdAlpha (fun q => exp (L q) • e) k q = 0 := by
              intro k q
              have z : star e ⬝ᵥ (stdAlpha k *ᵥ e) = 0 := by
                fin_cases k <;> simp [he, stdAlpha, dotProduct, Fin.sum_univ_four, Pi.single_apply]
              unfold current
              rw [mulVec_smul, star_smul, smul_dotProduct, dotProduct_smul, z]
              simp
  · exact ((L.contDiff).cexp).smul contDiff_const
  · intro q
    have d : HasFDerivAt (fun q => exp (L q) • e) ((exp (L q) • L).smulRight e) q :=
      (L.hasFDerivAt.cexp).smul_const e
    have t : dt (fun q => exp (L q) • e) q = (exp (L q) * (-(I * (c : ℂ) ^ 2))) • e := by
      unfold dt
      rw [d.fderiv]
      simp [hL]
    have x : ∀ k : Fin 3, dx k (fun q => exp (L q) • e) q = 0 := by
      intro k
      unfold dx
      rw [d.fderiv]
      simp [hL]
    have b : stdBeta *ᵥ e = e := by
      funext i
      fin_cases i <;> simp [he, stdBeta, mulVec, dotProduct, Fin.sum_univ_four, Pi.single_apply]
    unfold DiracAt
    rw [t]
    simp only [x, smul_zero, Pi.zero_apply, ofReal_zero, zero_smul, add_zero, mulVec_zero, Finset.sum_const_zero,
      zero_add, sub_zero, mulVec_smul, b, smul_smul]
    funext i
    simp only [zero_mul, zero_smul, Finset.sum_const_zero, zero_add, sub_zero, Pi.smul_apply, smul_eq_mul]
    linear_combination (-(exp (L q) * (c : ℂ) ^ 2 * e i)) * I_mul_I
  · intro q
    have hE : elec c 0 0 = fun _ _ => 0 := by
      funext i p
      unfold elec dx dt
      simp
    have hB : mag 0 = fun _ _ => 0 := by
      funext i p
      fin_cases i <;> simp [mag, curl, dx]
    unfold CoupledAt
    rw [hE, hB]
    constructor
    · simp [dvg, dx, den]
    · simp [dvg, dx]
    · intro i
      fin_cases i <;> simp [curl, dx, dt]
    · intro i
      fin_cases i <;> simp [curl, dx, dt, cur]
  · exact den

/-- A free solution on which the symmetrised and canonical momentum densities differ at a point. The spinor is a
polynomial times a phase and is not normalisable; the statement is local. -/
example (c : ℝ) (A3_c : c ≠ 0) : ∃ ψ : ST → Fin 4 → ℂ, ContDiff ℝ 2 ψ
    ∧ (∀ q, DiracAt (n := 2) c stdAlpha stdBeta 0 0 ψ q)
    ∧ ∃ q, symMom c stdAlpha 0 0 ψ 0 q ≠ mom c 0 ψ 0 q := by
  set L : ST →L[ℝ] ℂ := (-(I * (c : ℂ) ^ 2)) • ofRealCLM.comp (ContinuousLinearMap.fst ℝ ℝ (Fin 3 → ℝ)) with hL
  set X : Fin 3 → ST →L[ℝ] ℂ := fun k => ofRealCLM.comp
    ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) k).comp (ContinuousLinearMap.snd ℝ ℝ (Fin 3 → ℝ)))
    with hX
  set e0 : Fin 4 → ℂ := Pi.single 0 1 with he0
  set e1 : Fin 4 → ℂ := Pi.single 1 1 with he1
  set M : ST →L[ℝ] (Fin 4 → ℂ) := ((-2 : ℂ) • X 2).smulRight e0 + (X 0 + I • X 1).smulRight e1 with hM
  set ψ : ST → Fin 4 → ℂ := fun q => exp (L q) • M q with hψ
  have cd : ContDiff ℝ 2 ψ := ((L.contDiff).cexp).smul M.contDiff
  have d : ∀ q, HasFDerivAt ψ (exp (L q) • M + (exp (L q) • L).smulRight (M q)) q := fun q =>
    (L.hasFDerivAt.cexp).smul M.hasFDerivAt
  have t : ∀ q, dt ψ q = (-(I * (c : ℂ) ^ 2)) • ψ q := by
    intro q
    unfold dt
    rw [(d q).fderiv]
    funext i
    simp [hψ, hL, hM, hX]
    ring
  have x : ∀ q (k : Fin 3), dx k ψ q = exp (L q) • M (0, Pi.single k 1) := by
    intro q k
    unfold dx
    rw [(d q).fderiv]
    simp [hL]
  have b : ∀ q, stdBeta *ᵥ ψ q = ψ q := by
    intro q
    funext i
    fin_cases i <;> simp [hψ, hM, he0, he1, stdBeta, mulVec, dotProduct, Fin.sum_univ_four, Pi.single_apply]
  have div : ∑ k : Fin 3, stdAlpha k *ᵥ M (0, Pi.single k 1) = 0 := by
    funext i
    rw [Fin.sum_univ_three]
    fin_cases i <;> simp [hM, hX, he0, he1, stdAlpha, mulVec, dotProduct, Fin.sum_univ_four, Pi.single_apply] <;>
      norm_num
  have eq : ∀ q, DiracAt (n := 2) c stdAlpha stdBeta 0 0 ψ q := by
    intro q
    have z : ∑ k : Fin 3, stdAlpha k *ᵥ ((-(I * (c : ℂ))) • dx k ψ q + (((0 : Fin 3 → ST → ℝ) k q : ℝ) : ℂ) • ψ q)
        = 0 := by
      have h : ∀ k : Fin 3, stdAlpha k *ᵥ ((-(I * (c : ℂ))) • dx k ψ q + (((0 : Fin 3 → ST → ℝ) k q : ℝ) : ℂ) • ψ q)
          = ((-(I * (c : ℂ))) * exp (L q)) • (stdAlpha k *ᵥ M (0, Pi.single k 1)) := by
        intro k
        rw [x]
        simp [mulVec_smul, mulVec_neg, smul_smul]
      simp only [h, ← Finset.smul_sum, div, smul_zero]
    unfold DiracAt
    rw [t, z, b]
    funext i
    simp only [Pi.zero_apply, ofReal_zero, zero_smul, zero_add, sub_zero, Pi.smul_apply, smul_eq_mul]
    linear_combination (-((c : ℂ) ^ 2 * ψ q i)) * I_mul_I
  refine ⟨ψ, cd, eq, (0, Pi.single 1 1), ?_⟩
  set q : ST := (0, Pi.single 1 1) with hq
  have v : ψ q = I • e1 := by
    funext i
    simp [hψ, hL, hM, hX, hq, Pi.single_apply]
  have T : Dt 0 ψ q = (-(I * (c : ℂ) ^ 2)) • ψ q := by
    rw [← t q]
    unfold Dt cov dt
    simp
  have flux : enFlux c stdAlpha 0 ψ 0 q = 0 := by
    have z : br (stdAlpha 0) e1 e1 = 0 := by
      simp [br, he1, stdAlpha, mulVec, dotProduct, Fin.sum_univ_four, Pi.single_apply]
    unfold enFlux
    rw [T, br_smul_right, v, br_smul_right, br_smul_left, z]
    simp
  have m : mom c 0 ψ 0 q = -1 := by
    have D : Dk c 0 0 ψ q = e1 := by
      have e : Dk c 0 0 ψ q = dx 0 ψ q := by
        unfold Dk cov dx
        simp
      rw [e, x]
      funext i
      simp [hL, hM, hX, hq, Pi.single_apply]
    unfold mom
    rw [D, v, br_smul_left]
    simp [br, he1, dotProduct, Fin.sum_univ_four, Pi.single_apply]
  unfold symMom
  rw [flux, m]
  norm_num

end AimProofs.DiracStress
