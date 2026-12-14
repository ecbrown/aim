/- Copyright (C) 2026 Eric Brown -/
/-
Stronger and weaker-hypothesis forms of the covariant current statements, found by the independent review of the
headline words and added as new theorems; the originals in `DiracCovariantCurrents` are unchanged.
-/
import AimProofs.DiracCovariantCurrents
import AimProofs.DiracRegionalAction

open Matrix Complex ComplexConjugate MeasureTheory Set Filter
open scoped Topology
open AimProofs AimProofs.Gordon

namespace AimProofs.Lorentz

/-- **The two divergences agree for every twice continuously differentiable field**: no equation is used. -/
theorem same_divergence_identically (ψ : (Fin 4 → ℝ) → Fin 4 → ℂ) (hψ : ContDiff ℝ 2 ψ) (x : Fin 4 → ℝ) :
    ∑ μ, cpartial (current (gam 0) 0 (form 1 0 1 0) (fun _ _ => 0) 0 ψ μ) x μ
      = ∑ μ, cpartial (current (gam 0) 0 (form 1 0 0 0) (fun _ _ => 0) 0 ψ μ) x μ := by
  have d1 : ∀ y, DifferentiableAt ℝ ψ y := fun y => (hψ.differentiable two_ne_zero) y
  have cb : ∀ M, ContDiff ℝ 2 (bil (gam 0) M ψ) := fun M =>
    contDiff_iff_contDiffAt.2 fun y => contDiff_bil _ _ _ hψ.contDiffAt
  have D : ∀ ν y, covD (fun _ _ => 0) 0 ψ y ν = spinorPartial ψ y ν := by
    intro ν y; unfold covD; simp
  have z : (0 : Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) = fun μ => ((0 : ℝ) : ℂ) • gam μ := by funext μ; simp
  have split : ∀ μ, current (gam 0) 0 (form 1 0 1 0) (fun _ _ => 0) 0 ψ μ
      = fun y => current (gam 0) 0 (form 1 0 0 0) (fun _ _ => 0) 0 ψ μ y
          + ∑ ν, cpartial (bil (gam 0) (sig gam μ ν) ψ) y ν := by
    intro μ
    rw [z, current_form, current_form]
    funext y
    dsimp only
    rw [add_assoc, ← Finset.sum_add_distrib]
    refine congrArg _ (Finset.sum_congr rfl fun ν _ => ?_)
    rw [cpartial_bil _ _ _ _ (d1 y)]
    simp only [D, map_one, map_zero, one_mul, zero_mul, add_zero]
    ring
  have dc : ∀ M ν y, DifferentiableAt ℝ (fun y => cpartial (bil (gam 0) M ψ) y ν) y := fun M ν y =>
    differentiableAt_cpartial (contDiff_bil _ _ _ hψ.contDiffAt) ν
  have cv : ∀ ν, ContDiff ℝ 1 (fun y => spinorPartial ψ y ν) := fun ν =>
    (hψ.fderiv_right (m := 1) (by norm_num)).clm_apply contDiff_const
  have dbase : ∀ μ, DifferentiableAt ℝ (current (gam 0) 0 (form 1 0 0 0) (fun _ _ => 0) 0 ψ μ) x := by
    intro μ
    rw [z, current_form]
    simp only [D, ofReal_zero, zero_mul, zero_add, map_zero, add_zero, map_one]
    refine DifferentiableAt.fun_sum fun ν _ => ?_
    have a : DifferentiableAt ℝ (fun y => diracBar (gam 0) (ψ y) ⬝ᵥ spinorPartial ψ y ν) x := by
      have := (AimProofs.Action.fderiv_pair (gam 0) 1 ψ (fun y => spinorPartial ψ y ν) x 0 (d1 x)
        ((cv ν).differentiable one_ne_zero x)).1
      simpa [one_mulVec] using this
    have b : DifferentiableAt ℝ (fun y => diracBar (gam 0) (spinorPartial ψ y ν) ⬝ᵥ ψ y) x := by
      have := (AimProofs.Action.fderiv_pair (gam 0) 1 (fun y => spinorPartial ψ y ν) ψ x 0
        ((cv ν).differentiable one_ne_zero x) (d1 x)).1
      simpa [one_mulVec] using this
    exact (a.const_mul _).add (b.const_mul _) |>.congr_of_eventuallyEq (Eventually.of_forall fun y => by simp; ring)
  have sym : ∀ M (μ ν : Fin 4), cpartial (fun y => cpartial (bil (gam 0) M ψ) y ν) x μ
      = cpartial (fun y => cpartial (bil (gam 0) M ψ) y μ) x ν := by
    intro M μ ν
    have h2 : ContDiffAt ℝ 2 (bil (gam 0) M ψ) x := (cb M).contDiffAt
    have dd : DifferentiableAt ℝ (fderiv ℝ (bil (gam 0) M ψ)) x :=
      (h2.fderiv_right (m := 1) (by norm_num)).differentiableAt (by norm_num)
    have e : ∀ a b : Fin 4, cpartial (fun y => cpartial (bil (gam 0) M ψ) y b) x a
        = fderiv ℝ (fderiv ℝ (bil (gam 0) M ψ)) x (Pi.single a 1) (Pi.single b 1) := by
      intro a b
      unfold cpartial
      rw [fderiv_clm_apply dd (differentiableAt_const _)]
      simp
    rw [e, e]
    exact (h2.isSymmSndFDerivAt (by simp)).eq _ _
  have anti : ∀ μ ν : Fin 4, bil (gam 0) (sig gam μ ν) ψ = fun y => -bil (gam 0) (sig gam ν μ) ψ y := by
    intro μ ν
    have s : sig gam μ ν = -sig gam ν μ := by
      unfold sig; rw [← smul_neg, neg_sub]
    funext y; simp [bil, s, neg_mulVec]
  have T : ∑ μ, ∑ ν, cpartial (fun y => cpartial (bil (gam 0) (sig gam μ ν) ψ) y ν) x μ = 0 := by
    set S := ∑ μ, ∑ ν, cpartial (fun y => cpartial (bil (gam 0) (sig gam μ ν) ψ) y ν) x μ with hS
    have : S = -S := by
      conv_lhs => rw [hS, Finset.sum_comm]
      rw [hS, ← Finset.sum_neg_distrib]
      refine Finset.sum_congr rfl fun a _ => ?_
      rw [← Finset.sum_neg_distrib]
      refine Finset.sum_congr rfl fun b _ => ?_
      rw [sym, anti]
      have : (fun y => cpartial (fun y => -bil (gam 0) (sig gam a b) ψ y) y b)
          = fun y => -cpartial (bil (gam 0) (sig gam a b) ψ) y b := by
        funext y; unfold cpartial; rw [fderiv_fun_neg]; rfl
      rw [this]; unfold cpartial; rw [fderiv_fun_neg]; rfl
    exact CharZero.eq_neg_self_iff.1 this
  have each : ∀ μ, cpartial (current (gam 0) 0 (form 1 0 1 0) (fun _ _ => 0) 0 ψ μ) x μ
      = cpartial (current (gam 0) 0 (form 1 0 0 0) (fun _ _ => 0) 0 ψ μ) x μ
        + ∑ ν, cpartial (fun y => cpartial (bil (gam 0) (sig gam μ ν) ψ) y ν) x μ := by
    intro μ
    have dc' : ∀ ν : Fin 4, DifferentiableAt ℝ (fun y => fderiv ℝ (bil (gam 0) (sig gam μ ν) ψ) y (Pi.single ν 1)) x :=
      fun ν => dc _ ν x
    rw [split μ]
    unfold cpartial
    rw [fderiv_fun_add (dbase μ) (DifferentiableAt.fun_sum fun ν _ => dc' ν), fderiv_fun_sum fun ν _ => dc' ν]
    simp
  simp only [each, Finset.sum_add_distrib, T, add_zero]

/-- **Covariant one-derivative currents without the reality condition on `M`.** -/
theorem covariant_divergence_without_reality (M : Fin 4 → Matrix (Fin 4) (Fin 4) ℂ)
    (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (M_vector : IsVector M) (M_parity : ParityEvenVector M)
    (N_tensor : IsTensor N) (N_parity : ParityEvenTensor N) :
    ∃ lam : ℝ, ∀ (A : Fin 4 → (Fin 4 → ℝ) → ℝ) (q m : ℝ) (ψ : (Fin 4 → ℝ) → Fin 4 → ℂ) (U : Set (Fin 4 → ℝ)),
      IsOpen U → ∀ (F1_psi : ContDiffOn ℝ 2 ψ U)
      (C1_dirac : ∀ y ∈ U, diracOp gam (fun ν => A ν y) q m (ψ y) (spinorPartial ψ y) = 0),
      ∀ x ∈ U, ∑ μ, cpartial (current (gam 0) M N A q ψ μ) x μ
        = (lam : ℂ) * ∑ μ, ∑ ν, metric μ ν * cpartial (fun y => cpartial (bil (gam 0) 1 ψ) y ν) x μ := by
  obtain ⟨c1, c3, hN⟩ := even_tensor N N_tensor N_parity
  have hM := even_vector M M_vector M_parity
  refine ⟨c1.re + c3.im, fun A q m ψ U hU hψ hD x hx => ?_⟩
  set b := M 0 0 0 with hb
  have eM : M = fun μ => b • gam μ := funext hM
  have eN : N = form c1 0 c3 0 := by
    funext μ ν
    exact hN μ ν
  have at2 : ContDiffAt ℝ 2 ψ x := hψ.contDiffAt (hU.mem_nhds hx)
  have dψ : DifferentiableAt ℝ ψ x := at2.differentiableAt two_ne_zero
  have z0 : (fun μ : Fin 4 => ((0 : ℝ) : ℂ) • gam μ) = 0 := by
    funext μ; simp
  have split : ∀ μ, current (gam 0) M N A q ψ μ
      = fun y => b * diracCurrent (gam 0) gam ψ μ y + current (gam 0) 0 N A q ψ μ y := by
    intro μ
    funext y
    unfold current diracCurrent
    rw [eM]
    simp only [smul_mulVec, dotProduct_smul, smul_eq_mul, Pi.zero_apply, zero_mulVec, dotProduct_zero, zero_add]
  have dJ : ∀ μ, DifferentiableAt ℝ (diracCurrent (gam 0) gam ψ μ) x := fun μ =>
    (contDiff_bil (gam 0) (gam μ) ψ at2).differentiableAt two_ne_zero
  have dr : ∀ μ, DifferentiableAt ℝ (current (gam 0) 0 N A q ψ μ) x := by
    intro μ
    have e : current (gam 0) 0 N A q ψ μ =ᶠ[𝓝 x] fun y =>
        ((c1.re + c3.im : ℝ) : ℂ) * (∑ ν, metric μ ν * cpartial (bil (gam 0) 1 ψ) y ν)
          + (((0 + 2 * m * c1.im : ℝ)) : ℂ) * diracCurrent (gam 0) gam ψ μ y
          + ((c3.re - c1.im : ℝ) : ℂ) * ∑ ν, cpartial (bil (gam 0) (sig gam μ ν) ψ) y ν := by
      refine eventuallyEq_of_mem (hU.mem_nhds hx) fun y hy => ?_
      rw [← reduced_current metric (gam 0) gam gam_clifford gam_adj A q m ψ y
        ((hψ.contDiffAt (hU.mem_nhds hy)).differentiableAt two_ne_zero) (hD y hy) c1 c3 0 μ, ← z0, eN]
      exact congrFun (current_form 0 c1 c3 A q ψ μ) y
    have s1 : DifferentiableAt ℝ (fun y => ∑ ν, metric μ ν * cpartial (bil (gam 0) 1 ψ) y ν) x :=
      DifferentiableAt.fun_sum fun ν _ => (differentiableAt_cpartial (contDiff_bil _ _ _ at2) ν).const_mul _
    have s3 : DifferentiableAt ℝ (fun y => ∑ ν, cpartial (bil (gam 0) (sig gam μ ν) ψ) y ν) x :=
      DifferentiableAt.fun_sum fun ν _ => differentiableAt_cpartial (contDiff_bil _ _ _ at2) ν
    exact (((s1.const_mul _).add ((dJ μ).const_mul _)).add (s3.const_mul _)).congr_of_eventuallyEq e
  have hsum : ∑ μ, cpartial (current (gam 0) M N A q ψ μ) x μ
      = b * ∑ μ, cpartial (diracCurrent (gam 0) gam ψ μ) x μ + ∑ μ, cpartial (current (gam 0) 0 N A q ψ μ) x μ := by
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun μ _ => ?_
    rw [split μ]
    unfold cpartial
    rw [fderiv_fun_add ((dJ μ).const_mul b) (dr μ), fderiv_const_mul (dJ μ)]
    rfl
  have cons : ∑ μ, cpartial (diracCurrent (gam 0) gam ψ μ) x μ = 0 :=
    dirac_current_conserved (gam 0) gam gam_adj A q m ψ x dψ (hD x hx)
  rw [hsum, cons, mul_zero, zero_add, eN, ← z0]
  simp only [current_form]
  exact reduced_divergence metric (gam 0) gam gam_clifford gam_adj A q m ψ U hU hψ hD c1 c3 _ x hx

/-- **What covariance fixes, and what it leaves free.** The divergence of the covariant one-derivative current is
fixed up to one number on solutions; the currents with `N = g` and `N = g + σ` have equal divergence for every twice
continuously differentiable field, and different components on one explicit field. -/
theorem covariant_divergence_and_free_component :
    (∀ (M : Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ),
      IsVector M → ParityEvenVector M → IsTensor N → ParityEvenTensor N →
      ∃ lam : ℝ, ∀ (A : Fin 4 → (Fin 4 → ℝ) → ℝ) (q m : ℝ) (ψ : (Fin 4 → ℝ) → Fin 4 → ℂ) (U : Set (Fin 4 → ℝ)),
        IsOpen U → ContDiffOn ℝ 2 ψ U →
        (∀ y ∈ U, diracOp gam (fun ν => A ν y) q m (ψ y) (spinorPartial ψ y) = 0) →
        ∀ x ∈ U, ∑ μ, cpartial (current (gam 0) M N A q ψ μ) x μ
          = (lam : ℂ) * ∑ μ, ∑ ν, metric μ ν * cpartial (fun y => cpartial (bil (gam 0) 1 ψ) y ν) x μ)
    ∧ (∀ ψ : (Fin 4 → ℝ) → Fin 4 → ℂ, ContDiff ℝ 2 ψ → ∀ x,
        ∑ μ, cpartial (current (gam 0) 0 (form 1 0 0 0) (fun _ _ => 0) 0 ψ μ) x μ
          = ∑ μ, cpartial (current (gam 0) 0 (form 1 0 1 0) (fun _ _ => 0) 0 ψ μ) x μ)
    ∧ (IsTensor (form 1 0 0 0) ∧ ParityEvenTensor (form 1 0 0 0))
    ∧ (IsTensor (form 1 0 1 0) ∧ ParityEvenTensor (form 1 0 1 0))
    ∧ ∀ m : ℝ, current (gam 0) 0 (form 1 0 0 0) (fun _ _ => 0) 0 (witness m) 2 ![0, 1, 0, 0] = 0
        ∧ current (gam 0) 0 (form 1 0 1 0) (fun _ _ => 0) 0 (witness m) 2 ![0, 1, 0, 0] ≠ 0 := by
  have d := same_divergence_different_normal_component 0
  refine ⟨fun M N hv hp ht hq => covariant_divergence_without_reality M N hv hp ht hq,
    fun ψ hψ x => (same_divergence_identically ψ hψ x).symm, d.1, d.2.1, fun m => ?_⟩
  have e := same_divergence_different_normal_component m
  exact ⟨e.2.2.2.1, e.2.2.2.2⟩

end AimProofs.Lorentz
