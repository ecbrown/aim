/- Copyright (C) 2026 Eric Brown -/
/-
Links between the files in `AimProofs/Core/`, and an instance showing that the hypotheses of the stationary box
theorems can be met by a function that is not constant (the one-dimensional harmonic oscillator ground state, not
normalised).

Register entries (`POSTULATES.md`): F1, F3.
-/
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import AimProofs.CoreComplexKinetic
import AimProofs.CoreLocalForce

open Complex ComplexConjugate Filter MeasureTheory Set
open AimProofs.Open (boxFlux)

namespace AimProofs.Core

variable {n : ℕ}

/-- The kinetic density of the virial identity is `G` of one orbital of unit occupation without vector potential. -/
theorem gradKinetic_eq_ckineticG (c : ℝ) (ψ : Pt n → ℂ) (x : Pt n) :
    gradKinetic ψ x = ckineticG c (fun _ _ => 0) (fun _ : Unit => 1) (fun _ => ψ) x := by
  unfold gradKinetic ckineticG kinMom
  simp [normSq_mul]

/-- The Hamiltonian of the force identity is `π²/2 + V` without vector potential. -/
theorem ham_eq_kinMomSq (c : ℝ) (V : Pt n → ℝ) (ψ : Pt n → ℂ) (x : Pt n) (hψ : ContDiffAt ℝ 2 ψ x) :
    ham V ψ x = (1 / 2) * kinMomSq c (fun _ _ => 0) ψ x + (V x : ℂ) * ψ x := by
  have e : ∀ (k : Fin (n + 1)) (f : Pt n → ℂ), kinMom c (fun _ _ => 0) k f = fun y => -I * pd k f y := by
    intro k f
    funext y
    simp [kinMom]
  have s : ∀ k, kinMom c (fun _ _ => 0) k (kinMom c (fun _ _ => 0) k ψ) x = -pd k (pd k ψ) x := by
    intro k
    have d : DifferentiableAt ℝ (pd k ψ) x :=
      (contDiffAt_pd (m := 1) hψ (by norm_num) k).differentiableAt (by simp)
    rw [e, e]
    change -I * pd k (fun y => -I * pd k ψ y) x = _
    rw [pd_const_mul d]
    linear_combination (pd k (pd k ψ) x) * I_mul_I
  unfold ham kinMomSq
  simp only [s, Finset.sum_neg_distrib]
  ring

/-- The harmonic oscillator ground state in one dimension solves `H ψ = ψ / 2`, so the force balance of every box
applies to it. -/
example (a b : Pt 0) (hab : a ≤ b) :
    -(∫ x in Icc a b, normSq (Complex.exp (-((x 0 : ℂ) ^ 2) / 2)) * pd 0 (fun y : Pt 0 => y 0 ^ 2 / 2) x)
      + boxFlux a b (fun l => stress 0 l (fun x : Pt 0 => Complex.exp (-((x 0 : ℂ) ^ 2) / 2))) = 0 := by
  have c0 : ∀ {m : WithTop ℕ∞}, ContDiff ℝ m (fun x : Pt 0 => (x 0 : ℂ)) :=
    fun {m} => ofRealCLM.contDiff.comp (contDiff_coord 0)
  have cψ : ContDiff ℝ 3 (fun x : Pt 0 => Complex.exp (-((x 0 : ℂ) ^ 2) / 2)) :=
    ((c0.pow 2).neg.div_const _).cexp
  have cV : ContDiff ℝ 1 (fun y : Pt 0 => y 0 ^ 2 / 2) := ((contDiff_coord 0).pow 2).div_const _
  refine box_force_stationary 0 _ (1 / 2) _ cψ cV a b hab fun y => ?_
  have dx : ∀ z : Pt 0, DifferentiableAt ℝ (fun x : Pt 0 => (x 0 : ℂ)) z :=
    fun z => (c0 (m := 1)).differentiable one_ne_zero z
  have px : ∀ z : Pt 0, pd 0 (fun x : Pt 0 => (x 0 : ℂ)) z = 1 := by
    intro z
    rw [pd_ofReal ((contDiff_coord 0 (m := 1)).differentiable one_ne_zero z)]
    unfold pd
    rw [show (fun x : Pt 0 => x 0) = ⇑(ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 1 => ℝ) 0) from rfl,
      ContinuousLinearMap.fderiv]
    simp
  have first : pd 0 (fun x : Pt 0 => Complex.exp (-((x 0 : ℂ) ^ 2) / 2))
      = fun z => -((z 0 : ℂ)) * Complex.exp (-((z 0 : ℂ) ^ 2) / 2) := by
    funext z
    have q : (fun x : Pt 0 => -((x 0 : ℂ) ^ 2) / 2) = fun x => (-(1 / 2) : ℂ) * ((x 0 : ℂ) * (x 0 : ℂ)) := by
      funext x
      ring
    have dq : DifferentiableAt ℝ (fun x : Pt 0 => -((x 0 : ℂ) ^ 2) / 2) z := by
      rw [q]
      exact ((dx z).mul (dx z)).const_mul _
    have pq : pd 0 (fun x : Pt 0 => -((x 0 : ℂ) ^ 2) / 2) z = -(z 0 : ℂ) := by
      rw [q, pd_const_mul (f := fun x : Pt 0 => (x 0 : ℂ) * (x 0 : ℂ)) ((dx z).mul (dx z)),
        pd_mul (dx z) (dx z), px]
      ring
    have h := dq.hasFDerivAt.cexp.fderiv
    unfold pd at pq ⊢
    rw [h]
    change Complex.exp (-((z 0 : ℂ) ^ 2) / 2) * (fderiv ℝ (fun x : Pt 0 => -((x 0 : ℂ) ^ 2) / 2) z) (Pi.single 0 1) = _
    rw [pq]
    ring
  have dψ : DifferentiableAt ℝ (fun x : Pt 0 => Complex.exp (-((x 0 : ℂ) ^ 2) / 2)) y :=
    cψ.differentiable (by norm_num) y
  unfold ham
  rw [Fin.sum_univ_one, first, pd_mul (f := fun z : Pt 0 => -((z 0 : ℂ))) (dx y).neg dψ, first]
  have pn : pd 0 (fun z : Pt 0 => -((z 0 : ℂ))) y = -1 := by
    have : (fun z : Pt 0 => -((z 0 : ℂ))) = fun z => (-1 : ℂ) * (z 0 : ℂ) := by
      funext z
      ring
    rw [this, pd_const_mul (dx y), px, mul_one]
  rw [pn]
  push_cast
  ring

end AimProofs.Core
