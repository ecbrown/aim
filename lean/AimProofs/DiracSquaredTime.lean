/- Copyright (C) 2026 Eric Brown -/
/-
The squared Dirac equation with time-dependent potentials: electron (charge -1), atomic units.

`π_k = -i ∂_k + A_k / c`, `Q = i ∂_t + φ`, `E = -∇φ - ∂_t A / c`, `B = ∇ × A`. The Dirac equation
`i ∂_t ψ = (c α·π + c² β - φ) ψ` is `Q ψ = (c α·π + c² β) ψ`. Smooth means infinitely differentiable on all of
spacetime, which excludes point nuclei.
-/
import Mathlib.Analysis.Calculus.FDeriv.Symmetric
import Mathlib.Analysis.Calculus.ContDiff.Operations
import Mathlib.Analysis.Complex.RealDeriv
import AimProofs.SquaredDiracFields
import AimProofs.OpenRegion

open Complex Matrix
open scoped ContDiff
open AimProofs.Squared (DiracMatrices StaticFields kinetic kinetic_sq)

namespace AimProofs.SquaredTime

/-! The algebraic core. -/

/-- If `Q ψ = (c α·π + c² β) ψ`, the spatial momenta have the magnetic commutators, `Q` commutes with the matrices
and `[Q, π_k] = -i E_k`, then `(π² + Σ·B/c - (i/c) α·E) ψ = (Q²/c² - c²) ψ`. -/
theorem squared_equation_time {W : Type*} [AddCommGroup W] [Module ℂ W]
    {α : Fin 3 → Module.End ℂ W} {β : Module.End ℂ W} {S π : Fin 3 → Module.End ℂ W} {Q : Module.End ℂ W}
    {B E : Fin 3 → Module.End ℂ W} {c : ℂ} (hc : c ≠ 0)
    (hD : DiracMatrices α β S) (hF : StaticFields α β π 0 B 0 c)
    (alpha_Q : ∀ k, Commute (α k) Q) (beta_Q : Commute β Q)
    (Q_pi : ∀ k, Q * π k - π k * Q = (-I) • E k)
    (ψ : W) (hψ : Q ψ = kinetic α β π c ψ) :
    ((∑ k, π k * π k) + c⁻¹ • (∑ k, S k * B k) - (I / c) • ∑ k, α k * E k) ψ
      = (c ^ 2)⁻¹ • Q (Q ψ) - c ^ 2 • ψ := by
  set M := kinetic α β π c with hM
  have comm : Q * M - M * Q = (-(I * c)) • ∑ k, α k * E k := by
    have h : Q * (∑ k, α k * π k) - (∑ k, α k * π k) * Q = (-I) • ∑ k, α k * E k := by
      rw [Finset.mul_sum, Finset.sum_mul, ← Finset.sum_sub_distrib, Finset.smul_sum]
      refine Finset.sum_congr rfl fun k _ => ?_
      rw [← mul_assoc, ← (alpha_Q k).eq, mul_assoc, mul_assoc, ← mul_sub, Q_pi, mul_smul_comm]
    rw [hM]
    unfold kinetic
    rw [mul_add, add_mul, mul_smul_comm, mul_smul_comm, smul_mul_assoc, smul_mul_assoc, beta_Q.eq,
      add_sub_add_right_eq_sub, ← smul_sub, h, smul_smul]
    congr 1
    ring
  have h2 : Q (Q ψ) = M (M ψ) + (-(I * c)) • (∑ k, α k * E k) ψ := by
    have := congrArg (fun T : Module.End ℂ W => T ψ) comm
    simp only [LinearMap.sub_apply, Module.End.mul_apply, LinearMap.smul_apply] at this
    rw [← this, ← hψ]
    abel
  have h3 : M (M ψ) = c ^ 2 • ((∑ k, π k * π k) + c⁻¹ • ∑ k, S k * B k) ψ + c ^ 4 • ψ := by
    have := congrArg (fun T : Module.End ℂ W => T ψ) (kinetic_sq hD hF)
    simpa only [Module.End.mul_apply, LinearMap.add_apply, LinearMap.smul_apply, Module.End.one_apply] using this
  have c2 : c ^ 2 ≠ 0 := pow_ne_zero _ hc
  rw [h2, h3]
  simp only [LinearMap.sub_apply, LinearMap.smul_apply, smul_add, smul_smul]
  rw [inv_mul_cancel₀ c2, one_smul, show (c ^ 2)⁻¹ * c ^ 4 = c ^ 2 by field_simp,
    show (c ^ 2)⁻¹ * -(I * c) = -(I / c) by field_simp, neg_smul]
  abel

/-! Fields on spacetime. -/

abbrev ST := ℝ × (Fin 3 → ℝ)

/-- Infinitely differentiable complex functions on spacetime. -/
def Smooth : Submodule ℂ (ST → ℂ) where
  carrier := {f | ContDiff ℝ ∞ f}
  add_mem' {f g} hf hg := by
    rw [Set.mem_ofPred_eq] at hf hg ⊢
    exact hf.add hg
  zero_mem' := by
    rw [Set.mem_ofPred_eq]
    exact contDiff_const
  smul_mem' c f hf := by
    rw [Set.mem_ofPred_eq] at hf ⊢
    exact ContDiff.const_smul c hf

theorem mem_smooth {f : ST → ℂ} : f ∈ Smooth ↔ ContDiff ℝ ∞ f := by
  change f ∈ {g : ST → ℂ | ContDiff ℝ ∞ g} ↔ _
  rw [Set.mem_ofPred_eq]

theorem smooth_cd (f : Smooth) : ContDiff ℝ ∞ (f : ST → ℂ) := mem_smooth.1 f.2

theorem smooth_diff (f : Smooth) : Differentiable ℝ (f : ST → ℂ) := (smooth_cd f).differentiable (by simp)

/-- The derivative along the spacetime vector `v`. -/
noncomputable def deriv (v : ST) : Module.End ℂ Smooth where
  toFun f := ⟨fun x => fderiv ℝ (f : ST → ℂ) x v,
    mem_smooth.2 (((smooth_cd f).fderiv_right (m := ∞) (by simp)).clm_apply contDiff_const)⟩
  map_add' f g := by
    ext x
    change fderiv ℝ ((f : ST → ℂ) + (g : ST → ℂ)) x v = _
    rw [fderiv_add (smooth_diff f x) (smooth_diff g x)]
    rfl
  map_smul' c f := by
    ext x
    change fderiv ℝ (c • (f : ST → ℂ)) x v = _
    rw [fderiv_const_smul (smooth_diff f x)]
    rfl

/-- Multiplication by a smooth function. -/
def mulBy (g : ST → ℂ) (hg : ContDiff ℝ ∞ g) : Module.End ℂ Smooth where
  toFun f := ⟨fun x => g x * (f : ST → ℂ) x, mem_smooth.2 (hg.mul (smooth_cd f))⟩
  map_add' f h := by
    ext x
    change g x * ((f : ST → ℂ) x + (h : ST → ℂ) x) = _
    rw [mul_add]
    rfl
  map_smul' c f := by
    ext x
    change g x * (c * (f : ST → ℂ) x) = c * (g x * (f : ST → ℂ) x)
    ring

/-- Time-dependent smooth potentials. -/
structure Potentials where
  A : Fin 3 → ST → ℝ
  φ : ST → ℝ
  hA : ∀ k, ContDiff ℝ ∞ (A k)
  hφ : ContDiff ℝ ∞ φ

noncomputable def pd (v : ST) (g : ST → ℝ) : ST → ℝ := fun x => fderiv ℝ g x v

theorem contDiff_pd {g : ST → ℝ} (hg : ContDiff ℝ ∞ g) (v : ST) : ContDiff ℝ ∞ (pd v g) :=
  (hg.fderiv_right (m := ∞) (by simp)).clm_apply contDiff_const

/-- The time direction. -/
def et : ST := (1, 0)

/-- The space direction `k`. -/
def ex (k : Fin 3) : ST := (0, Pi.single k 1)

theorem contDiff_ofReal {g : ST → ℝ} (hg : ContDiff ℝ ∞ g) : ContDiff ℝ ∞ (fun x => (g x : ℂ)) :=
  ofRealCLM.contDiff.comp hg

variable (P : Potentials) (c : ℝ)

noncomputable def aOverC (k : Fin 3) : ST → ℂ := fun x => (P.A k x : ℂ) / (c : ℂ)

theorem contDiff_aOverC (k : Fin 3) : ContDiff ℝ ∞ (aOverC P c k) := (contDiff_ofReal (P.hA k)).div_const _

/-- `π_k = -i ∂_k + A_k / c`. -/
noncomputable def mom (k : Fin 3) : Module.End ℂ Smooth :=
  (-I) • deriv (ex k) + mulBy (aOverC P c k) (contDiff_aOverC P c k)

/-- `Q = i ∂_t + φ`. -/
noncomputable def energyOp : Module.End ℂ Smooth :=
  I • deriv et + mulBy (fun x => (P.φ x : ℂ)) (contDiff_ofReal P.hφ)

/-- `E_k = -∂_k φ - ∂_t A_k / c`. -/
noncomputable def electric (k : Fin 3) : ST → ℝ := fun x => -pd (ex k) P.φ x - pd et (P.A k) x / c

/-- `B = ∇ × A`. -/
noncomputable def magnetic : Fin 3 → ST → ℝ :=
  ![fun x => pd (ex 1) (P.A 2) x - pd (ex 2) (P.A 1) x,
    fun x => pd (ex 2) (P.A 0) x - pd (ex 0) (P.A 2) x,
    fun x => pd (ex 0) (P.A 1) x - pd (ex 1) (P.A 0) x]

theorem contDiff_electric (k : Fin 3) : ContDiff ℝ ∞ (electric P c k) :=
  (contDiff_pd P.hφ _).neg.sub ((contDiff_pd (P.hA k) _).div_const _)

theorem contDiff_magnetic (k : Fin 3) : ContDiff ℝ ∞ (magnetic P k) := by
  fin_cases k <;> exact (contDiff_pd (P.hA _) _).sub (contDiff_pd (P.hA _) _)

noncomputable def electricOp (k : Fin 3) : Module.End ℂ Smooth :=
  mulBy (fun x => (electric P c k x : ℂ)) (contDiff_ofReal (contDiff_electric P c k))

noncomputable def magneticOp (k : Fin 3) : Module.End ℂ Smooth :=
  mulBy (fun x => (magnetic P k x : ℂ)) (contDiff_ofReal (contDiff_magnetic P k))

theorem deriv_comm (f : Smooth) (v w : ST) : deriv v (deriv w f) = deriv w (deriv v f) := by
  ext x
  have hd : DifferentiableAt ℝ (fderiv ℝ (f : ST → ℂ)) x :=
    ((smooth_cd f).fderiv_right (m := ∞) (by simp)).differentiable (by simp) x
  have e : ∀ a b : ST, (deriv a (deriv b f) : ST → ℂ) x = fderiv ℝ (fderiv ℝ (f : ST → ℂ)) x a b := by
    intro a b
    change fderiv ℝ (fun y => fderiv ℝ (f : ST → ℂ) y b) x a = _
    rw [fderiv_clm_apply hd (differentiableAt_const _)]
    simp
  rw [e, e]
  have hs : IsSymmSndFDerivAt ℝ (f : ST → ℂ) x := (smooth_cd f).contDiffAt.isSymmSndFDerivAt (by simp)
  exact hs.eq _ _

theorem deriv_mulBy {g : ST → ℂ} (hg : ContDiff ℝ ∞ g) (f : Smooth) (v x : ST) :
    (deriv v (mulBy g hg f) : ST → ℂ) x
      = fderiv ℝ g x v * (f : ST → ℂ) x + g x * (deriv v f : ST → ℂ) x := by
  change fderiv ℝ (fun y => g y * (f : ST → ℂ) y) x v = _
  rw [fderiv_fun_mul (hg.differentiable (by simp) x) (smooth_diff f x)]
  change g x * fderiv ℝ (f : ST → ℂ) x v + (f : ST → ℂ) x * fderiv ℝ g x v
    = fderiv ℝ g x v * (f : ST → ℂ) x + g x * fderiv ℝ (f : ST → ℂ) x v
  ring

theorem fderiv_ofReal_apply {g : ST → ℝ} (hg : ContDiff ℝ ∞ g) (x v : ST) :
    fderiv ℝ (fun y => (g y : ℂ)) x v = (pd v g x : ℂ) := by
  have h : HasFDerivAt (fun y => (g y : ℂ)) (ofRealCLM.comp (fderiv ℝ g x)) x :=
    ofRealCLM.hasFDerivAt.comp x (hg.differentiable (by simp) x).hasFDerivAt
  rw [h.fderiv]
  rfl

theorem fderiv_aOverC (k : Fin 3) (x v : ST) :
    fderiv ℝ (aOverC P c k) x v = (pd v (P.A k) x : ℂ) / (c : ℂ) := by
  have h : HasFDerivAt (aOverC P c k) ((c : ℂ)⁻¹ • ofRealCLM.comp (fderiv ℝ (P.A k) x)) x :=
    (ofRealCLM.hasFDerivAt.comp x ((P.hA k).differentiable (by simp) x).hasFDerivAt).mul_const (c : ℂ)⁻¹
  rw [h.fderiv]
  change (c : ℂ)⁻¹ * (fderiv ℝ (P.A k) x v : ℂ) = _
  rw [div_eq_inv_mul]
  rfl

theorem mom_apply (k : Fin 3) (f : Smooth) (x : ST) :
    (mom P c k f : ST → ℂ) x = -I * (deriv (ex k) f : ST → ℂ) x + aOverC P c k x * (f : ST → ℂ) x := rfl

theorem energyOp_apply (f : Smooth) (x : ST) :
    (energyOp P f : ST → ℂ) x = I * (deriv et f : ST → ℂ) x + (P.φ x : ℂ) * (f : ST → ℂ) x := rfl

theorem deriv_mom (v : ST) (k : Fin 3) (f : Smooth) (x : ST) :
    (deriv v (mom P c k f) : ST → ℂ) x
      = -I * (deriv v (deriv (ex k) f) : ST → ℂ) x
        + ((pd v (P.A k) x : ℂ) / c * (f : ST → ℂ) x + aOverC P c k x * (deriv v f : ST → ℂ) x) := by
  have h : deriv v (mom P c k f)
      = (-I) • deriv v (deriv (ex k) f) + deriv v (mulBy (aOverC P c k) (contDiff_aOverC P c k) f) := by
    unfold mom
    rw [LinearMap.add_apply, LinearMap.smul_apply, map_add, map_smul]
  rw [h]
  change -I * (deriv v (deriv (ex k) f) : ST → ℂ) x
    + (deriv v (mulBy (aOverC P c k) (contDiff_aOverC P c k) f) : ST → ℂ) x = _
  rw [deriv_mulBy, fderiv_aOverC]

theorem mom_commutator (j k : Fin 3) (f : Smooth) (x : ST) :
    (mom P c j (mom P c k f) : ST → ℂ) x - (mom P c k (mom P c j f) : ST → ℂ) x
      = -I / c * ((pd (ex j) (P.A k) x - pd (ex k) (P.A j) x : ℝ) : ℂ) * (f : ST → ℂ) x := by
  rw [mom_apply P c j (mom P c k f), mom_apply P c k (mom P c j f), deriv_mom, deriv_mom, mom_apply, mom_apply,
    deriv_comm f (ex j) (ex k),
    ofReal_sub]
  ring

/-- `[Q, π_k] = -i E_k`: here the time derivative of the vector potential enters the electric field. -/
theorem energy_mom_commutator (k : Fin 3) (f : Smooth) (x : ST) :
    (energyOp P (mom P c k f) : ST → ℂ) x - (mom P c k (energyOp P f) : ST → ℂ) x
      = -I * (electric P c k x : ℂ) * (f : ST → ℂ) x := by
  have h : deriv (ex k) (energyOp P f)
      = I • deriv (ex k) (deriv et f) + deriv (ex k) (mulBy (fun y => (P.φ y : ℂ)) (contDiff_ofReal P.hφ) f) := by
    unfold energyOp
    rw [LinearMap.add_apply, LinearMap.smul_apply, map_add, map_smul]
  have h2 : (deriv (ex k) (energyOp P f) : ST → ℂ) x
      = I * (deriv (ex k) (deriv et f) : ST → ℂ) x
        + ((pd (ex k) P.φ x : ℂ) * (f : ST → ℂ) x + (P.φ x : ℂ) * (deriv (ex k) f : ST → ℂ) x) := by
    rw [h]
    change I * (deriv (ex k) (deriv et f) : ST → ℂ) x
      + (deriv (ex k) (mulBy (fun y => (P.φ y : ℂ)) (contDiff_ofReal P.hφ) f) : ST → ℂ) x = _
    rw [deriv_mulBy, fderiv_ofReal_apply P.hφ]
  rw [energyOp_apply, mom_apply P c k (energyOp P f), deriv_mom, h2, mom_apply, energyOp_apply,
    deriv_comm f et (ex k)]
  unfold electric aOverC
  push_cast
  linear_combination ((deriv (ex k) f : ST → ℂ) x * 0) * I_mul_I

/-! Four-component spinors. -/

abbrev Spinor := Fin 4 → Smooth

def each (T : Module.End ℂ Smooth) : Module.End ℂ Spinor := LinearMap.pi fun a => T ∘ₗ LinearMap.proj a

def matrixOp : Matrix (Fin 4) (Fin 4) ℂ →ₐ[ℂ] Module.End ℂ Spinor :=
  AlgHom.ofLinearMap
    { toFun := fun M => LinearMap.pi fun a => ∑ b, M a b • LinearMap.proj b
      map_add' := fun M N => by
        refine LinearMap.ext fun ψ => funext fun a => ?_
        simp [add_smul, Finset.sum_add_distrib]
      map_smul' := fun z M => by
        refine LinearMap.ext fun ψ => funext fun a => ?_
        simp [mul_smul, Finset.smul_sum] }
    (by
      refine LinearMap.ext fun ψ => funext fun a => ?_
      simp [Matrix.one_apply, ite_smul])
    (fun M N => by
      refine LinearMap.ext fun ψ => funext fun a => ?_
      simp only [LinearMap.coe_mk, AddHom.coe_mk, Module.End.mul_apply, LinearMap.pi_apply, LinearMap.coe_sum,
        Finset.sum_apply, LinearMap.smul_apply, LinearMap.proj_apply, Matrix.mul_apply, Finset.sum_smul,
        Finset.smul_sum, smul_smul]
      rw [Finset.sum_comm])

theorem matrixOp_apply (M : Matrix (Fin 4) (Fin 4) ℂ) (ψ : Spinor) (a : Fin 4) :
    matrixOp M ψ a = ∑ b, M a b • ψ b := by
  change (LinearMap.pi fun a => ∑ b, M a b • LinearMap.proj (R := ℂ) (φ := fun _ : Fin 4 => Smooth) b) ψ a = _
  simp

theorem commute_matrixOp_each (M : Matrix (Fin 4) (Fin 4) ℂ) (T : Module.End ℂ Smooth) :
    Commute (matrixOp M) (each T) := by
  refine LinearMap.ext fun ψ => funext fun a => ?_
  change matrixOp M (each T ψ) a = T (matrixOp M ψ a)
  rw [matrixOp_apply, matrixOp_apply, map_sum]
  exact Finset.sum_congr rfl fun b _ => (map_smul T _ _).symm

theorem each_mul (S T : Module.End ℂ Smooth) : each (S * T) = each S * each T := rfl

theorem each_sub (S T : Module.End ℂ Smooth) : each (S - T) = each S - each T := rfl

theorem each_smul (z : ℂ) (T : Module.End ℂ Smooth) : each (z • T) = z • each T := rfl

theorem staticPart (α : Fin 3 → Matrix (Fin 4) (Fin 4) ℂ) (β : Matrix (Fin 4) (Fin 4) ℂ) :
    StaticFields (fun k => matrixOp (α k)) (matrixOp β) (fun k => each (mom P c k)) 0
      (fun k => each (magneticOp P k)) 0 (c : ℂ) := by
  have comm : ∀ (j k l : Fin 3), (∀ x, magnetic P l x = pd (ex j) (P.A k) x - pd (ex k) (P.A j) x) →
      each (mom P c j) * each (mom P c k) - each (mom P c k) * each (mom P c j)
        = (-I / (c : ℂ)) • each (magneticOp P l) := by
    intro j k l h
    rw [← each_mul, ← each_mul, ← each_sub, ← each_smul]
    congr 1
    refine LinearMap.ext fun f => Subtype.ext (funext fun x => ?_)
    change (mom P c j (mom P c k f) : ST → ℂ) x - (mom P c k (mom P c j f) : ST → ℂ) x
      = -I / (c : ℂ) * ((magnetic P l x : ℂ) * (f : ST → ℂ) x)
    rw [mom_commutator, h, mul_assoc]
  exact
    { alpha_pi := fun j k => commute_matrixOp_each _ _
      beta_pi := fun k => commute_matrixOp_each _ _
      alpha_V := fun k => Commute.zero_right _
      beta_V := Commute.zero_right _
      pi01 := comm 0 1 2 (fun _ => rfl)
      pi12 := comm 1 2 0 (fun _ => rfl)
      pi20 := comm 2 0 1 (fun _ => rfl)
      pi_V := fun k => by simp }

/-- **Squared Dirac equation, time dependent.** For smooth potentials and a smooth spinor with
`(i ∂_t + φ) ψ = (c α·π + c² β) ψ` everywhere:
`(π² + Σ·B/c - (i/c) α·E) ψ = ((i ∂_t + φ)²/c² - c²) ψ`. -/
theorem squared_dirac_time (α : Fin 3 → Matrix (Fin 4) (Fin 4) ℂ) (β : Matrix (Fin 4) (Fin 4) ℂ)
    (S : Fin 3 → Matrix (Fin 4) (Fin 4) ℂ) (C1_matrices : DiracMatrices α β S) (A3_c : c ≠ 0) (ψ : Spinor)
    (C1_dirac : each (energyOp P) ψ
      = kinetic (fun k => matrixOp (α k)) (matrixOp β) (fun k => each (mom P c k)) (c : ℂ) ψ) :
    ((∑ k, each (mom P c k) * each (mom P c k)) + (c : ℂ)⁻¹ • (∑ k, matrixOp (S k) * each (magneticOp P k))
        - (I / (c : ℂ)) • ∑ k, matrixOp (α k) * each (electricOp P c k)) ψ
      = ((c : ℂ) ^ 2)⁻¹ • each (energyOp P) (each (energyOp P) ψ) - (c : ℂ) ^ 2 • ψ := by
  have comm : ∀ k, each (energyOp P) * each (mom P c k) - each (mom P c k) * each (energyOp P)
      = (-I) • each (electricOp P c k) := by
    intro k
    rw [← each_mul, ← each_mul, ← each_sub, ← each_smul]
    congr 1
    refine LinearMap.ext fun f => Subtype.ext (funext fun x => ?_)
    change (energyOp P (mom P c k f) : ST → ℂ) x - (mom P c k (energyOp P f) : ST → ℂ) x
      = -I * ((electric P c k x : ℂ) * (f : ST → ℂ) x)
    rw [energy_mom_commutator, mul_assoc]
  have hm := AimProofs.Squared.DiracMatrices.map (R' := Module.End ℂ Spinor) matrixOp C1_matrices
  exact squared_equation_time (W := Spinor) (α := fun k => matrixOp (α k)) (β := matrixOp β)
    (S := fun k => matrixOp (S k)) (π := fun k => each (mom P c k)) (Q := each (energyOp P))
    (B := fun k => each (magneticOp P k)) (E := fun k => each (electricOp P c k)) (c := (c : ℂ))
    (ofReal_ne_zero.2 A3_c) hm (staticPart P c α β) (fun k => commute_matrixOp_each (α k) (energyOp P))
    (commute_matrixOp_each β (energyOp P)) comm ψ C1_dirac

/-- The values of a smooth spinor, as a field. -/
def field (ψ : Spinor) : ST → Fin 4 → ℂ := fun p a => (ψ a : ST → ℂ) p

theorem fderiv_field (ψ : Spinor) (p v : ST) (a : Fin 4) :
    fderiv ℝ (field ψ) p v a = (deriv v (ψ a) : ST → ℂ) p := by
  have h : HasFDerivAt (field ψ) (ContinuousLinearMap.pi fun a => fderiv ℝ (ψ a : ST → ℂ) p) p :=
    hasFDerivAt_pi.2 fun a => (smooth_diff (ψ a) p).hasFDerivAt
  rw [h.fderiv]
  rfl

/-- The hypothesis of `squared_dirac_time` is the Dirac equation `Open.DiracAt` at every point of spacetime. -/
theorem dirac_iff (α : Fin 3 → Matrix (Fin 4) (Fin 4) ℂ) (β : Matrix (Fin 4) (Fin 4) ℂ) (A3_c : c ≠ 0)
    (ψ : Spinor) :
    each (energyOp P) ψ = kinetic (fun k => matrixOp (α k)) (matrixOp β) (fun k => each (mom P c k)) (c : ℂ) ψ
      ↔ ∀ p, Open.DiracAt (n := 2) c α β P.A P.φ (field ψ) p := by
  have hc : (c : ℂ) ≠ 0 := ofReal_ne_zero.2 A3_c
  have val : ∀ (a : Fin 4) (p : ST),
      ((kinetic (fun k => matrixOp (α k)) (matrixOp β) (fun k => each (mom P c k)) (c : ℂ) ψ) a : ST → ℂ) p
        = (∑ k, α k *ᵥ ((-(I * c)) • Open.dx (n := 2) k (field ψ) p + (P.A k p : ℂ) • field ψ p)) a
          + (((c : ℂ) ^ 2) • (β *ᵥ field ψ p)) a := by
    intro a p
    have m : ∀ (M : Matrix (Fin 4) (Fin 4) ℂ) (χ : Spinor), ((matrixOp M χ) a : ST → ℂ) p
        = ∑ b, M a b * (χ b : ST → ℂ) p := by
      intro M χ
      rw [matrixOp_apply]
      simp only [AddSubmonoidClass.coe_finsetSum, Finset.sum_apply, SetLike.val_smul, Pi.smul_apply, smul_eq_mul]
    unfold kinetic
    simp only [LinearMap.add_apply, LinearMap.smul_apply, LinearMap.coe_sum, Finset.sum_apply, Module.End.mul_apply,
      Pi.add_apply, Pi.smul_apply, Submodule.coe_add, SetLike.val_smul, AddSubmonoidClass.coe_finsetSum, smul_eq_mul, m]
    rw [Finset.mul_sum]
    congr 1
    refine Finset.sum_congr rfl fun k _ => ?_
    unfold mulVec dotProduct
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun b _ => ?_
    have d : Open.dx (n := 2) k (field ψ) p b = (deriv (ex k) (ψ b) : ST → ℂ) p := fderiv_field ψ p (ex k) b
    change (c : ℂ) * (α k a b * (mom P c k (ψ b) : ST → ℂ) p)
      = α k a b * (-(I * c) * Open.dx (n := 2) k (field ψ) p b + (P.A k p : ℂ) * (ψ b : ST → ℂ) p)
    rw [d, mom_apply]
    unfold aOverC
    field_simp
  have lhs : ∀ (a : Fin 4) (p : ST), ((each (energyOp P) ψ) a : ST → ℂ) p
      = (I • Open.dt (n := 2) (field ψ) p) a + (P.φ p : ℂ) * field ψ p a := by
    intro a p
    have d : Open.dt (n := 2) (field ψ) p a = (deriv et (ψ a) : ST → ℂ) p := fderiv_field ψ p et a
    rw [Pi.smul_apply, d]
    rfl
  have point : ∀ (a : Fin 4) (p : ST),
      (((each (energyOp P) ψ) a : ST → ℂ) p
        = ((kinetic (fun k => matrixOp (α k)) (matrixOp β) (fun k => each (mom P c k)) (c : ℂ) ψ) a : ST → ℂ) p)
      ↔ (I • Open.dt (n := 2) (field ψ) p) a
          = ((∑ k, α k *ᵥ ((-(I * c)) • Open.dx (n := 2) k (field ψ) p + (P.A k p : ℂ) • field ψ p))
              + ((c : ℂ) ^ 2) • (β *ᵥ field ψ p) - (P.φ p : ℂ) • field ψ p) a := by
    intro a p
    rw [lhs, val, Pi.sub_apply, Pi.add_apply, Pi.smul_apply (P.φ p : ℂ), smul_eq_mul, eq_sub_iff_add_eq]
  constructor
  · intro h p
    funext a
    exact (point a p).1 (by rw [h])
  · intro h
    funext a
    exact Subtype.ext (funext fun p => (point a p).2 (congrFun (h p) a))

end AimProofs.SquaredTime
