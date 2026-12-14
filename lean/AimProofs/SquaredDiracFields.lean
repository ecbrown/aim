/- Copyright (C) 2026 Eric Brown -/
/-
The squared Dirac equation for actual fields: electron (charge -1), static smooth potentials, atomic units.

`π_k = -i ∂_k + A_k / c`, `H = c α·π + c² β - φ`, `E = -∇φ`, `B = ∇ × A`.
Smooth means infinitely differentiable, which excludes point nuclei. The two commutators that fix the signs are
proved here from the derivative; nothing about them is assumed.
-/
import Mathlib.Analysis.Calculus.FDeriv.Symmetric
import Mathlib.Analysis.Calculus.ContDiff.Operations
import Mathlib.Analysis.Complex.RealDeriv
import Mathlib.LinearAlgebra.Matrix.Notation
import AimProofs.SquaredDirac

open Complex Matrix
open scoped ContDiff

namespace AimProofs.Squared

/-- Points of space. -/
abbrev Space := Fin 3 → ℝ

/-- Infinitely differentiable complex functions on space. -/
def Smooth : Submodule ℂ (Space → ℂ) where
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

theorem mem_smooth {f : Space → ℂ} : f ∈ Smooth ↔ ContDiff ℝ ∞ f := by
  change f ∈ {g : Space → ℂ | ContDiff ℝ ∞ g} ↔ _
  rw [Set.mem_ofPred_eq]

theorem smooth_cd (f : Smooth) : ContDiff ℝ ∞ (f : Space → ℂ) := mem_smooth.1 f.2

theorem smooth_diff (f : Smooth) : Differentiable ℝ (f : Space → ℂ) :=
  (smooth_cd f).differentiable (by simp)

theorem contDiff_partial (f : Smooth) (k : Fin 3) :
    ContDiff ℝ ∞ (fun x => fderiv ℝ (f : Space → ℂ) x (Pi.single k 1)) :=
  ((smooth_cd f).fderiv_right (m := ∞) (by simp)).clm_apply contDiff_const

/-- The partial derivative `∂_k`. -/
noncomputable def deriv (k : Fin 3) : Module.End ℂ Smooth where
  toFun f := ⟨fun x => fderiv ℝ (f : Space → ℂ) x (Pi.single k 1), mem_smooth.2 (contDiff_partial f k)⟩
  map_add' f g := by
    ext x
    change fderiv ℝ ((f : Space → ℂ) + (g : Space → ℂ)) x _ = _
    rw [fderiv_add (smooth_diff f x) (smooth_diff g x)]
    rfl
  map_smul' c f := by
    ext x
    change fderiv ℝ (c • (f : Space → ℂ)) x _ = _
    rw [fderiv_const_smul (smooth_diff f x)]
    rfl

/-- Multiplication by a smooth function. -/
def mulBy (g : Space → ℂ) (hg : ContDiff ℝ ∞ g) : Module.End ℂ Smooth where
  toFun f := ⟨fun x => g x * (f : Space → ℂ) x, mem_smooth.2 (hg.mul (smooth_cd f))⟩
  map_add' f h := by
    ext x
    change g x * ((f : Space → ℂ) x + (h : Space → ℂ) x) = _
    rw [mul_add]
    rfl
  map_smul' c f := by
    ext x
    change g x * (c * (f : Space → ℂ) x) = c * (g x * (f : Space → ℂ) x)
    ring

theorem contDiff_ofReal {g : Space → ℝ} (hg : ContDiff ℝ ∞ g) : ContDiff ℝ ∞ (fun x => (g x : ℂ)) :=
  ofRealCLM.contDiff.comp hg

/-- Static potentials: a smooth vector potential and a smooth scalar potential. -/
structure Potentials where
  A : Fin 3 → Space → ℝ
  φ : Space → ℝ
  hA : ∀ k, ContDiff ℝ ∞ (A k)
  hφ : ContDiff ℝ ∞ φ

/-- Partial derivative of a real function. -/
noncomputable def pd (k : Fin 3) (g : Space → ℝ) : Space → ℝ :=
  fun x => fderiv ℝ g x (Pi.single k 1)

theorem contDiff_pd {g : Space → ℝ} (hg : ContDiff ℝ ∞ g) (k : Fin 3) : ContDiff ℝ ∞ (pd k g) :=
  (hg.fderiv_right (m := ∞) (by simp)).clm_apply contDiff_const

variable (P : Potentials) (c : ℝ)

/-- `A_k / c` as a complex function. -/
noncomputable def aOverC (k : Fin 3) : Space → ℂ := fun x => (P.A k x : ℂ) / (c : ℂ)

theorem contDiff_aOverC (k : Fin 3) : ContDiff ℝ ∞ (aOverC P c k) :=
  (contDiff_ofReal (P.hA k)).div_const _

/-- The kinetic momentum of an electron, `π_k = -i ∂_k + A_k / c`. -/
noncomputable def mom (k : Fin 3) : Module.End ℂ Smooth :=
  (-I) • deriv k + mulBy (aOverC P c k) (contDiff_aOverC P c k)

/-- The potential energy of an electron, `V = -φ`. -/
noncomputable def potential : Module.End ℂ Smooth :=
  mulBy (fun x => ((-P.φ x : ℝ) : ℂ)) (contDiff_ofReal P.hφ.neg)

/-- The electric field `E = -∇φ`. -/
noncomputable def electric (k : Fin 3) : Space → ℝ := fun x => -pd k P.φ x

/-- The magnetic field `B = ∇ × A`. -/
noncomputable def magnetic : Fin 3 → Space → ℝ :=
  ![fun x => pd 1 (P.A 2) x - pd 2 (P.A 1) x,
    fun x => pd 2 (P.A 0) x - pd 0 (P.A 2) x,
    fun x => pd 0 (P.A 1) x - pd 1 (P.A 0) x]

theorem contDiff_electric (k : Fin 3) : ContDiff ℝ ∞ (electric P k) := (contDiff_pd P.hφ k).neg

theorem contDiff_magnetic (k : Fin 3) : ContDiff ℝ ∞ (magnetic P k) := by
  fin_cases k <;> exact (contDiff_pd (P.hA _) _).sub (contDiff_pd (P.hA _) _)

noncomputable def electricOp (k : Fin 3) : Module.End ℂ Smooth :=
  mulBy (fun x => (electric P k x : ℂ)) (contDiff_ofReal (contDiff_electric P k))

noncomputable def magneticOp (k : Fin 3) : Module.End ℂ Smooth :=
  mulBy (fun x => (magnetic P k x : ℂ)) (contDiff_ofReal (contDiff_magnetic P k))

/-- Second partial derivatives commute. -/
theorem deriv_comm (f : Smooth) (j k : Fin 3) : deriv j (deriv k f) = deriv k (deriv j f) := by
  ext x
  have hd : DifferentiableAt ℝ (fderiv ℝ (f : Space → ℂ)) x :=
    ((smooth_cd f).fderiv_right (m := ∞) (by simp)).differentiable (by simp) x
  have e : ∀ a b : Fin 3, (deriv a (deriv b f) : Space → ℂ) x
      = fderiv ℝ (fderiv ℝ (f : Space → ℂ)) x (Pi.single a 1) (Pi.single b 1) := by
    intro a b
    change fderiv ℝ (fun y => fderiv ℝ (f : Space → ℂ) y (Pi.single b 1)) x (Pi.single a 1) = _
    rw [fderiv_clm_apply hd (differentiableAt_const _)]
    simp
  rw [e, e]
  have hs : IsSymmSndFDerivAt ℝ (f : Space → ℂ) x :=
    (smooth_cd f).contDiffAt.isSymmSndFDerivAt (by simp)
  exact hs.eq _ _

/-- Product rule for `∂_k` and a multiplication operator. -/
theorem deriv_mulBy {g : Space → ℂ} (hg : ContDiff ℝ ∞ g) (f : Smooth) (k : Fin 3) (x : Space) :
    (deriv k (mulBy g hg f) : Space → ℂ) x
      = fderiv ℝ g x (Pi.single k 1) * (f : Space → ℂ) x + g x * (deriv k f : Space → ℂ) x := by
  change fderiv ℝ (fun y => g y * (f : Space → ℂ) y) x (Pi.single k 1) = _
  rw [fderiv_fun_mul (hg.differentiable (by simp) x) (smooth_diff f x)]
  change g x * fderiv ℝ (f : Space → ℂ) x (Pi.single k 1) + (f : Space → ℂ) x * fderiv ℝ g x (Pi.single k 1) = _
  change _ = fderiv ℝ g x (Pi.single k 1) * (f : Space → ℂ) x + g x * fderiv ℝ (f : Space → ℂ) x (Pi.single k 1)
  ring

theorem fderiv_ofReal_apply {g : Space → ℝ} (hg : ContDiff ℝ ∞ g) (x v : Space) :
    fderiv ℝ (fun y => (g y : ℂ)) x v = (fderiv ℝ g x v : ℂ) := by
  have h : HasFDerivAt (fun y => (g y : ℂ)) (ofRealCLM.comp (fderiv ℝ g x)) x :=
    ofRealCLM.hasFDerivAt.comp x (hg.differentiable (by simp) x).hasFDerivAt
  rw [h.fderiv]
  rfl

theorem fderiv_aOverC (k : Fin 3) (x v : Space) :
    fderiv ℝ (aOverC P c k) x v = (fderiv ℝ (P.A k) x v : ℂ) / (c : ℂ) := by
  have h : HasFDerivAt (aOverC P c k)
      ((c : ℂ)⁻¹ • ofRealCLM.comp (fderiv ℝ (P.A k) x)) x := by
    have := (ofRealCLM.hasFDerivAt.comp x ((P.hA k).differentiable (by simp) x).hasFDerivAt).mul_const (c : ℂ)⁻¹
    exact this
  rw [h.fderiv]
  change (c : ℂ)⁻¹ * (fderiv ℝ (P.A k) x v : ℂ) = _
  rw [div_eq_inv_mul]

theorem mom_apply (k : Fin 3) (f : Smooth) (x : Space) :
    (mom P c k f : Space → ℂ) x = -I * (deriv k f : Space → ℂ) x + aOverC P c k x * (f : Space → ℂ) x := rfl

theorem mom_mom (j k : Fin 3) (f : Smooth) (x : Space) :
    (mom P c j (mom P c k f) : Space → ℂ) x
      = -(deriv j (deriv k f) : Space → ℂ) x
        - I * ((pd j (P.A k) x : ℂ) / c * (f : Space → ℂ) x + aOverC P c k x * (deriv j f : Space → ℂ) x)
        - I * aOverC P c j x * (deriv k f : Space → ℂ) x
        + aOverC P c j x * aOverC P c k x * (f : Space → ℂ) x := by
  have h : deriv j (mom P c k f)
      = (-I) • deriv j (deriv k f) + deriv j (mulBy (aOverC P c k) (contDiff_aOverC P c k) f) := by
    unfold mom
    rw [LinearMap.add_apply, LinearMap.smul_apply, map_add, map_smul]
  rw [mom_apply, h]
  change -I * (-I * (deriv j (deriv k f) : Space → ℂ) x
      + (deriv j (mulBy (aOverC P c k) (contDiff_aOverC P c k) f) : Space → ℂ) x)
    + aOverC P c j x * (mom P c k f : Space → ℂ) x = _
  rw [deriv_mulBy, fderiv_aOverC, mom_apply]
  unfold pd
  linear_combination ((deriv j (deriv k f) : Space → ℂ) x) * I_mul_I

/-- `[π_j, π_k] f = -(i/c) (∂_j A_k - ∂_k A_j) f`. -/
theorem mom_commutator (j k : Fin 3) (f : Smooth) (x : Space) :
    (mom P c j (mom P c k f) : Space → ℂ) x - (mom P c k (mom P c j f) : Space → ℂ) x
      = -I / c * ((pd j (P.A k) x - pd k (P.A j) x : ℝ) : ℂ) * (f : Space → ℂ) x := by
  rw [mom_mom, mom_mom, deriv_comm f j k, ofReal_sub]
  ring

/-- `[π_k, V] f = -i E_k f`. -/
theorem mom_potential_commutator (k : Fin 3) (f : Smooth) (x : Space) :
    (mom P c k (potential P f) : Space → ℂ) x - (potential P (mom P c k f) : Space → ℂ) x
      = -I * (electric P k x : ℂ) * (f : Space → ℂ) x := by
  rw [mom_apply]
  change -I * (deriv k (potential P f) : Space → ℂ) x + aOverC P c k x * (((-P.φ x : ℝ) : ℂ) * (f : Space → ℂ) x)
    - ((-P.φ x : ℝ) : ℂ) * (mom P c k f : Space → ℂ) x = _
  unfold potential
  have d : fderiv ℝ (fun y => ((-P.φ y : ℝ) : ℂ)) x (Pi.single k 1) = (electric P k x : ℂ) := by
    rw [fderiv_ofReal_apply (g := fun y => -P.φ y) P.hφ.neg, fderiv_fun_neg]
    rfl
  rw [deriv_mulBy, d, mom_apply]
  ring

/-! Four-component spinors. -/

/-- Smooth four-component spinors. -/
abbrev Spinor := Fin 4 → Smooth

/-- An operator on functions, applied to every component. -/
def each (T : Module.End ℂ Smooth) : Module.End ℂ Spinor :=
  LinearMap.pi fun a => T ∘ₗ LinearMap.proj a

/-- A constant matrix acting on the spinor index. -/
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

/-- The matrix relations survive any algebra homomorphism. -/
theorem DiracMatrices.map {R R' : Type*} [Ring R] [Algebra ℂ R] [Ring R'] [Algebra ℂ R'] (g : R →ₐ[ℂ] R')
    {α : Fin 3 → R} {β : R} {S : Fin 3 → R} (h : DiracMatrices α β S) :
    DiracMatrices (fun k => g (α k)) (g β) (fun k => g (S k)) where
  sq k := by rw [← map_mul, h.sq, map_one]
  m01 := by rw [← map_mul, h.m01, map_smul]
  m10 := by rw [← map_mul, h.m10, map_neg, map_smul]
  m12 := by rw [← map_mul, h.m12, map_smul]
  m21 := by rw [← map_mul, h.m21, map_neg, map_smul]
  m20 := by rw [← map_mul, h.m20, map_smul]
  m02 := by rw [← map_mul, h.m02, map_neg, map_smul]
  beta_sq := by rw [← map_mul, h.beta_sq, map_one]
  anti k := by rw [← map_mul, ← map_mul, ← map_add, h.anti, map_zero]

/-- The operators built from smooth potentials satisfy all the commutation hypotheses of the algebraic core. -/
theorem staticFields (α : Fin 3 → Matrix (Fin 4) (Fin 4) ℂ) (β : Matrix (Fin 4) (Fin 4) ℂ) :
    StaticFields (fun k => matrixOp (α k)) (matrixOp β) (fun k => each (mom P c k)) (each (potential P))
      (fun k => each (magneticOp P k)) (fun k => each (electricOp P k)) (c : ℂ) := by
  have comm : ∀ (j k l : Fin 3), (∀ x, magnetic P l x = pd j (P.A k) x - pd k (P.A j) x) →
      each (mom P c j) * each (mom P c k) - each (mom P c k) * each (mom P c j)
        = (-I / (c : ℂ)) • each (magneticOp P l) := by
    intro j k l h
    rw [← each_mul, ← each_mul, ← each_sub, ← each_smul]
    congr 1
    refine LinearMap.ext fun f => Subtype.ext (funext fun x => ?_)
    change (mom P c j (mom P c k f) : Space → ℂ) x - (mom P c k (mom P c j f) : Space → ℂ) x
      = -I / (c : ℂ) * ((magnetic P l x : ℂ) * (f : Space → ℂ) x)
    rw [mom_commutator, h, mul_assoc]
  exact
    { alpha_pi := fun j k => commute_matrixOp_each _ _
      beta_pi := fun k => commute_matrixOp_each _ _
      alpha_V := fun k => commute_matrixOp_each _ _
      beta_V := commute_matrixOp_each _ _
      pi01 := comm 0 1 2 (fun _ => rfl)
      pi12 := comm 1 2 0 (fun _ => rfl)
      pi20 := comm 2 0 1 (fun _ => rfl)
      pi_V := fun k => by
        rw [← each_mul, ← each_mul, ← each_sub, ← each_smul]
        congr 1
        refine LinearMap.ext fun f => Subtype.ext (funext fun x => ?_)
        change (mom P c k (potential P f) : Space → ℂ) x - (potential P (mom P c k f) : Space → ℂ) x
          = -I * ((electric P k x : ℂ) * (f : Space → ℂ) x)
        rw [mom_potential_commutator, mul_assoc] }

/-- The Dirac Hamiltonian of an electron, `c α·π + c² β - φ`. -/
noncomputable def hamiltonian (α : Fin 3 → Matrix (Fin 4) (Fin 4) ℂ) (β : Matrix (Fin 4) (Fin 4) ℂ) :
    Module.End ℂ Spinor :=
  kinetic (fun k => matrixOp (α k)) (matrixOp β) (fun k => each (mom P c k)) (c : ℂ) + each (potential P)

/-- **Squared Dirac equation.** For smooth static potentials and a smooth spinor with `H ψ = ε ψ`:
`(π² + Σ·B/c - (i/c) α·E) ψ = ((ε + φ)²/c² - c²) ψ`, with the right side written through `V = -φ`. -/
theorem squared_dirac_equation (α : Fin 3 → Matrix (Fin 4) (Fin 4) ℂ) (β : Matrix (Fin 4) (Fin 4) ℂ)
    (S : Fin 3 → Matrix (Fin 4) (Fin 4) ℂ) (hD : DiracMatrices α β S) (hc : c ≠ 0) (ε : ℂ) (ψ : Spinor)
    (hψ : hamiltonian P c α β ψ = ε • ψ) :
    ((∑ k, each (mom P c k) * each (mom P c k)) + (c : ℂ)⁻¹ • (∑ k, matrixOp (S k) * each (magneticOp P k))
        - (I / (c : ℂ)) • ∑ k, matrixOp (α k) * each (electricOp P k)) ψ
      = ((c : ℂ) ^ 2)⁻¹ • (ε • (ε • ψ - each (potential P) ψ) - each (potential P) (ε • ψ - each (potential P) ψ))
        - (c : ℂ) ^ 2 • ψ := by
  have hm := DiracMatrices.map (R' := Module.End ℂ Spinor) matrixOp hD
  have hf := staticFields P c α β
  have hc' : (c : ℂ) ≠ 0 := ofReal_ne_zero.2 hc
  unfold hamiltonian at hψ
  exact squared_equation (W := Spinor) hc' hm hf ψ hψ

/-- The right side, evaluated: it is multiplication by `(ε + φ(x))²/c²`. -/
theorem potential_side (ε : ℂ) (ψ : Spinor) (a : Fin 4) (x : Space) :
    ((ε • (ε • ψ - each (potential P) ψ) - each (potential P) (ε • ψ - each (potential P) ψ)) a : Space → ℂ) x
      = (ε + (P.φ x : ℂ)) ^ 2 * (ψ a : Space → ℂ) x := by
  change ε * (ε * (ψ a : Space → ℂ) x - ((-P.φ x : ℝ) : ℂ) * (ψ a : Space → ℂ) x)
    - ((-P.φ x : ℝ) : ℂ) * (ε * (ψ a : Space → ℂ) x - ((-P.φ x : ℝ) : ℂ) * (ψ a : Space → ℂ) x) = _
  rw [ofReal_neg]
  ring

/-- The squared Dirac equation at each point and spinor component: for `H ψ = ε ψ` with
`H = c α·π + c² β - φ`, `((π² + Σ·B/c - (i/c) α·E) ψ)_a (x) = ((ε + φ(x))² / c² - c²) ψ_a (x)`. -/
theorem squared_dirac_pointwise (α : Fin 3 → Matrix (Fin 4) (Fin 4) ℂ) (β : Matrix (Fin 4) (Fin 4) ℂ)
    (S : Fin 3 → Matrix (Fin 4) (Fin 4) ℂ) (hD : DiracMatrices α β S) (hc : c ≠ 0) (ε : ℂ) (ψ : Spinor)
    (hψ : hamiltonian P c α β ψ = ε • ψ) (a : Fin 4) (x : Space) :
    ((((∑ k, each (mom P c k) * each (mom P c k)) + (c : ℂ)⁻¹ • (∑ k, matrixOp (S k) * each (magneticOp P k))
        - (I / (c : ℂ)) • ∑ k, matrixOp (α k) * each (electricOp P k)) ψ) a : Space → ℂ) x
      = ((ε + (P.φ x : ℂ)) ^ 2 / (c : ℂ) ^ 2 - (c : ℂ) ^ 2) * (ψ a : Space → ℂ) x := by
  rw [squared_dirac_equation P c α β S hD hc ε ψ hψ]
  set Y := ε • (ε • ψ - each (potential P) ψ) - each (potential P) (ε • ψ - each (potential P) ψ) with hY
  change ((c : ℂ) ^ 2)⁻¹ * (Y a : Space → ℂ) x - (c : ℂ) ^ 2 * (ψ a : Space → ℂ) x = _
  rw [hY, potential_side]
  ring

/-! The standard representation satisfies the matrix relations. -/

def stdAlpha : Fin 3 → Matrix (Fin 4) (Fin 4) ℂ :=
  ![!![0, 0, 0, 1; 0, 0, 1, 0; 0, 1, 0, 0; 1, 0, 0, 0],
    !![0, 0, 0, -I; 0, 0, I, 0; 0, -I, 0, 0; I, 0, 0, 0],
    !![0, 0, 1, 0; 0, 0, 0, -1; 1, 0, 0, 0; 0, -1, 0, 0]]

def stdBeta : Matrix (Fin 4) (Fin 4) ℂ :=
  !![1, 0, 0, 0; 0, 1, 0, 0; 0, 0, -1, 0; 0, 0, 0, -1]

def stdSigma : Fin 3 → Matrix (Fin 4) (Fin 4) ℂ :=
  ![!![0, 1, 0, 0; 1, 0, 0, 0; 0, 0, 0, 1; 0, 0, 1, 0],
    !![0, -I, 0, 0; I, 0, 0, 0; 0, 0, 0, -I; 0, 0, I, 0],
    !![1, 0, 0, 0; 0, -1, 0, 0; 0, 0, 1, 0; 0, 0, 0, -1]]

theorem stdDiracMatrices : DiracMatrices stdAlpha stdBeta stdSigma := by
  constructor
  case sq =>
    intro k
    ext i j
    fin_cases k <;> fin_cases i <;> fin_cases j <;> simp [stdAlpha, Matrix.mul_apply, Fin.sum_univ_four]
  case anti =>
    intro k
    ext i j
    fin_cases k <;> fin_cases i <;> fin_cases j <;> simp [stdAlpha, stdBeta, Matrix.mul_apply, Fin.sum_univ_four]
  all_goals
    ext i j
    fin_cases i <;> fin_cases j <;> simp [stdAlpha, stdBeta, stdSigma, Matrix.mul_apply, Fin.sum_univ_four]

end AimProofs.Squared
