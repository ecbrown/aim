/-
Copyright (C) 2026 Eric C. Brown
SPDX-License-Identifier: MIT

The first-order Dirac action does not select atoms.

The claim examined: the regions on which the surface term of the first variation vanishes, for every real local rescaling of the
spinor, are the regions bounded by zero-flux surfaces of the density `ψ†ψ`. It is false.

* `linearised_eq`: the first variation of the symmetrised first-order density is the two field equations contracted with the
  variation, plus the divergence of `boundaryCurrent`. So `boundaryCurrent` is the surface term, and not a definition of convenience.
* `dirac_every_region_closed`: for the rescaling `δψ = ε ψ`, `ε` real, that divergence integrates to zero over every set, of any
  shape. `dirac_every_box_closed` is the same with the flux through the faces of a box.
* `dirac_claim_false`: where the density has a nonzero spatial slope at one point, some box is closed and is not bounded by zero flux.
* `dirac_all_variations_force_zero`: if every once continuously differentiable variation is admitted, a closed box has `ψ = 0` on
  each face whose matrix `γ^0 γ^k` is invertible. The first class accepts too many regions, the second too few.

Consequence for AIM: the zero-flux condition on `J^0 = ψ†ψ` is a postulate about the density (CONVENTIONS.md, Section 6.6), and is not
derived from the first-order Dirac action.

Not shown: that no other class of variations and no other action selects zero-flux regions. Some do, and choosing one is the postulate.
Point nuclei and the Maxwell part of the action are not treated. No condition is put on the matrices, so the statements are not
special to relativity: the first-order (Levy-Leblond) form of the Schrodinger equation is covered too.
-/
import Mathlib.Analysis.Calculus.ContDiff.Operations
import Mathlib.Analysis.Calculus.ContDiff.RCLike
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Distribution.AEEqOfIntegralContDiff
import Mathlib.LinearAlgebra.Matrix.ConjTranspose
import Mathlib.LinearAlgebra.Matrix.DotProduct
import Mathlib.MeasureTheory.Integral.DivergenceTheorem
import Mathlib.Topology.Instances.Matrix

open MeasureTheory Set Matrix Complex Filter ComplexConjugate
open scoped Topology ContDiff ComplexOrder

namespace AimProofs.DiracAction

/-! ### The density at a point -/

section

variable {d s : Type*} [Fintype d] [Fintype s]

/-- Left side of the Dirac equation, (i γ^μ (∂_μ + i q A_μ) - m) ψ. -/
def diracOp (γ : d → Matrix s s ℂ) (A : d → ℝ) (q m : ℝ) (ψ : s → ℂ) (dψ : d → s → ℂ) : s → ℂ :=
  (∑ μ, γ μ *ᵥ (I • dψ μ - ((q * A μ : ℝ) : ℂ) • ψ)) - (m : ℂ) • ψ

/-- Left side of the adjoint equation for the row spinor `φ`, -i ∂_μ φ γ^μ - q A_μ φ γ^μ - m φ. -/
def adjointOp (γ : d → Matrix s s ℂ) (A : d → ℝ) (q m : ℝ) (φ : s → ℂ) (dφ : d → s → ℂ) : s → ℂ :=
  (∑ μ, (-I • dφ μ - ((q * A μ : ℝ) : ℂ) • φ) ᵥ* γ μ) - (m : ℂ) • φ

/-- The symmetrised first-order Dirac Lagrangian density at a point. -/
noncomputable def diracLagrangian (γ : d → Matrix s s ℂ) (A : d → ℝ) (q m : ℝ)
    (ψ : s → ℂ) (dψ : d → s → ℂ) (φ : s → ℂ) (dφ : d → s → ℂ) : ℂ :=
  (I / 2) * ∑ μ, (φ ⬝ᵥ (γ μ *ᵥ dψ μ) - dφ μ ⬝ᵥ (γ μ *ᵥ ψ))
    - ∑ μ, ((q * A μ : ℝ) : ℂ) * (φ ⬝ᵥ (γ μ *ᵥ ψ))
    - (m : ℂ) * (φ ⬝ᵥ ψ)

/-- The Dirac adjoint of a spinor, ψ† γ⁰, as a row. -/
def diracBar (γ0 : Matrix s s ℂ) (ψ : s → ℂ) : s → ℂ :=
  star ψ ᵥ* γ0

end

/-! ### The density of a field, its first variation and the surface term -/

section

variable {d s : Type*} [Fintype d] [Fintype s] [DecidableEq d]

variable (γ0 : Matrix s s ℂ) (γ : d → Matrix s s ℂ) (A : d → (d → ℝ) → ℝ) (q m : ℝ)

/-- The partial derivative of a spinor field. -/
noncomputable def spinorPartial (ψ : (d → ℝ) → s → ℂ) (x : d → ℝ) (μ : d) : s → ℂ :=
  fderiv ℝ ψ x (Pi.single μ 1)

/-- The linearised kinetic and potential terms with the row spinor taken from `a` and the column spinor from `b`. -/
noncomputable def crossL (a b : (d → ℝ) → s → ℂ) (x : d → ℝ) : ℂ :=
  diracLagrangian γ (fun ν => A ν x) q m (b x) (spinorPartial b x) (diracBar γ0 (a x))
    (fun ν => diracBar γ0 (spinorPartial a x ν))

/-- The symmetrised first-order Lagrangian density of a spinor field. -/
noncomputable def lag (ψ : (d → ℝ) → s → ℂ) : (d → ℝ) → ℂ := crossL γ0 γ A q m ψ ψ

/-- The linearised Lagrangian. -/
noncomputable def linearised (ψ η : (d → ℝ) → s → ℂ) : (d → ℝ) → ℂ :=
  fun x => crossL γ0 γ A q m ψ η x + crossL γ0 γ A q m η ψ x

/-- The varied field `ψ + ε η`. -/
def varied (ψ η : (d → ℝ) → s → ℂ) (ε : ℝ) : (d → ℝ) → s → ℂ := fun x => ψ x + (ε : ℂ) • η x

/-- The boundary current `(i/2)(ψ̄γ^μη - η̄γ^μψ)`. -/
noncomputable def boundaryCurrent (ψ η : (d → ℝ) → s → ℂ) (μ : d) (x : d → ℝ) : ℂ :=
  (I / 2) * (diracBar γ0 (ψ x) ⬝ᵥ (γ μ *ᵥ η x) - diracBar γ0 (η x) ⬝ᵥ (γ μ *ᵥ ψ x))

theorem spinorPartial_varied (ψ η : (d → ℝ) → s → ℂ) (ε : ℝ) (x : d → ℝ) (hψ : DifferentiableAt ℝ ψ x)
    (hη : DifferentiableAt ℝ η x) :
    spinorPartial (varied ψ η ε) x = fun μ => spinorPartial ψ x μ + (ε : ℂ) • spinorPartial η x μ := by
  funext μ
  unfold spinorPartial varied
  rw [fderiv_fun_add hψ (hη.fun_const_smul _), fderiv_fun_const_smul hη]
  rfl

omit [DecidableEq d] in
theorem diracBar_add_smul (u v : s → ℂ) (ε : ℝ) :
    diracBar γ0 (u + (ε : ℂ) • v) = diracBar γ0 u + (ε : ℂ) • diracBar γ0 v := by
  unfold diracBar
  rw [star_add, star_smul, add_vecMul, smul_vecMul]
  congr 2

/-- The Lagrangian of the varied field is exactly quadratic in `ε`. -/
theorem lag_varied (ψ η : (d → ℝ) → s → ℂ) (ε : ℝ) (x : d → ℝ) (hψ : DifferentiableAt ℝ ψ x)
    (hη : DifferentiableAt ℝ η x) :
    lag γ0 γ A q m (varied ψ η ε) x
      = lag γ0 γ A q m ψ x + (ε : ℂ) * linearised γ0 γ A q m ψ η x + (ε : ℂ) ^ 2 * lag γ0 γ A q m η x := by
  unfold lag linearised crossL
  rw [spinorPartial_varied ψ η ε x hψ hη]
  have e : varied ψ η ε x = ψ x + (ε : ℂ) • η x := rfl
  simp only [e, diracBar_add_smul]
  unfold diracLagrangian
  have k : ∀ μ, (diracBar γ0 (ψ x) + (ε : ℂ) • diracBar γ0 (η x))
          ⬝ᵥ (γ μ *ᵥ (spinorPartial ψ x μ + (ε : ℂ) • spinorPartial η x μ))
        - (diracBar γ0 (spinorPartial ψ x μ) + (ε : ℂ) • diracBar γ0 (spinorPartial η x μ))
          ⬝ᵥ (γ μ *ᵥ (ψ x + (ε : ℂ) • η x))
      = (diracBar γ0 (ψ x) ⬝ᵥ (γ μ *ᵥ spinorPartial ψ x μ) - diracBar γ0 (spinorPartial ψ x μ) ⬝ᵥ (γ μ *ᵥ ψ x))
        + (ε : ℂ) * ((diracBar γ0 (ψ x) ⬝ᵥ (γ μ *ᵥ spinorPartial η x μ)
              - diracBar γ0 (spinorPartial ψ x μ) ⬝ᵥ (γ μ *ᵥ η x))
            + (diracBar γ0 (η x) ⬝ᵥ (γ μ *ᵥ spinorPartial ψ x μ)
              - diracBar γ0 (spinorPartial η x μ) ⬝ᵥ (γ μ *ᵥ ψ x)))
        + (ε : ℂ) ^ 2 * (diracBar γ0 (η x) ⬝ᵥ (γ μ *ᵥ spinorPartial η x μ)
              - diracBar γ0 (spinorPartial η x μ) ⬝ᵥ (γ μ *ᵥ η x)) := by
    intro μ
    simp only [mulVec_add, mulVec_smul, add_dotProduct, dotProduct_add, smul_dotProduct, dotProduct_smul,
      smul_eq_mul]
    ring
  have p : ∀ μ, ((q * A μ x : ℝ) : ℂ) * ((diracBar γ0 (ψ x) + (ε : ℂ) • diracBar γ0 (η x))
          ⬝ᵥ (γ μ *ᵥ (ψ x + (ε : ℂ) • η x)))
      = ((q * A μ x : ℝ) : ℂ) * (diracBar γ0 (ψ x) ⬝ᵥ (γ μ *ᵥ ψ x))
        + (ε : ℂ) * (((q * A μ x : ℝ) : ℂ) * (diracBar γ0 (ψ x) ⬝ᵥ (γ μ *ᵥ η x))
            + ((q * A μ x : ℝ) : ℂ) * (diracBar γ0 (η x) ⬝ᵥ (γ μ *ᵥ ψ x)))
        + (ε : ℂ) ^ 2 * (((q * A μ x : ℝ) : ℂ) * (diracBar γ0 (η x) ⬝ᵥ (γ μ *ᵥ η x))) := by
    intro μ
    simp only [mulVec_add, mulVec_smul, add_dotProduct, dotProduct_add, smul_dotProduct, dotProduct_smul,
      smul_eq_mul]
    ring
  rw [Finset.sum_congr rfl fun μ _ => k μ, Finset.sum_congr rfl fun μ _ => p μ]
  simp only [add_dotProduct, dotProduct_add, smul_dotProduct, dotProduct_smul, smul_eq_mul,
    Finset.sum_add_distrib, ← Finset.mul_sum]
  ring

omit [DecidableEq d] in
/-- Product rule for `ā M b` with two fields. -/
theorem fderiv_pair (M : Matrix s s ℂ) (a b : (d → ℝ) → s → ℂ) (x v : d → ℝ) (ha : DifferentiableAt ℝ a x)
    (hb : DifferentiableAt ℝ b x) :
    DifferentiableAt ℝ (fun y => diracBar γ0 (a y) ⬝ᵥ (M *ᵥ b y)) x ∧
      fderiv ℝ (fun y => diracBar γ0 (a y) ⬝ᵥ (M *ᵥ b y)) x v
        = diracBar γ0 (fderiv ℝ a x v) ⬝ᵥ (M *ᵥ b x) + diracBar γ0 (a x) ⬝ᵥ (M *ᵥ fderiv ℝ b x v) := by
  have compa : ∀ i, HasFDerivAt (fun y => a y i) ((ContinuousLinearMap.proj i).comp (fderiv ℝ a x)) x :=
    fun i => hasFDerivAt_pi'.1 ha.hasFDerivAt i
  have compb : ∀ i, HasFDerivAt (fun y => b y i) ((ContinuousLinearMap.proj i).comp (fderiv ℝ b x)) x :=
    fun i => hasFDerivAt_pi'.1 hb.hasFDerivAt i
  have hconj : ∀ i, HasFDerivAt (fun y => (starRingEnd ℂ) (a y i))
      (conjCLE.toContinuousLinearMap.comp ((ContinuousLinearMap.proj i).comp (fderiv ℝ a x))) x :=
    fun i => conjCLE.toContinuousLinearMap.hasFDerivAt.comp x (compa i)
  have h : HasFDerivAt (fun y => ∑ j, (∑ i, (starRingEnd ℂ) (a y i) * γ0 i j) * ∑ k, M j k * b y k)
      (∑ j, ((∑ i, (starRingEnd ℂ) (a x i) * γ0 i j) •
            (∑ k, M j k • (ContinuousLinearMap.proj k).comp (fderiv ℝ b x))
          + (∑ k, M j k * b x k) •
            (∑ i, γ0 i j • conjCLE.toContinuousLinearMap.comp ((ContinuousLinearMap.proj i).comp (fderiv ℝ a x))))) x := by
    refine HasFDerivAt.fun_sum fun j _ => HasFDerivAt.mul ?_ ?_
    · exact HasFDerivAt.fun_sum fun i _ => (hconj i).mul_const (γ0 i j)
    · exact HasFDerivAt.fun_sum fun k _ => (compb k).const_mul (M j k)
  have form : ∀ u w : s → ℂ, diracBar γ0 u ⬝ᵥ (M *ᵥ w)
      = ∑ j, (∑ i, (starRingEnd ℂ) (u i) * γ0 i j) * ∑ k, M j k * w k := fun u w => rfl
  have expand : (fun y => diracBar γ0 (a y) ⬝ᵥ (M *ᵥ b y))
      = fun y => ∑ j, (∑ i, (starRingEnd ℂ) (a y i) * γ0 i j) * ∑ k, M j k * b y k := rfl
  rw [expand]
  refine ⟨h.differentiableAt, ?_⟩
  rw [h.fderiv, form, form, ← Finset.sum_add_distrib]
  simp only [_root_.sum_apply, _root_.add_apply, _root_.smul_apply,
    smul_eq_mul, ContinuousLinearMap.comp_apply, ContinuousLinearMap.proj_apply, ContinuousLinearEquiv.coe_coe,
    conjCLE_apply]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [add_comm, mul_comm (∑ k, M j k * b x k)]
  congr 2
  exact Finset.sum_congr rfl fun i _ => mul_comm _ _

theorem fderiv_boundaryCurrent (ψ η : (d → ℝ) → s → ℂ) (x : d → ℝ) (hψ : DifferentiableAt ℝ ψ x)
    (hη : DifferentiableAt ℝ η x) (μ ν : d) :
    DifferentiableAt ℝ (boundaryCurrent γ0 γ ψ η μ) x ∧
      fderiv ℝ (boundaryCurrent γ0 γ ψ η μ) x (Pi.single ν 1)
        = (I / 2) * ((diracBar γ0 (spinorPartial ψ x ν) ⬝ᵥ (γ μ *ᵥ η x)
              + diracBar γ0 (ψ x) ⬝ᵥ (γ μ *ᵥ spinorPartial η x ν))
            - (diracBar γ0 (spinorPartial η x ν) ⬝ᵥ (γ μ *ᵥ ψ x)
              + diracBar γ0 (η x) ⬝ᵥ (γ μ *ᵥ spinorPartial ψ x ν))) := by
  have a := fderiv_pair γ0 (γ μ) ψ η x (Pi.single ν 1) hψ hη
  have b := fderiv_pair γ0 (γ μ) η ψ x (Pi.single ν 1) hη hψ
  have h := (a.1.hasFDerivAt.fun_sub b.1.hasFDerivAt).const_mul (I / 2)
  refine ⟨h.differentiableAt, ?_⟩
  unfold boundaryCurrent
  rw [h.fderiv]
  change (I / 2) * (fderiv ℝ (fun y => diracBar γ0 (ψ y) ⬝ᵥ (γ μ *ᵥ η y)) x (Pi.single ν 1)
    - fderiv ℝ (fun y => diracBar γ0 (η y) ⬝ᵥ (γ μ *ᵥ ψ y)) x (Pi.single ν 1)) = _
  rw [a.2, b.2]
  rfl

/-- **The first variation, off shell**: the linearised Lagrangian is `η̄ (Dψ) + (ψ̄ D†) η + ∂_μ B^μ`. -/
theorem linearised_eq (ψ η : (d → ℝ) → s → ℂ) (x : d → ℝ) (hψ : DifferentiableAt ℝ ψ x)
    (hη : DifferentiableAt ℝ η x) :
    linearised γ0 γ A q m ψ η x
      = diracBar γ0 (η x) ⬝ᵥ diracOp γ (fun ν => A ν x) q m (ψ x) (spinorPartial ψ x)
        + adjointOp γ (fun ν => A ν x) q m (diracBar γ0 (ψ x)) (fun ν => diracBar γ0 (spinorPartial ψ x ν)) ⬝ᵥ η x
        + ∑ μ, fderiv ℝ (boundaryCurrent γ0 γ ψ η μ) x (Pi.single μ 1) := by
  have h1 : ∀ φ : s → ℂ, φ ⬝ᵥ diracOp γ (fun ν => A ν x) q m (ψ x) (spinorPartial ψ x)
      = (∑ μ, (I * (φ ⬝ᵥ (γ μ *ᵥ spinorPartial ψ x μ)) - ((q * A μ x : ℝ) : ℂ) * (φ ⬝ᵥ (γ μ *ᵥ ψ x))))
        - (m : ℂ) * (φ ⬝ᵥ ψ x) := by
    intro φ
    simp only [diracOp, dotProduct_sub, dotProduct_sum, Matrix.mulVec_sub, Matrix.mulVec_smul,
      dotProduct_smul, smul_eq_mul]
  have h2 : ∀ (φ : s → ℂ) (dφ : d → s → ℂ), adjointOp γ (fun ν => A ν x) q m φ dφ ⬝ᵥ η x
      = (∑ μ, (-I * (dφ μ ⬝ᵥ (γ μ *ᵥ η x)) - ((q * A μ x : ℝ) : ℂ) * (φ ⬝ᵥ (γ μ *ᵥ η x))))
        - (m : ℂ) * (φ ⬝ᵥ η x) := by
    intro φ dφ
    simp only [adjointOp, sub_dotProduct, sum_dotProduct, Matrix.sub_vecMul, Matrix.smul_vecMul,
      smul_dotProduct, smul_eq_mul, ← Matrix.dotProduct_mulVec]
  rw [h1, h2]
  simp only [fun μ => (fderiv_boundaryCurrent γ0 γ ψ η x hψ hη μ μ).2]
  unfold linearised crossL diracLagrangian
  have gen : ∀ (a b v w f g h : d → ℂ), (∀ μ, (I / 2) * a μ - v μ + ((I / 2) * b μ - w μ) = f μ + g μ + h μ) →
      ∀ m1 m2 : ℂ, (I / 2) * (∑ μ, a μ) - (∑ μ, v μ) - m1 + ((I / 2) * (∑ μ, b μ) - (∑ μ, w μ) - m2)
        = ((∑ μ, f μ) - m2) + ((∑ μ, g μ) - m1) + ∑ μ, h μ := by
    intro a b v w f g h e m1 m2
    have t := Finset.sum_congr (s₁ := Finset.univ) rfl fun μ _ => e μ
    simp only [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum] at t
    linear_combination t
  dsimp only
  refine gen _ _ _ _ _ _ _ (fun μ => ?_) _ _
  ring

end

/-! ### Boxes -/

section

variable {n : ℕ}

/-- A coordinate is a smooth function of the point. -/
theorem contDiff_coord {k : WithTop ℕ∞} (i : Fin (n + 1)) : ContDiff ℝ k (fun z : Fin (n + 1) → ℝ => z i) :=
  (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin (n + 1) => ℝ) i).contDiff


/-- Partial derivative along the coordinate `i`. -/
noncomputable def partialD (i : Fin (n + 1)) (f : (Fin (n + 1) → ℝ) → ℝ) : (Fin (n + 1) → ℝ) → ℝ :=
  fun x => fderiv ℝ f x (Pi.single i 1)

/-- The outward flux of a complex vector field through the faces of a spacetime box. -/
noncomputable def flux (a b : Fin (n + 1) → ℝ) (w : Fin (n + 1) → (Fin (n + 1) → ℝ) → ℂ) : ℂ :=
  ∑ i : Fin (n + 1),
    ((∫ y in Icc (a ∘ i.succAbove) (b ∘ i.succAbove), w i (i.insertNth (b i) y)) -
      ∫ y in Icc (a ∘ i.succAbove) (b ∘ i.succAbove), w i (i.insertNth (a i) y))

/-- The outward flux of a vector field through the faces of a box. -/
noncomputable def boxFlux (a b : Fin (n + 1) → ℝ) (w : Fin (n + 1) → (Fin (n + 1) → ℝ) → ℝ) : ℝ :=
  ∑ i : Fin (n + 1),
    ((∫ y in Icc (a ∘ i.succAbove) (b ∘ i.succAbove), w i (i.insertNth (b i) y)) -
      ∫ y in Icc (a ∘ i.succAbove) (b ∘ i.succAbove), w i (i.insertNth (a i) y))

theorem integral_divergence (w : Fin (n + 1) → (Fin (n + 1) → ℝ) → ℂ) (hw : ∀ i, ContDiff ℝ 1 (w i))
    (a b : Fin (n + 1) → ℝ) (hab : a ≤ b) :
    ∫ x in Icc a b, ∑ i, fderiv ℝ (w i) x (Pi.single i 1) = flux a b w := by
  exact integral_divergence_of_hasFDerivAt_off_countable' a b hab w (fun i x => fderiv ℝ (w i) x) ∅ countable_empty
    (fun i => (hw i).continuous.continuousOn)
    (fun x _ i => ((hw i).differentiable one_ne_zero x).hasFDerivAt)
    ((continuous_finsetSum _ fun i _ =>
      ((hw i).continuous_fderiv one_ne_zero).clm_apply continuous_const).integrableOn_Icc)

theorem boxFlux_eq_zero_of_faces (F : Fin (n + 1) → (Fin (n + 1) → ℝ) → ℝ) (a b : (Fin (n + 1) → ℝ))
    (h : ∀ i : Fin (n + 1), ∀ y ∈ Icc (a ∘ i.succAbove) (b ∘ i.succAbove),
      F i (i.insertNth (a i) y) = 0 ∧ F i (i.insertNth (b i) y) = 0) : boxFlux a b F = 0 := by
  unfold boxFlux
  refine Finset.sum_eq_zero fun i _ => ?_
  rw [setIntegral_eq_zero_of_forall_eq_zero fun y hy => (h i y hy).2,
    setIntegral_eq_zero_of_forall_eq_zero fun y hy => (h i y hy).1, sub_zero]

/-- **The fundamental lemma on a closed box.** -/
theorem face_eq_zero_of_integral_smooth {m : ℕ} {F : (Fin m → ℝ) → ℝ} (hF : Continuous F) {a' b' : Fin m → ℝ}
    (hab : ∀ k, a' k < b' k)
    (h : ∀ φ : (Fin m → ℝ) → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ →
        tsupport φ ⊆ Set.pi Set.univ (fun k => Ioo (a' k) (b' k)) → ∫ y, φ y * F y = 0) :
    ∀ y ∈ Icc a' b', F y = 0 := by
  set U : Set (Fin m → ℝ) := Set.pi Set.univ (fun k => Ioo (a' k) (b' k)) with hU
  have hUo : IsOpen U := isOpen_set_pi Set.finite_univ (fun k _ => isOpen_Ioo)
  have hae := hUo.ae_eq_zero_of_integral_contDiff_smul_eq_zero (μ := volume)
    (hF.locallyIntegrable.locallyIntegrableOn U)
    (fun g hg hc hs => by simpa [smul_eq_mul] using h g hg hc hs)
  have hU0 : ∀ y ∈ U, F y = 0 := by
    have h1 : F =ᵐ[volume.restrict U] fun _ => (0 : ℝ) := by
      rw [Filter.EventuallyEq, ae_restrict_iff' hUo.measurableSet]
      exact hae
    exact fun y hy => Measure.eqOn_open_of_ae_eq h1 hUo hF.continuousOn continuousOn_const hy
  have hcl : closure U = Icc a' b' := by
    rw [hU, closure_pi_set]
    simp only [closure_Ioo (hab _).ne]
    exact Set.pi_univ_Icc a' b'
  have hclosed : IsClosed {y | F y = 0} := isClosed_eq hF continuous_const
  intro y hy
  rw [← hcl] at hy
  exact (closure_minimal (fun z hz => hU0 z hz) hclosed) hy

/-- **The face flux of a product `χ(z_i) φ(z')` times a field.** For `φ` supported inside the open box of the face
`i`, only the faces `z_i = a_i` and `z_i = b_i` carry flux, and they carry `χ(a_i)` and `χ(b_i)` times the integral of
`φ V_i` over the face. -/
theorem boxFlux_profile (V : Fin (n + 1) → (Fin (n + 1) → ℝ) → ℝ) (a b : (Fin (n + 1) → ℝ)) (i : Fin (n + 1)) (χ : ℝ → ℝ)
    (φ : (Fin n → ℝ) → ℝ)
    (hφ : tsupport φ ⊆ Set.pi Set.univ (fun k => Ioo ((a ∘ i.succAbove) k) ((b ∘ i.succAbove) k))) :
    boxFlux a b (fun k z => (χ (z i) * φ (fun l => z (i.succAbove l))) * V k z)
      = χ (b i) * (∫ y in Icc (a ∘ i.succAbove) (b ∘ i.succAbove), φ y * V i (i.insertNth (b i) y))
        - χ (a i) * (∫ y in Icc (a ∘ i.succAbove) (b ∘ i.succAbove), φ y * V i (i.insertNth (a i) y)) := by
  have hz : ∀ z : Fin n → ℝ, (∃ k, z k ∉ Ioo (a (i.succAbove k)) (b (i.succAbove k))) → φ z = 0 := by
    rintro z ⟨k, hk⟩
    have : z ∉ tsupport φ := fun hmem => hk (hφ hmem k (Set.mem_univ k))
    exact image_eq_zero_of_notMem_tsupport this
  unfold boxFlux
  rw [Finset.sum_eq_single i]
  · have eb : ∀ y : Fin n → ℝ,
        (χ ((i.insertNth (b i) y : (Fin (n + 1) → ℝ)) i) * φ (fun l => (i.insertNth (b i) y : (Fin (n + 1) → ℝ)) (i.succAbove l)))
          * V i (i.insertNth (b i) y) = χ (b i) * (φ y * V i (i.insertNth (b i) y)) := by
      intro y
      simp only [Fin.insertNth_apply_same, Fin.insertNth_apply_succAbove]
      ring
    have ea : ∀ y : Fin n → ℝ,
        (χ ((i.insertNth (a i) y : (Fin (n + 1) → ℝ)) i) * φ (fun l => (i.insertNth (a i) y : (Fin (n + 1) → ℝ)) (i.succAbove l)))
          * V i (i.insertNth (a i) y) = χ (a i) * (φ y * V i (i.insertNth (a i) y)) := by
      intro y
      simp only [Fin.insertNth_apply_same, Fin.insertNth_apply_succAbove]
      ring
    simp only [eb, ea, integral_const_mul]
  · intro j _ hj
    obtain ⟨k, hk⟩ := Fin.exists_succAbove_eq hj
    subst hk
    have hb : ∀ y : Fin n → ℝ, φ (fun l => ((i.succAbove k).insertNth (b (i.succAbove k)) y : (Fin (n + 1) → ℝ)) (i.succAbove l)) = 0 := by
      intro y
      refine hz _ ⟨k, ?_⟩
      simp only [Fin.insertNth_apply_same]
      exact fun h => lt_irrefl _ h.2
    have ha : ∀ y : Fin n → ℝ, φ (fun l => ((i.succAbove k).insertNth (a (i.succAbove k)) y : (Fin (n + 1) → ℝ)) (i.succAbove l)) = 0 := by
      intro y
      refine hz _ ⟨k, ?_⟩
      simp only [Fin.insertNth_apply_same]
      exact fun h => lt_irrefl _ h.1
    rw [setIntegral_eq_zero_of_forall_eq_zero (fun y _ => by simp only [hb y, mul_zero, zero_mul]),
      setIntegral_eq_zero_of_forall_eq_zero (fun y _ => by simp only [ha y, mul_zero, zero_mul]), sub_zero]
  · intro h
    exact absurd (Finset.mem_univ i) h

/-- **Closure of a box is zero normal flux on its faces.** For a continuous vector field `V` and a box with `a < b`, the face
flux of `ε V` vanishes for every `C¹` function `ε` exactly when the normal component of `V` is zero at every point of every
face. -/
theorem boxFlux_eps_eq_zero_iff (V : Fin (n + 1) → (Fin (n + 1) → ℝ) → ℝ) (hV : ∀ k, Continuous (V k)) (a b : (Fin (n + 1) → ℝ))
    (hab : ∀ i, a i < b i) :
    (∀ ε : (Fin (n + 1) → ℝ) → ℝ, ContDiff ℝ 1 ε → boxFlux a b (fun k y => ε y * V k y) = 0) ↔
      ∀ i : Fin (n + 1), ∀ y ∈ Icc (a ∘ i.succAbove) (b ∘ i.succAbove),
        V i (i.insertNth (a i) y) = 0 ∧ V i (i.insertNth (b i) y) = 0 := by
  constructor
  · intro H i
    have hFb : Continuous (fun y : Fin n → ℝ => V i (i.insertNth (b i) y)) :=
      (hV i).comp (Continuous.finInsertNth i continuous_const continuous_id)
    have hFa : Continuous (fun y : Fin n → ℝ => V i (i.insertNth (a i) y)) :=
      (hV i).comp (Continuous.finInsertNth i continuous_const continuous_id)
    have hba : 0 < b i - a i := sub_pos.2 (hab i)
    have key : ∀ (χ : ℝ → ℝ), ContDiff ℝ 1 χ → ∀ φ : (Fin n → ℝ) → ℝ, ContDiff ℝ ∞ φ →
        tsupport φ ⊆ Set.pi Set.univ (fun k => Ioo ((a ∘ i.succAbove) k) ((b ∘ i.succAbove) k)) →
        χ (b i) * (∫ y in Icc (a ∘ i.succAbove) (b ∘ i.succAbove), φ y * V i (i.insertNth (b i) y))
          - χ (a i) * (∫ y in Icc (a ∘ i.succAbove) (b ∘ i.succAbove), φ y * V i (i.insertNth (a i) y)) = 0 := by
      intro χ hχ φ hφ hs
      have hε : ContDiff ℝ 1 (fun z : (Fin (n + 1) → ℝ) => χ (z i) * φ (fun l => z (i.succAbove l))) := by
        refine (hχ.comp (contDiff_coord i)).mul ?_
        exact (hφ.of_le (by exact_mod_cast le_top)).comp (contDiff_pi.2 fun l => contDiff_coord (i.succAbove l))
      rw [← boxFlux_profile V a b i χ φ hs]
      exact H _ hε
    have toWhole : ∀ (φ : (Fin n → ℝ) → ℝ) (F : (Fin n → ℝ) → ℝ),
        tsupport φ ⊆ Set.pi Set.univ (fun k => Ioo ((a ∘ i.succAbove) k) ((b ∘ i.succAbove) k)) →
        ∫ y in Icc (a ∘ i.succAbove) (b ∘ i.succAbove), φ y * F y = ∫ y, φ y * F y := by
      intro φ F hs
      refine setIntegral_eq_integral_of_forall_compl_eq_zero fun y hy => ?_
      have : y ∉ tsupport φ := fun hmem => hy ⟨fun k => (hs hmem k (Set.mem_univ k)).1.le,
        fun k => (hs hmem k (Set.mem_univ k)).2.le⟩
      rw [image_eq_zero_of_notMem_tsupport this, zero_mul]
    have upper : ∀ y ∈ Icc (a ∘ i.succAbove) (b ∘ i.succAbove), V i (i.insertNth (b i) y) = 0 := by
      refine face_eq_zero_of_integral_smooth hFb (fun k => hab (i.succAbove k)) ?_
      intro φ hφ hc hs
      have h1 := key (fun s => (s - a i) / (b i - a i)) ((contDiff_id.sub contDiff_const).div_const _) φ hφ hs
      simp only [sub_self, zero_div, zero_mul, sub_zero, div_self hba.ne', one_mul] at h1
      rw [← toWhole φ _ hs]
      exact h1
    have lower : ∀ y ∈ Icc (a ∘ i.succAbove) (b ∘ i.succAbove), V i (i.insertNth (a i) y) = 0 := by
      refine face_eq_zero_of_integral_smooth hFa (fun k => hab (i.succAbove k)) ?_
      intro φ hφ hc hs
      have h1 := key (fun s => (b i - s) / (b i - a i)) ((contDiff_const.sub contDiff_id).div_const _) φ hφ hs
      beta_reduce at h1
      have e1 : (b i - b i) / (b i - a i) = 0 := by rw [sub_self, zero_div]
      have e2 : (b i - a i) / (b i - a i) = 1 := div_self hba.ne'
      rw [e1, e2] at h1
      rw [← toWhole φ _ hs]
      linarith
    exact fun y hy => ⟨lower y hy, upper y hy⟩
  · intro h ε _
    exact boxFlux_eq_zero_of_faces _ a b fun i y hy => by
      obtain ⟨h1, h2⟩ := h i y hy
      exact ⟨by simp only [h1, mul_zero], by simp only [h2, mul_zero]⟩

end

/-! ### Real rescalings have no surface term -/

section

variable {d s : Type*} [Fintype s]

/-- The Dirac adjoint of a real multiple is the real multiple of the adjoint. -/
theorem diracBar_real_smul (γ0 : Matrix s s ℂ) (r : ℝ) (v : s → ℂ) :
    diracBar γ0 ((r : ℂ) • v) = (r : ℂ) • diracBar γ0 v := by
  unfold diracBar
  rw [star_smul, smul_vecMul, Complex.star_def, conj_ofReal]

end

section

variable {d s : Type*} [Fintype s]

/-- **No surface term for a real rescaling.** For `δψ = f ψ` with `f` real, the boundary current is zero at every point, on a solution
or not, whatever the derivatives of `f` are. -/
theorem boundaryCurrent_local_rescaling (γ0 : Matrix s s ℂ) (γ : d → Matrix s s ℂ) (ψ : (d → ℝ) → s → ℂ)
    (f : (d → ℝ) → ℝ) (μ : d) (x : d → ℝ) : boundaryCurrent γ0 γ ψ (fun y => (f y : ℂ) • ψ y) μ x = 0 := by
  unfold boundaryCurrent
  rw [diracBar_real_smul, mulVec_smul, dotProduct_smul, smul_dotProduct, sub_self, mul_zero]

/-- The boundary current of a real rescaling is the zero function. -/
theorem boundaryCurrent_local_rescaling_fun (γ0 : Matrix s s ℂ) (γ : d → Matrix s s ℂ) (ψ : (d → ℝ) → s → ℂ)
    (f : (d → ℝ) → ℝ) (μ : d) : boundaryCurrent γ0 γ ψ (fun y => (f y : ℂ) • ψ y) μ = fun _ => 0 :=
  funext fun x => boundaryCurrent_local_rescaling γ0 γ ψ f μ x

/-- The flux of that boundary current through the faces of a box is zero. -/
theorem flux_boundaryCurrent_local_rescaling {n : ℕ} (γ0 : Matrix s s ℂ) (γ : Fin (n + 1) → Matrix s s ℂ)
    (ψ : (Fin (n + 1) → ℝ) → s → ℂ) (f : (Fin (n + 1) → ℝ) → ℝ) (a b : Fin (n + 1) → ℝ) :
    flux a b (boundaryCurrent γ0 γ ψ (fun y => (f y : ℂ) • ψ y)) = 0 := by
  unfold flux
  simp only [boundaryCurrent_local_rescaling_fun, integral_zero, sub_self, Finset.sum_const_zero]

end

/-! ### Which regions are closed -/

section

variable {s : Type*} [Fintype s] {n : ℕ}

/-- A region is closed for the first-order Dirac form under real local rescalings: the integral over it of the divergence of
the boundary current of `δψ = ε ψ` is zero for every `ε`. -/
def DiracRegionClosed (γ0 : Matrix s s ℂ) (γ : Fin n → Matrix s s ℂ) (ψ : (Fin n → ℝ) → s → ℂ) (Ω : Set (Fin n → ℝ)) : Prop :=
  ∀ ε : (Fin n → ℝ) → ℝ,
    ∫ x in Ω, ∑ μ, fderiv ℝ (boundaryCurrent γ0 γ ψ (fun y => (ε y : ℂ) • ψ y) μ) x (Pi.single μ 1) = 0

/-- **The first-order Dirac form closes every set.** Its boundary current for a real rescaling is zero at every point, so the
shape, the size and the place of the region do not matter. -/
theorem dirac_every_region_closed (γ0 : Matrix s s ℂ) (γ : Fin n → Matrix s s ℂ) (ψ : (Fin n → ℝ) → s → ℂ)
    (Ω : Set (Fin n → ℝ)) : DiracRegionClosed γ0 γ ψ Ω := by
  intro ε
  refine setIntegral_eq_zero_of_forall_eq_zero fun x _ => Finset.sum_eq_zero fun μ _ => ?_
  rw [boundaryCurrent_local_rescaling_fun γ0 γ ψ ε μ]
  simp

/-- Zero normal derivative of `f` on every spatial face of a box of time (coordinate `0`) and space. -/
def SpatialZeroFlux {n : ℕ} (f : (Fin (n + 1) → ℝ) → ℝ) (a b : Fin (n + 1) → ℝ) : Prop :=
  ∀ i : Fin (n + 1), i ≠ 0 → ∀ y ∈ Icc (a ∘ i.succAbove) (b ∘ i.succAbove),
    partialD i f (i.insertNth (a i) y) = 0 ∧ partialD i f (i.insertNth (b i) y) = 0

/-- If `f` has a nonzero spatial slope at a point, the unit box with that corner is not bounded by zero flux. -/
theorem unit_box_not_zeroFlux {n : ℕ} (f : (Fin (n + 1) → ℝ) → ℝ) (x : Fin (n + 1) → ℝ) (k : Fin (n + 1)) (hk : k ≠ 0)
    (hx : partialD k f x ≠ 0) : ¬ SpatialZeroFlux f x (fun i => x i + 1) := by
  intro h
  have hy : x ∘ k.succAbove ∈ Icc (x ∘ k.succAbove) ((fun i => x i + 1) ∘ k.succAbove) :=
    ⟨le_refl _, fun j => by simp⟩
  have e : k.insertNth (x k) (x ∘ k.succAbove) = x := Fin.insertNth_self_removeNth k x
  exact hx (by simpa only [e] using (h k hk _ hy).1)

/-- A box is closed for a class of variations when the surface term of the first variation of the first-order Dirac action
vanishes for every variation of the class. -/
def DiracClosed (γ0 : Matrix s s ℂ) (γ : Fin (n + 1) → Matrix s s ℂ) (ψ : (Fin (n + 1) → ℝ) → s → ℂ)
    (class_ : Set ((Fin (n + 1) → ℝ) → s → ℂ)) (a b : Fin (n + 1) → ℝ) : Prop :=
  ∀ η ∈ class_, flux a b (boundaryCurrent γ0 γ ψ η) = 0

/-- The real local rescalings `δψ = ε ψ`, `ε` a smooth real function of time and position. -/
def rescalings (ψ : (Fin (n + 1) → ℝ) → s → ℂ) : Set ((Fin (n + 1) → ℝ) → s → ℂ) :=
  {η | ∃ ε : (Fin (n + 1) → ℝ) → ℝ, ContDiff ℝ 1 ε ∧ η = fun y => (ε y : ℂ) • ψ y}

/-- **Every box is closed under real rescalings.** No equation and no property of the box is used. -/
theorem dirac_every_box_closed (γ0 : Matrix s s ℂ) (γ : Fin (n + 1) → Matrix s s ℂ) (ψ : (Fin (n + 1) → ℝ) → s → ℂ)
    (a b : Fin (n + 1) → ℝ) : DiracClosed γ0 γ ψ (rescalings ψ) a b := by
  rintro η ⟨ε, _, rfl⟩
  exact flux_boundaryCurrent_local_rescaling γ0 γ ψ ε a b

/-- **The counterexample.** Where a density has a nonzero spatial slope at one point, there is a box of positive size that
the Dirac action closes and that zero-flux surfaces of the density do not bound. The density is arbitrary; `ψ†ψ` is the
case of the electron density. -/
theorem dirac_closed_not_zeroFlux (γ0 : Matrix s s ℂ) (γ : Fin (n + 1) → Matrix s s ℂ)
    (ψ : (Fin (n + 1) → ℝ) → s → ℂ) (ρ : (Fin (n + 1) → ℝ) → ℝ)
    (slope : ∃ x, ∃ k : Fin (n + 1), k ≠ 0 ∧ partialD k ρ x ≠ 0) :
    ∃ a b : Fin (n + 1) → ℝ, (∀ i, a i < b i) ∧ DiracClosed γ0 γ ψ (rescalings ψ) a b ∧ ¬ SpatialZeroFlux ρ a b := by
  obtain ⟨x, k, hk, hx⟩ := slope
  exact ⟨x, fun i => x i + 1, fun i => by simp, dirac_every_box_closed γ0 γ ψ _ _, unit_box_not_zeroFlux ρ x k hk hx⟩

/-- **The claim is false.** Real local rescalings are the class of variations. For a spinor whose electron density `ψ†ψ` has a nonzero spatial slope somewhere, it is not true
that the boxes closed under the variation of the Dirac action are the boxes bounded by zero-flux surfaces of the density. -/
theorem dirac_claim_false (γ0 : Matrix s s ℂ) (γ : Fin (n + 1) → Matrix s s ℂ) (ψ : (Fin (n + 1) → ℝ) → s → ℂ)
    (slope : ∃ x, ∃ k : Fin (n + 1), k ≠ 0 ∧ partialD k (fun y => ∑ i, normSq (ψ y i)) x ≠ 0) :
    ¬ ∀ a b : Fin (n + 1) → ℝ, (∀ i, a i < b i) →
      (DiracClosed γ0 γ ψ (rescalings ψ) a b ↔ SpatialZeroFlux (fun y => ∑ i, normSq (ψ y i)) a b) := by
  intro h
  obtain ⟨a, b, hab, hc, hz⟩ := dirac_closed_not_zeroFlux γ0 γ ψ _ slope
  exact hz ((h a b hab).1 hc)

/-- If the surface term at a point vanishes for every value of the variation, and `γ0 N` is invertible, the spinor is zero there. -/
theorem eq_zero_of_all_values [DecidableEq s] {γ0 N : Matrix s s ℂ} (h0 : IsUnit (γ0 * N)) {u : s → ℂ}
    (h : ∀ v : s → ℂ, (I / 2) * (diracBar γ0 u ⬝ᵥ (N *ᵥ v) - diracBar γ0 v ⬝ᵥ (N *ᵥ u)) = 0) : u = 0 := by
  have hI : (I / 2 : ℂ) ≠ 0 := div_ne_zero I_ne_zero two_ne_zero
  have key : ∀ v : s → ℂ, diracBar γ0 v ⬝ᵥ (N *ᵥ u) = 0 := by
    intro v
    have h1 := (mul_eq_zero.1 (h v)).resolve_left hI
    have h2 := (mul_eq_zero.1 (h (I • v))).resolve_left hI
    have e : diracBar γ0 (I • v) = (-I) • diracBar γ0 v := by
      unfold diracBar
      rw [star_smul, smul_vecMul, Complex.star_def, conj_I]
    rw [e, mulVec_smul, dotProduct_smul, smul_dotProduct, smul_eq_mul, smul_eq_mul] at h2
    have h3 : I * (diracBar γ0 u ⬝ᵥ (N *ᵥ v) + diracBar γ0 v ⬝ᵥ (N *ᵥ u)) = 0 := by linear_combination h2
    have h4 := (mul_eq_zero.1 h3).resolve_left I_ne_zero
    linear_combination (h4 - h1) / 2
  have z : (γ0 * N) *ᵥ u = 0 := by
    have h1 := key ((γ0 * N) *ᵥ u)
    unfold diracBar at h1
    rw [← dotProduct_mulVec, mulVec_mulVec] at h1
    exact dotProduct_star_self_eq_zero.1 h1
  obtain ⟨M, hM⟩ := h0.exists_left_inv
  rw [← one_mulVec u, ← hM, ← mulVec_mulVec, z, mulVec_zero]

/-- The surface term along `ε v`, `v` a fixed spinor, is `ε` times that along `v`. -/
theorem boundaryCurrent_const (γ0 : Matrix s s ℂ) (γ : Fin (n + 1) → Matrix s s ℂ) (ψ : (Fin (n + 1) → ℝ) → s → ℂ)
    (ε : (Fin (n + 1) → ℝ) → ℝ) (v : s → ℂ) (k : Fin (n + 1)) (x : Fin (n + 1) → ℝ) :
    boundaryCurrent γ0 γ ψ (fun y => (ε y : ℂ) • v) k x = (ε x : ℂ) * boundaryCurrent γ0 γ ψ (fun _ => v) k x := by
  unfold boundaryCurrent
  simp only [diracBar_real_smul, mulVec_smul, dotProduct_smul, smul_dotProduct, smul_eq_mul]
  ring

/-- **All variations ask for `ψ = 0` on the faces.** If the surface term of the first-order Dirac action vanishes on a box for every
continuously differentiable variation, the spinor is zero at every point of each face whose normal matrix is invertible. -/
theorem dirac_all_variations_force_zero [DecidableEq s] (γ0 : Matrix s s ℂ) (γ : Fin (n + 1) → Matrix s s ℂ)
    (ψ : (Fin (n + 1) → ℝ) → s → ℂ) (hψ : Continuous ψ) (a b : Fin (n + 1) → ℝ) (hab : ∀ i, a i < b i)
    (h : DiracClosed γ0 γ ψ {η | ContDiff ℝ 1 η} a b) (k : Fin (n + 1)) (hk : IsUnit (γ0 * γ k))
    (y : Fin n → ℝ) (hy : y ∈ Icc (a ∘ k.succAbove) (b ∘ k.succAbove)) :
    ψ (k.insertNth (a k) y) = 0 ∧ ψ (k.insertNth (b k) y) = 0 := by
  have cont : ∀ (v : s → ℂ) (i : Fin (n + 1)), Continuous (boundaryCurrent γ0 γ ψ (fun _ => v) i) := by
    intro v i
    unfold boundaryCurrent diracBar
    fun_prop
  have cint : ∀ (v : s → ℂ) (ε : (Fin (n + 1) → ℝ) → ℝ), Continuous ε → ∀ (i : Fin (n + 1)) (t : ℝ),
      IntegrableOn (fun z : Fin n → ℝ => (ε (i.insertNth t z) : ℂ) * boundaryCurrent γ0 γ ψ (fun _ => v) i (i.insertNth t z))
        (Icc (a ∘ i.succAbove) (b ∘ i.succAbove)) := by
    intro v ε hε i t
    have hi : Continuous fun z : Fin n → ℝ => (i.insertNth t z : Fin (n + 1) → ℝ) := by fun_prop
    exact ((Complex.continuous_ofReal.comp (hε.comp hi)).mul ((cont v i).comp hi)).continuousOn.integrableOn_compact
      isCompact_Icc
  have parts : ∀ (L : ℂ →L[ℝ] ℝ), (∀ (r : ℝ) (z : ℂ), L ((r : ℂ) * z) = r * L z) → ∀ v : s → ℂ,
      L (boundaryCurrent γ0 γ ψ (fun _ => v) k (k.insertNth (a k) y)) = 0 ∧
        L (boundaryCurrent γ0 γ ψ (fun _ => v) k (k.insertNth (b k) y)) = 0 := by
    intro L hL v
    refine (boxFlux_eps_eq_zero_iff (fun i z => L (boundaryCurrent γ0 γ ψ (fun _ => v) i z))
      (fun i => L.continuous.comp (cont v i)) a b hab).1 (fun ε hε => ?_) k y hy
    have h1 := congrArg L (h (fun z => (ε z : ℂ) • v)
      ((Complex.ofRealCLM.contDiff.comp hε).smul contDiff_const))
    unfold flux at h1
    rw [map_sum, map_zero] at h1
    unfold boxFlux
    rw [← h1]
    refine Finset.sum_congr rfl fun i _ => ?_
    simp only [boundaryCurrent_const]
    rw [map_sub, ← L.integral_comp_comm (cint v ε hε.continuous i (b i)),
      ← L.integral_comp_comm (cint v ε hε.continuous i (a i))]
    simp only [hL]
  have re := parts Complex.reCLM (fun r z => by simp)
  have im := parts Complex.imCLM (fun r z => by simp)
  exact ⟨eq_zero_of_all_values hk fun v => Complex.ext (re v).1 (im v).1,
    eq_zero_of_all_values hk fun v => Complex.ext (re v).2 (im v).2⟩

end

end AimProofs.DiracAction
