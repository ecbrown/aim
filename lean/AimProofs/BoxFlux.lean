/- Copyright (C) 2026 Eric Brown -/
/-
The integral of the Laplacian over a rectangular box, from Mathlib's divergence theorem on boxes
(`Mathlib/MeasureTheory/Integral/DivergenceTheorem.lean`).

A box is not an atomic basin: its faces are flat and are chosen in advance, while the boundary of an atomic basin
is a curved zero-flux surface of the density itself. Nothing here constructs or integrates over a basin.
The functions are assumed twice continuously differentiable everywhere, which excludes the nuclear cusps of an
exact point-nucleus density.
-/
import Mathlib.MeasureTheory.Integral.DivergenceTheorem
import Mathlib.Analysis.Calculus.ContDiff.Basic
import Mathlib.Analysis.Calculus.ContDiff.WithLp
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import AimProofs.KineticIdentity

open MeasureTheory Set
open scoped Laplacian Gradient

namespace AimProofs

variable {n : ℕ}

/-- Partial derivative along the coordinate `i`. -/
noncomputable def partialD (i : Fin (n + 1)) (f : (Fin (n + 1) → ℝ) → ℝ) : (Fin (n + 1) → ℝ) → ℝ :=
  fun x => fderiv ℝ f x (Pi.single i 1)

/-- The Laplacian in Cartesian coordinates. -/
noncomputable def lap (f : (Fin (n + 1) → ℝ) → ℝ) : (Fin (n + 1) → ℝ) → ℝ :=
  fun x => ∑ i, partialD i (partialD i f) x

theorem contDiff_partialD {f : (Fin (n + 1) → ℝ) → ℝ} (hf : ContDiff ℝ 2 f) (i : Fin (n + 1)) :
    ContDiff ℝ 1 (partialD i f) :=
  (hf.fderiv_right (m := 1) (by norm_num)).clm_apply contDiff_const

theorem continuous_lap {f : (Fin (n + 1) → ℝ) → ℝ} (hf : ContDiff ℝ 2 f) : Continuous (lap f) := by
  refine continuous_finsetSum _ fun i _ => ?_
  exact ((contDiff_partialD hf i).continuous_fderiv one_ne_zero).clm_apply continuous_const

/-- The integral of the Laplacian over a box is the total outward flux of the gradient through its faces. -/
theorem integral_lap_eq_flux {f : (Fin (n + 1) → ℝ) → ℝ} (hf : ContDiff ℝ 2 f)
    (a b : Fin (n + 1) → ℝ) (hab : a ≤ b) :
    ∫ x in Icc a b, lap f x =
      ∑ i : Fin (n + 1),
        ((∫ y in Icc (a ∘ i.succAbove) (b ∘ i.succAbove), partialD i f (i.insertNth (b i) y)) -
          ∫ y in Icc (a ∘ i.succAbove) (b ∘ i.succAbove), partialD i f (i.insertNth (a i) y)) :=
  integral_divergence_of_hasFDerivAt_off_countable' a b hab (fun i => partialD i f)
    (fun i x => fderiv ℝ (partialD i f) x) ∅ countable_empty
    (fun i => (contDiff_partialD hf i).continuous.continuousOn)
    (fun x _ i => ((contDiff_partialD hf i).differentiable one_ne_zero x).hasFDerivAt)
    ((continuous_lap hf).integrableOn_Icc)

/-- The normal derivative of `f` vanishes on both faces of the box in every coordinate direction. -/
def ZeroFluxOnFaces (f : (Fin (n + 1) → ℝ) → ℝ) (a b : Fin (n + 1) → ℝ) : Prop :=
  ∀ i : Fin (n + 1), ∀ y ∈ Icc (a ∘ i.succAbove) (b ∘ i.succAbove),
    partialD i f (i.insertNth (a i) y) = 0 ∧ partialD i f (i.insertNth (b i) y) = 0

/-- Zero flux on the boundary of a box makes the integral of the Laplacian over the box vanish. -/
theorem integral_lap_eq_zero {f : (Fin (n + 1) → ℝ) → ℝ} (hf : ContDiff ℝ 2 f)
    (a b : Fin (n + 1) → ℝ) (hab : a ≤ b) (hflux : ZeroFluxOnFaces f a b) :
    ∫ x in Icc a b, lap f x = 0 := by
  rw [integral_lap_eq_flux hf a b hab]
  refine Finset.sum_eq_zero fun i _ => ?_
  rw [setIntegral_eq_zero_of_forall_eq_zero fun y hy => (hflux i y hy).2,
    setIntegral_eq_zero_of_forall_eq_zero fun y hy => (hflux i y hy).1, sub_zero]

/-- The coordinate Laplacian used here is Mathlib's Laplacian on Euclidean space. -/
theorem lap_eq_laplacian {f : (Fin (n + 1) → ℝ) → ℝ} (hf : ContDiff ℝ 2 f) (x : Fin (n + 1) → ℝ) :
    lap f x = Δ (fun y : EuclideanSpace ℝ (Fin (n + 1)) => f y.ofLp) (WithLp.toLp 2 x) := by
  let L : EuclideanSpace ℝ (Fin (n + 1)) ≃L[ℝ] (Fin (n + 1) → ℝ) :=
    PiLp.continuousLinearEquiv 2 ℝ (fun _ : Fin (n + 1) => ℝ)
  have hg : (fun y : EuclideanSpace ℝ (Fin (n + 1)) => f y.ofLp) = f ∘ L := rfl
  rw [hg, InnerProductSpace.laplacian_eq_iteratedFDeriv_orthonormalBasis (f ∘ L)
    (EuclideanSpace.basisFun (Fin (n + 1)) ℝ)]
  refine Finset.sum_congr rfl fun i _ => ?_
  have hcomp := L.toContinuousLinearMap.iteratedFDeriv_comp_right (f := f) hf
    (WithLp.toLp 2 x) (i := 2) le_rfl
  have hL : (L.toContinuousLinearMap : EuclideanSpace ℝ (Fin (n + 1)) → (Fin (n + 1) → ℝ)) = L := rfl
  rw [hL] at hcomp
  rw [hcomp]
  have hLx : L (WithLp.toLp 2 x) = x := rfl
  have hLe : L (EuclideanSpace.basisFun (Fin (n + 1)) ℝ i) = Pi.single i 1 := by
    rw [EuclideanSpace.basisFun_apply]
    change WithLp.ofLp (EuclideanSpace.single i (1 : ℝ)) = Pi.single i 1
    simp
  rw [ContinuousMultilinearMap.compContinuousLinearMap_apply, hLx, iteratedFDeriv_two_apply]
  simp only [Matrix.cons_val_zero, Matrix.cons_val_one, ContinuousLinearEquiv.coe_coe, hLe]
  unfold partialD
  have hd : DifferentiableAt ℝ (fderiv ℝ f) x :=
    (hf.fderiv_right (m := 1) (by norm_num)).differentiable one_ne_zero x
  rw [fderiv_clm_apply hd (differentiableAt_const _)]
  simp

/-- Consequence for orbitals: if the density has zero flux on the faces of a box, then the integrals of `K`
and of `G` over that box are equal. -/
theorem integral_kineticK_eq_integral_kineticG {ι : Type*} [Fintype ι] (occ : ι → ℝ)
    (ψ : ι → EuclideanSpace ℝ (Fin (n + 1)) → ℝ) (hψ : ∀ i, ContDiff ℝ 2 (ψ i))
    (a b : Fin (n + 1) → ℝ) (hab : a ≤ b)
    (hflux : ZeroFluxOnFaces (fun x => density occ ψ (WithLp.toLp 2 x)) a b) :
    ∫ x in Icc a b, kineticK occ ψ (WithLp.toLp 2 x)
      = ∫ x in Icc a b, kineticG occ ψ (WithLp.toLp 2 x) := by
  have hto : ContDiff ℝ 2 (fun x : Fin (n + 1) → ℝ => WithLp.toLp 2 x) := PiLp.contDiff_toLp
  have hρ : ContDiff ℝ 2 (fun x => density occ ψ (WithLp.toLp 2 x)) := by
    unfold density
    exact ContDiff.sum fun i _ => contDiff_const.mul (((hψ i).comp hto).pow 2)
  have hΔ : ∀ x : Fin (n + 1) → ℝ,
      Δ (density occ ψ) (WithLp.toLp 2 x) = lap (fun y => density occ ψ (WithLp.toLp 2 y)) x := by
    intro x
    rw [lap_eq_laplacian hρ x]
  have hdiff : ∀ x : Fin (n + 1) → ℝ,
      kineticK occ ψ (WithLp.toLp 2 x) - kineticG occ ψ (WithLp.toLp 2 x)
        = -(1 / 4) * lap (fun y => density occ ψ (WithLp.toLp 2 y)) x := by
    intro x
    rw [kineticK_sub_kineticG occ ψ _ (fun i => (hψ i).contDiffAt), hΔ]
  have hG : Continuous (fun x : Fin (n + 1) → ℝ => kineticG occ ψ (WithLp.toLp 2 x)) := by
    unfold kineticG gradient
    apply Continuous.mul continuous_const
    apply continuous_finsetSum
    intro i _
    apply Continuous.mul continuous_const
    refine Continuous.pow ?_ 2
    refine Continuous.norm (E := EuclideanSpace ℝ (Fin (n + 1))) ?_
    exact (InnerProductSpace.toDual ℝ (EuclideanSpace ℝ (Fin (n + 1)))).symm.continuous.comp
      (((hψ i).continuous_fderiv two_ne_zero).comp hto.continuous)
  have hK : Continuous (fun x : Fin (n + 1) → ℝ => kineticK occ ψ (WithLp.toLp 2 x)) := by
    have : (fun x : Fin (n + 1) → ℝ => kineticK occ ψ (WithLp.toLp 2 x))
        = fun x => -(1 / 4) * lap (fun y => density occ ψ (WithLp.toLp 2 y)) x
            + kineticG occ ψ (WithLp.toLp 2 x) := by
      funext x
      rw [← hdiff]
      ring
    rw [this]
    exact (continuous_const.mul (continuous_lap hρ)).add hG
  rw [← sub_eq_zero, ← integral_sub hK.integrableOn_Icc hG.integrableOn_Icc]
  simp only [hdiff]
  rw [integral_const_mul, integral_lap_eq_zero hρ a b hab hflux, mul_zero]

/-- The hypotheses can be met by a function that is not constant: the cosine on the interval from 0 to π. -/
example : ZeroFluxOnFaces (n := 0) (fun x => Real.cos (x 0)) (fun _ => 0) (fun _ => Real.pi) := by
  intro i y _
  have hi : i = 0 := Subsingleton.elim (α := Fin 1) i 0
  subst hi
  have h : ∀ x : Fin 1 → ℝ,
      partialD (n := 0) 0 (fun x => Real.cos (x 0)) x = -Real.sin (x 0) := by
    intro x
    unfold partialD
    rw [((hasFDerivAt_apply (𝕜 := ℝ) (0 : Fin 1) x).cos).fderiv]
    simp
  simp [h]

end AimProofs
