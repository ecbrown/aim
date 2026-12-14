/- Copyright (C) 2026 Eric Brown -/
/-
A curved region on which the zero pulled-back flux condition holds for a stated mathematical field: the annular
sector `1 ≤ r ≤ √2`, `0 ≤ θ ≤ 1` in the plane and the field `cos(π r²)`.

The field is a mathematical example: it is not the density of any state shown here, and the sector is not a basin.
-/
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import AimProofs.OpenAtomAction

open MeasureTheory Set
open AimProofs.Open (boxFlux)

namespace AimProofs.OpenAtom

/-- Polar coordinates `(r, θ) ↦ (r cos θ, r sin θ)`. -/
noncomputable def polarMap : Vec 1 → Vec 1 :=
  fun ξ => ![ξ 0 * Real.cos (ξ 1), ξ 0 * Real.sin (ξ 1)]

/-- The field `cos(π (x² + y²))`. -/
noncomputable def ringField : Vec 1 → ℝ :=
  fun x => Real.cos (Real.pi * (x 0 ^ 2 + x 1 ^ 2))

/-- The lower corner `r = 1`, `θ = 0`. -/
def sectorLo : Vec 1 := ![1, 0]

/-- The upper corner `r = √2`, `θ = 1`. -/
noncomputable def sectorHi : Vec 1 := ![Real.sqrt 2, 1]

theorem sector_le : sectorLo ≤ sectorHi := by
  intro i
  fin_cases i
  · exact Real.one_le_sqrt.2 one_le_two
  · exact zero_le_one

theorem contDiff_polarMap : ContDiff ℝ 2 polarMap := by
  refine contDiff_pi.2 fun i => ?_
  have c0 : ContDiff ℝ 2 (fun ξ : Vec 1 => ξ 0) := contDiff_pi.1 contDiff_id (0 : Fin 2)
  have c1 : ContDiff ℝ 2 (fun ξ : Vec 1 => ξ 1) := contDiff_pi.1 contDiff_id (1 : Fin 2)
  fin_cases i
  · exact c0.mul (Real.contDiff_cos.comp c1)
  · exact c0.mul (Real.contDiff_sin.comp c1)

theorem contDiff_ringField : ContDiff ℝ 2 ringField := by
  have c0 : ContDiff ℝ 2 (fun ξ : Vec 1 => ξ 0) := contDiff_pi.1 contDiff_id (0 : Fin 2)
  have c1 : ContDiff ℝ 2 (fun ξ : Vec 1 => ξ 1) := contDiff_pi.1 contDiff_id (1 : Fin 2)
  exact Real.contDiff_cos.comp (contDiff_const.mul ((c0.pow 2).add (c1.pow 2)))

theorem cols_polarMap (ξ : Vec 1) :
    cols polarMap ξ 0 = ![Real.cos (ξ 1), Real.sin (ξ 1)]
      ∧ cols polarMap ξ 1 = ![-(ξ 0 * Real.sin (ξ 1)), ξ 0 * Real.cos (ξ 1)] := by
  have p : ∀ i : Fin 2, HasFDerivAt (fun y : Vec 1 => y i)
      (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 2 => ℝ) i) ξ := fun i => hasFDerivAt_apply i ξ
  have h0 := (p 0).mul (p 1).cos
  have h1 := (p 0).mul (p 1).sin
  have d : ∀ i, DifferentiableAt ℝ (fun y => polarMap y i) ξ :=
    fun i => (contDiff_pi.1 contDiff_polarMap i).differentiable two_ne_zero ξ
  have e : fderiv ℝ polarMap ξ = ContinuousLinearMap.pi fun i => fderiv ℝ (fun y => polarMap y i) ξ :=
    (hasFDerivAt_pi.2 fun i => (d i).hasFDerivAt).fderiv
  have f0 : fderiv ℝ (fun y => polarMap y 0) ξ = _ := h0.fderiv
  have f1 : fderiv ℝ (fun y => polarMap y 1) ξ = _ := h1.fderiv
  constructor
  · funext k
    unfold cols
    rw [e, ContinuousLinearMap.pi_apply]
    fin_cases k
    · change fderiv ℝ (fun y => polarMap y 0) ξ (Pi.single 0 1) = Real.cos (ξ 1)
      rw [f0]
      simp
    · change fderiv ℝ (fun y => polarMap y 1) ξ (Pi.single 0 1) = Real.sin (ξ 1)
      rw [f1]
      simp
  · funext k
    unfold cols
    rw [e, ContinuousLinearMap.pi_apply]
    fin_cases k
    · change fderiv ℝ (fun y => polarMap y 0) ξ (Pi.single 1 1) = -(ξ 0 * Real.sin (ξ 1))
      rw [f0]
      simp
    · change fderiv ℝ (fun y => polarMap y 1) ξ (Pi.single 1 1) = ξ 0 * Real.cos (ξ 1)
      rw [f1]
      simp

theorem jac_polarMap (ξ : Vec 1) : jac polarMap ξ = ξ 0 := by
  unfold jac
  rw [detCols_apply, Matrix.det_fin_two]
  simp only [Matrix.of_apply, (cols_polarMap ξ).1, (cols_polarMap ξ).2, Matrix.cons_val_zero, Matrix.cons_val_one]
  linear_combination (ξ 0) * Real.sin_sq_add_cos_sq (ξ 1)

theorem gradVec_ringField (x : Vec 1) :
    gradVec ringField x = fun k => -Real.sin (Real.pi * (x 0 ^ 2 + x 1 ^ 2)) * (Real.pi * (2 * x k)) := by
  funext k
  have p : ∀ i : Fin 2, HasFDerivAt (fun y : Vec 1 => y i)
      (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 2 => ℝ) i) x := fun i => hasFDerivAt_apply i x
  have h := ((((p 0).pow 2).add ((p 1).pow 2)).const_mul Real.pi).cos
  have f : fderiv ℝ ringField x = _ := h.fderiv
  unfold gradVec partialD
  rw [f]
  fin_cases k <;> simp

/-- The gradient of the field along the polar map is a multiple of the radial column. -/
theorem gradVec_ringField_polar (ξ : Vec 1) :
    gradVec ringField (polarMap ξ)
      = (-Real.sin (Real.pi * ξ 0 ^ 2) * (Real.pi * (2 * ξ 0))) • cols polarMap ξ 0 := by
  have r : polarMap ξ 0 ^ 2 + polarMap ξ 1 ^ 2 = ξ 0 ^ 2 := by
    change (ξ 0 * Real.cos (ξ 1)) ^ 2 + (ξ 0 * Real.sin (ξ 1)) ^ 2 = ξ 0 ^ 2
    linear_combination (ξ 0 ^ 2) * Real.sin_sq_add_cos_sq (ξ 1)
  rw [gradVec_ringField, r, (cols_polarMap ξ).1]
  funext k
  fin_cases k
  · change _ * (Real.pi * (2 * (ξ 0 * Real.cos (ξ 1)))) = _ * Real.cos (ξ 1)
    ring
  · change _ * (Real.pi * (2 * (ξ 0 * Real.sin (ξ 1)))) = _ * Real.sin (ξ 1)
    ring

/-- The gradient of `cos(π r²)` has zero flux through all four sides of the sector. -/
theorem sector_zero_flux : ZeroPullFlux polarMap (gradVec ringField ∘ polarMap) sectorLo sectorHi := by
  have side : ∀ ξ : Vec 1, pullFlux polarMap (gradVec ringField ∘ polarMap) 1 ξ = 0 := by
    intro ξ
    refine pullFlux_eq_zero_of_tangent _ _ 1 ξ (fun _ => -Real.sin (Real.pi * ξ 0 ^ 2) * (Real.pi * (2 * ξ 0))) ?_
    rw [show Finset.univ.erase (1 : Fin (1 + 1)) = {0} by decide, Finset.sum_singleton]
    exact gradVec_ringField_polar ξ
  have ring' : ∀ ξ : Vec 1, Real.sin (Real.pi * ξ 0 ^ 2) = 0 →
      pullFlux polarMap (gradVec ringField ∘ polarMap) 0 ξ = 0 := by
    intro ξ h
    unfold pullFlux
    rw [Function.comp_apply, gradVec_ringField_polar, h, neg_zero, zero_mul, zero_smul, detCols_eq_detRowAlternating]
    exact (Matrix.detRowAlternating (R := ℝ) (n := Fin (1 + 1))).map_update_zero _ _
  intro i y _
  fin_cases i
  · constructor
    · refine ring' _ ?_
      have : (Fin.insertNth (α := fun _ => ℝ) (0 : Fin (1 + 1)) (sectorLo 0) y) 0 = 1 := by
        rw [Fin.insertNth_apply_same]
        rfl
      change Real.sin (Real.pi * (Fin.insertNth (α := fun _ => ℝ) (0 : Fin (1 + 1)) (sectorLo 0) y) 0 ^ 2) = 0
      rw [this, one_pow, mul_one, Real.sin_pi]
    · refine ring' _ ?_
      have : (Fin.insertNth (α := fun _ => ℝ) (0 : Fin (1 + 1)) (sectorHi 0) y) 0 = Real.sqrt 2 := by
        rw [Fin.insertNth_apply_same]
        rfl
      change Real.sin (Real.pi * (Fin.insertNth (α := fun _ => ℝ) (0 : Fin (1 + 1)) (sectorHi 0) y) 0 ^ 2) = 0
      rw [this, Real.sq_sqrt zero_le_two, mul_comm, Real.sin_two_pi]
  · exact ⟨side _, side _⟩

theorem sector_injective : InjOn polarMap (Icc sectorLo sectorHi) := by
  intro x hx y hy h
  have rx : 1 ≤ x 0 := hx.1 0
  have ry : 1 ≤ y 0 := hy.1 0
  have h0 : x 0 * Real.cos (x 1) = y 0 * Real.cos (y 1) := congrFun h 0
  have h1 : x 0 * Real.sin (x 1) = y 0 * Real.sin (y 1) := congrFun h 1
  have sq : x 0 ^ 2 = y 0 ^ 2 := by
    have : (x 0 * Real.cos (x 1)) ^ 2 + (x 0 * Real.sin (x 1)) ^ 2
        = (y 0 * Real.cos (y 1)) ^ 2 + (y 0 * Real.sin (y 1)) ^ 2 := by rw [h0, h1]
    linear_combination this - (x 0 ^ 2) * Real.sin_sq_add_cos_sq (x 1)
      + (y 0 ^ 2) * Real.sin_sq_add_cos_sq (y 1)
  have r : x 0 = y 0 := (pow_left_inj₀ (by linarith) (by linarith) two_ne_zero).1 sq
  rw [r] at h0
  have c : Real.cos (x 1) = Real.cos (y 1) := mul_left_cancel₀ (by linarith : y 0 ≠ 0) h0
  have mem : ∀ z : Vec 1, z ∈ Icc sectorLo sectorHi → z 1 ∈ Icc 0 Real.pi := by
    intro z hz
    have l : (0 : ℝ) ≤ z 1 := hz.1 1
    have u : z 1 ≤ 1 := hz.2 1
    exact ⟨l, by linarith [Real.two_le_pi]⟩
  have t : x 1 = y 1 := Real.injOn_cos (mem x hx) (mem y hy) c
  funext k
  fin_cases k
  · exact r
  · exact t

/-- **A curved zero-flux region exists**: the integral of the Laplacian of `cos(π r²)` over the annular sector
itself is zero, while the field is not constant on it. -/
theorem sector_integral_lap_eq_zero :
    ∫ x in polarMap '' Icc sectorLo sectorHi, divg (gradVec ringField) x = 0 := by
  have pos : ∀ ξ ∈ Icc sectorLo sectorHi, 0 ≤ jac polarMap ξ := by
    intro ξ hξ
    have : (1 : ℝ) ≤ ξ 0 := hξ.1 0
    rw [jac_polarMap]
    linarith
  rw [image_gauss contDiff_polarMap (contDiff_gradVec contDiff_ringField) _ _ sector_le sector_injective pos]
  exact boxFlux_eq_zero_of_faces _ _ _ sector_zero_flux

theorem sector_field_not_constant :
    ∃ x ∈ polarMap '' Icc sectorLo sectorHi, ∃ y ∈ polarMap '' Icc sectorLo sectorHi, ringField x ≠ ringField y := by
  have mem : ∀ r : ℝ, 1 ≤ r → r ≤ Real.sqrt 2 → ![r, 0] ∈ Icc sectorLo sectorHi := by
    intro r h1 h2
    constructor <;> intro i <;> fin_cases i
    · exact h1
    · exact le_rfl
    · exact h2
    · exact zero_le_one
  have val : ∀ r : ℝ, ringField (polarMap ![r, 0]) = Real.cos (Real.pi * r ^ 2) := by
    intro r
    simp [ringField, polarMap]
  have s32 : Real.sqrt (3 / 2) ≤ Real.sqrt 2 := Real.sqrt_le_sqrt (by norm_num)
  have l32 : 1 ≤ Real.sqrt (3 / 2) := Real.one_le_sqrt.2 (by norm_num)
  refine ⟨_, mem_image_of_mem _ (mem 1 le_rfl (Real.one_le_sqrt.2 one_le_two)), _,
    mem_image_of_mem _ (mem _ l32 s32), ?_⟩
  rw [val, val, one_pow, mul_one, Real.cos_pi, Real.sq_sqrt (by norm_num)]
  have : Real.cos (Real.pi * (3 / 2)) = 0 := by
    rw [show Real.pi * (3 / 2) = Real.pi / 2 + Real.pi by ring, Real.cos_add_pi, Real.cos_pi_div_two, neg_zero]
  rw [this]
  norm_num

end AimProofs.OpenAtom
