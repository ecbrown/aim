/- Copyright (C) 2026 Eric Brown -/
/-
Gauss' theorem on the image of a rectangular box under a twice continuously differentiable map, in coordinates
pulled back to the box.

For a map `Φ` of `ℝ^(n+1)` to itself and a vector `W` given at the points of the box, `pullFlux Φ W i` is the
determinant of the Jacobian matrix of `Φ` with its column `i` replaced by `W`. By Cramer's rule it is the
component `i` of (adjugate of the Jacobian) times `W`. Its integrals over the two faces `ξ_i = a_i, b_i` are what
`boxFlux` adds up.

No surface measure is defined and nothing here identifies a face integral of `pullFlux` with a surface integral of
`w · n` over the image of the face (Nanson's formula). The map may fold or degenerate; only the statements about
the image set assume that it is injective on the box with non-negative Jacobian determinant. A smooth image of a
box is not an atomic basin: it is chosen in advance and is not built from a density.
-/
import Mathlib.Analysis.Calculus.FDeriv.Symmetric
import Mathlib.Analysis.Calculus.FDeriv.Analytic
import Mathlib.LinearAlgebra.Matrix.Adjugate
import Mathlib.MeasureTheory.Function.Jacobian
import AimProofs.BoxFlux
import AimProofs.OpenRegion

open MeasureTheory Set Matrix
open AimProofs.Open (boxFlux)

namespace AimProofs.OpenAtom

variable {n : ℕ}

/-- Points and vectors in Cartesian coordinates. -/
abbrev Vec (n : ℕ) := Fin (n + 1) → ℝ

/-- The determinant of `n+1` column vectors, as a continuous multilinear map. -/
noncomputable def detCols : ContinuousMultilinearMap ℝ (fun _ : Fin (n + 1) => Vec n) ℝ :=
  ∑ σ : Equiv.Perm (Fin (n + 1)), ((Equiv.Perm.sign σ : ℤ) : ℝ) •
    (ContinuousMultilinearMap.mkPiAlgebra ℝ (Fin (n + 1)) ℝ).compContinuousLinearMap
      (fun i => ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin (n + 1) => ℝ) (σ i))

theorem detCols_apply (c : Fin (n + 1) → Vec n) : detCols c = (Matrix.of fun k i => c i k).det := by
  rw [Matrix.det_apply]
  unfold detCols
  rw [_root_.sum_apply]
  refine Finset.sum_congr rfl fun σ _ => ?_
  rw [_root_.smul_apply, ContinuousMultilinearMap.compContinuousLinearMap_apply,
    ContinuousMultilinearMap.mkPiAlgebra_apply, Units.smul_def, zsmul_eq_mul, smul_eq_mul]
  rfl

theorem detCols_eq_detRowAlternating (c : Fin (n + 1) → Vec n) :
    detCols c = Matrix.detRowAlternating (R := ℝ) (n := Fin (n + 1)) c := by
  rw [detCols_apply, ← Matrix.det_transpose]
  rfl

/-- Column `i` of the Jacobian matrix of `Φ`. -/
noncomputable def cols (Φ : Vec n → Vec n) (ξ : Vec n) : Fin (n + 1) → Vec n :=
  fun i => fderiv ℝ Φ ξ (Pi.single i 1)

/-- The Jacobian determinant of `Φ`. -/
noncomputable def jac (Φ : Vec n → Vec n) (ξ : Vec n) : ℝ :=
  detCols (cols Φ ξ)

/-- The Jacobian determinant with column `i` replaced by `W ξ`: component `i` of the pulled-back flux of `W`. -/
noncomputable def pullFlux (Φ W : Vec n → Vec n) (i : Fin (n + 1)) (ξ : Vec n) : ℝ :=
  detCols (Function.update (cols Φ ξ) i (W ξ))

/-- The divergence of a vector field on `ℝ^(n+1)`. -/
noncomputable def divg (w : Vec n → Vec n) (x : Vec n) : ℝ :=
  ∑ k, fderiv ℝ w x (Pi.single k 1) k

theorem pullFlux_eq_cramer (Φ W : Vec n → Vec n) (i : Fin (n + 1)) (ξ : Vec n) :
    pullFlux Φ W i ξ = Matrix.cramer (Matrix.of fun k j => cols Φ ξ j k) (W ξ) i := by
  rw [Matrix.cramer_apply]
  unfold pullFlux
  rw [detCols_apply]
  congr 1
  ext k j
  by_cases h : j = i
  · subst h
    simp
  · simp [h]

/-- Cramer's rule: the pulled-back flux components rebuild the vector from the Jacobian columns. -/
theorem sum_pullFlux_smul_cols (Φ W : Vec n → Vec n) (ξ : Vec n) :
    ∑ i, pullFlux Φ W i ξ • cols Φ ξ i = jac Φ ξ • W ξ := by
  have h := Matrix.mulVec_cramer (Matrix.of fun k j => cols Φ ξ j k) (W ξ)
  unfold jac
  rw [detCols_apply, ← h]
  funext k
  rw [Finset.sum_apply]
  unfold Matrix.mulVec dotProduct
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [pullFlux_eq_cramer, Pi.smul_apply, smul_eq_mul, mul_comm]
  rfl

/-- Applying a linear map to one column at a time and adding gives the trace times the determinant. -/
theorem sum_detCols_update_clm (c : Fin (n + 1) → Vec n) (L : Vec n →L[ℝ] Vec n) :
    ∑ i, detCols (Function.update c i (L (c i))) = (∑ k, L (Pi.single k 1) k) * detCols c := by
  set A : Matrix (Fin (n + 1)) (Fin (n + 1)) ℝ := Matrix.of fun k j => c j k with hA
  set M : Matrix (Fin (n + 1)) (Fin (n + 1)) ℝ := LinearMap.toMatrix' (L : Vec n →ₗ[ℝ] Vec n) with hM
  have hL : ∀ v, L v = M *ᵥ v := by
    intro v
    rw [hM, LinearMap.toMatrix'_mulVec]
    rfl
  have one : ∀ i, detCols (Function.update c i (L (c i))) = (A.adjugate * (M * A)) i i := by
    intro i
    have e : detCols (Function.update c i (L (c i))) = Matrix.cramer A (L (c i)) i := by
      rw [Matrix.cramer_apply, detCols_apply]
      congr 1
      ext k j
      by_cases h : j = i
      · subst h
        simp
      · simp [h, hA]
    rw [e, Matrix.cramer_eq_adjugate_mulVec, hL]
    rfl
  have tr : (∑ k, L (Pi.single k 1) k) = M.trace := by
    unfold Matrix.trace
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [Matrix.diag_apply, hM, LinearMap.toMatrix'_apply]
    rfl
  simp only [one]
  change (A.adjugate * (M * A)).trace = _
  rw [Matrix.trace_mul_comm, Matrix.mul_assoc, Matrix.mul_adjugate, Matrix.mul_smul, Matrix.mul_one,
    Matrix.trace_smul, tr, smul_eq_mul, detCols_apply, mul_comm]

theorem contDiff_cols {Φ : Vec n → Vec n} (hΦ : ContDiff ℝ 2 Φ) (i : Fin (n + 1)) :
    ContDiff ℝ 1 (fun ξ => cols Φ ξ i) :=
  (hΦ.fderiv_right (m := 1) (by norm_num)).clm_apply contDiff_const

theorem contDiff_jac {Φ : Vec n → Vec n} (hΦ : ContDiff ℝ 2 Φ) : ContDiff ℝ 1 (jac Φ) :=
  (detCols (n := n)).contDiff.comp (contDiff_pi.2 fun i => contDiff_cols hΦ i)

theorem contDiff_update_cols {Φ W : Vec n → Vec n} (hΦ : ContDiff ℝ 2 Φ) (hW : ContDiff ℝ 1 W)
    (i : Fin (n + 1)) : ContDiff ℝ 1 (fun ξ => Function.update (cols Φ ξ) i (W ξ)) := by
  refine contDiff_pi.2 fun j => ?_
  by_cases h : j = i
  · subst h
    simpa using hW
  · simpa [h] using contDiff_cols hΦ j

theorem contDiff_pullFlux {Φ W : Vec n → Vec n} (hΦ : ContDiff ℝ 2 Φ) (hW : ContDiff ℝ 1 W)
    (i : Fin (n + 1)) : ContDiff ℝ 1 (pullFlux Φ W i) :=
  (detCols (n := n)).contDiff.comp (contDiff_update_cols hΦ hW i)

/-- Derivative of a determinant of differentiable columns: differentiate one column at a time. -/
theorem fderiv_detCols {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] (g : E → Fin (n + 1) → Vec n) (x : E)
    (hg : ∀ j, DifferentiableAt ℝ (fun y => g y j) x) (h : E) :
    fderiv ℝ (fun y => detCols (g y)) x h
      = ∑ j, detCols (Function.update (g x) j (fderiv ℝ (fun y => g y j) x h)) := by
  have hg' : HasFDerivAt g (ContinuousLinearMap.pi fun j => fderiv ℝ (fun y => g y j) x) x :=
    hasFDerivAt_pi.2 fun j => (hg j).hasFDerivAt
  have hd := ((detCols (n := n)).hasFDerivAt (g x)).comp x hg'
  rw [show (fun y => detCols (g y)) = (⇑(detCols (n := n)) ∘ g) from rfl, hd.fderiv,
    ContinuousLinearMap.comp_apply, ContinuousMultilinearMap.linearDeriv_apply]
  rfl

/-- Mixed second derivatives of `Φ` commute. -/
theorem fderiv_cols_comm {Φ : Vec n → Vec n} (hΦ : ContDiff ℝ 2 Φ) (ξ : Vec n) (i j : Fin (n + 1)) :
    fderiv ℝ (fun y => cols Φ y j) ξ (Pi.single i 1) = fderiv ℝ (fun y => cols Φ y i) ξ (Pi.single j 1) := by
  have hd : DifferentiableAt ℝ (fderiv ℝ Φ) ξ :=
    (hΦ.fderiv_right (m := 1) (by norm_num)).differentiable one_ne_zero ξ
  have e : ∀ v w : Vec n, fderiv ℝ (fun y => fderiv ℝ Φ y v) ξ w = fderiv ℝ (fderiv ℝ Φ) ξ w v := by
    intro v w
    rw [fderiv_clm_apply hd (differentiableAt_const _)]
    simp
  have sym : IsSymmSndFDerivAt ℝ Φ ξ := hΦ.contDiffAt.isSymmSndFDerivAt (by simp)
  unfold cols
  rw [e, e]
  exact sym _ _

/-- **The Piola identity with a vector.** The divergence of the pulled-back flux of `W` only differentiates `W`:
all second derivatives of `Φ` cancel. -/
theorem sum_partialD_pullFlux {Φ W : Vec n → Vec n} (hΦ : ContDiff ℝ 2 Φ) (hW : ContDiff ℝ 1 W) (ξ : Vec n) :
    ∑ i, partialD i (pullFlux Φ W i) ξ
      = ∑ i, detCols (Function.update (cols Φ ξ) i (fderiv ℝ W ξ (Pi.single i 1))) := by
  set c := cols Φ ξ with hc
  set H : Fin (n + 1) → Fin (n + 1) → Vec n :=
    fun j i => fderiv ℝ (fun y => cols Φ y j) ξ (Pi.single i 1) with hH
  set T : Fin (n + 1) → Fin (n + 1) → ℝ :=
    fun i j => if j = i then 0 else detCols (Function.update (Function.update c i (W ξ)) j (H j i)) with hT
  have one : ∀ i, partialD i (pullFlux Φ W i) ξ
      = detCols (Function.update c i (fderiv ℝ W ξ (Pi.single i 1))) + ∑ j, T i j := by
    intro i
    have dg : ∀ j, DifferentiableAt ℝ (fun y => Function.update (cols Φ y) i (W y) j) ξ :=
      fun j => (contDiff_pi.1 (contDiff_update_cols hΦ hW i) j).differentiable one_ne_zero ξ
    unfold partialD
    change fderiv ℝ (fun y => detCols (Function.update (cols Φ y) i (W y))) ξ (Pi.single i 1) = _
    rw [fderiv_detCols _ ξ dg]
    have term : ∀ j, detCols (Function.update (Function.update (cols Φ ξ) i (W ξ)) j
          (fderiv ℝ (fun y => Function.update (cols Φ y) i (W y) j) ξ (Pi.single i 1)))
        = (if j = i then detCols (Function.update c i (fderiv ℝ W ξ (Pi.single i 1))) else 0) + T i j := by
      intro j
      by_cases h : j = i
      · subst h
        have : (fun y => Function.update (cols Φ y) j (W y) j) = W := by
          funext y
          simp
        simp [hT, hc]
      · have : (fun y => Function.update (cols Φ y) i (W y) j) = fun y => cols Φ y j := by
          funext y
          simp [h]
        simp [hT, h, hc, hH]
    simp only [term, Finset.sum_add_distrib, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
  have anti : ∀ i j, T j i = -T i j := by
    intro i j
    by_cases h : j = i
    · subst h
      simp [hT]
    have h' : i ≠ j := fun e => h e.symm
    have sw : Function.update (Function.update c j (W ξ)) i (H i j)
        = (Function.update (Function.update c i (W ξ)) j (H j i)) ∘ Equiv.swap i j := by
      have sym : H i j = H j i := fderiv_cols_comm hΦ ξ j i
      funext k
      rw [Function.comp_apply]
      by_cases hki : k = i
      · subst hki
        rw [Equiv.swap_apply_left]
        simp [sym]
      by_cases hkj : k = j
      · subst hkj
        rw [Equiv.swap_apply_right]
        simp [h, h']
      rw [Equiv.swap_apply_of_ne_of_ne hki hkj]
      simp [hki, hkj]
    simp only [hT, ite_eq_right h, ite_eq_right h']
    rw [sw, detCols_eq_detRowAlternating, detCols_eq_detRowAlternating]
    exact (Matrix.detRowAlternating (R := ℝ) (n := Fin (n + 1))).map_swap _ h'
  have zero : ∑ i, ∑ j, T i j = 0 := by
    have : ∑ i, ∑ j, T i j = -∑ i, ∑ j, T i j := by
      conv_lhs => rw [Finset.sum_comm]
      rw [← Finset.sum_neg_distrib]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [← Finset.sum_neg_distrib]
      exact Finset.sum_congr rfl fun j _ => anti i j
    linarith
  simp only [one, Finset.sum_add_distrib, zero, add_zero]

/-- **The Piola identity for a field of space.** The divergence on the box of the pulled-back flux of `w ∘ Φ` is
the Jacobian determinant times the divergence of `w` at the image point. -/
theorem sum_partialD_pullFlux_comp {Φ w : Vec n → Vec n} (hΦ : ContDiff ℝ 2 Φ) (hw : ContDiff ℝ 1 w)
    (ξ : Vec n) : ∑ i, partialD i (pullFlux Φ (w ∘ Φ) i) ξ = jac Φ ξ * divg w (Φ ξ) := by
  rw [sum_partialD_pullFlux hΦ (hw.comp (hΦ.of_le (by norm_num)))]
  have d : ∀ i, fderiv ℝ (w ∘ Φ) ξ (Pi.single i 1) = fderiv ℝ w (Φ ξ) (cols Φ ξ i) := by
    intro i
    rw [fderiv_comp ξ (hw.differentiable one_ne_zero _) (hΦ.differentiable two_ne_zero _)]
    rfl
  simp only [d]
  rw [sum_detCols_update_clm, mul_comm]
  rfl

/-- Product form: a scalar of space times the pulled-back flux of a vector given on the box. -/
theorem sum_partialD_mul_pullFlux {Φ W : Vec n → Vec n} {f : Vec n → ℝ} (hΦ : ContDiff ℝ 2 Φ)
    (hW : ContDiff ℝ 1 W) (hf : ContDiff ℝ 1 f) (ξ : Vec n) :
    ∑ i, partialD i (fun y => f (Φ y) * pullFlux Φ W i y) ξ
      = jac Φ ξ * fderiv ℝ f (Φ ξ) (W ξ)
        + f (Φ ξ) * ∑ i, detCols (Function.update (cols Φ ξ) i (fderiv ℝ W ξ (Pi.single i 1))) := by
  have df : DifferentiableAt ℝ (fun y => f (Φ y)) ξ :=
    (hf.comp (hΦ.of_le (by norm_num))).differentiable one_ne_zero ξ
  have one : ∀ i, partialD i (fun y => f (Φ y) * pullFlux Φ W i y) ξ
      = fderiv ℝ f (Φ ξ) (pullFlux Φ W i ξ • cols Φ ξ i) + f (Φ ξ) * partialD i (pullFlux Φ W i) ξ := by
    intro i
    unfold partialD
    rw [fderiv_fun_mul df ((contDiff_pullFlux hΦ hW i).differentiable one_ne_zero ξ)]
    have : fderiv ℝ (fun y => f (Φ y)) ξ (Pi.single i 1) = fderiv ℝ f (Φ ξ) (cols Φ ξ i) := by
      rw [show (fun y => f (Φ y)) = f ∘ Φ from rfl,
        fderiv_comp ξ (hf.differentiable one_ne_zero _) (hΦ.differentiable two_ne_zero _)]
      rfl
    rw [_root_.add_apply, _root_.smul_apply, _root_.smul_apply, this, map_smul]
    simp only [smul_eq_mul]
    ring
  simp only [one, Finset.sum_add_distrib]
  rw [← map_sum, sum_pullFlux_smul_cols, map_smul, smul_eq_mul, ← Finset.mul_sum, sum_partialD_pullFlux hΦ hW]

/-- Gauss' theorem on a box for continuously differentiable components. -/
theorem box_gauss (F : Fin (n + 1) → Vec n → ℝ) (hF : ∀ i, ContDiff ℝ 1 (F i)) (a b : Vec n) (hab : a ≤ b) :
    ∫ ξ in Icc a b, ∑ i, partialD i (F i) ξ = boxFlux a b F :=
  integral_divergence_of_hasFDerivAt_off_countable' a b hab F (fun i ξ => fderiv ℝ (F i) ξ) ∅ countable_empty
    (fun i => (hF i).continuous.continuousOn)
    (fun ξ _ i => ((hF i).differentiable one_ne_zero ξ).hasFDerivAt)
    ((continuous_finsetSum _ fun i _ =>
      ((hF i).continuous_fderiv one_ne_zero).clm_apply continuous_const).integrableOn_Icc)

theorem continuous_divg {w : Vec n → Vec n} (hw : ContDiff ℝ 1 w) : Continuous (divg w) :=
  continuous_finsetSum _ fun k _ =>
    (continuous_apply k).comp ((hw.continuous_fderiv one_ne_zero).clm_apply continuous_const)

/-- **Gauss' theorem on a smooth image of a box, pulled back to the box.** -/
theorem image_gauss_pulled {Φ w : Vec n → Vec n} (hΦ : ContDiff ℝ 2 Φ) (hw : ContDiff ℝ 1 w)
    (a b : Vec n) (hab : a ≤ b) :
    ∫ ξ in Icc a b, jac Φ ξ * divg w (Φ ξ) = boxFlux a b (pullFlux Φ (w ∘ Φ)) := by
  rw [← box_gauss _ (fun i => contDiff_pullFlux hΦ (hw.comp (hΦ.of_le (by norm_num))) i) a b hab]
  simp only [sum_partialD_pullFlux_comp hΦ hw]

theorem det_fderiv_eq_jac (Φ : Vec n → Vec n) (ξ : Vec n) : (fderiv ℝ Φ ξ).det = jac Φ ξ := by
  unfold jac
  rw [detCols_apply, ContinuousLinearMap.det, ← LinearMap.det_toMatrix']
  congr 1

/-- Change of variables: where `Φ` is injective on the box with non-negative Jacobian determinant, integrals over
the image set are integrals over the box with the weight `jac Φ`. -/
theorem integral_image_box {Φ : Vec n → Vec n} (hΦ : Differentiable ℝ Φ) (a b : Vec n)
    (hinj : InjOn Φ (Icc a b)) (hpos : ∀ ξ ∈ Icc a b, 0 ≤ jac Φ ξ) (g : Vec n → ℝ) :
    ∫ x in Φ '' Icc a b, g x = ∫ ξ in Icc a b, jac Φ ξ * g (Φ ξ) := by
  rw [integral_image_eq_integral_abs_det_fderiv_smul volume measurableSet_Icc
    (fun ξ _ => (hΦ ξ).hasFDerivAt.hasFDerivWithinAt) hinj g]
  refine setIntegral_congr_fun measurableSet_Icc fun ξ hξ => ?_
  rw [det_fderiv_eq_jac, abs_of_nonneg (hpos ξ hξ), smul_eq_mul]

/-- **Gauss' theorem on the image set** of a box: the integral of the divergence over the set `Φ '' [a,b]` is the
pulled-back flux through the faces of the box. -/
theorem image_gauss {Φ w : Vec n → Vec n} (hΦ : ContDiff ℝ 2 Φ) (hw : ContDiff ℝ 1 w) (a b : Vec n) (hab : a ≤ b)
    (hinj : InjOn Φ (Icc a b)) (hpos : ∀ ξ ∈ Icc a b, 0 ≤ jac Φ ξ) :
    ∫ x in Φ '' Icc a b, divg w x = boxFlux a b (pullFlux Φ (w ∘ Φ)) := by
  rw [integral_image_box (hΦ.differentiable two_ne_zero) a b hinj hpos, image_gauss_pulled hΦ hw a b hab]

/-- The pulled-back flux of `W` vanishes on both faces of the box in every coordinate direction. -/
def ZeroPullFlux (Φ W : Vec n → Vec n) (a b : Vec n) : Prop :=
  ∀ i : Fin (n + 1), ∀ y ∈ Icc (a ∘ i.succAbove) (b ∘ i.succAbove),
    pullFlux Φ W i (i.insertNth (a i) y) = 0 ∧ pullFlux Φ W i (i.insertNth (b i) y) = 0

theorem boxFlux_eq_zero_of_faces (F : Fin (n + 1) → Vec n → ℝ) (a b : Vec n)
    (h : ∀ i : Fin (n + 1), ∀ y ∈ Icc (a ∘ i.succAbove) (b ∘ i.succAbove),
      F i (i.insertNth (a i) y) = 0 ∧ F i (i.insertNth (b i) y) = 0) : boxFlux a b F = 0 := by
  unfold boxFlux
  refine Finset.sum_eq_zero fun i _ => ?_
  rw [setIntegral_eq_zero_of_forall_eq_zero fun y hy => (h i y hy).2,
    setIntegral_eq_zero_of_forall_eq_zero fun y hy => (h i y hy).1, sub_zero]

/-- A vector tangent to a face (a combination of the other Jacobian columns) has no pulled-back flux through it. -/
theorem pullFlux_eq_zero_of_tangent (Φ W : Vec n → Vec n) (i : Fin (n + 1)) (ξ : Vec n)
    (c : Fin (n + 1) → ℝ) (h : W ξ = ∑ j ∈ Finset.univ.erase i, c j • cols Φ ξ j) : pullFlux Φ W i ξ = 0 := by
  unfold pullFlux
  rw [h, detCols_eq_detRowAlternating, AlternatingMap.map_update_sum]
  refine Finset.sum_eq_zero fun j hj => ?_
  have hne : j ≠ i := (Finset.mem_erase.1 hj).1
  rw [AlternatingMap.map_update_smul, AlternatingMap.map_update_self _ _ hne.symm, smul_zero]

/-- Zero pulled-back flux of `w ∘ Φ` on the faces makes the weighted integral of its divergence vanish. -/
theorem image_integral_divg_eq_zero {Φ w : Vec n → Vec n} (hΦ : ContDiff ℝ 2 Φ) (hw : ContDiff ℝ 1 w)
    (a b : Vec n) (hab : a ≤ b) (hflux : ZeroPullFlux Φ (w ∘ Φ) a b) :
    ∫ ξ in Icc a b, jac Φ ξ * divg w (Φ ξ) = 0 := by
  rw [image_gauss_pulled hΦ hw a b hab]
  exact boxFlux_eq_zero_of_faces _ a b hflux

end AimProofs.OpenAtom
