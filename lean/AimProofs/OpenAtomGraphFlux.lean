/- Copyright (C) 2026 Eric Brown -/
/-
Gauss flux for a vertical graph slab over a rectangular base, with graph
cap fluxes and four side fluxes written as parameter integrals.
-/
import AimProofs.OpenAtomBoxImage

open MeasureTheory Set
open AimProofs.OpenAtom
open AimProofs.Open (boxFlux)

namespace AimProofs.OpenAtom.GraphPatch

abbrev V3 := Fin 3 → ℝ

def areaVec (p q : V3 → ℝ) (ξ : V3) : V3 := fun k =>
  if k = 0 then -p ξ else if k = 1 then -q ξ else if k = 2 then 1 else 0

def dot3 (u v : V3) : ℝ := u 0 * v 0 + u 1 * v 1 + u 2 * v 2

def faceValue (Φ w : V3 → V3) (p q : V3 → ℝ) (i : Fin 3) (ξ : V3) : ℝ :=
  if i = 2 then dot3 (w (Φ ξ)) (areaVec p q ξ) else w (Φ ξ) i

def faceDomain (a b : V3) (i : Fin 3) : Set (Fin 2 → ℝ) :=
  Icc (a ∘ i.succAbove) (b ∘ i.succAbove)

noncomputable def sideFlux (Φ w : V3 → V3) (i : Fin 3) (a b : V3) (t : ℝ) : ℝ :=
  ∫ y in faceDomain a b i, w (Φ (i.insertNth t y)) i

noncomputable def capFlux (Φ w : V3 → V3) (p q : V3 → ℝ) (a b : V3) (t : ℝ) : ℝ :=
  ∫ y in faceDomain a b 2, dot3 (w (Φ (Fin.last 2 |>.insertNth t y)))
    (areaVec p q (Fin.last 2 |>.insertNth t y))

/-- The six oriented boundary contributions of a graph slab.  Directions 0 and 1 are the two pairs
of side walls; direction 2 is the upper and lower graph cap, with outward orientation supplied by
the `+ upper - lower` convention. -/
noncomputable def graphSlabBoundaryFlux (Φ w : V3 → V3) (p q : V3 → ℝ) (a b : V3) : ℝ :=
  (sideFlux Φ w 0 a b (b 0) - sideFlux Φ w 0 a b (a 0)) +
  (sideFlux Φ w 1 a b (b 1) - sideFlux Φ w 1 a b (a 1)) +
  (capFlux Φ w p q a b (b 2) - capFlux Φ w p q a b (a 2))

theorem pullFlux_graphCap {Φ w : V3 → V3} {p q : V3 → ℝ}
    (h0 : ∀ ξ k, cols Φ ξ 0 k = if k = 0 then 1 else if k = 2 then p ξ else 0)
    (h1 : ∀ ξ k, cols Φ ξ 1 k = if k = 1 then 1 else if k = 2 then q ξ else 0)
    (_h2 : ∀ ξ k, cols Φ ξ 2 k = if k = 2 then 1 else 0)
    (ξ : V3) :
    pullFlux Φ (w ∘ Φ) 2 ξ = dot3 (w (Φ ξ)) (areaVec p q ξ) := by
  rw [pullFlux, detCols_apply, Matrix.det_fin_three]
  simp [dot3, areaVec, h0, h1, Function.update]
  ring

theorem pullFlux_graphSide0 {Φ w : V3 → V3} {p q : V3 → ℝ}
    (_h0 : ∀ ξ k, cols Φ ξ 0 k = if k = 0 then 1 else if k = 2 then p ξ else 0)
    (h1 : ∀ ξ k, cols Φ ξ 1 k = if k = 1 then 1 else if k = 2 then q ξ else 0)
    (h2 : ∀ ξ k, cols Φ ξ 2 k = if k = 2 then 1 else 0)
    (ξ : V3) : pullFlux Φ (w ∘ Φ) 0 ξ = w (Φ ξ) 0 := by
  rw [pullFlux, detCols_apply, Matrix.det_fin_three]
  simp [h1, h2, Function.update]

theorem pullFlux_graphSide1 {Φ w : V3 → V3} {p q : V3 → ℝ}
    (h0 : ∀ ξ k, cols Φ ξ 0 k = if k = 0 then 1 else if k = 2 then p ξ else 0)
    (_h1 : ∀ ξ k, cols Φ ξ 1 k = if k = 1 then 1 else if k = 2 then q ξ else 0)
    (h2 : ∀ ξ k, cols Φ ξ 2 k = if k = 2 then 1 else 0)
    (ξ : V3) : pullFlux Φ (w ∘ Φ) 1 ξ = w (Φ ξ) 1 := by
  rw [pullFlux, detCols_apply, Matrix.det_fin_three]
  simp [h0, h2, Function.update]

theorem jac_graphSlab {Φ : V3 → V3} {p q : V3 → ℝ}
    (h0 : ∀ ξ k, cols Φ ξ 0 k = if k = 0 then 1 else if k = 2 then p ξ else 0)
    (h1 : ∀ ξ k, cols Φ ξ 1 k = if k = 1 then 1 else if k = 2 then q ξ else 0)
    (h2 : ∀ ξ k, cols Φ ξ 2 k = if k = 2 then 1 else 0)
    (ξ : V3) : jac Φ ξ = 1 := by
  rw [jac, detCols_apply, Matrix.det_fin_three]
  simp [h0, h1, h2]

theorem pullFlux_graphFace {Φ w : V3 → V3} {p q : V3 → ℝ}
    (h0 : ∀ ξ k, cols Φ ξ 0 k = if k = 0 then 1 else if k = 2 then p ξ else 0)
    (h1 : ∀ ξ k, cols Φ ξ 1 k = if k = 1 then 1 else if k = 2 then q ξ else 0)
    (h2 : ∀ ξ k, cols Φ ξ 2 k = if k = 2 then 1 else 0)
    (i : Fin 3) (ξ : V3) : pullFlux Φ (w ∘ Φ) i ξ = faceValue Φ w p q i ξ := by
  fin_cases i
  · simp [faceValue, pullFlux_graphSide0 h0 h1 h2 ξ]
  · simp [faceValue, pullFlux_graphSide1 h0 h1 h2 ξ]
  · simp [faceValue, pullFlux_graphCap h0 h1 h2 ξ]

theorem boxFlux_eq_graphSlabBoundary {Φ w : V3 → V3} {p q : V3 → ℝ}
    (h0 : ∀ ξ k, cols Φ ξ 0 k = if k = 0 then 1 else if k = 2 then p ξ else 0)
    (h1 : ∀ ξ k, cols Φ ξ 1 k = if k = 1 then 1 else if k = 2 then q ξ else 0)
    (h2 : ∀ ξ k, cols Φ ξ 2 k = if k = 2 then 1 else 0)
    (a b : V3) :
  boxFlux a b (pullFlux Φ (w ∘ Φ)) = graphSlabBoundaryFlux Φ w p q a b := by
  have hface : pullFlux Φ (w ∘ Φ) = faceValue Φ w p q := by
    funext i ξ
    exact pullFlux_graphFace h0 h1 h2 i ξ
  rw [hface]
  simp [AimProofs.Open.boxFlux, graphSlabBoundaryFlux, sideFlux, capFlux, faceDomain,
    faceValue, areaVec, dot3, Fin.sum_univ_succ]
  ; ring

/-- Gauss on the image of a box sheared vertically by a graph: the volume divergence equals
the flux through both graph caps and all four side walls.  The graph-cap area vector is
`(-p,-q,1)`, where `p,q` are the horizontal slopes encoded by the chart columns. -/
theorem graphSlab_gauss {Φ w : V3 → V3} {p q : V3 → ℝ}
    (hΦ : ContDiff ℝ 2 Φ) (hw : ContDiff ℝ 1 w)
    (h0 : ∀ ξ k, cols Φ ξ 0 k = if k = 0 then 1 else if k = 2 then p ξ else 0)
    (h1 : ∀ ξ k, cols Φ ξ 1 k = if k = 1 then 1 else if k = 2 then q ξ else 0)
    (h2 : ∀ ξ k, cols Φ ξ 2 k = if k = 2 then 1 else 0)
    (a b : V3) (hab : a ≤ b) :
    ∫ ξ in Icc a b, divg w (Φ ξ) = graphSlabBoundaryFlux Φ w p q a b := by
  calc
    ∫ ξ in Icc a b, divg w (Φ ξ)
        = ∫ ξ in Icc a b, jac Φ ξ * divg w (Φ ξ) := by
          apply setIntegral_congr_fun measurableSet_Icc
          intro ξ hξ
          change divg w (Φ ξ) = jac Φ ξ * divg w (Φ ξ)
          rw [jac_graphSlab h0 h1 h2]
          ring
    _ = boxFlux a b (pullFlux Φ (w ∘ Φ)) := image_gauss_pulled hΦ hw a b hab
    _ = graphSlabBoundaryFlux Φ w p q a b := boxFlux_eq_graphSlabBoundary h0 h1 h2 a b

abbrev V2 := Fin 2 → ℝ

def horizontalBase (ξ : V3) : V2 := fun i => ξ i.castSucc

def verticalUnit : V3 := Pi.single (Fin.last 2) 1

/-- The vertical shear whose lower and upper boundaries are the graph of `g` and its translate by the slab height. -/
def graphChart (g : V2 → ℝ) (ξ : V3) : V3 := ξ + g (horizontalBase ξ) • verticalUnit

noncomputable def graphSlope (g : V2 → ℝ) (ξ : V3) (i : Fin 2) : ℝ :=
  fderiv ℝ g (horizontalBase ξ) (Pi.single i 1)

noncomputable def horizontalBaseCLM : V3 →L[ℝ] V2 :=
  ContinuousLinearMap.pi fun i =>
    ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) (i.castSucc)

theorem horizontalBase_eq_clm : horizontalBase = horizontalBaseCLM := by
  funext ξ
  ext i
  rfl

theorem horizontalBase_single (i : Fin 3) :
    horizontalBaseCLM (Pi.single i 1) = fun j => if j.castSucc = i then 1 else 0 := by
  ext j
  simp [horizontalBaseCLM, ContinuousLinearMap.pi_apply, ContinuousLinearMap.proj_apply,
    Pi.single_apply]

theorem horizontalBase_single_zero :
    horizontalBaseCLM (Pi.single (0 : Fin 3) 1) = Pi.single (0 : Fin 2) 1 := by
  ext j
  fin_cases j <;> simp [horizontalBaseCLM]

theorem horizontalBase_single_one :
    horizontalBaseCLM (Pi.single (1 : Fin 3) 1) = Pi.single (1 : Fin 2) 1 := by
  ext j
  fin_cases j <;> simp [horizontalBaseCLM]

theorem horizontalBase_single_last :
    horizontalBaseCLM (Pi.single (2 : Fin 3) 1) = 0 := by
  ext j
  fin_cases j <;> simp [horizontalBaseCLM]

theorem fderiv_graphChart {g : V2 → ℝ} (hg : ContDiff ℝ 2 g) (ξ : V3) (v : V3) :
    fderiv ℝ (graphChart g) ξ v = v + (fderiv ℝ g (horizontalBase ξ) (horizontalBaseCLM v)) • verticalUnit := by
  have hb : DifferentiableAt ℝ horizontalBase ξ := by
    rw [horizontalBase_eq_clm]
    exact horizontalBaseCLM.differentiableAt
  have hs : DifferentiableAt ℝ (fun η : V3 => g (horizontalBase η)) ξ :=
    (hg.differentiable two_ne_zero _).comp ξ hb
  change fderiv ℝ (fun η : V3 => id η +
    ((fun ζ : V3 => g (horizontalBase ζ)) • fun _ : V3 => verticalUnit) η) ξ v = _
  rw [fderiv_fun_add differentiableAt_id (hs.smul (differentiableAt_const verticalUnit))]
  rw [fderiv_smul hs (differentiableAt_const verticalUnit)]
  simp only [fderiv_id, _root_.add_apply, ContinuousLinearMap.id_apply,
    ContinuousLinearMap.smulRight_apply, _root_.smul_apply]
  have hc : fderiv ℝ (fun η : V3 => g (horizontalBase η)) ξ v =
      fderiv ℝ g (horizontalBase ξ) (horizontalBaseCLM v) := by
    have hbd : fderiv ℝ horizontalBase ξ = horizontalBaseCLM := by
      rw [horizontalBase_eq_clm]
      exact horizontalBaseCLM.hasFDerivAt.fderiv
    rw [show (fun η : V3 => g (horizontalBase η)) = g ∘ horizontalBase from rfl,
      fderiv_comp ξ (hg.differentiable two_ne_zero _) hb, hbd]
    rfl
  rw [hc]
  simp [verticalUnit]

theorem graphChart_columns {g : V2 → ℝ} (hg : ContDiff ℝ 2 g) :
    (∀ ξ k, cols (graphChart g) ξ 0 k =
      if k = 0 then 1 else if k = 2 then graphSlope g ξ 0 else 0) ∧
    (∀ ξ k, cols (graphChart g) ξ 1 k =
      if k = 1 then 1 else if k = 2 then graphSlope g ξ 1 else 0) ∧
    (∀ ξ k, cols (graphChart g) ξ 2 k = if k = 2 then 1 else 0) := by
  refine ⟨?_, ?_, ?_⟩
  · intro ξ k
    rw [cols, fderiv_graphChart hg]
    simp [graphSlope, horizontalBase_single_zero]
    fin_cases k <;> simp [verticalUnit]
  · intro ξ k
    rw [cols, fderiv_graphChart hg]
    simp [graphSlope, horizontalBase_single_one]
    fin_cases k <;> simp [verticalUnit]
  · intro ξ k
    rw [cols, fderiv_graphChart hg]
    simp [horizontalBase_single_last, verticalUnit]
    fin_cases k <;> simp

theorem graphChart_contDiff {g : V2 → ℝ} (hg : ContDiff ℝ 2 g) :
    ContDiff ℝ 2 (graphChart g) := by
  have hb : ContDiff ℝ 2 horizontalBase := by
    rw [horizontalBase_eq_clm]
    exact horizontalBaseCLM.contDiff
  unfold graphChart
  exact contDiff_id.add ((hg.comp hb).smul contDiff_const)

def graphChartInv (g : V2 → ℝ) (ξ : V3) : V3 := ξ - g (horizontalBase ξ) • verticalUnit

theorem horizontalBase_graphChart (g : V2 → ℝ) (ξ : V3) :
    horizontalBase (graphChart g ξ) = horizontalBase ξ := by
  ext i
  fin_cases i <;> simp [horizontalBase, graphChart, verticalUnit]

theorem graphChartInv_left (g : V2 → ℝ) (ξ : V3) : graphChartInv g (graphChart g ξ) = ξ := by
  change (ξ + g (horizontalBase ξ) • verticalUnit) -
    g (horizontalBase (graphChart g ξ)) • verticalUnit = ξ
  rw [horizontalBase_graphChart]
  exact add_sub_cancel_right _ _

theorem graphChart_injective (g : V2 → ℝ) : Function.Injective (graphChart g) := by
  intro ξ η h
  have hinv := congrArg (graphChartInv g) h
  rw [graphChartInv_left, graphChartInv_left] at hinv
  exact hinv

/-- Gauss for a genuine `C²` graph slab over a rectangular base.  The boundary consists of the two graph caps
with oriented area vector `(-∂₁g,-∂₂g,1)`, plus the four side walls. -/
theorem graph_gauss {g : V2 → ℝ} (hg : ContDiff ℝ 2 g) (hw : ContDiff ℝ 1 w)
    (a b : V3) (hab : a ≤ b) :
    ∫ ξ in Icc a b, divg w (graphChart g ξ) =
      graphSlabBoundaryFlux (graphChart g) w (fun ξ => graphSlope g ξ 0)
        (fun ξ => graphSlope g ξ 1) a b := by
  have hc := graphChart_columns hg
  exact graphSlab_gauss (graphChart_contDiff hg) hw hc.1 hc.2.1 hc.2.2 a b hab

/-- The preceding result over the actual image region, with the surface terms written as graph parameter
integrals.  `image_gauss` supplies the change of variables and requires injectivity and positive Jacobian. -/
theorem graphImage_gauss {g : V2 → ℝ} (hg : ContDiff ℝ 2 g) (hw : ContDiff ℝ 1 w)
    (a b : V3) (hab : a ≤ b) :
    ∫ x in graphChart g '' Icc a b, divg w x =
      graphSlabBoundaryFlux (graphChart g) w (fun ξ => graphSlope g ξ 0)
        (fun ξ => graphSlope g ξ 1) a b := by
  have hc := graphChart_columns hg
  rw [image_gauss (graphChart_contDiff hg) hw a b hab
    (fun ξ hξ η hη h => graphChart_injective g h)
    (fun ξ hξ => by rw [jac_graphSlab hc.1 hc.2.1 hc.2.2]; norm_num)]
  exact boxFlux_eq_graphSlabBoundary hc.1 hc.2.1 hc.2.2 a b

end AimProofs.OpenAtom.GraphPatch
