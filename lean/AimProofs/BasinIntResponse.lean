/- Copyright (C) 2026 Eric Brown -/
/-
Responses over moving regions: the derivative, in a parameter, of the integral of a parameter-dependent function over
a region carried by a flow is the part from the function with the region held plus the part from the region with the
function held. The parameter is the flow time, and the field that carries the region does not depend on it. The part
from the region is a volume integral of a divergence; where the region is a box, or a smooth image of a box, it is a
sum of face integrals.

Nothing here shows that the basins of a perturbed density are carried by such a flow, beyond the rigid translation of
`BasinIntReynolds`.
-/
import AimProofs.BasinIntReynolds
import AimProofs.OpenAtomBoxImage

open MeasureTheory Filter Set Metric Asymptotics
open scoped Topology NNReal ENNReal
open AimProofs.Basins
open AimProofs.Open (boxFlux)

namespace AimProofs.BasinInt

variable {n : ℕ} {V : (Fin n → ℝ) → (Fin n → ℝ)}

/-- Carrying a carried region adds the times. -/
theorem image_flow_image_flow (h : Tame V) (s t : ℝ) (Ω : Set (Fin n → ℝ)) :
    flow h s '' (flow h t '' Ω) = flow h (s + t) '' Ω := by
  rw [image_image]
  exact image_congr' fun x => flow_add h s t x

/-- **The part from the function, with the region held.** If `θ t` has the derivative `θ'` in the mean at the
parameter value `s`, the integral over a set `Ω` has the derivative `∫_Ω θ'` there. -/
theorem hasDerivAt_setIntegral_of_mean {θ : ℝ → (Fin n → ℝ) → ℝ} {θ' : (Fin n → ℝ) → ℝ} {s : ℝ}
    (iθ : ∀ t, Integrable (θ t)) (iθ' : Integrable θ')
    (mean : (fun t => ∫ x, ‖θ (s + t) x - θ s x - t * θ' x‖) =o[𝓝 0] fun t => t) (Ω : Set (Fin n → ℝ)) :
    HasDerivAt (fun t => ∫ x in Ω, θ t x) (∫ x in Ω, θ' x) s := by
  rw [hasDerivAt_iff_isLittleO_nhds_zero]
  refine IsBigO.trans_isLittleO (IsBigO.of_bound 1 (Eventually.of_forall fun t => ?_)) mean
  rw [one_mul, Real.norm_of_nonneg (integral_nonneg fun _ => norm_nonneg _)]
  have ii : Integrable fun x => θ (s + t) x - θ s x - t * θ' x := ((iθ _).sub (iθ s)).sub (iθ'.const_mul t)
  have e : (∫ x in Ω, θ (s + t) x) - (∫ x in Ω, θ s x) - t • ∫ x in Ω, θ' x
      = ∫ x in Ω, (θ (s + t) x - θ s x - t * θ' x) := by
    rw [integral_sub (by exact ((iθ _).sub (iθ s)).integrableOn) (iθ'.const_mul t).integrableOn,
      integral_sub (iθ _).integrableOn (iθ s).integrableOn, integral_const_mul, smul_eq_mul]
  rw [e]
  exact (norm_integral_le_integral_norm _).trans
    (setIntegral_le_integral ii.norm (Eventually.of_forall fun _ => norm_nonneg _))

/-- **The part from the region, with the function held**, at every parameter value: Reynolds transport of
`BasinIntReynolds`, moved from time zero to time `s`. -/
theorem hasDerivAt_integral_image_flow_at (h : Tame V) {Ω : Set (Fin n → ℝ)} (mΩ : MeasurableSet Ω)
    {θ : (Fin n → ℝ) → ℝ} (cθ : ContDiff ℝ 1 θ) (iθ : Integrable θ) (iH : Integrable fun x => fderiv ℝ θ x (V x))
    (s : ℝ) :
    HasDerivAt (fun t => ∫ x in flow h t '' Ω, θ x) (∫ x in flow h s '' Ω, divg (fun y => θ y • V y) x) s := by
  have base := hasDerivAt_integral_image_flow h (measurableSet_image_flow h s mΩ) cθ iθ iH
  simp only [image_flow_image_flow] at base
  rw [← sub_self s] at base
  refine (base.comp_sub_const s s).congr_of_eventuallyEq (Eventually.of_forall fun u => ?_)
  simp only [sub_add_cancel]

/-- **Response over a carried region: a fixed-region part plus a boundary-shift part.** `Ω` measurable, carried by
the flow of `V`; `θ t` integrable for every `t`, once continuously differentiable at `t = s` with `∇(θ s)·V`
integrable, and with the derivative `θ'` in the mean at `s`. Then at `s`: the integral with the region held at its
position at `s` has the derivative `∫ θ'`; the integral with the function held at `θ s` has the derivative
`∫ div (θ s V)`; and the integral with both moving has the sum of the two. All three integrals on the right are over
the region at `s`. -/
theorem hasDerivAt_response_carried (h : Tame V) {Ω : Set (Fin n → ℝ)} (mΩ : MeasurableSet Ω)
    {θ : ℝ → (Fin n → ℝ) → ℝ} {θ' : (Fin n → ℝ) → ℝ} {s : ℝ} (cθ : ContDiff ℝ 1 (θ s))
    (iθ : ∀ t, Integrable (θ t)) (iθ' : Integrable θ') (iH : Integrable fun x => fderiv ℝ (θ s) x (V x))
    (mean : (fun t => ∫ x, ‖θ (s + t) x - θ s x - t * θ' x‖) =o[𝓝 0] fun t => t) :
    HasDerivAt (fun t => ∫ x in flow h s '' Ω, θ t x) (∫ x in flow h s '' Ω, θ' x) s ∧
      HasDerivAt (fun t => ∫ x in flow h t '' Ω, θ s x)
        (∫ x in flow h s '' Ω, divg (fun y => θ s y • V y) x) s ∧
      HasDerivAt (fun t => ∫ x in flow h t '' Ω, θ t x)
        ((∫ x in flow h s '' Ω, θ' x) + ∫ x in flow h s '' Ω, divg (fun y => θ s y • V y) x) s := by
  refine ⟨hasDerivAt_setIntegral_of_mean iθ iθ' mean _,
    hasDerivAt_integral_image_flow_at h mΩ cθ (iθ s) iH s, ?_⟩
  have base := hasDerivAt_integral_image_flow_time h (measurableSet_image_flow h s mΩ) (θ := fun t => θ (s + t))
    (θ' := θ') (by simpa only [add_zero] using cθ) (fun t => iθ _) iθ' (by simpa only [add_zero] using iH)
    (by simpa only [add_zero] using mean)
  simp only [add_zero, image_flow_image_flow] at base
  rw [← sub_self s] at base
  refine (base.comp_sub_const s s).congr_of_eventuallyEq (Eventually.of_forall fun u => ?_)
  simp only [sub_add_cancel, add_sub_cancel]

/-! ### Surface forms -/

/-- Gauss' theorem on a box, for the divergence used here. -/
theorem setIntegral_divg_box {w : (Fin (n + 1) → ℝ) → (Fin (n + 1) → ℝ)} (hw : ContDiff ℝ 1 w)
    (a b : Fin (n + 1) → ℝ) (hab : a ≤ b) : ∫ x in Icc a b, divg w x = boxFlux a b fun i x => w x i := by
  rw [← OpenAtom.box_gauss _ (fun i => contDiff_pi.1 hw i) a b hab]
  refine integral_congr_ae (Eventually.of_forall fun x => Finset.sum_congr rfl fun i _ => ?_)
  have : fderiv ℝ (fun y => w y i) x = (ContinuousLinearMap.proj i).comp (fderiv ℝ w x) :=
    ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin (n + 1) => ℝ) i).hasFDerivAt.comp x
      (hw.differentiable one_ne_zero x).hasFDerivAt).fderiv
  unfold partialD
  rw [this]
  rfl

/-- **Surface form on a box.** For a box carried by the flow, the boundary-shift part of the response at time zero is
the sum over the directions of the difference of the integrals of `θ 0 · V_i` over the two faces. -/
theorem hasDerivAt_response_box {V : (Fin (n + 1) → ℝ) → (Fin (n + 1) → ℝ)} (h : Tame V) {a b : Fin (n + 1) → ℝ}
    (hab : a ≤ b) {θ : ℝ → (Fin (n + 1) → ℝ) → ℝ} {θ' : (Fin (n + 1) → ℝ) → ℝ} (cθ : ContDiff ℝ 1 (θ 0))
    (iθ : ∀ t, Integrable (θ t)) (iθ' : Integrable θ') (iH : Integrable fun x => fderiv ℝ (θ 0) x (V x))
    (mean : (fun t => ∫ x, ‖θ t x - θ 0 x - t * θ' x‖) =o[𝓝 0] fun t => t) :
    HasDerivAt (fun t => ∫ x in flow h t '' Icc a b, θ t x)
      ((∫ x in Icc a b, θ' x) + boxFlux a b fun i x => θ 0 x * V x i) 0 := by
  refine (hasDerivAt_integral_image_flow_time h measurableSet_Icc cθ iθ iθ' iH mean).congr_deriv ?_
  rw [setIntegral_divg_box (by exact cθ.smul h.smooth) a b hab]
  rfl

/-- **Surface form on a smooth image of a box**, written on the faces of the box. `Φ` is twice continuously
differentiable, injective on `[a, b]`, with non-negative Jacobian determinant there. -/
theorem hasDerivAt_response_image_box {V : (Fin (n + 1) → ℝ) → (Fin (n + 1) → ℝ)} (h : Tame V)
    {Φ : (Fin (n + 1) → ℝ) → (Fin (n + 1) → ℝ)} (hΦ : ContDiff ℝ 2 Φ) {a b : Fin (n + 1) → ℝ} (hab : a ≤ b)
    (inj : InjOn Φ (Icc a b)) (pos : ∀ ξ ∈ Icc a b, 0 ≤ OpenAtom.jac Φ ξ)
    {θ : ℝ → (Fin (n + 1) → ℝ) → ℝ} {θ' : (Fin (n + 1) → ℝ) → ℝ} (cθ : ContDiff ℝ 1 (θ 0))
    (iθ : ∀ t, Integrable (θ t)) (iθ' : Integrable θ') (iH : Integrable fun x => fderiv ℝ (θ 0) x (V x))
    (mean : (fun t => ∫ x, ‖θ t x - θ 0 x - t * θ' x‖) =o[𝓝 0] fun t => t) :
    HasDerivAt (fun t => ∫ x in flow h t '' (Φ '' Icc a b), θ t x)
      ((∫ x in Φ '' Icc a b, θ' x) + boxFlux a b (OpenAtom.pullFlux Φ ((fun x => θ 0 x • V x) ∘ Φ))) 0 := by
  have mΦ : MeasurableSet (Φ '' Icc a b) := (isCompact_Icc.image hΦ.continuous).measurableSet
  refine (hasDerivAt_integral_image_flow_time h mΦ cθ iθ iθ' iH mean).congr_deriv ?_
  have w : ContDiff ℝ 1 fun x => θ 0 x • V x := cθ.smul h.smooth
  rw [← OpenAtom.image_gauss hΦ w a b hab inj pos]
  rfl

end AimProofs.BasinInt
