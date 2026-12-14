/- Copyright (C) 2026 Eric Brown -/
/-
The first variation of the first-order Dirac action over a region.

Natural units, covariant form. `d` indexes spacetime coordinates. The action of a region `Ω` is
`∫_Ω ℒ[ψ]` with `ℒ` the symmetrised first-order Lagrangian density with `ψ† γ⁰`. The field is varied linearly,
`ψ + ε η`, and the region may be any family `Ω ε`.

(A) If `ℒ[ψ]` vanishes on a compact set containing all the regions (as it does where `ψ` solves the Dirac equation)
and `Ω ε` is continuous at `ε = 0` in measure, the derivative of the regional action is the integral of the linearised Lagrangian over `Ω 0`:
no term from the motion of the boundary.
(B) Off shell the linearised Lagrangian is the two equations contracted with the variation plus the divergence of
`B^μ = (i/2)(ψ̄γ^μη - η̄γ^μψ)`.
(C) On a spacetime box, the derivative is the flux of `B` through the faces. Boxes only.
-/
import Mathlib.MeasureTheory.Integral.DivergenceTheorem
import Mathlib.MeasureTheory.Constructions.Pi
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Slope
import Mathlib.Analysis.Calculus.ContDiff.Operations
import Mathlib.Analysis.Calculus.ContDiff.RCLike
import Mathlib.Topology.Instances.Matrix
import AimProofs.Dirac
import AimProofs.DiracCurrent

open MeasureTheory Set Matrix Complex Filter
open scoped Topology symmDiff

namespace AimProofs.Action

variable {d s : Type*} [Fintype d] [Fintype s] [DecidableEq d]

variable (γ0 : Matrix s s ℂ) (γ : d → Matrix s s ℂ) (A : d → (d → ℝ) → ℝ) (q m : ℝ)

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

/-! Continuity. -/

theorem continuous_spinorPartial {ψ : (d → ℝ) → s → ℂ} (hψ : ContDiff ℝ 1 ψ) (μ : d) :
    Continuous (fun x => spinorPartial ψ x μ) :=
  (hψ.continuous_fderiv one_ne_zero).clm_apply continuous_const

omit [Fintype d] [DecidableEq d] in
theorem continuous_diracBar {u : (d → ℝ) → s → ℂ} (hu : Continuous u) : Continuous (fun x => diracBar γ0 (u x)) :=
  (continuous_star.comp hu).matrix_vecMul continuous_const

theorem continuous_crossL (F1_A : ∀ ν, Continuous (A ν)) {a b : (d → ℝ) → s → ℂ} (ha : ContDiff ℝ 1 a)
    (hb : ContDiff ℝ 1 b) : Continuous (crossL γ0 γ A q m a b) := by
  have ca := continuous_diracBar γ0 ha.continuous
  have cda := fun μ => continuous_diracBar γ0 (continuous_spinorPartial ha μ)
  have cb := hb.continuous
  have cdb := fun μ => continuous_spinorPartial hb μ
  have mv : ∀ (μ : d) {v : (d → ℝ) → s → ℂ}, Continuous v → Continuous (fun x => γ μ *ᵥ v x) :=
    fun μ v hv => continuous_const.matrix_mulVec hv
  unfold crossL diracLagrangian
  refine ((continuous_const.mul (continuous_finsetSum _ fun μ _ =>
    (ca.dotProduct (mv μ (cdb μ))).sub ((cda μ).dotProduct (mv μ cb)))).sub
    (continuous_finsetSum _ fun μ _ => ?_)).sub (continuous_const.mul (ca.dotProduct cb))
  exact (continuous_ofReal.comp (continuous_const.mul (F1_A μ))).mul (ca.dotProduct (mv μ cb))

theorem continuous_linearised (F1_A : ∀ ν, Continuous (A ν)) {ψ η : (d → ℝ) → s → ℂ} (hψ : ContDiff ℝ 1 ψ)
    (hη : ContDiff ℝ 1 η) : Continuous (linearised γ0 γ A q m ψ η) :=
  (continuous_crossL γ0 γ A q m F1_A hψ hη).add (continuous_crossL γ0 γ A q m F1_A hη hψ)

/-! (A) No displacement term. -/

/-- The integral of a continuous function over a family of subsets of a compact set is continuous wherever the family
is continuous in measure. -/
theorem tendsto_regionIntegral {X F : Type*} [TopologicalSpace X] [T2Space X] [MeasurableSpace X]
    [OpensMeasurableSpace X] [NormedAddCommGroup F] [NormedSpace ℝ F] [SecondCountableTopologyEither X F]
    (μ : Measure X) [IsFiniteMeasureOnCompacts μ] (f : X → F) (hf : Continuous f) (K : Set X) (hK : IsCompact K)
    (Ω : ℝ → Set X) (meas : ∀ ε, MeasurableSet (Ω ε)) (sub : ∀ ε, Ω ε ⊆ K)
    (cont : Tendsto (fun ε => μ (Ω ε ∆ Ω 0)) (𝓝 0) (𝓝 0)) :
    Tendsto (fun ε => ∫ x in Ω ε, f x ∂μ) (𝓝 0) (𝓝 (∫ x in Ω 0, f x ∂μ)) := by
  obtain ⟨M, hM⟩ := hK.exists_bound_of_continuousOn hf.continuousOn
  have M' : ∀ x ∈ K, ‖f x‖ ≤ max M 0 := fun x hx => (hM x hx).trans (le_max_left _ _)
  have int : ∀ S ⊆ K, IntegrableOn f S μ := fun S h => (hf.continuousOn.integrableOn_compact hK).mono_set h
  have fin : ∀ S ⊆ K, μ S < ⊤ := fun S h => (measure_mono h).trans_lt hK.measure_lt_top
  have bound : ∀ ε, ‖(∫ x in Ω ε, f x ∂μ) - ∫ x in Ω 0, f x ∂μ‖ ≤ 2 * max M 0 * (μ (Ω ε ∆ Ω 0)).toReal := by
    intro ε
    have s1 : Ω ε \ Ω 0 ⊆ K := diff_subset.trans (sub ε)
    have s2 : Ω 0 \ Ω ε ⊆ K := diff_subset.trans (sub 0)
    have sd : Ω ε ∆ Ω 0 ⊆ K := union_subset s1 s2
    have a := integral_inter_add_sdiff (meas 0) (int _ (sub ε))
    have b := integral_inter_add_sdiff (meas ε) (int _ (sub 0))
    rw [inter_comm] at b
    have e : (∫ x in Ω ε, f x ∂μ) - ∫ x in Ω 0, f x ∂μ
        = (∫ x in Ω ε \ Ω 0, f x ∂μ) - ∫ x in Ω 0 \ Ω ε, f x ∂μ := by
      rw [← a, ← b]
      abel
    have one : ∀ S ⊆ Ω ε ∆ Ω 0, ‖∫ x in S, f x ∂μ‖ ≤ max M 0 * (μ (Ω ε ∆ Ω 0)).toReal := by
      intro S h
      refine (norm_setIntegral_le_of_norm_le_const (fin S (h.trans sd)) fun x hx => M' x (sd (h hx))).trans ?_
      exact mul_le_mul_of_nonneg_left (ENNReal.toReal_mono (fin _ sd).ne (measure_mono h)) (le_max_right _ _)
    rw [e]
    refine (norm_sub_le _ _).trans ?_
    have u := one (Ω ε \ Ω 0) subset_union_left
    have v := one (Ω 0 \ Ω ε) subset_union_right
    linarith
  rw [tendsto_iff_norm_sub_tendsto_zero]
  have z : Tendsto (fun ε => 2 * max M 0 * (μ (Ω ε ∆ Ω 0)).toReal) (𝓝 0) (𝓝 0) := by
    simpa using ((ENNReal.tendsto_toReal ENNReal.zero_ne_top).comp cont).const_mul (2 * max M 0)
  exact squeeze_zero (fun _ => norm_nonneg _) bound z

/-- **No displacement term.** Let the Lagrangian density of `ψ` vanish on a compact set `K`, and let `Ω ε ⊆ K` be any
family of measurable sets continuous at `0` in measure. Then the derivative at `0` of `∫_{Ω ε} ℒ[ψ + ε η]` is the
integral over `Ω 0` of the linearised Lagrangian. Only the vanishing of `ℒ[ψ]` is used, no field equation. -/
theorem regional_action_derivative_of_vanishing (F1_A : ∀ ν, Continuous (A ν))
    (ψ η : (d → ℝ) → s → ℂ) (F1_psi : ContDiff ℝ 1 ψ) (F1_eta : ContDiff ℝ 1 η)
    (K : Set (d → ℝ)) (hK : IsCompact K) (Ω : ℝ → Set (d → ℝ)) (meas : ∀ ε, MeasurableSet (Ω ε))
    (sub : ∀ ε, Ω ε ⊆ K) (cont : Tendsto (fun ε => volume (Ω ε ∆ Ω 0)) (𝓝 0) (𝓝 0))
    (onshell : ∀ x ∈ K, lag γ0 γ A q m ψ x = 0) :
    HasDerivAt (fun ε => ∫ x in Ω ε, lag γ0 γ A q m (varied ψ η ε) x)
      (∫ x in Ω 0, linearised γ0 γ A q m ψ η x) 0 := by
  have cl : Continuous (linearised γ0 γ A q m ψ η) := continuous_linearised γ0 γ A q m F1_A F1_psi F1_eta
  have ce : Continuous (lag γ0 γ A q m η) := continuous_crossL γ0 γ A q m F1_A F1_eta F1_eta
  have int : ∀ (f : (d → ℝ) → ℂ), Continuous f → ∀ ε, IntegrableOn f (Ω ε) := fun f hf ε =>
    (hf.continuousOn.integrableOn_compact hK).mono_set (sub ε)
  have val : ∀ ε : ℝ, ∫ x in Ω ε, lag γ0 γ A q m (varied ψ η ε) x
      = (ε : ℂ) * (∫ x in Ω ε, linearised γ0 γ A q m ψ η x) + (ε : ℂ) ^ 2 * ∫ x in Ω ε, lag γ0 γ A q m η x := by
    intro ε
    rw [← integral_const_mul, ← integral_const_mul, ← integral_add ((int _ cl ε).const_mul _)
      ((int _ ce ε).const_mul _)]
    refine setIntegral_congr_fun (meas ε) fun x hx => ?_
    rw [lag_varied γ0 γ A q m ψ η ε x (F1_psi.differentiable one_ne_zero x) (F1_eta.differentiable one_ne_zero x),
      onshell x (sub ε hx), zero_add]
  rw [hasDerivAt_iff_tendsto_slope_zero]
  have lim : Tendsto (fun ε : ℝ => (∫ x in Ω ε, linearised γ0 γ A q m ψ η x)
      + (ε : ℂ) * ∫ x in Ω ε, lag γ0 γ A q m η x) (𝓝 0) (𝓝 (∫ x in Ω 0, linearised γ0 γ A q m ψ η x)) := by
    have a := tendsto_regionIntegral volume _ cl K hK Ω meas sub cont
    have b := tendsto_regionIntegral volume _ ce K hK Ω meas sub cont
    have c : Tendsto (fun ε : ℝ => (ε : ℂ)) (𝓝 0) (𝓝 0) := by
      simpa using continuous_ofReal.tendsto 0
    simpa using a.add (c.mul b)
  refine (lim.mono_left nhdsWithin_le_nhds).congr' ?_
  filter_upwards [self_mem_nhdsWithin] with ε (hε : ε ≠ 0)
  have h0 : ∫ x in Ω 0, lag γ0 γ A q m (varied ψ η 0) x = 0 := by
    rw [val 0]
    simp
  have hε' : (ε : ℂ) ≠ 0 := ofReal_ne_zero.2 hε
  rw [zero_add, h0, sub_zero, val ε, real_smul, ofReal_inv]
  field_simp

/-- The same when `ψ` solves the Dirac equation on `K`, which makes `ℒ[ψ]` vanish there. -/
theorem regional_action_derivative (C1_adj : ∀ μ, (γ μ)ᴴ * γ0 = γ0 * γ μ) (F1_A : ∀ ν, Continuous (A ν))
    (ψ η : (d → ℝ) → s → ℂ) (F1_psi : ContDiff ℝ 1 ψ) (F1_eta : ContDiff ℝ 1 η)
    (K : Set (d → ℝ)) (hK : IsCompact K) (Ω : ℝ → Set (d → ℝ)) (meas : ∀ ε, MeasurableSet (Ω ε))
    (sub : ∀ ε, Ω ε ⊆ K) (cont : Tendsto (fun ε => volume (Ω ε ∆ Ω 0)) (𝓝 0) (𝓝 0))
    (C1_dirac : ∀ x ∈ K, diracOp γ (fun ν => A ν x) q m (ψ x) (spinorPartial ψ x) = 0) :
    HasDerivAt (fun ε => ∫ x in Ω ε, lag γ0 γ A q m (varied ψ η ε) x)
      (∫ x in Ω 0, linearised γ0 γ A q m ψ η x) 0 :=
  regional_action_derivative_of_vanishing γ0 γ A q m F1_A ψ η F1_psi F1_eta K hK Ω meas sub cont fun x hx =>
    diracLagrangian_eq_zero_of_dirac γ0 γ C1_adj _ q m _ _ (C1_dirac x hx)

/-! (B) The first variation, off shell. -/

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
  simp only [_root_.sum_apply, ContinuousLinearMap.add_apply, ContinuousLinearMap.smul_apply,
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

/-- On a solution the linearised Lagrangian is a pure divergence. -/
theorem linearised_eq_divergence (C1_adj : ∀ μ, (γ μ)ᴴ * γ0 = γ0 * γ μ) (ψ η : (d → ℝ) → s → ℂ) (x : d → ℝ)
    (hψ : DifferentiableAt ℝ ψ x) (hη : DifferentiableAt ℝ η x)
    (C1_dirac : diracOp γ (fun ν => A ν x) q m (ψ x) (spinorPartial ψ x) = 0) :
    linearised γ0 γ A q m ψ η x = ∑ μ, fderiv ℝ (boundaryCurrent γ0 γ ψ η μ) x (Pi.single μ 1) := by
  classical
  rw [linearised_eq γ0 γ A q m ψ η x hψ hη, C1_dirac, adjointOp_diracBar γ0 γ C1_adj, C1_dirac]
  simp [diracBar]

omit [DecidableEq d] in
theorem contDiff_boundaryCurrent (ψ η : (d → ℝ) → s → ℂ) (hψ : ContDiff ℝ 1 ψ) (hη : ContDiff ℝ 1 η) (μ : d) :
    ContDiff ℝ 1 (boundaryCurrent γ0 γ ψ η μ) := by
  have pair : ∀ (a b : (d → ℝ) → s → ℂ), ContDiff ℝ 1 a → ContDiff ℝ 1 b →
      ContDiff ℝ 1 (fun y => diracBar γ0 (a y) ⬝ᵥ (γ μ *ᵥ b y)) := by
    intro a b ha hb
    change ContDiff ℝ 1 (fun y => ∑ j, (∑ i, (starRingEnd ℂ) (a y i) * γ0 i j) * ∑ k, γ μ j k * b y k)
    refine ContDiff.sum fun j _ => ContDiff.mul (ContDiff.sum fun i _ => ContDiff.mul ?_ contDiff_const)
      (ContDiff.sum fun k _ => contDiff_const.mul (contDiff_pi.1 hb k))
    exact conjCLE.toContinuousLinearMap.contDiff.comp (contDiff_pi.1 ha i)
  exact contDiff_const.mul ((pair ψ η hψ hη).sub (pair η ψ hη hψ))

/-! (C) Boxes. -/

section Box

variable {n : ℕ}

/-- The outward flux of a complex vector field through the faces of a spacetime box. -/
noncomputable def flux (a b : Fin (n + 1) → ℝ) (w : Fin (n + 1) → (Fin (n + 1) → ℝ) → ℂ) : ℂ :=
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

variable (γ0 : Matrix s s ℂ) (γ : Fin (n + 1) → Matrix s s ℂ) (A : Fin (n + 1) → (Fin (n + 1) → ℝ) → ℝ) (q m : ℝ)

/-- **Regional action identity on boxes.** Let `ψ` solve the Dirac equation on a compact set `K`, and let
`Ω ε ⊆ K` be measurable, continuous at `0` in measure, with `Ω 0` a box. Then
`d/dε ∫_{Ω ε} ℒ[ψ + ε η]` at `0` is the flux of `(i/2)(ψ̄γ^μη - η̄γ^μψ)` through the faces of the box. -/
theorem regional_action_identity_box (C1_adj : ∀ μ, (γ μ)ᴴ * γ0 = γ0 * γ μ) (F1_A : ∀ ν, Continuous (A ν))
    (ψ η : (Fin (n + 1) → ℝ) → s → ℂ) (F1_psi : ContDiff ℝ 1 ψ) (F1_eta : ContDiff ℝ 1 η)
    (K : Set (Fin (n + 1) → ℝ)) (hK : IsCompact K) (Ω : ℝ → Set (Fin (n + 1) → ℝ))
    (meas : ∀ ε, MeasurableSet (Ω ε)) (sub : ∀ ε, Ω ε ⊆ K)
    (cont : Tendsto (fun ε => volume (Ω ε ∆ Ω 0)) (𝓝 0) (𝓝 0))
    (a b : Fin (n + 1) → ℝ) (hab : a ≤ b) (box : Ω 0 = Icc a b)
    (C1_dirac : ∀ x ∈ K, diracOp γ (fun ν => A ν x) q m (ψ x) (spinorPartial ψ x) = 0) :
    HasDerivAt (fun ε => ∫ x in Ω ε, lag γ0 γ A q m (varied ψ η ε) x)
      (flux a b (boundaryCurrent γ0 γ ψ η)) 0 := by
  have h := regional_action_derivative γ0 γ A q m C1_adj F1_A ψ η F1_psi F1_eta K hK Ω meas sub cont C1_dirac
  rw [← integral_divergence _ (contDiff_boundaryCurrent γ0 γ ψ η F1_psi F1_eta) a b hab]
  have e : ∫ x in Ω 0, linearised γ0 γ A q m ψ η x
      = ∫ x in Icc a b, ∑ μ, fderiv ℝ (boundaryCurrent γ0 γ ψ η μ) x (Pi.single μ 1) := by
    rw [box]
    refine setIntegral_congr_fun measurableSet_Icc fun x hx => ?_
    exact linearised_eq_divergence γ0 γ A q m C1_adj ψ η x (F1_psi.differentiable one_ne_zero x)
      (F1_eta.differentiable one_ne_zero x) (C1_dirac x (sub 0 (box ▸ hx)))
  rwa [e] at h

end Box

omit [DecidableEq d] in
/-- For a generator, `η = -i χ` with `χ = Gψ`, the boundary current is the symmetrised generator current
`(1/2)(ψ̄γ^μχ + χ̄γ^μψ)`. -/
theorem boundaryCurrent_generator (ψ χ : (d → ℝ) → s → ℂ) (μ : d) (x : d → ℝ) :
    boundaryCurrent γ0 γ ψ (fun y => (-I) • χ y) μ x
      = (1 / 2) * (diracBar γ0 (ψ x) ⬝ᵥ (γ μ *ᵥ χ x) + diracBar γ0 (χ x) ⬝ᵥ (γ μ *ᵥ ψ x)) := by
  have b : diracBar γ0 ((-I) • χ x) = I • diracBar γ0 (χ x) := by
    unfold diracBar
    rw [star_smul, smul_vecMul, star_neg, Complex.star_def, conj_I, neg_neg]
  unfold boundaryCurrent
  rw [b, mulVec_smul, dotProduct_smul, smul_dotProduct, smul_eq_mul, smul_eq_mul]
  linear_combination (-(diracBar γ0 (ψ x) ⬝ᵥ (γ μ *ᵥ χ x) + diracBar γ0 (χ x) ⬝ᵥ (γ μ *ᵥ ψ x)) / 2) * I_mul_I

end AimProofs.Action
