/- Copyright (C) 2026 Eric Brown -/
/-
What asking a region for the first-order form of its variation does, and does not, ask of the region, for a Dirac
field. The first three sections use natural units and the covariant form of `DiracRegionalAction`; the last uses the
static atomic-unit form of `SquaredDiracFields`.

A representative here is the symmetrised first-order density `lag` plus an added density. When the added density is a
total divergence of a current of the point, the field and its first derivative, the field equations are the same
(`Action.dirac_stationary_add_divergence_iff`). The first-order form of the variation is the integral over the unvaried
region of the linearised first-order density; on a box it is the flux of the boundary current
(`Action.regional_action_identity_box_on_box`).

Nothing here says that a principle of the whole system should be extended to regions (a choice, register B5), which
representative or which surface is right, or that any family of atomic regions meets the hypotheses.
-/
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import AimProofs.BoxFlux
import AimProofs.DiracTotalDivergence
import AimProofs.HeadlineLorentz
import AimProofs.OpenRegion
import AimProofs.SquaredDiracFields

open MeasureTheory Filter Set Matrix Complex ComplexConjugate
open scoped Topology symmDiff
open AimProofs.Action AimProofs.Lorentz AimProofs.Gordon
open AimProofs.Open (boxFlux)

namespace AimProofs.DiracBoundary

/-! ### Representatives and the first-order form -/

/-- **The regional action of a representative has the derivative "first-order form plus `N'`" exactly when its added
regional integral has the derivative `N'`.** With `N' = 0`: the first-order form holds exactly when the added integral
is stationary. -/
theorem first_order_form_iff {d s : Type*} [Fintype d] [Fintype s] [DecidableEq d] (γ0 : Matrix s s ℂ)
    (γ : d → Matrix s s ℂ) (A : d → (d → ℝ) → ℝ) (q m : ℝ) (F1_A : ∀ ν, Continuous (A ν))
    (ψ η : (d → ℝ) → s → ℂ) (F1_psi : ContDiff ℝ 1 ψ) (F1_eta : ContDiff ℝ 1 η) (K : Set (d → ℝ)) (hK : IsCompact K)
    (Ω : ℝ → Set (d → ℝ)) (meas : ∀ ε, MeasurableSet (Ω ε)) (sub : ∀ ε, Ω ε ⊆ K)
    (cont : Tendsto (fun ε => volume (Ω ε ∆ Ω 0)) (𝓝 0) (𝓝 0)) (onshell : ∀ x ∈ K, lag γ0 γ A q m ψ x = 0)
    (D : ℝ → (d → ℝ) → ℂ) (iD : ∀ ε, IntegrableOn (D ε) (Ω ε)) (N' : ℂ) :
    HasDerivAt (fun ε => ∫ x in Ω ε, (lag γ0 γ A q m (varied ψ η ε) x + D ε x))
        ((∫ x in Ω 0, linearised γ0 γ A q m ψ η x) + N') 0
      ↔ HasDerivAt (fun ε => ∫ x in Ω ε, D ε x) N' 0 := by
  have base := regional_action_derivative_of_vanishing γ0 γ A q m F1_A ψ η F1_psi F1_eta K hK Ω meas sub cont onshell
  have iL : ∀ ε : ℝ, IntegrableOn (lag γ0 γ A q m (varied ψ η ε)) (Ω ε) := fun ε => by
    have v : ContDiff ℝ 1 (varied ψ η ε) := F1_psi.add (F1_eta.const_smul (ε : ℂ))
    exact ((continuous_crossL γ0 γ A q m F1_A v v).continuousOn.integrableOn_compact hK).mono_set (sub ε)
  have split : (fun ε => ∫ x in Ω ε, (lag γ0 γ A q m (varied ψ η ε) x + D ε x))
      = fun ε => (∫ x in Ω ε, lag γ0 γ A q m (varied ψ η ε) x) + ∫ x in Ω ε, D ε x :=
    funext fun ε => integral_add (iL ε) (iD ε)
  rw [split]
  refine ⟨fun h => ?_, fun h => base.add h⟩
  refine ((h.sub base).congr_deriv (add_sub_cancel_left _ _)).congr_of_eventuallyEq
    (Eventually.of_forall fun ε => ?_)
  simp

/-! ### Explicit free solutions -/

/-- The derivative of the phase `e^{-iEt}`. -/
theorem hasFDerivAt_phase (E : ℝ) (x : Fin 4 → ℝ) :
    HasFDerivAt (fun x : Fin 4 → ℝ => exp (-(I * (E * x 0 : ℝ))))
      (exp (-(I * (E * x 0 : ℝ))) • -(I • ofRealCLM.comp (E • ContinuousLinearMap.proj (R := ℝ)
        (φ := fun _ : Fin 4 => ℝ) 0))) x := by
  have e : HasFDerivAt (fun x : Fin 4 → ℝ => ((E * x 0 : ℝ) : ℂ))
      (ofRealCLM.comp (E • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 0)) x :=
    ofRealCLM.hasFDerivAt.comp x ((hasFDerivAt_apply (𝕜 := ℝ) 0 x).const_mul E)
  exact ((e.const_mul I).neg).cexp

theorem contDiff_phase (E : ℝ) {k : WithTop ℕ∞} :
    ContDiff ℝ k fun x : Fin 4 → ℝ => exp (-(I * (E * x 0 : ℝ))) := by
  have e : ContDiff ℝ k (fun x : Fin 4 → ℝ => ((E * x 0 : ℝ) : ℂ)) :=
    ofRealCLM.contDiff.comp (contDiff_const.mul (contDiff_pi.1 contDiff_id 0))
  exact ((contDiff_const.mul e).neg).cexp

/-- The partial derivatives of `e^{-iEt} v(x)`. -/
theorem spinorPartial_phase_smul (E : ℝ) {v : (Fin 4 → ℝ) → Fin 4 → ℂ} {v' : (Fin 4 → ℝ) →L[ℝ] (Fin 4 → ℂ)}
    {x : Fin 4 → ℝ} (hv : HasFDerivAt v v' x) (μ : Fin 4) :
    spinorPartial (fun y => exp (-(I * (E * y 0 : ℝ))) • v y) x μ
      = exp (-(I * (E * x 0 : ℝ))) • (v' (Pi.single μ 1) + (if μ = 0 then -(I * E) else 0) • v x) := by
  have h : HasFDerivAt (fun y => exp (-(I * (E * y 0 : ℝ))) • v y)
      (exp (-(I * (E * x 0 : ℝ))) • v' + (exp (-(I * (E * x 0 : ℝ))) • -(I • ofRealCLM.comp (E •
        ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 0))).smulRight (v x)) x :=
    (hasFDerivAt_phase E x).smul hv
  unfold spinorPartial
  rw [h.fderiv]
  funext a
  fin_cases μ <;>
    simp [Pi.single_apply, ContinuousLinearMap.smulRight_apply] <;> ring

/-- A phase `e^{-iEt}` drops out of every bilinear. -/
theorem bar_phase (M : Matrix (Fin 4) (Fin 4) ℂ) (r : ℝ) (v w : Fin 4 → ℂ) :
    diracBar (gam 0) (exp (-(I * (r : ℂ))) • v) ⬝ᵥ (M *ᵥ (exp (-(I * (r : ℂ))) • w))
      = diracBar (gam 0) v ⬝ᵥ (M *ᵥ w) := by
  have one : conj (exp (-(I * (r : ℂ)))) * exp (-(I * (r : ℂ))) = 1 := by
    rw [← exp_conj, ← exp_add, map_neg, map_mul, conj_I, conj_ofReal, neg_mul, neg_neg, add_neg_cancel, exp_zero]
  have bar : diracBar (gam 0) (exp (-(I * (r : ℂ))) • v) = conj (exp (-(I * (r : ℂ)))) • diracBar (gam 0) v := by
    unfold diracBar
    rw [star_smul, smul_vecMul]
    rfl
  rw [bar, mulVec_smul, smul_dotProduct, dotProduct_smul, smul_eq_mul, smul_eq_mul, ← mul_assoc, one, one_mul]

/-! ### The value on the solution does not fix what is asked -/

/-- The rest solution `e^{-imt}(1, 0, 0, 0)` of the free Dirac equation. -/
noncomputable def rest (m : ℝ) : (Fin 4 → ℝ) → Fin 4 → ℂ :=
  fun x => exp (-(I * (m * x 0 : ℝ))) • ![1, 0, 0, 0]

/-- The variation `x₃ e^{-imt}(0, 0, 1, 0)`. -/
noncomputable def restVar (m : ℝ) : (Fin 4 → ℝ) → Fin 4 → ℂ :=
  fun x => exp (-(I * (m * x 0 : ℝ))) • ![0, 0, (x 3 : ℂ), 0]

theorem contDiff_rest (m : ℝ) {k : WithTop ℕ∞} : ContDiff ℝ k (rest m) :=
  (contDiff_phase m).smul contDiff_const

theorem contDiff_restVar (m : ℝ) {k : WithTop ℕ∞} : ContDiff ℝ k (restVar m) := by
  refine (contDiff_phase m).smul (contDiff_pi.2 fun a => ?_)
  fin_cases a
  · exact contDiff_const
  · exact contDiff_const
  · exact ofRealCLM.contDiff.comp (contDiff_pi.1 contDiff_id 3)
  · exact contDiff_const

theorem rest_solves (m : ℝ) (x : Fin 4 → ℝ) :
    diracOp gam (fun _ => 0) 0 m (rest m x) (spinorPartial (rest m) x) = 0 := by
  have d : ∀ μ, spinorPartial (rest m) x μ
      = exp (-(I * (m * x 0 : ℝ))) • ((if μ = 0 then -(I * m) else 0) • ![1, 0, 0, 0]) := by
    intro μ
    have h := spinorPartial_phase_smul m (hasFDerivAt_const (![1, 0, 0, 0] : Fin 4 → ℂ) x) μ
    rw [_root_.zero_apply, zero_add] at h
    exact h
  funext a
  unfold diracOp
  simp only [d, rest]
  fin_cases a <;> simp [gam, Fin.sum_univ_four, Matrix.mulVec, dotProduct] <;> ring_nf <;> simp [I_sq]

theorem varied_rest (m ε : ℝ) (x : Fin 4 → ℝ) :
    varied (rest m) (restVar m) ε x = exp (-(I * (m * x 0 : ℝ))) • ![1, 0, (ε : ℂ) * x 3, 0] := by
  funext a
  unfold varied rest restVar
  fin_cases a <;> simp <;> ring

/-- The Dirac current of the varied field. -/
theorem current_varied_rest (m ε : ℝ) (μ : Fin 4) (x : Fin 4 → ℝ) :
    diracCurrent (gam 0) gam (varied (rest m) (restVar m) ε) μ x
      = ![((1 + ε ^ 2 * x 3 ^ 2 : ℝ) : ℂ), 0, 0, ((2 * ε * x 3 : ℝ) : ℂ)] μ := by
  unfold diracCurrent
  rw [varied_rest, bar_phase]
  fin_cases μ <;> simp [diracBar, gam, Matrix.mulVec, Matrix.vecMul, dotProduct, Fin.sum_univ_four] <;> ring

/-- The divergence of the Dirac current of the varied field is `2ε` everywhere. -/
theorem divergence_current_varied_rest (m ε : ℝ) (x : Fin 4 → ℝ) :
    ∑ μ, fderiv ℝ (diracCurrent (gam 0) gam (varied (rest m) (restVar m) ε) μ) x (Pi.single μ 1) = 2 * (ε : ℂ) := by
  have e : ∀ μ, diracCurrent (gam 0) gam (varied (rest m) (restVar m) ε) μ
      = fun y => ![((1 + ε ^ 2 * y 3 ^ 2 : ℝ) : ℂ), 0, 0, ((2 * ε * y 3 : ℝ) : ℂ)] μ :=
    fun μ => funext (current_varied_rest m ε μ)
  have z : HasFDerivAt (fun y : Fin 4 → ℝ => ((1 + ε ^ 2 * y 3 ^ 2 : ℝ) : ℂ))
      (ofRealCLM.comp (ε ^ 2 • ((2 * x 3) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 3))) x := by
    refine ofRealCLM.hasFDerivAt.comp x ?_
    have p := ((hasFDerivAt_apply (𝕜 := ℝ) (3 : Fin 4) x).pow 2).const_mul (ε ^ 2)
    refine (p.const_add 1).congr_fderiv ?_
    norm_num
  have t : HasFDerivAt (fun y : Fin 4 → ℝ => ((2 * ε * y 3 : ℝ) : ℂ))
      (ofRealCLM.comp ((2 * ε) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 3)) x :=
    ofRealCLM.hasFDerivAt.comp x ((hasFDerivAt_apply (𝕜 := ℝ) (3 : Fin 4) x).const_mul (2 * ε))
  rw [Fin.sum_univ_four, e 0, e 1, e 2, e 3]
  simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Matrix.cons_val_three,
    Matrix.tail_cons, Matrix.head_cons, fderiv_fun_const, Pi.zero_apply, _root_.zero_apply, add_zero]
  rw [z.fderiv, t.fderiv]
  simp [Pi.single_apply]

theorem linearised_rest (m : ℝ) (x : Fin 4 → ℝ) :
    linearised (gam 0) gam (fun _ _ => 0) 0 m (rest m) (restVar m) x = 0 := by
  have b : ∀ μ, boundaryCurrent (gam 0) gam (rest m) (restVar m) μ = fun _ => 0 := by
    intro μ
    funext y
    unfold boundaryCurrent rest restVar
    rw [bar_phase, bar_phase]
    fin_cases μ <;> simp [diracBar, gam, Matrix.mulVec, Matrix.vecMul, dotProduct, Fin.sum_univ_four]
  rw [linearised_eq_divergence (gam 0) gam (fun _ _ => 0) 0 m gam_adj (rest m) (restVar m) x
    ((contDiff_rest m (k := 1)).differentiable one_ne_zero x)
    ((contDiff_restVar m (k := 1)).differentiable one_ne_zero x) (rest_solves m x)]
  simp [b]

/-- **The value of a representative on the solution does not fix what is asked of a region.** The divergence of the
Dirac current vanishes on the rest solution, so adding it leaves the value of the Lagrangian there unchanged (and it
leaves the field equations unchanged, by `Action.dirac_stationary_add_divergence_iff`). Yet for the variation
`x₃ e^{-imt}(0,0,1,0)`, over every family of regions continuous in measure, the first-order action is stationary and
the action with that divergence added changes at the rate twice the volume of the region. -/
theorem value_on_solution_does_not_fix_condition (m : ℝ) (K : Set (Fin 4 → ℝ)) (hK : IsCompact K)
    (Ω : ℝ → Set (Fin 4 → ℝ)) (meas : ∀ ε, MeasurableSet (Ω ε)) (sub : ∀ ε, Ω ε ⊆ K)
    (cont : Tendsto (fun ε => volume (Ω ε ∆ Ω 0)) (𝓝 0) (𝓝 0)) :
    (∀ x, diracOp gam (fun _ => 0) 0 m (rest m x) (spinorPartial (rest m) x) = 0) ∧
      (∀ x, ∑ μ, fderiv ℝ (diracCurrent (gam 0) gam (rest m) μ) x (Pi.single μ 1) = 0) ∧
      HasDerivAt (fun ε => ∫ x in Ω ε, lag (gam 0) gam (fun _ _ => 0) 0 m (varied (rest m) (restVar m) ε) x) 0 0 ∧
      HasDerivAt (fun ε => ∫ x in Ω ε, (lag (gam 0) gam (fun _ _ => 0) 0 m (varied (rest m) (restVar m) ε) x
          + ∑ μ, fderiv ℝ (diracCurrent (gam 0) gam (varied (rest m) (restVar m) ε) μ) x (Pi.single μ 1)))
        (2 * (volume.real (Ω 0) : ℂ)) 0 := by
  have v0 : varied (rest m) (restVar m) 0 = rest m := by
    funext x
    simp [varied]
  have value : ∀ x, ∑ μ, fderiv ℝ (diracCurrent (gam 0) gam (rest m) μ) x (Pi.single μ 1) = 0 := by
    intro x
    have := divergence_current_varied_rest m 0 x
    rwa [v0, ofReal_zero, mul_zero] at this
  have onshell : ∀ x ∈ K, lag (gam 0) gam (fun _ _ => 0) 0 m (rest m) x = 0 := fun x _ =>
    diracLagrangian_eq_zero_of_dirac (gam 0) gam gam_adj _ 0 m _ _ (rest_solves m x)
  have zero : ∫ x in Ω 0, linearised (gam 0) gam (fun _ _ => 0) 0 m (rest m) (restVar m) x = 0 :=
    integral_eq_zero_of_ae (Eventually.of_forall fun x => linearised_rest m x)
  have first := regional_action_derivative_of_vanishing (gam 0) gam (fun _ _ => 0) 0 m (fun _ => continuous_const)
    (rest m) (restVar m) (contDiff_rest m) (contDiff_restVar m) K hK Ω meas sub cont onshell
  rw [zero] at first
  refine ⟨rest_solves m, value, first, ?_⟩
  have added : HasDerivAt (fun ε => ∫ x in Ω ε,
      ∑ μ, fderiv ℝ (diracCurrent (gam 0) gam (varied (rest m) (restVar m) ε) μ) x (Pi.single μ 1))
      (2 * (volume.real (Ω 0) : ℂ)) 0 := by
    have e : ∀ ε : ℝ, ∫ x in Ω ε, ∑ μ, fderiv ℝ (diracCurrent (gam 0) gam (varied (rest m) (restVar m) ε) μ) x
        (Pi.single μ 1) = 2 * (ε : ℂ) * ∫ _ in Ω ε, (1 : ℂ) := by
      intro ε
      rw [← integral_const_mul]
      exact integral_congr_ae (Eventually.of_forall fun x => by
        simp only [divergence_current_varied_rest, mul_one])
    have one : Tendsto (fun ε => ∫ _ in Ω ε, (1 : ℂ)) (𝓝 0) (𝓝 (∫ _ in Ω 0, (1 : ℂ))) :=
      tendsto_regionIntegral volume (fun _ => (1 : ℂ)) continuous_const K hK Ω meas sub cont
    have vol : ∫ _ in Ω 0, (1 : ℂ) = (volume.real (Ω 0) : ℂ) := by
      rw [setIntegral_const, real_smul, mul_one]
    simp only [e]
    rw [hasDerivAt_iff_tendsto_slope_zero, ← vol]
    refine ((one.const_mul 2).mono_left nhdsWithin_le_nhds).congr' ?_
    filter_upwards [self_mem_nhdsWithin] with ε (hε : ε ≠ 0)
    have : (ε : ℂ) ≠ 0 := ofReal_ne_zero.2 hε
    rw [zero_add, ofReal_zero, mul_zero, zero_mul, sub_zero, real_smul, ofReal_inv]
    field_simp
  have iD : ∀ ε : ℝ, IntegrableOn (fun x =>
      ∑ μ, fderiv ℝ (diracCurrent (gam 0) gam (varied (rest m) (restVar m) ε) μ) x (Pi.single μ 1)) (Ω ε) := by
    intro ε
    simp only [divergence_current_varied_rest]
    exact (continuous_const.continuousOn.integrableOn_compact hK).mono_set (sub ε)
  have := (first_order_form_iff (gam 0) gam (fun _ _ => 0) 0 m (fun _ => continuous_const) (rest m) (restVar m)
    (contDiff_rest m) (contDiff_restVar m) K hK Ω meas sub cont onshell _ iD _).2 added
  rwa [zero, zero_add] at this

/-! ### Covariant representatives and the densities of a frame -/

/-- The density of the nuclear frame with weight `c` on the lower components: `|L|² + c |S|²`. At `c = 1` it is
`J⁰ = ψ†ψ`, at `c = -1` it is `ψ̄ψ` (standard representation). -/
noncomputable def frameDensity (c : ℝ) (ψ : (Fin 4 → ℝ) → Fin 4 → ℂ) : (Fin 4 → ℝ) → ℝ :=
  fun x => ‖ψ x 0‖ ^ 2 + ‖ψ x 1‖ ^ 2 + c * (‖ψ x 2‖ ^ 2 + ‖ψ x 3‖ ^ 2)

/-- The polynomial part of `quadSol`. -/
noncomputable def quadPoly (m : ℝ) : (Fin 4 → ℝ) → Fin 4 → ℂ := fun x =>
  ![-2 * (x 3 : ℂ) + I * ((m * (x 1 ^ 2 + x 2 ^ 2 - 2 * x 3 ^ 2) : ℝ) : ℂ), (x 1 : ℂ) + I * (x 2 : ℂ),
    -2 * (x 3 : ℂ), (x 1 : ℂ) + I * (x 2 : ℂ)]

/-- A stationary free solution of frequency `m`, polynomial in space:
`e^{-imt}(-2z + imu, x + iy, -2z, x + iy)` with `u = x² + y² - 2z²`. -/
noncomputable def quadSol (m : ℝ) : (Fin 4 → ℝ) → Fin 4 → ℂ :=
  fun x => exp (-(I * (m * x 0 : ℝ))) • quadPoly m x

/-- The partial derivatives of `quadPoly`. -/
noncomputable def quadD (m : ℝ) (x : Fin 4 → ℝ) : Fin 4 → Fin 4 → ℂ :=
  ![![0, 0, 0, 0], ![I * ((2 * m * x 1 : ℝ) : ℂ), 1, 0, 1], ![I * ((2 * m * x 2 : ℝ) : ℂ), I, 0, I],
    ![-2 - I * ((4 * m * x 3 : ℝ) : ℂ), 0, -2, 0]]

theorem contDiff_coordC (k : Fin 4) {n : WithTop ℕ∞} : ContDiff ℝ n fun y : Fin 4 → ℝ => (y k : ℂ) :=
  ofRealCLM.contDiff.comp (contDiff_pi.1 contDiff_id k)

theorem contDiff_quadPoly (m : ℝ) {n : WithTop ℕ∞} : ContDiff ℝ n (quadPoly m) := by
  have u : ContDiff ℝ n fun y : Fin 4 → ℝ => ((m * (y 1 ^ 2 + y 2 ^ 2 - 2 * y 3 ^ 2) : ℝ) : ℂ) := by
    have c : ∀ k : Fin 4, ContDiff ℝ n fun y : Fin 4 → ℝ => y k := fun k => contDiff_pi.1 contDiff_id k
    exact ofRealCLM.contDiff.comp (contDiff_const.mul ((((c 1).pow 2).add ((c 2).pow 2)).sub
      (contDiff_const.mul ((c 3).pow 2))))
  refine contDiff_pi.2 fun a => ?_
  fin_cases a
  · exact (contDiff_const.mul (contDiff_coordC 3)).add (contDiff_const.mul u)
  · exact (contDiff_coordC 1).add (contDiff_const.mul (contDiff_coordC 2))
  · exact contDiff_const.mul (contDiff_coordC 3)
  · exact (contDiff_coordC 1).add (contDiff_const.mul (contDiff_coordC 2))

theorem contDiff_quadSol (m : ℝ) {n : WithTop ℕ∞} : ContDiff ℝ n (quadSol m) :=
  (contDiff_phase m).smul (contDiff_quadPoly m)

theorem spinorPartial_quadSol (m : ℝ) (x : Fin 4 → ℝ) (μ : Fin 4) :
    spinorPartial (quadSol m) x μ
      = exp (-(I * (m * x 0 : ℝ))) • (quadD m x μ + (if μ = 0 then -(I * m) else 0) • quadPoly m x) := by
  have c : ∀ k : Fin 4, HasFDerivAt (fun y : Fin 4 → ℝ => (y k : ℂ))
      (ofRealCLM.comp (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) k)) x := fun k =>
    ofRealCLM.hasFDerivAt.comp x (hasFDerivAt_apply (𝕜 := ℝ) k x)
  have u : HasFDerivAt (fun y : Fin 4 → ℝ => ((m * (y 1 ^ 2 + y 2 ^ 2 - 2 * y 3 ^ 2) : ℝ) : ℂ))
      (ofRealCLM.comp (m • ((2 * x 1) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 1
        + (2 * x 2) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 2
        - (4 * x 3) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 3))) x := by
    refine ofRealCLM.hasFDerivAt.comp x ?_
    have p := ((((hasFDerivAt_apply (𝕜 := ℝ) (1 : Fin 4) x).pow 2).add ((hasFDerivAt_apply (𝕜 := ℝ) (2 : Fin 4) x).pow 2)).sub
      (((hasFDerivAt_apply (𝕜 := ℝ) (3 : Fin 4) x).pow 2).const_mul 2)).const_mul m
    refine p.congr_fderiv ?_
    refine ContinuousLinearMap.ext fun w => ?_
    simp only [_root_.add_apply, _root_.sub_apply, _root_.smul_apply, ContinuousLinearMap.proj_apply, smul_eq_mul,
      nsmul_eq_mul, Nat.cast_ofNat, Nat.add_one_sub_one, pow_one]
    ring
  have h : HasFDerivAt (quadPoly m) (ContinuousLinearMap.pi
      ![(-2 : ℂ) • ofRealCLM.comp (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 3)
          + I • ofRealCLM.comp (m • ((2 * x 1) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 1
            + (2 * x 2) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 2
            - (4 * x 3) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 3)),
        ofRealCLM.comp (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 1)
          + I • ofRealCLM.comp (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 2),
        (-2 : ℂ) • ofRealCLM.comp (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 3),
        ofRealCLM.comp (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 1)
          + I • ofRealCLM.comp (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 2)]) x := by
    refine hasFDerivAt_pi.2 fun a => ?_
    fin_cases a
    · exact ((c 3).const_mul (-2)).add (u.const_mul I)
    · exact (c 1).add ((c 2).const_mul I)
    · exact (c 3).const_mul (-2)
    · exact (c 1).add ((c 2).const_mul I)
  have s := spinorPartial_phase_smul m h μ
  unfold quadSol
  rw [s]
  congr 2
  funext a
  unfold quadD
  fin_cases μ <;> fin_cases a <;> simp [Pi.single_apply] <;> ring

theorem quadSol_solves (m : ℝ) (x : Fin 4 → ℝ) :
    diracOp gam (fun _ => 0) 0 m (quadSol m x) (spinorPartial (quadSol m) x) = 0 := by
  funext a
  unfold diracOp
  simp only [spinorPartial_quadSol, quadSol, quadD, quadPoly]
  fin_cases a <;> simp [gam, Fin.sum_univ_four, Matrix.mulVec, dotProduct] <;> ring_nf <;> simp [I_sq] <;> ring

theorem bil_quadSol (m : ℝ) (M : Matrix (Fin 4) (Fin 4) ℂ) (y : Fin 4 → ℝ) :
    bil (gam 0) M (quadSol m) y = diracBar (gam 0) (quadPoly m y) ⬝ᵥ (M *ᵥ quadPoly m y) := by
  unfold bil quadSol
  exact bar_phase M _ _ _

/-- `ψ̄ψ` of `quadSol` is `(mu)²`. -/
theorem scalar_quadSol (m : ℝ) :
    bil (gam 0) 1 (quadSol m) = fun y => (((m * (y 1 ^ 2 + y 2 ^ 2 - 2 * y 3 ^ 2)) ^ 2 : ℝ) : ℂ) := by
  funext y
  rw [bil_quadSol]
  simp [quadPoly, diracBar, gam, Matrix.mulVec, Matrix.vecMul, dotProduct, Fin.sum_univ_four, Matrix.one_apply,
    map_ofNat]
  ring_nf
  simp [I_sq]
  ring

theorem frameDensity_quadSol (c m : ℝ) :
    frameDensity c (quadSol m) = fun y => (m * (y 1 ^ 2 + y 2 ^ 2 - 2 * y 3 ^ 2)) ^ 2
      + (1 + c) * (y 1 ^ 2 + y 2 ^ 2 + 4 * y 3 ^ 2) := by
  funext y
  have one : ‖exp (-(I * (m * y 0 : ℝ)))‖ = 1 := by
    rw [show -(I * ((m * y 0 : ℝ) : ℂ)) = ((-(m * y 0) : ℝ) : ℂ) * I by push_cast; ring, norm_exp_ofReal_mul_I]
  unfold frameDensity quadSol quadPoly
  simp only [Pi.smul_apply, smul_eq_mul, norm_mul, one, one_mul, ← normSq_eq_norm_sq]
  simp [normSq_apply, ← ofReal_pow]
  ring

/-- All second partial derivatives of `(mu)²` vanish at the origin, and the Laplacian of `|L|² + c |S|²` there is
`12 (1 + c)`. -/
theorem second_partials_quadSol (m c : ℝ) :
    (∀ μ ν : Fin 4, cpartial (fun y => cpartial (bil (gam 0) 1 (quadSol m)) y ν) 0 μ = 0) ∧
      ∑ i : Fin 3, fderiv ℝ (fun y => fderiv ℝ (frameDensity c (quadSol m)) y (Pi.single i.succ 1)) 0
        (Pi.single i.succ 1) = 12 * (1 + c) := by
  have p : ∀ (k : Fin 4) (y : Fin 4 → ℝ), HasFDerivAt (fun z : Fin 4 → ℝ => z k)
      (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) k) y := fun k y => hasFDerivAt_apply k y
  have u : ∀ y : Fin 4 → ℝ, HasFDerivAt (fun z : Fin 4 → ℝ => z 1 ^ 2 + z 2 ^ 2 - 2 * z 3 ^ 2)
      ((2 * y 1) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 1
        + (2 * y 2) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 2
        - (4 * y 3) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 3) y := by
    intro y
    refine ((((p 1 y).pow 2).add ((p 2 y).pow 2)).sub (((p 3 y).pow 2).const_mul 2)).congr_fderiv ?_
    refine ContinuousLinearMap.ext fun w => ?_
    simp
    ring
  have q : ∀ y : Fin 4 → ℝ, HasFDerivAt (fun z : Fin 4 → ℝ => z 1 ^ 2 + z 2 ^ 2 + 4 * z 3 ^ 2)
      ((2 * y 1) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 1
        + (2 * y 2) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 2
        + (8 * y 3) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 3) y := by
    intro y
    refine ((((p 1 y).pow 2).add ((p 2 y).pow 2)).add (((p 3 y).pow 2).const_mul 4)).congr_fderiv ?_
    refine ContinuousLinearMap.ext fun w => ?_
    simp
    ring
  have sq : ∀ y : Fin 4 → ℝ, HasFDerivAt (fun z : Fin 4 → ℝ => (m * (z 1 ^ 2 + z 2 ^ 2 - 2 * z 3 ^ 2)) ^ 2)
      ((2 * m ^ 2 * (y 1 ^ 2 + y 2 ^ 2 - 2 * y 3 ^ 2)) •
        ((2 * y 1) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 1
          + (2 * y 2) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 2
          - (4 * y 3) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 3)) y := by
    intro y
    refine (((u y).const_mul m).pow 2).congr_fderiv ?_
    refine ContinuousLinearMap.ext fun w => ?_
    simp
    ring
  -- the first partial derivatives
  have ds : ∀ (ν : Fin 4) (y : Fin 4 → ℝ),
      fderiv ℝ (fun z : Fin 4 → ℝ => (m * (z 1 ^ 2 + z 2 ^ 2 - 2 * z 3 ^ 2)) ^ 2) y (Pi.single ν 1)
        = 2 * m ^ 2 * (y 1 ^ 2 + y 2 ^ 2 - 2 * y 3 ^ 2) * ![0, 2 * y 1, 2 * y 2, -(4 * y 3)] ν := by
    intro ν y
    rw [(sq y).fderiv]
    fin_cases ν <;> simp [Pi.single_apply]
  have linear : ∀ ν : Fin 4, ∃ L : (Fin 4 → ℝ) →L[ℝ] ℝ, ∀ y : Fin 4 → ℝ, ![0, 2 * y 1, 2 * y 2, -(4 * y 3)] ν = L y := by
    intro ν
    refine ⟨![0, (2 : ℝ) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 1,
      (2 : ℝ) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 2,
      -((4 : ℝ) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 3)] ν, fun y => ?_⟩
    fin_cases ν <;> simp
  have second : ∀ μ ν : Fin 4, HasFDerivAt
      (fun y : Fin 4 → ℝ => 2 * m ^ 2 * (y 1 ^ 2 + y 2 ^ 2 - 2 * y 3 ^ 2) * ![0, 2 * y 1, 2 * y 2, -(4 * y 3)] ν)
      (0 : (Fin 4 → ℝ) →L[ℝ] ℝ) 0 := by
    intro μ ν
    obtain ⟨L, hL⟩ := linear ν
    have h := ((u 0).const_mul (2 * m ^ 2)).mul (L.hasFDerivAt (x := (0 : Fin 4 → ℝ)))
    simp only [hL]
    refine h.congr_fderiv ?_
    simp
  have ofr : ∀ {f : (Fin 4 → ℝ) → ℝ} {y : Fin 4 → ℝ}, DifferentiableAt ℝ f y → ∀ ν : Fin 4,
      cpartial (fun z => (f z : ℂ)) y ν = (fderiv ℝ f y (Pi.single ν 1) : ℂ) := by
    intro f y hf ν
    have h : HasFDerivAt (fun z => (f z : ℂ)) (ofRealCLM.comp (fderiv ℝ f y)) y :=
      ofRealCLM.hasFDerivAt.comp y hf.hasFDerivAt
    unfold cpartial
    rw [h.fderiv]
    rfl
  constructor
  · intro μ ν
    have e : (fun y => cpartial (bil (gam 0) 1 (quadSol m)) y ν) = fun y =>
        ((2 * m ^ 2 * (y 1 ^ 2 + y 2 ^ 2 - 2 * y 3 ^ 2) * ![0, 2 * y 1, 2 * y 2, -(4 * y 3)] ν : ℝ) : ℂ) := by
      funext y
      rw [scalar_quadSol, ofr (sq y).differentiableAt, ds]
    rw [e, ofr (second μ ν).differentiableAt, (second μ ν).fderiv]
    simp
  · have df : ∀ y : Fin 4 → ℝ, HasFDerivAt (frameDensity c (quadSol m))
        ((2 * m ^ 2 * (y 1 ^ 2 + y 2 ^ 2 - 2 * y 3 ^ 2)) •
          ((2 * y 1) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 1
            + (2 * y 2) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 2
            - (4 * y 3) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 3)
          + (1 + c) • ((2 * y 1) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 1
            + (2 * y 2) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 2
            + (8 * y 3) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 3)) y := by
      intro y
      rw [frameDensity_quadSol]
      exact (sq y).add ((q y).const_mul (1 + c))
    have d1 : ∀ i : Fin 3, (fun y => fderiv ℝ (frameDensity c (quadSol m)) y (Pi.single i.succ 1))
        = fun y => 2 * m ^ 2 * (y 1 ^ 2 + y 2 ^ 2 - 2 * y 3 ^ 2) * ![0, 2 * y 1, 2 * y 2, -(4 * y 3)] i.succ
          + (1 + c) * ![0, 2 * y 1, 2 * y 2, 8 * y 3] i.succ := by
      intro i
      funext y
      rw [(df y).fderiv]
      fin_cases i <;> simp [Pi.single_apply, Fin.succ]
    have d2 : ∀ i : Fin 3, fderiv ℝ (fun y => fderiv ℝ (frameDensity c (quadSol m)) y (Pi.single i.succ 1)) 0
        (Pi.single i.succ 1) = (1 + c) * ![2, 2, 8] i := by
      intro i
      obtain ⟨L, hL, v⟩ : ∃ L : (Fin 4 → ℝ) →L[ℝ] ℝ,
          (∀ y : Fin 4 → ℝ, ![0, 2 * y 1, 2 * y 2, 8 * y 3] i.succ = L y) ∧ L (Pi.single i.succ 1) = ![2, 2, 8] i := by
        refine ⟨![(2 : ℝ) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 1,
          (2 : ℝ) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 2,
          (8 : ℝ) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 3] i, fun y => ?_, ?_⟩
        · fin_cases i <;> simp [Fin.succ]
        · fin_cases i <;> simp [Fin.succ, Pi.single_apply]
      have h : HasFDerivAt (fun y : Fin 4 → ℝ => 2 * m ^ 2 * (y 1 ^ 2 + y 2 ^ 2 - 2 * y 3 ^ 2)
            * ![0, 2 * y 1, 2 * y 2, -(4 * y 3)] i.succ + (1 + c) * L y) (0 + (1 + c) • L) 0 :=
        (second 0 i.succ).add ((L.hasFDerivAt (x := (0 : Fin 4 → ℝ))).const_mul (1 + c))
      rw [d1 i]
      simp only [hL]
      rw [h.fderiv, zero_add, _root_.smul_apply, v, smul_eq_mul]
    rw [Finset.sum_congr rfl fun i _ => d2 i, Fin.sum_univ_three]
    simp
    ring

/-- **No on-shell divergence of a covariant current of the class is a non-zero multiple of the Laplacian of a frame
density.** On the explicit free solution `quadSol`, every covariant parity-even current with at most one derivative has
zero divergence at the origin, while the Laplacian of `|L|² + c |S|²` there is `12 (1 + c)`. So for `c ≠ -1`, in
particular for `J⁰` (`c = 1`), no nonzero multiple of that Laplacian is the on-shell divergence of such a current. -/
theorem no_covariant_divergence_is_frame_laplacian (M : Fin 4 → Matrix (Fin 4) (Fin 4) ℂ)
    (N : Fin 4 → Fin 4 → Matrix (Fin 4) (Fin 4) ℂ) (M_vector : IsVector M) (M_parity : ParityEvenVector M)
    (M_real : ∀ μ, gam 0 * (M μ)ᴴ * gam 0 = M μ) (N_tensor : IsTensor N) (N_parity : ParityEvenTensor N) (m : ℝ) :
    (∀ x, diracOp gam (fun _ => 0) 0 m (quadSol m x) (spinorPartial (quadSol m) x) = 0) ∧
      ∑ μ, cpartial (current (gam 0) M N (fun _ _ => 0) 0 (quadSol m) μ) 0 μ = 0 ∧
      (∀ c : ℝ, ∑ i : Fin 3, fderiv ℝ (fun y => fderiv ℝ (frameDensity c (quadSol m)) y (Pi.single i.succ 1)) 0
        (Pi.single i.succ 1) = 12 * (1 + c)) ∧
      ∀ c κ : ℝ, c ≠ -1 → κ ≠ 0 → ∑ μ, cpartial (current (gam 0) M N (fun _ _ => 0) 0 (quadSol m) μ) 0 μ
        ≠ ((κ * ∑ i : Fin 3, fderiv ℝ (fun y => fderiv ℝ (frameDensity c (quadSol m)) y (Pi.single i.succ 1)) 0
          (Pi.single i.succ 1) : ℝ) : ℂ) := by
  obtain ⟨lam, h⟩ := covariant_divergence_on_shell M N M_vector M_parity M_real N_tensor N_parity
  have zero : ∑ μ, cpartial (current (gam 0) M N (fun _ _ => 0) 0 (quadSol m) μ) 0 μ = 0 := by
    rw [h (fun _ _ => 0) 0 m (quadSol m) Set.univ isOpen_univ (contDiff_quadSol m).contDiffOn
      (fun y _ => quadSol_solves m y) 0 (Set.mem_univ _)]
    simp [(second_partials_quadSol m 0).1]
  refine ⟨quadSol_solves m, zero, fun c => (second_partials_quadSol m c).2, fun c κ hc hκ e => ?_⟩
  rw [zero, (second_partials_quadSol m c).2] at e
  have : κ * (12 * (1 + c)) = 0 := by exact_mod_cast e.symm
  rcases mul_eq_zero.1 this with k | k
  · exact hκ k
  · exact hc (by linarith)

/-! ### Zero net flux of `∇J⁰` without zero flux -/

/-- A standing wave of the free Dirac equation along the third axis, for `E² = m² + p²`. -/
noncomputable def standing (E p m : ℝ) : (Fin 4 → ℝ) → Fin 4 → ℂ :=
  fun x => exp (-(I * (E * x 0 : ℝ))) •
    ![(((E + m) * Real.cos (p * x 3) : ℝ) : ℂ), 0, I * ((p * Real.sin (p * x 3) : ℝ) : ℂ), 0]

theorem standing_solves {E p m : ℝ} (hE : E ^ 2 = m ^ 2 + p ^ 2) (x : Fin 4 → ℝ) :
    diracOp gam (fun _ => 0) 0 m (standing E p m x) (spinorPartial (standing E p m) x) = 0 := by
  have a : HasFDerivAt (fun y : Fin 4 → ℝ => p * y 3)
      (p • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 3) x :=
    (hasFDerivAt_apply (𝕜 := ℝ) (3 : Fin 4) x).const_mul p
  have cs := ofRealCLM.hasFDerivAt.comp x (a.cos.const_mul (E + m))
  have sn := ofRealCLM.hasFDerivAt.comp x (a.sin.const_mul p)
  have v : HasFDerivAt (fun y : Fin 4 → ℝ => ![(((E + m) * Real.cos (p * y 3) : ℝ) : ℂ), 0,
      I * ((p * Real.sin (p * y 3) : ℝ) : ℂ), 0])
      (ContinuousLinearMap.pi ![ofRealCLM.comp ((E + m) • -Real.sin (p * x 3) •
          (p • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 3)), 0,
        I • ofRealCLM.comp (p • Real.cos (p * x 3) •
          (p • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 3)), 0]) x := by
    refine hasFDerivAt_pi.2 fun a => ?_
    fin_cases a
    · exact cs
    · exact hasFDerivAt_const 0 x
    · exact sn.const_mul I
    · exact hasFDerivAt_const 0 x
  have d : ∀ μ : Fin 4, spinorPartial (standing E p m) x μ = exp (-(I * (E * x 0 : ℝ))) •
      (![![0, 0, 0, 0], ![0, 0, 0, 0], ![0, 0, 0, 0],
          ![((-((E + m) * Real.sin (p * x 3) * p) : ℝ) : ℂ), 0, I * ((p * Real.cos (p * x 3) * p : ℝ) : ℂ), 0]] μ
        + (if μ = 0 then -(I * E) else 0) •
          ![(((E + m) * Real.cos (p * x 3) : ℝ) : ℂ), 0, I * ((p * Real.sin (p * x 3) : ℝ) : ℂ), 0]) := by
    intro μ
    have s := spinorPartial_phase_smul E v μ
    unfold standing
    rw [s]
    congr 2
    funext b
    fin_cases μ <;> fin_cases b <;> simp [Pi.single_apply] <;> ring
  have hE' : (E : ℂ) ^ 2 = (m : ℂ) ^ 2 + (p : ℂ) ^ 2 := by exact_mod_cast congrArg ((↑) : ℝ → ℂ) hE
  funext b
  unfold diracOp
  simp only [d, standing, ofReal_mul, ofReal_add, ofReal_neg]
  generalize exp (-(I * ((E : ℂ) * (x 0 : ℂ)))) = w
  generalize ((Real.cos (p * x 3) : ℝ) : ℂ) = C
  generalize ((Real.sin (p * x 3) : ℝ) : ℂ) = T
  fin_cases b <;> simp [gam, Fin.sum_univ_four, Matrix.mulVec, dotProduct] <;> ring_nf <;> simp [I_sq] <;> ring_nf
  linear_combination (w * C) * hE'

/-- **Zero net flux of `∇J⁰` through a box does not give zero flux.** For the standing wave with `E² = m² + p²`,
`m ≠ 0`, `p > 0`, at every time, the flux of the gradient of `J⁰ = ψ†ψ` through the faces of every box whose faces
across the third axis are at `π/(4p)` and `π/(4p) + π/p` is zero, while the normal derivative of `J⁰` vanishes nowhere
on those two faces. -/
theorem density_net_flux_zero_not_pointwise {E p m : ℝ} (hE : E ^ 2 = m ^ 2 + p ^ 2) (hp : 0 < p) (hm : m ≠ 0)
    (t : ℝ) (a b : Fin 3 → ℝ) (za : a 2 = Real.pi / (4 * p)) (zb : b 2 = a 2 + Real.pi / p) :
    (∀ x, diracOp gam (fun _ => 0) 0 m (standing E p m x) (spinorPartial (standing E p m) x) = 0) ∧
      boxFlux a b (fun i y => partialD i (fun z => frameDensity 1 (standing E p m) (Fin.cons t z)) y) = 0 ∧
      ∀ y : Fin 3 → ℝ, y 2 = a 2 ∨ y 2 = b 2 →
        partialD 2 (fun z => frameDensity 1 (standing E p m) (Fin.cons t z)) y ≠ 0 := by
  set h : ℝ → ℝ := fun z => ((E + m) * Real.cos (p * z)) ^ 2 + (p * Real.sin (p * z)) ^ 2 with hh
  have dens : (fun z : Fin 3 → ℝ => frameDensity 1 (standing E p m) (Fin.cons t z)) = fun z => h (z 2) := by
    funext z
    have c3 : (Fin.cons t z : Fin 4 → ℝ) 3 = z 2 := rfl
    have one : ‖exp (-(I * (E * (Fin.cons t z : Fin 4 → ℝ) 0 : ℝ)))‖ = 1 := by
      rw [show -(I * ((E * (Fin.cons t z : Fin 4 → ℝ) 0 : ℝ) : ℂ))
        = ((-(E * (Fin.cons t z : Fin 4 → ℝ) 0) : ℝ) : ℂ) * I by push_cast; ring, norm_exp_ofReal_mul_I]
    unfold frameDensity standing
    simp only [Pi.smul_apply, smul_eq_mul, norm_mul, one, one_mul, c3, hh]
    simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Matrix.cons_val_three,
      Matrix.tail_cons, Matrix.head_cons, norm_zero, norm_mul, norm_I, one_mul, norm_real, Real.norm_eq_abs]
    simp only [mul_pow, sq_abs]
    ring
  have dh : ∀ z, HasDerivAt h (-(p * ((E + m) ^ 2 - p ^ 2) * Real.sin (2 * (p * z)))) z := by
    intro z
    have a : HasDerivAt (fun z => p * z) p z := by simpa using (hasDerivAt_id z).const_mul p
    have s := ((a.cos.const_mul (E + m)).pow 2).add ((a.sin.const_mul p).pow 2)
    refine s.congr_deriv ?_
    rw [Real.sin_two_mul]
    norm_num
    ring
  have factor : (E + m) ^ 2 - p ^ 2 = 2 * m * (E + m) := by linear_combination hE
  have Em : E + m ≠ 0 := by
    intro z
    have e : E = -m := by linarith
    rw [e, neg_sq] at hE
    have : p ^ 2 = 0 := by linarith
    exact hp.ne' (pow_eq_zero_iff two_ne_zero |>.1 this)
  have pd : ∀ (i : Fin 3) (y : Fin 3 → ℝ), partialD i (fun z => h (z 2)) y
      = if i = 2 then -(p * ((E + m) ^ 2 - p ^ 2) * Real.sin (2 * (p * y 2))) else 0 := by
    intro i y
    have c : HasFDerivAt (fun z : Fin 3 → ℝ => h (z 2))
        ((-(p * ((E + m) ^ 2 - p ^ 2) * Real.sin (2 * (p * y 2)))) •
          ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) 2) y :=
      HasDerivAt.comp_hasFDerivAt (f := fun z : Fin 3 → ℝ => z 2) y (dh (y 2)) (hasFDerivAt_apply (𝕜 := ℝ) (2 : Fin 3) y)
    unfold partialD
    rw [c.fderiv]
    fin_cases i <;> simp [Pi.single_apply]
  have s1 : Real.sin (2 * (p * a 2)) = 1 := by
    rw [za, show 2 * (p * (Real.pi / (4 * p))) = Real.pi / 2 by field_simp; ring, Real.sin_pi_div_two]
  have s2 : Real.sin (2 * (p * b 2)) = 1 := by
    rw [zb, za, show 2 * (p * (Real.pi / (4 * p) + Real.pi / p)) = Real.pi / 2 + 2 * Real.pi by field_simp; ring,
      Real.sin_add_two_pi, Real.sin_pi_div_two]
  refine ⟨standing_solves hE, ?_, fun y hy => ?_⟩
  · unfold boxFlux
    refine Finset.sum_eq_zero fun i _ => sub_eq_zero.2 ?_
    refine congrArg _ (funext fun y => ?_)
    dsimp only
    rw [dens, pd, pd]
    by_cases hi : i = 2
    · subst hi
      rw [if_pos rfl, if_pos rfl, Fin.insertNth_apply_same, Fin.insertNth_apply_same, s1, s2]
    · rw [if_neg hi, if_neg hi]
  · rw [dens, pd, if_pos rfl]
    have s : Real.sin (2 * (p * y 2)) = 1 := by
      rcases hy with e | e <;> rw [e]
      · exact s1
      · exact s2
    rw [s, mul_one, neg_ne_zero, factor]
    exact mul_ne_zero hp.ne' (mul_ne_zero (mul_ne_zero two_ne_zero hm) Em)

/-! ### The squared action paired with `ψ†`, in static fields -/

section Squared

open AimProofs.Squared

variable (P : Potentials) (c : ℝ)

/-- For one smooth function, `Re (f̄ π_k π_k f) = |π_k f|² - ½ ∂_k ∂_k |f|²`. -/
theorem re_conj_mom_mom (k : Fin 3) (f : Smooth) (x : AimProofs.Squared.Space) :
    (conj ((f : AimProofs.Squared.Space → ℂ) x) * (mom P c k (mom P c k f) : AimProofs.Squared.Space → ℂ) x).re
      = ‖(mom P c k f : AimProofs.Squared.Space → ℂ) x‖ ^ 2
        - 1 / 2 * pd k (pd k fun y => ‖(f : AimProofs.Squared.Space → ℂ) y‖ ^ 2) x := by
  have dd : ∀ (g : Smooth) (y : AimProofs.Squared.Space), HasFDerivAt (g : AimProofs.Squared.Space → ℂ)
      (fderiv ℝ (g : AimProofs.Squared.Space → ℂ) y) y := fun g y => (smooth_diff g y).hasFDerivAt
  have pair : ∀ (g h : Smooth) (y : AimProofs.Squared.Space), HasFDerivAt
      (fun z => (conj ((g : AimProofs.Squared.Space → ℂ) z) * (h : AimProofs.Squared.Space → ℂ) z).re)
      (reCLM.comp (conj ((g : AimProofs.Squared.Space → ℂ) y) • fderiv ℝ (h : AimProofs.Squared.Space → ℂ) y
        + (h : AimProofs.Squared.Space → ℂ) y •
          (conjCLE.toContinuousLinearMap.comp (fderiv ℝ (g : AimProofs.Squared.Space → ℂ) y)))) y := by
    intro g h y
    have cg := conjCLE.toContinuousLinearMap.hasFDerivAt.comp y (dd g y)
    exact reCLM.hasFDerivAt.comp y (cg.mul (dd h y))
  have n : (fun y => ‖(f : AimProofs.Squared.Space → ℂ) y‖ ^ 2)
      = fun y => (conj ((f : AimProofs.Squared.Space → ℂ) y) * (f : AimProofs.Squared.Space → ℂ) y).re := by
    funext y
    rw [← normSq_eq_norm_sq, mul_comm, mul_conj, ofReal_re]
  have d1 : pd k (fun y => ‖(f : AimProofs.Squared.Space → ℂ) y‖ ^ 2) = fun y =>
      2 * (conj ((f : AimProofs.Squared.Space → ℂ) y) * (AimProofs.Squared.deriv k f : AimProofs.Squared.Space → ℂ) y).re := by
    funext y
    unfold pd
    rw [n, (pair f f y).fderiv]
    change (conj ((f : AimProofs.Squared.Space → ℂ) y) * fderiv ℝ (f : AimProofs.Squared.Space → ℂ) y (Pi.single k 1)
      + (f : AimProofs.Squared.Space → ℂ) y * conj (fderiv ℝ (f : AimProofs.Squared.Space → ℂ) y (Pi.single k 1))).re = _
    change _ = 2 * (conj ((f : AimProofs.Squared.Space → ℂ) y)
      * fderiv ℝ (f : AimProofs.Squared.Space → ℂ) y (Pi.single k 1)).re
    simp [mul_re]
    ring
  have d2 : pd k (pd k fun y => ‖(f : AimProofs.Squared.Space → ℂ) y‖ ^ 2) x
      = 2 * (conj ((AimProofs.Squared.deriv k f : AimProofs.Squared.Space → ℂ) x)
            * (AimProofs.Squared.deriv k f : AimProofs.Squared.Space → ℂ) x
          + conj ((f : AimProofs.Squared.Space → ℂ) x)
            * (AimProofs.Squared.deriv k (AimProofs.Squared.deriv k f) : AimProofs.Squared.Space → ℂ) x).re := by
    rw [d1]
    unfold pd
    rw [((pair f (AimProofs.Squared.deriv k f) x).const_mul 2).fderiv]
    change 2 * (conj ((f : AimProofs.Squared.Space → ℂ) x)
        * fderiv ℝ (AimProofs.Squared.deriv k f : AimProofs.Squared.Space → ℂ) x (Pi.single k 1)
      + (AimProofs.Squared.deriv k f : AimProofs.Squared.Space → ℂ) x
        * conj (fderiv ℝ (f : AimProofs.Squared.Space → ℂ) x (Pi.single k 1))).re = _
    rw [add_comm (conj ((AimProofs.Squared.deriv k f : AimProofs.Squared.Space → ℂ) x) * _),
      mul_comm (conj ((AimProofs.Squared.deriv k f : AimProofs.Squared.Space → ℂ) x))]
    rfl
  have a : aOverC P c k x = ((P.A k x / c : ℝ) : ℂ) := by
    unfold aOverC
    push_cast
    rfl
  have a' : ((AimProofs.Squared.pd k (P.A k) x : ℝ) : ℂ) / (c : ℂ) = ((AimProofs.Squared.pd k (P.A k) x / c : ℝ) : ℂ) := by
    push_cast
    rfl
  rw [mom_mom, mom_apply, d2, a, a', ← normSq_eq_norm_sq]
  generalize (f : AimProofs.Squared.Space → ℂ) x = u
  generalize (AimProofs.Squared.deriv k f : AimProofs.Squared.Space → ℂ) x = v
  generalize (AimProofs.Squared.deriv k (AimProofs.Squared.deriv k f) : AimProofs.Squared.Space → ℂ) x = w
  generalize P.A k x / c = r
  generalize AimProofs.Squared.pd k (P.A k) x / c = r'
  simp [normSq_apply, mul_re, mul_im]
  ring

/-- A matrix acting on a spinor after an operator on each component, at a point. -/
theorem matrix_each_apply (M : Fin 3 → Matrix (Fin 4) (Fin 4) ℂ) (T : Fin 3 → Module.End ℂ Smooth) (ψ : Spinor)
    (a : Fin 4) (x : AimProofs.Squared.Space) :
    ((((∑ k, matrixOp (M k) * each (T k)) ψ) a : Smooth) : AimProofs.Squared.Space → ℂ) x
      = ∑ k, ∑ b, M k a b * ((T k (ψ b) : Smooth) : AimProofs.Squared.Space → ℂ) x := by
  have e : ((∑ k, matrixOp (M k) * each (T k)) ψ) a = ∑ k, ∑ b, M k a b • T k (ψ b) := by
    rw [LinearMap.sum_apply, Finset.sum_apply]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [Module.End.mul_apply, matrixOp_apply]
    rfl
  rw [e]
  simp only [Submodule.coe_sum, Finset.sum_apply, Submodule.coe_smul, Pi.smul_apply, smul_eq_mul]

theorem kinetic_apply (ψ : Spinor) (a : Fin 4) (x : AimProofs.Squared.Space) :
    ((((∑ k, each (mom P c k) * each (mom P c k)) ψ) a : Smooth) : AimProofs.Squared.Space → ℂ) x
      = ∑ k, ((mom P c k (mom P c k (ψ a)) : Smooth) : AimProofs.Squared.Space → ℂ) x := by
  have e : ((∑ k, each (mom P c k) * each (mom P c k)) ψ) a = ∑ k, mom P c k (mom P c k (ψ a)) := by
    rw [LinearMap.sum_apply, Finset.sum_apply]
    rfl
  rw [e]
  simp only [Submodule.coe_sum, Finset.sum_apply]

/-- The expectation value of a Hermitian matrix is real. -/
theorem im_hermitian_form {M : Matrix (Fin 4) (Fin 4) ℂ} (h : Mᴴ = M) (v : Fin 4 → ℂ) :
    (∑ a, conj (v a) * ∑ b, M a b * v b).im = 0 := by
  have e : conj (∑ a, conj (v a) * ∑ b, M a b * v b) = ∑ a, conj (v a) * ∑ b, M a b * v b := by
    simp only [map_sum, map_mul, Complex.conj_conj, Finset.mul_sum]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => ?_
    have : conj (M b a) = M a b := by
      have := congrFun (congrFun h a) b
      rwa [conjTranspose_apply] at this
    rw [this]
    ring
  exact conj_eq_iff_im.1 e

/-- **The value of the squared action paired with `ψ†`.** For a Dirac eigenstate with real energy in static smooth
fields, `½[(ε + φ)²/c² - c²] J⁰ - ½|πψ|² - (1/2c) ψ† Σ·B ψ = -¼ ∇² J⁰`. -/
theorem psi_dagger_squared_value (α S : Fin 3 → Matrix (Fin 4) (Fin 4) ℂ) (β : Matrix (Fin 4) (Fin 4) ℂ)
    (hD : DiracMatrices α β S) (hα : ∀ k, (α k)ᴴ = α k) (hc : c ≠ 0) (ε : ℝ) (ψ : Spinor)
    (hψ : hamiltonian P c α β ψ = (ε : ℂ) • ψ) (x : AimProofs.Squared.Space) :
    1 / 2 * ((ε + P.φ x) ^ 2 / c ^ 2 - c ^ 2) * ∑ a, ‖(ψ a : AimProofs.Squared.Space → ℂ) x‖ ^ 2
        - 1 / 2 * ∑ k, ∑ a, ‖(mom P c k (ψ a) : AimProofs.Squared.Space → ℂ) x‖ ^ 2
        - 1 / (2 * c) * ∑ k, magnetic P k x
          * (∑ a, conj ((ψ a : AimProofs.Squared.Space → ℂ) x)
              * ∑ b, S k a b * (ψ b : AimProofs.Squared.Space → ℂ) x).re
      = -(1 / 4) * ∑ k, pd k (pd k fun y => ∑ a, ‖(ψ a : AimProofs.Squared.Space → ℂ) y‖ ^ 2) x := by
  set v : Fin 4 → ℂ := fun a => (ψ a : AimProofs.Squared.Space → ℂ) x with hv
  set κ : ℝ := (ε + P.φ x) ^ 2 / c ^ 2 - c ^ 2 with hκ
  have eq : ∀ a, (∑ k, ((mom P c k (mom P c k (ψ a)) : Smooth) : AimProofs.Squared.Space → ℂ) x)
      + (c : ℂ)⁻¹ * (∑ k, ∑ b, S k a b * ((magnetic P k x : ℂ) * v b))
      - I / (c : ℂ) * (∑ k, ∑ b, α k a b * ((electric P k x : ℂ) * v b)) = (κ : ℂ) * v a := by
    intro a
    have h := squared_dirac_pointwise P c α β S hD hc (ε : ℂ) ψ hψ a x
    have split : ((((((∑ k, each (mom P c k) * each (mom P c k)) + (c : ℂ)⁻¹ • (∑ k, matrixOp (S k) * each (magneticOp P k))
          - (I / (c : ℂ)) • ∑ k, matrixOp (α k) * each (electricOp P k)) ψ) a : Smooth)
          : AimProofs.Squared.Space → ℂ) x)
        = ((((∑ k, each (mom P c k) * each (mom P c k)) ψ) a : Smooth) : AimProofs.Squared.Space → ℂ) x
          + (c : ℂ)⁻¹ * ((((∑ k, matrixOp (S k) * each (magneticOp P k)) ψ) a : Smooth) : AimProofs.Squared.Space → ℂ) x
          - I / (c : ℂ) * ((((∑ k, matrixOp (α k) * each (electricOp P k)) ψ) a : Smooth) : AimProofs.Squared.Space → ℂ) x :=
      rfl
    rw [split, kinetic_apply, matrix_each_apply, matrix_each_apply] at h
    have r : ((ε : ℂ) + (P.φ x : ℂ)) ^ 2 / (c : ℂ) ^ 2 - (c : ℂ) ^ 2 = (κ : ℂ) := by
      rw [hκ]
      push_cast
      rfl
    rw [r] at h
    exact h
  have total : ∑ a, (conj (v a) * ((∑ k, ((mom P c k (mom P c k (ψ a)) : Smooth) : AimProofs.Squared.Space → ℂ) x)
        + (c : ℂ)⁻¹ * (∑ k, ∑ b, S k a b * ((magnetic P k x : ℂ) * v b))
        - I / (c : ℂ) * (∑ k, ∑ b, α k a b * ((electric P k x : ℂ) * v b)))).re
      = ∑ a, (conj (v a) * ((κ : ℂ) * v a)).re :=
    Finset.sum_congr rfl fun a _ => by rw [eq a]
  have rhs : ∑ a, (conj (v a) * ((κ : ℂ) * v a)).re = κ * ∑ a, ‖v a‖ ^ 2 := by
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun a _ => ?_
    rw [← mul_assoc, mul_comm (conj (v a)), mul_assoc, re_ofReal_mul, mul_comm (conj (v a)), mul_conj, ofReal_re,
      normSq_eq_norm_sq]
  have mat : ∀ (M : Fin 3 → Matrix (Fin 4) (Fin 4) ℂ) (F : Fin 3 → ℝ),
      ∑ a, conj (v a) * ∑ k, ∑ b, M k a b * ((F k : ℂ) * v b)
        = ∑ k, (F k : ℂ) * ∑ a, conj (v a) * ∑ b, M k a b * v b := by
    intro M F
    simp only [Finset.mul_sum]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ => ?_
    ring
  have kin : ∑ a, (conj (v a) * ∑ k, ((mom P c k (mom P c k (ψ a)) : Smooth) : AimProofs.Squared.Space → ℂ) x).re
      = (∑ k, ∑ a, ‖(mom P c k (ψ a) : AimProofs.Squared.Space → ℂ) x‖ ^ 2)
        - 1 / 2 * ∑ k, ∑ a, pd k (pd k fun y => ‖(ψ a : AimProofs.Squared.Space → ℂ) y‖ ^ 2) x := by
    simp only [Finset.mul_sum, re_sum]
    rw [Finset.sum_comm, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl fun a _ => re_conj_mom_mom P c k (ψ a) x
  have mag : ∑ a, (conj (v a) * ((c : ℂ)⁻¹ * ∑ k, ∑ b, S k a b * ((magnetic P k x : ℂ) * v b))).re
      = c⁻¹ * ∑ k, magnetic P k x * (∑ a, conj (v a) * ∑ b, S k a b * v b).re := by
    rw [← re_sum]
    have : ∑ a, conj (v a) * ((c : ℂ)⁻¹ * ∑ k, ∑ b, S k a b * ((magnetic P k x : ℂ) * v b))
        = ((c⁻¹ : ℝ) : ℂ) * ∑ k, (magnetic P k x : ℂ) * ∑ a, conj (v a) * ∑ b, S k a b * v b := by
      rw [← mat S fun k => magnetic P k x, Finset.mul_sum]
      refine Finset.sum_congr rfl fun a _ => ?_
      rw [ofReal_inv]
      ring
    rw [this, re_ofReal_mul, re_sum]
    exact congrArg _ (Finset.sum_congr rfl fun k _ => re_ofReal_mul _ _)
  have ele : ∑ a, (conj (v a) * (I / (c : ℂ) * ∑ k, ∑ b, α k a b * ((electric P k x : ℂ) * v b))).re = 0 := by
    rw [← re_sum]
    have : ∑ a, conj (v a) * (I / (c : ℂ) * ∑ k, ∑ b, α k a b * ((electric P k x : ℂ) * v b))
        = I * ((c⁻¹ : ℝ) : ℂ) * ∑ k, (electric P k x : ℂ) * ∑ a, conj (v a) * ∑ b, α k a b * v b := by
      rw [← mat α fun k => electric P k x, Finset.mul_sum]
      refine Finset.sum_congr rfl fun a _ => ?_
      rw [ofReal_inv]
      ring
    rw [this]
    have real : (∑ k, (electric P k x : ℂ) * ∑ a, conj (v a) * ∑ b, α k a b * v b).im = 0 := by
      rw [im_sum]
      refine Finset.sum_eq_zero fun k _ => ?_
      rw [im_ofReal_mul, im_hermitian_form (hα k), mul_zero]
    rw [mul_assoc, I_mul_re, im_ofReal_mul, real, mul_zero, neg_zero]
  have lap : ∀ k, pd k (pd k fun y => ∑ a, ‖(ψ a : AimProofs.Squared.Space → ℂ) y‖ ^ 2) x
      = ∑ a, pd k (pd k fun y => ‖(ψ a : AimProofs.Squared.Space → ℂ) y‖ ^ 2) x := by
    intro k
    have s : ∀ a, ContDiff ℝ 2 fun y => ‖(ψ a : AimProofs.Squared.Space → ℂ) y‖ ^ 2 := fun a =>
      ((smooth_cd (ψ a)).of_le (WithTop.coe_le_coe.2 le_top)).norm_sq ℝ
    have sum1 : pd k (fun y => ∑ a, ‖(ψ a : AimProofs.Squared.Space → ℂ) y‖ ^ 2)
        = fun y => ∑ a, pd k (fun z => ‖(ψ a : AimProofs.Squared.Space → ℂ) z‖ ^ 2) y := by
      funext y
      unfold pd
      rw [fderiv_fun_sum fun a _ => (s a).differentiable two_ne_zero y, _root_.sum_apply]
    have d : ∀ a, Differentiable ℝ (pd k fun z => ‖(ψ a : AimProofs.Squared.Space → ℂ) z‖ ^ 2) := fun a =>
      (((s a).fderiv_right (m := 1) (by norm_num)).clm_apply contDiff_const).differentiable one_ne_zero
    rw [sum1]
    change fderiv ℝ (fun y => ∑ a, pd k (fun z => ‖(ψ a : AimProofs.Squared.Space → ℂ) z‖ ^ 2) y) x (Pi.single k 1) = _
    rw [fderiv_fun_sum fun a _ => d a x, _root_.sum_apply]
    rfl
  simp only [mul_add, mul_sub, add_re, sub_re, Finset.sum_add_distrib, Finset.sum_sub_distrib] at total
  rw [kin, mag, ele, rhs] at total
  simp only [lap]
  have e1 : 1 / (2 * c) = 1 / 2 * c⁻¹ := by
    rw [one_div, mul_inv, one_div]
  rw [e1]
  linear_combination (-(1 / 2) : ℝ) * total

/-- **Without its `α·E` term the squared equation holds for a Dirac eigenstate only where `E` or the spinor
vanishes.** If, as the standard variation gives (not proved here), that equation is the one of the squared action
paired with `ψ†`, then that action is not an action for the Dirac eigenstates where there is an electric field. -/
theorem psi_dagger_equation_iff (α S : Fin 3 → Matrix (Fin 4) (Fin 4) ℂ) (β : Matrix (Fin 4) (Fin 4) ℂ)
    (hD : DiracMatrices α β S) (hc : c ≠ 0) (ε : ℝ) (ψ : Spinor) (hψ : hamiltonian P c α β ψ = (ε : ℂ) • ψ)
    (x : AimProofs.Squared.Space) :
    (∀ a, ((((((∑ k, each (mom P c k) * each (mom P c k)) + (c : ℂ)⁻¹ • (∑ k, matrixOp (S k) * each (magneticOp P k)))
          ψ) a : Smooth) : AimProofs.Squared.Space → ℂ) x)
        = (((ε : ℂ) + (P.φ x : ℂ)) ^ 2 / (c : ℂ) ^ 2 - (c : ℂ) ^ 2) * (ψ a : AimProofs.Squared.Space → ℂ) x)
      ↔ (∀ k, electric P k x = 0) ∨ ∀ a, (ψ a : AimProofs.Squared.Space → ℂ) x = 0 := by
  set v : Fin 4 → ℂ := fun a => (ψ a : AimProofs.Squared.Space → ℂ) x with hv
  set Aop : Matrix (Fin 4) (Fin 4) ℂ := ∑ k, (electric P k x : ℂ) • α k with hAop
  have act : ∀ a, (∑ k, ∑ b, α k a b * ((electric P k x : ℂ) * v b)) = (Aop *ᵥ v) a := by
    intro a
    rw [hAop]
    simp only [Matrix.mulVec, dotProduct, Matrix.sum_apply, Matrix.smul_apply, smul_eq_mul, Finset.sum_mul]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun b _ => Finset.sum_congr rfl fun k _ => ?_
    ring
  have gap : ∀ a, (((((∑ k, each (mom P c k) * each (mom P c k)) + (c : ℂ)⁻¹ • (∑ k, matrixOp (S k) * each (magneticOp P k)))
        ψ) a : Smooth) : AimProofs.Squared.Space → ℂ) x
      = (((ε : ℂ) + (P.φ x : ℂ)) ^ 2 / (c : ℂ) ^ 2 - (c : ℂ) ^ 2) * v a + I / (c : ℂ) * (Aop *ᵥ v) a := by
    intro a
    have h := squared_dirac_pointwise P c α β S hD hc (ε : ℂ) ψ hψ a x
    have split : ((((((∑ k, each (mom P c k) * each (mom P c k)) + (c : ℂ)⁻¹ • (∑ k, matrixOp (S k) * each (magneticOp P k))
          - (I / (c : ℂ)) • ∑ k, matrixOp (α k) * each (electricOp P k)) ψ) a : Smooth)
          : AimProofs.Squared.Space → ℂ) x)
        = (((((∑ k, each (mom P c k) * each (mom P c k)) + (c : ℂ)⁻¹ • (∑ k, matrixOp (S k) * each (magneticOp P k)))
              ψ) a : Smooth) : AimProofs.Squared.Space → ℂ) x
          - I / (c : ℂ) * ((((∑ k, matrixOp (α k) * each (electricOp P k)) ψ) a : Smooth) : AimProofs.Squared.Space → ℂ) x :=
      rfl
    rw [split, matrix_each_apply] at h
    have : (∑ k, ∑ b, α k a b * ((electricOp P k (ψ b) : Smooth) : AimProofs.Squared.Space → ℂ) x)
        = (Aop *ᵥ v) a := by
      rw [← act]
      rfl
    rw [this] at h
    exact sub_eq_iff_eq_add.1 h
  have anti : ∀ j k : Fin 3, α j * α k + α k * α j = if j = k then (2 : ℂ) • (1 : Matrix (Fin 4) (Fin 4) ℂ) else 0 := by
    intro j k
    fin_cases j <;> fin_cases k <;> simp [hD.sq, hD.m01, hD.m10, hD.m12, hD.m21, hD.m20, hD.m02, two_smul]
  have square : Aop * Aop = ((∑ k, electric P k x ^ 2 : ℝ) : ℂ) • (1 : Matrix (Fin 4) (Fin 4) ℂ) := by
    have e : Aop * Aop + Aop * Aop = ∑ j, ∑ k, ((electric P j x : ℂ) * (electric P k x : ℂ)) • (α j * α k + α k * α j) := by
      have one : Aop * Aop = ∑ j, ∑ k, ((electric P j x : ℂ) * (electric P k x : ℂ)) • (α j * α k) := by
        rw [hAop, Finset.sum_mul]
        refine Finset.sum_congr rfl fun j _ => ?_
        rw [Finset.mul_sum]
        refine Finset.sum_congr rfl fun k _ => ?_
        rw [smul_mul_assoc, mul_smul_comm, smul_smul]
      have two : Aop * Aop = ∑ j, ∑ k, ((electric P j x : ℂ) * (electric P k x : ℂ)) • (α k * α j) := by
        rw [one, Finset.sum_comm]
        refine Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun k _ => ?_
        rw [mul_comm]
      conv_lhs => arg 1; rw [one]
      conv_lhs => arg 2; rw [two]
      rw [← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun j _ => ?_
      rw [← Finset.sum_add_distrib]
      exact Finset.sum_congr rfl fun k _ => (smul_add _ _ _).symm
    simp only [anti, smul_ite, smul_zero, Finset.sum_ite_eq, Finset.mem_univ, if_true, smul_smul] at e
    rw [← Finset.sum_smul] at e
    have two : (2 : ℂ) • (Aop * Aop) = (2 : ℂ) • (((∑ k, electric P k x ^ 2 : ℝ) : ℂ) • (1 : Matrix (Fin 4) (Fin 4) ℂ)) := by
      rw [two_smul, e, smul_smul]
      congr 1
      push_cast
      rw [Finset.mul_sum]
      exact Finset.sum_congr rfl fun k _ => by ring
    exact smul_right_injective _ (two_ne_zero' ℂ) two
  have kernel : Aop *ᵥ v = 0 ↔ (∀ k, electric P k x = 0) ∨ v = 0 := by
    constructor
    · intro h
      by_cases z : v = 0
      · exact Or.inr z
      refine Or.inl fun k => ?_
      have : ((∑ k, electric P k x ^ 2 : ℝ) : ℂ) • v = 0 := by
        have := congrArg (fun w => Aop *ᵥ w) h
        simp only [mulVec_mulVec, mulVec_zero, square, smul_mulVec, one_mulVec] at this
        exact this
      have s : ∑ k, electric P k x ^ 2 = 0 := by
        exact_mod_cast (smul_eq_zero.1 this).resolve_right z
      exact (pow_eq_zero_iff two_ne_zero).1
        ((Finset.sum_eq_zero_iff_of_nonneg fun _ _ => sq_nonneg _).1 s k (Finset.mem_univ k))
    · rintro (h | h)
      · have : Aop = 0 := by
          rw [hAop]
          exact Finset.sum_eq_zero fun k _ => by rw [h k, ofReal_zero, zero_smul]
        rw [this, zero_mulVec]
      · rw [h, mulVec_zero]
  have ic : I / (c : ℂ) ≠ 0 := div_ne_zero I_ne_zero (ofReal_ne_zero.2 hc)
  have iff1 : (∀ a, (((((∑ k, each (mom P c k) * each (mom P c k)) + (c : ℂ)⁻¹ • (∑ k, matrixOp (S k) * each (magneticOp P k)))
        ψ) a : Smooth) : AimProofs.Squared.Space → ℂ) x
      = (((ε : ℂ) + (P.φ x : ℂ)) ^ 2 / (c : ℂ) ^ 2 - (c : ℂ) ^ 2) * v a) ↔ Aop *ᵥ v = 0 := by
    constructor
    · intro h
      funext a
      have := (gap a).symm.trans (h a)
      rw [add_eq_left, mul_eq_zero] at this
      exact this.resolve_left ic
    · intro h a
      rw [gap a, h, Pi.zero_apply, mul_zero, add_zero]
  rw [iff1, kernel]
  exact or_congr Iff.rfl funext_iff

end Squared

end AimProofs.DiracBoundary
