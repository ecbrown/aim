/- Copyright (C) 2026 Eric Brown -/
/-
Adding a total divergence to a Lagrangian density.

The added term is the divergence of a current `Q` that is a function `q` of the point, the field value and its first
derivative. Its integral over a box depends only on the field and its first derivative on the faces; so variations
vanishing there together with their first derivatives do not see it. Vanishing of the variation alone is not enough
when `Q` contains a derivative (`divergence_term_needs_derivative`).

For the first-order Dirac action the stationary fields, under smooth variations compactly supported inside the box,
are exactly the solutions of the Dirac equation there, with or without the added divergence.
-/
import Mathlib.Analysis.Distribution.AEEqOfIntegralContDiff
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.MeasureTheory.Measure.OpenPos
import AimProofs.DiracRegionalAction

open MeasureTheory Set Matrix Complex Filter
open scoped Topology ContDiff ComplexConjugate

namespace AimProofs.Action

variable {n : ℕ} {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]

/-- The current built from a function of the point, the field value and the first derivative. -/
noncomputable def jetCurrent (q : (Fin (n + 1) → ℝ) → V → ((Fin (n + 1) → ℝ) →L[ℝ] V) → Fin (n + 1) → ℂ)
    (ψ : (Fin (n + 1) → ℝ) → V) (i : Fin (n + 1)) : (Fin (n + 1) → ℝ) → ℂ :=
  fun x => q x (ψ x) (fderiv ℝ ψ x) i

/-- The integral over the box of the divergence of the current. -/
noncomputable def divergenceAction (q : (Fin (n + 1) → ℝ) → V → ((Fin (n + 1) → ℝ) →L[ℝ] V) → Fin (n + 1) → ℂ)
    (a b : Fin (n + 1) → ℝ) (ψ : (Fin (n + 1) → ℝ) → V) : ℂ :=
  ∫ x in Icc a b, ∑ i, fderiv ℝ (jetCurrent q ψ i) x (Pi.single i 1)

/-- Two fields with the same value and first derivative on the faces give the same integrated divergence. -/
theorem divergenceAction_congr (q : (Fin (n + 1) → ℝ) → V → ((Fin (n + 1) → ℝ) →L[ℝ] V) → Fin (n + 1) → ℂ)
    (a b : Fin (n + 1) → ℝ) (hab : a ≤ b) (ψ χ : (Fin (n + 1) → ℝ) → V)
    (F1_psi : ∀ i, ContDiff ℝ 1 (jetCurrent q ψ i)) (F1_chi : ∀ i, ContDiff ℝ 1 (jetCurrent q χ i))
    (faces : ∀ i : Fin (n + 1), ∀ y ∈ Icc (a ∘ i.succAbove) (b ∘ i.succAbove), ∀ z ∈ ({a i, b i} : Set ℝ),
      χ (i.insertNth z y) = ψ (i.insertNth z y) ∧ fderiv ℝ χ (i.insertNth z y) = fderiv ℝ ψ (i.insertNth z y)) :
    divergenceAction q a b χ = divergenceAction q a b ψ := by
  unfold divergenceAction
  rw [integral_divergence _ F1_chi a b hab, integral_divergence _ F1_psi a b hab]
  unfold flux
  refine Finset.sum_congr rfl fun i _ => ?_
  have e : ∀ z ∈ ({a i, b i} : Set ℝ),
      ∫ y in Icc (a ∘ i.succAbove) (b ∘ i.succAbove), jetCurrent q χ i (i.insertNth z y)
        = ∫ y in Icc (a ∘ i.succAbove) (b ∘ i.succAbove), jetCurrent q ψ i (i.insertNth z y) := by
    intro z hz
    refine setIntegral_congr_fun measurableSet_Icc fun y hy => ?_
    obtain ⟨h1, h2⟩ := faces i y hy z hz
    unfold jetCurrent
    rw [h1, h2]
  rw [e (b i) (by simp), e (a i) (by simp)]

/-- **A total divergence does not see variations that vanish, with their first derivatives, on the faces.** -/
theorem divergenceAction_variation (q : (Fin (n + 1) → ℝ) → V → ((Fin (n + 1) → ℝ) →L[ℝ] V) → Fin (n + 1) → ℂ)
    (a b : Fin (n + 1) → ℝ) (hab : a ≤ b) (ψ η : (Fin (n + 1) → ℝ) → V)
    (F1_psi : Differentiable ℝ ψ) (F1_eta : Differentiable ℝ η)
    (F1_current : ∀ (ε : ℝ) i, ContDiff ℝ 1 (jetCurrent q (fun x => ψ x + ε • η x) i))
    (faces : ∀ i : Fin (n + 1), ∀ y ∈ Icc (a ∘ i.succAbove) (b ∘ i.succAbove), ∀ z ∈ ({a i, b i} : Set ℝ),
      η (i.insertNth z y) = 0 ∧ fderiv ℝ η (i.insertNth z y) = 0) (ε : ℝ) :
    divergenceAction q a b (fun x => ψ x + ε • η x) = divergenceAction q a b ψ := by
  have z : (fun x => ψ x + (0 : ℝ) • η x) = ψ := by
    funext x
    simp
  refine divergenceAction_congr q a b hab ψ _ (fun i => z ▸ F1_current 0 i) (F1_current ε) fun i y hy w hw => ?_
  obtain ⟨h1, h2⟩ := faces i y hy w hw
  refine ⟨by rw [h1, smul_zero, add_zero], ?_⟩
  rw [fderiv_fun_add (F1_psi _) ((F1_eta _).fun_const_smul ε), fderiv_fun_const_smul (F1_eta _), h2, smul_zero,
    add_zero]

/-- Consequently stationarity of any action along such a variation is unchanged by adding the divergence. -/
theorem stationary_add_divergence (q : (Fin (n + 1) → ℝ) → V → ((Fin (n + 1) → ℝ) →L[ℝ] V) → Fin (n + 1) → ℂ)
    (a b : Fin (n + 1) → ℝ) (hab : a ≤ b) (ψ η : (Fin (n + 1) → ℝ) → V)
    (F1_psi : Differentiable ℝ ψ) (F1_eta : Differentiable ℝ η)
    (F1_current : ∀ (ε : ℝ) i, ContDiff ℝ 1 (jetCurrent q (fun x => ψ x + ε • η x) i))
    (faces : ∀ i : Fin (n + 1), ∀ y ∈ Icc (a ∘ i.succAbove) (b ∘ i.succAbove), ∀ z ∈ ({a i, b i} : Set ℝ),
      η (i.insertNth z y) = 0 ∧ fderiv ℝ η (i.insertNth z y) = 0) (S : ℝ → ℂ) (D : ℂ) :
    HasDerivAt (fun ε => S ε + divergenceAction q a b (fun x => ψ x + ε • η x)) D 0 ↔ HasDerivAt S D 0 := by
  have e : (fun ε => S ε + divergenceAction q a b (fun x => ψ x + ε • η x))
      = fun ε => S ε + divergenceAction q a b ψ := by
    funext ε
    rw [divergenceAction_variation q a b hab ψ η F1_psi F1_eta F1_current faces]
  rw [e]
  exact hasDerivAt_add_const_iff _

/-- The derivative condition cannot be dropped: in one dimension, with `Q = ψ'`, the variation `η = x(1-x)` vanishes
at both ends of `[0, 1]` but changes the integrated divergence. -/
theorem divergence_term_needs_derivative :
    ∃ (q : (Fin 1 → ℝ) → ℝ → ((Fin 1 → ℝ) →L[ℝ] ℝ) → Fin 1 → ℂ) (η : (Fin 1 → ℝ) → ℝ),
      ContDiff ℝ 2 η ∧ η (fun _ => 0) = 0 ∧ η (fun _ => 1) = 0 ∧
        divergenceAction q (fun _ => 0) (fun _ => 1) (fun x => 0 + (1 : ℝ) • η x)
          ≠ divergenceAction q (fun _ => 0) (fun _ => 1) (fun _ => 0) := by
  refine ⟨fun _ _ L _ => (L (Pi.single 0 1) : ℂ), fun x => x 0 * (1 - x 0), ?_, by simp, by simp, ?_⟩
  · have c : ContDiff ℝ 2 (fun x : Fin 1 → ℝ => x 0) := contDiff_pi.1 contDiff_id 0
    exact c.mul (contDiff_const.sub c)
  have d : ∀ x : Fin 1 → ℝ, HasFDerivAt (fun x : Fin 1 → ℝ => x 0 * (1 - x 0))
      ((1 - 2 * x 0) • ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 1 => ℝ) 0) x := by
    intro x
    have p : HasFDerivAt (fun x : Fin 1 → ℝ => x 0) (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 1 => ℝ) 0) x :=
      hasFDerivAt_apply 0 x
    refine (p.mul (p.const_sub 1)).congr_fderiv ?_
    ext v
    simp only [_root_.add_apply, _root_.smul_apply, _root_.neg_apply, smul_eq_mul]
    ring
  have cur : jetCurrent (n := 0) (V := ℝ) (fun _ _ L _ => (L (Pi.single 0 1) : ℂ))
      (fun x => 0 + (1 : ℝ) • (x 0 * (1 - x 0))) 0 = fun x => ((1 - 2 * x 0 : ℝ) : ℂ) := by
    funext x
    unfold jetCurrent
    have e : (fun x : Fin 1 → ℝ => 0 + (1 : ℝ) • (x 0 * (1 - x 0))) = fun x => x 0 * (1 - x 0) := by
      funext y
      simp
    rw [e, (d x).fderiv]
    simp
  have zero : jetCurrent (n := 0) (V := ℝ) (fun _ _ L _ => (L (Pi.single 0 1) : ℂ)) (fun _ => 0) 0 = fun _ => 0 := by
    funext x
    unfold jetCurrent
    simp
  have der : ∀ x : Fin 1 → ℝ, fderiv ℝ (fun x : Fin 1 → ℝ => ((1 - 2 * x 0 : ℝ) : ℂ)) x (Pi.single 0 1) = -2 := by
    intro x
    have p : HasFDerivAt (fun x : Fin 1 → ℝ => x 0) (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 1 => ℝ) 0) x :=
      hasFDerivAt_apply 0 x
    have h := ofRealCLM.hasFDerivAt.comp x ((p.const_mul 2).const_sub 1)
    change fderiv ℝ (ofRealCLM ∘ fun x : Fin 1 → ℝ => 1 - 2 * x 0) x (Pi.single 0 1) = -2
    rw [h.fderiv]
    simp
  unfold divergenceAction
  have s1 : ∀ f : Fin (0 + 1) → ℂ, ∑ i, f i = f 0 := fun f => Fin.sum_univ_one f
  simp only [s1, cur, zero, der]
  have v : volume.real (Icc (fun _ : Fin 1 => (0 : ℝ)) (fun _ => 1)) = 1 := by
    rw [measureReal_def, Real.volume_Icc_pi]
    simp
  rw [setIntegral_const, v]
  simp

/-! The first-order Dirac action: stationary fields are the solutions. -/

variable {s : Type*} [Fintype s] [DecidableEq s]
  (γ0 : Matrix s s ℂ) (γ : Fin (n + 1) → Matrix s s ℂ) (A : Fin (n + 1) → (Fin (n + 1) → ℝ) → ℝ) (q m : ℝ)

/-- The first-order Dirac action of a box. -/
noncomputable def diracAction (a b : Fin (n + 1) → ℝ) (ψ : (Fin (n + 1) → ℝ) → s → ℂ) : ℂ :=
  ∫ x in Icc a b, lag γ0 γ A q m ψ x

/-- A test variation: smooth, compactly supported inside the open box. -/
structure Test (a b : Fin (n + 1) → ℝ) (η : (Fin (n + 1) → ℝ) → s → ℂ) : Prop where
  smooth : ContDiff ℝ ∞ η
  compact : HasCompactSupport η
  inside : tsupport η ⊆ interior (Icc a b)

theorem Test.faces {a b : Fin (n + 1) → ℝ} {η : (Fin (n + 1) → ℝ) → s → ℂ} (h : Test a b η) :
    ∀ i : Fin (n + 1), ∀ y ∈ Icc (a ∘ i.succAbove) (b ∘ i.succAbove), ∀ z ∈ ({a i, b i} : Set ℝ),
      η (i.insertNth z y) = 0 ∧ fderiv ℝ η (i.insertNth z y) = 0 := by
  intro i y _ z hz
  have out : (i.insertNth z y : Fin (n + 1) → ℝ) ∉ tsupport η := by
    intro hm
    have hi := h.inside hm
    rw [← pi_univ_Icc, interior_pi_set finite_univ] at hi
    have := hi i (mem_univ i)
    simp only [interior_Icc, Fin.insertNth_apply_same] at this
    rcases hz with rfl | rfl
    · exact lt_irrefl _ this.1
    · exact lt_irrefl _ this.2
  exact ⟨image_eq_zero_of_notMem_tsupport out, fderiv_of_notMem_tsupport ℝ out⟩

/-- The first derivative of the Dirac action along `ψ + ε η`, off shell. -/
theorem diracAction_derivative (F1_A : ∀ ν, Continuous (A ν)) (ψ η : (Fin (n + 1) → ℝ) → s → ℂ)
    (F1_psi : ContDiff ℝ 1 ψ) (F1_eta : ContDiff ℝ 1 η) (a b : Fin (n + 1) → ℝ) :
    HasDerivAt (fun ε => diracAction γ0 γ A q m a b (varied ψ η ε))
      (∫ x in Icc a b, linearised γ0 γ A q m ψ η x) 0 := by
  have c0 : Continuous (lag γ0 γ A q m ψ) := continuous_crossL γ0 γ A q m F1_A F1_psi F1_psi
  have c1 : Continuous (linearised γ0 γ A q m ψ η) := continuous_linearised γ0 γ A q m F1_A F1_psi F1_eta
  have c2 : Continuous (lag γ0 γ A q m η) := continuous_crossL γ0 γ A q m F1_A F1_eta F1_eta
  have val : (fun ε => diracAction γ0 γ A q m a b (varied ψ η ε))
      = fun ε : ℝ => (∫ x in Icc a b, lag γ0 γ A q m ψ x)
          + (ε : ℂ) * (∫ x in Icc a b, linearised γ0 γ A q m ψ η x)
          + (ε : ℂ) ^ 2 * ∫ x in Icc a b, lag γ0 γ A q m η x := by
    funext ε
    unfold diracAction
    have i0 : IntegrableOn (lag γ0 γ A q m ψ) (Icc a b) := c0.integrableOn_Icc
    have i1 : IntegrableOn (fun x => (ε : ℂ) * linearised γ0 γ A q m ψ η x) (Icc a b) :=
      c1.integrableOn_Icc.const_mul _
    have i2 : IntegrableOn (fun x => (ε : ℂ) ^ 2 * lag γ0 γ A q m η x) (Icc a b) :=
      c2.integrableOn_Icc.const_mul _
    have i01 : IntegrableOn (fun x => lag γ0 γ A q m ψ x + (ε : ℂ) * linearised γ0 γ A q m ψ η x) (Icc a b) :=
      i0.add i1
    rw [← integral_const_mul, ← integral_const_mul, ← integral_add i0 i1, ← integral_add i01 i2]
    exact setIntegral_congr_fun measurableSet_Icc fun x _ =>
      lag_varied γ0 γ A q m ψ η ε x (F1_psi.differentiable one_ne_zero x) (F1_eta.differentiable one_ne_zero x)
  rw [val]
  have e : HasDerivAt (fun ε : ℝ => (ε : ℂ)) 1 0 := by
    simpa using (hasDerivAt_id (0 : ℝ)).ofReal_comp
  have h := ((e.mul_const (∫ x in Icc a b, linearised γ0 γ A q m ψ η x)).const_add
    (∫ x in Icc a b, lag γ0 γ A q m ψ x)).add ((e.pow 2).mul_const (∫ x in Icc a b, lag γ0 γ A q m η x))
  refine h.congr_deriv ?_
  simp

/-- For a test variation, the first derivative is the integral of the two equations against the variation. -/
theorem diracAction_derivative_test (F1_A : ∀ ν, Continuous (A ν)) (ψ η : (Fin (n + 1) → ℝ) → s → ℂ)
    (F1_psi : ContDiff ℝ 1 ψ) (a b : Fin (n + 1) → ℝ) (hab : a ≤ b) (hη : Test a b η) :
    ∫ x in Icc a b, linearised γ0 γ A q m ψ η x
      = ∫ x in Icc a b, (diracBar γ0 (η x) ⬝ᵥ diracOp γ (fun ν => A ν x) q m (ψ x) (spinorPartial ψ x)
          + adjointOp γ (fun ν => A ν x) q m (diracBar γ0 (ψ x)) (fun ν => diracBar γ0 (spinorPartial ψ x ν)) ⬝ᵥ η x) := by
  have F1_eta : ContDiff ℝ 1 η := hη.smooth.of_le (by exact_mod_cast le_top)
  have cB := contDiff_boundaryCurrent γ0 γ ψ η F1_psi F1_eta
  set D := fun x => ∑ μ, fderiv ℝ (boundaryCurrent γ0 γ ψ η μ) x (Pi.single μ 1) with hD
  have cD : Continuous D :=
    continuous_finsetSum _ fun i _ => ((cB i).continuous_fderiv one_ne_zero).clm_apply continuous_const
  have zD : ∫ x in Icc a b, D x = 0 := by
    rw [hD, integral_divergence _ cB a b hab]
    unfold flux
    refine Finset.sum_eq_zero fun i _ => ?_
    have z : ∀ w ∈ ({a i, b i} : Set ℝ),
        ∫ y in Icc (a ∘ i.succAbove) (b ∘ i.succAbove), boundaryCurrent γ0 γ ψ η i (i.insertNth w y) = 0 := by
      intro w hw
      refine setIntegral_eq_zero_of_forall_eq_zero fun y hy => ?_
      unfold boundaryCurrent
      rw [(hη.faces i y hy w hw).1]
      simp [diracBar]
    rw [z (b i) (by simp), z (a i) (by simp), sub_zero]
  have e : ∀ x, linearised γ0 γ A q m ψ η x
      = (diracBar γ0 (η x) ⬝ᵥ diracOp γ (fun ν => A ν x) q m (ψ x) (spinorPartial ψ x)
          + adjointOp γ (fun ν => A ν x) q m (diracBar γ0 (ψ x)) (fun ν => diracBar γ0 (spinorPartial ψ x ν)) ⬝ᵥ η x)
        + D x := fun x =>
    linearised_eq γ0 γ A q m ψ η x (F1_psi.differentiable one_ne_zero x) (F1_eta.differentiable one_ne_zero x)
  have c1 : Continuous (linearised γ0 γ A q m ψ η) := continuous_linearised γ0 γ A q m F1_A F1_psi F1_eta
  have : (fun x => diracBar γ0 (η x) ⬝ᵥ diracOp γ (fun ν => A ν x) q m (ψ x) (spinorPartial ψ x)
        + adjointOp γ (fun ν => A ν x) q m (diracBar γ0 (ψ x)) (fun ν => diracBar γ0 (spinorPartial ψ x ν)) ⬝ᵥ η x)
      = fun x => linearised γ0 γ A q m ψ η x - D x := by
    funext x
    rw [e x, add_sub_cancel_right]
  rw [this, integral_sub c1.integrableOn_Icc cD.integrableOn_Icc, zD, sub_zero]

theorem continuous_diracOp (F1_A : ∀ ν, Continuous (A ν)) (ψ : (Fin (n + 1) → ℝ) → s → ℂ) (F1_psi : ContDiff ℝ 1 ψ) :
    Continuous (fun x => diracOp γ (fun ν => A ν x) q m (ψ x) (spinorPartial ψ x)) := by
  unfold diracOp
  refine (continuous_finsetSum _ fun μ _ => continuous_const.matrix_mulVec ?_).sub
    (F1_psi.continuous.const_smul (m : ℂ))
  exact ((continuous_spinorPartial F1_psi μ).const_smul I).sub
    ((continuous_ofReal.comp (continuous_const.mul (F1_A μ))).smul F1_psi.continuous)

/-- The fundamental lemma in the form needed here: if a continuous spinor-valued `w` pairs to zero in real part with
every test variation, it vanishes inside the box. -/
theorem eq_zero_of_test_pairing (w : (Fin (n + 1) → ℝ) → s → ℂ) (cw : Continuous w) (a b : Fin (n + 1) → ℝ)
    (H : ∀ η, Test a b η → ∫ x in Icc a b, (star (η x) ⬝ᵥ w x + conj (star (η x) ⬝ᵥ w x)) = 0) :
    ∀ x ∈ interior (Icc a b), w x = 0 := by
  have zero : ∀ (k : s) (z : ℂ), EqOn (fun y => (conj z * w y k).re) 0 (interior (Icc a b)) := by
    intro k z
    have ch : Continuous (fun y => (conj z * w y k).re) :=
      continuous_re.comp (continuous_const.mul ((continuous_apply k).comp cw))
    have ae : ∀ᵐ y, y ∈ interior (Icc a b) → (conj z * w y k).re = 0 := by
      refine isOpen_interior.ae_eq_zero_of_integral_contDiff_smul_eq_zero
        (ch.locallyIntegrable.locallyIntegrableOn _) fun g gs gc gin => ?_
      have supp : tsupport (fun y => g y • (Pi.single k z : s → ℂ)) ⊆ tsupport g :=
        tsupport_smul_subset_left g fun _ => (Pi.single k z : s → ℂ)
      have T : Test a b (fun y => g y • (Pi.single k z : s → ℂ)) :=
        ⟨gs.smul contDiff_const, gc.of_isClosed_subset (isClosed_tsupport _) supp, supp.trans gin⟩
      have z0 := H _ T
      have pt : ∀ y, star (g y • (Pi.single k z : s → ℂ)) ⬝ᵥ w y + conj (star (g y • (Pi.single k z : s → ℂ)) ⬝ᵥ w y)
          = ((2 * (g y • (conj z * w y k).re) : ℝ) : ℂ) := by
        intro y
        have s1 : star (g y • (Pi.single k z : s → ℂ)) = Pi.single k ((g y : ℂ) * conj z) := by
          funext j
          by_cases hj : j = k
          · subst hj
            simp [real_smul]
          · simp [Pi.single_eq_of_ne hj]
        rw [s1, single_dotProduct, mul_assoc, add_conj, re_ofReal_mul, smul_eq_mul]
      rw [setIntegral_congr_fun measurableSet_Icc fun y _ => pt y, integral_complex_ofReal, ofReal_eq_zero,
        integral_const_mul] at z0
      have all : ∫ y in Icc a b, g y • (conj z * w y k).re = ∫ y, g y • (conj z * w y k).re := by
        refine setIntegral_eq_integral_of_forall_compl_eq_zero fun y hy => ?_
        have : y ∉ tsupport g := fun m => hy (interior_subset (gin m))
        rw [image_eq_zero_of_notMem_tsupport this, zero_smul]
      rw [← all]
      exact (mul_eq_zero.1 z0).resolve_left two_ne_zero
    exact Measure.eqOn_open_of_ae_eq (μ := volume) ((ae_restrict_iff' measurableSet_interior).2 ae) isOpen_interior
      ch.continuousOn continuousOn_const
  intro x hx
  funext k
  have r := zero k 1 hx
  have i := zero k I hx
  simp only [map_one, one_mul, Pi.zero_apply] at r
  simp only [conj_I, neg_mul, neg_re, I_mul_re, neg_neg, Pi.zero_apply] at i
  exact Complex.ext r i

omit [DecidableEq s] in
theorem bar_pairing (C1_herm : γ0ᴴ = γ0) (u v : s → ℂ) :
    diracBar γ0 u ⬝ᵥ v + diracBar γ0 v ⬝ᵥ u = star u ⬝ᵥ (γ0 *ᵥ v) + conj (star u ⬝ᵥ (γ0 *ᵥ v)) := by
  have one : ∀ x y : s → ℂ, diracBar γ0 x ⬝ᵥ y = star x ⬝ᵥ (γ0 *ᵥ y) := fun x y => by
    unfold diracBar
    rw [← dotProduct_mulVec]
  have two : conj (star u ⬝ᵥ (γ0 *ᵥ v)) = star v ⬝ᵥ (γ0 *ᵥ u) := by
    rw [← Complex.star_def, star_dotProduct, star_star, star_mulVec, C1_herm, ← dotProduct_mulVec]
  rw [one, one, two]

/-- **Stationary fields are solutions.** With `γ⁰` Hermitian and `γ⁰γ⁰ = 1`, the first-order Dirac action of a box is
stationary at `ψ` under every smooth variation compactly supported inside the box exactly when `ψ` satisfies the
Dirac equation at every interior point. -/
theorem dirac_stationary_iff (C1_adj : ∀ μ, (γ μ)ᴴ * γ0 = γ0 * γ μ) (C1_herm : γ0ᴴ = γ0) (C1_sq : γ0 * γ0 = 1)
    (F1_A : ∀ ν, Continuous (A ν)) (ψ : (Fin (n + 1) → ℝ) → s → ℂ) (F1_psi : ContDiff ℝ 1 ψ)
    (a b : Fin (n + 1) → ℝ) (hab : a ≤ b) :
    (∀ η, Test a b η → HasDerivAt (fun ε => diracAction γ0 γ A q m a b (varied ψ η ε)) 0 0)
      ↔ ∀ x ∈ interior (Icc a b), diracOp γ (fun ν => A ν x) q m (ψ x) (spinorPartial ψ x) = 0 := by
  have key : ∀ η, Test a b η → (HasDerivAt (fun ε => diracAction γ0 γ A q m a b (varied ψ η ε)) 0 0
      ↔ ∫ x in Icc a b, (star (η x) ⬝ᵥ (γ0 *ᵥ diracOp γ (fun ν => A ν x) q m (ψ x) (spinorPartial ψ x))
          + conj (star (η x) ⬝ᵥ (γ0 *ᵥ diracOp γ (fun ν => A ν x) q m (ψ x) (spinorPartial ψ x)))) = 0) := by
    intro η hη
    have h := diracAction_derivative γ0 γ A q m F1_A ψ η F1_psi (hη.smooth.of_le (by exact_mod_cast le_top)) a b
    rw [diracAction_derivative_test γ0 γ A q m F1_A ψ η F1_psi a b hab hη] at h
    have e : ∫ x in Icc a b, (diracBar γ0 (η x) ⬝ᵥ diracOp γ (fun ν => A ν x) q m (ψ x) (spinorPartial ψ x)
          + adjointOp γ (fun ν => A ν x) q m (diracBar γ0 (ψ x)) (fun ν => diracBar γ0 (spinorPartial ψ x ν)) ⬝ᵥ η x)
        = ∫ x in Icc a b, (star (η x) ⬝ᵥ (γ0 *ᵥ diracOp γ (fun ν => A ν x) q m (ψ x) (spinorPartial ψ x))
          + conj (star (η x) ⬝ᵥ (γ0 *ᵥ diracOp γ (fun ν => A ν x) q m (ψ x) (spinorPartial ψ x)))) :=
      setIntegral_congr_fun measurableSet_Icc fun x _ => by
        rw [adjointOp_diracBar γ0 γ C1_adj]
        exact bar_pairing γ0 C1_herm _ _
    rw [e] at h
    exact ⟨fun z => h.unique z, fun z => z ▸ h⟩
  constructor
  · intro st x hx
    have cw : Continuous (fun x => γ0 *ᵥ diracOp γ (fun ν => A ν x) q m (ψ x) (spinorPartial ψ x)) :=
      continuous_const.matrix_mulVec (continuous_diracOp γ A q m F1_A ψ F1_psi)
    have w0 := eq_zero_of_test_pairing _ cw a b (fun η hη => (key η hη).1 (st η hη)) x hx
    have := congrArg (fun v => γ0 *ᵥ v) w0
    simpa only [mulVec_mulVec, C1_sq, one_mulVec, mulVec_zero] using this
  · intro sol η hη
    rw [key η hη]
    refine setIntegral_eq_zero_of_forall_eq_zero fun x _ => ?_
    by_cases m' : x ∈ tsupport η
    · rw [sol x (hη.inside m')]
      simp
    · rw [image_eq_zero_of_notMem_tsupport m']
      simp

/-- **Adding a total divergence leaves the Dirac field equations unchanged**: for any current built from the point, the
field and its first derivative (continuously differentiable along the varied fields), the action with the divergence
added is stationary under all test variations exactly when `ψ` solves the Dirac equation inside the box. -/
theorem dirac_stationary_add_divergence_iff (C1_adj : ∀ μ, (γ μ)ᴴ * γ0 = γ0 * γ μ) (C1_herm : γ0ᴴ = γ0)
    (C1_sq : γ0 * γ0 = 1) (F1_A : ∀ ν, Continuous (A ν))
    (Q : (Fin (n + 1) → ℝ) → (s → ℂ) → ((Fin (n + 1) → ℝ) →L[ℝ] (s → ℂ)) → Fin (n + 1) → ℂ)
    (ψ : (Fin (n + 1) → ℝ) → s → ℂ) (F1_psi : ContDiff ℝ 1 ψ) (a b : Fin (n + 1) → ℝ) (hab : a ≤ b)
    (F1_current : ∀ η, Test a b η → ∀ (ε : ℝ) i, ContDiff ℝ 1 (jetCurrent Q (fun x => ψ x + ε • η x) i)) :
    (∀ η, Test a b η → HasDerivAt
        (fun ε : ℝ => diracAction γ0 γ A q m a b (varied ψ η ε) + divergenceAction Q a b (fun x => ψ x + ε • η x)) 0 0)
      ↔ ∀ x ∈ interior (Icc a b), diracOp γ (fun ν => A ν x) q m (ψ x) (spinorPartial ψ x) = 0 := by
  rw [← dirac_stationary_iff γ0 γ A q m C1_adj C1_herm C1_sq F1_A ψ F1_psi a b hab]
  refine forall_congr' fun η => forall_congr' fun hη => ?_
  exact stationary_add_divergence Q a b hab ψ η (F1_psi.differentiable one_ne_zero)
    (hη.smooth.differentiable (by simp)) (F1_current η hη) hη.faces _ _

end AimProofs.Action
