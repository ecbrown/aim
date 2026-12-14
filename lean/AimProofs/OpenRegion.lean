/- Copyright (C) 2026 Eric Brown -/
/-
Layer 0 of `POSTULATES.md` section S: balance laws that hold for any region, with no atom definition.

`t` is time and `x ∈ ℝ^(n+1)` a point of space. Fields are once continuously differentiable on spacetime, which
excludes point nuclei. The volume form holds for every compact region. The surface form is proved for rectangular
boxes, at rest or in uniform translation. Curved regions, and regions that deform, are not covered.
-/
import Mathlib.Analysis.Calculus.ParametricIntegral
import Mathlib.Analysis.Calculus.ContDiff.Operations
import Mathlib.Analysis.Complex.RealDeriv
import Mathlib.MeasureTheory.Integral.DivergenceTheorem
import AimProofs.Dirac
import AimProofs.DiracCurrent

open MeasureTheory Set Metric Matrix Complex ComplexConjugate

namespace AimProofs.Open

variable {n : ℕ}

/-- Time derivative of a field on spacetime. -/
noncomputable def dt {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] (f : ℝ × (Fin (n + 1) → ℝ) → F)
    (p : ℝ × (Fin (n + 1) → ℝ)) : F :=
  fderiv ℝ f p (1, 0)

/-- Spatial derivative along coordinate `i` of a field on spacetime. -/
noncomputable def dx {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] (i : Fin (n + 1))
    (f : ℝ × (Fin (n + 1) → ℝ) → F) (p : ℝ × (Fin (n + 1) → ℝ)) : F :=
  fderiv ℝ f p (0, Pi.single i 1)

theorem continuous_dt {f : ℝ × (Fin (n + 1) → ℝ) → ℝ} (hf : ContDiff ℝ 1 f) : Continuous (dt f) :=
  (hf.continuous_fderiv one_ne_zero).clm_apply continuous_const

theorem continuous_dx {f : ℝ × (Fin (n + 1) → ℝ) → ℝ} (hf : ContDiff ℝ 1 f) (i : Fin (n + 1)) :
    Continuous (dx i f) :=
  (hf.continuous_fderiv one_ne_zero).clm_apply continuous_const

/-- Differentiation under the integral over any compact region. -/
theorem hasDerivAt_regionIntegral (ρ : ℝ × (Fin (n + 1) → ℝ) → ℝ) (hρ : ContDiff ℝ 1 ρ)
    (Ω : Set (Fin (n + 1) → ℝ)) (hΩ : IsCompact Ω) (t : ℝ) :
    HasDerivAt (fun s => ∫ x in Ω, ρ (s, x)) (∫ x in Ω, dt ρ (t, x)) t := by
  have : IsFiniteMeasure (volume.restrict Ω) := ⟨by simpa using hΩ.measure_lt_top⟩
  obtain ⟨M, hM⟩ := ((isCompact_closedBall t 1).prod hΩ).exists_bound_of_continuousOn
    (continuous_dt hρ).continuousOn
  have hc : ∀ s : ℝ, Continuous (fun x : Fin (n + 1) → ℝ => ρ (s, x)) := fun s =>
    hρ.continuous.comp (Continuous.prodMk_right s)
  refine (hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := volume.restrict Ω)
    (F := fun s x => ρ (s, x)) (F' := fun s x => dt ρ (s, x)) (bound := fun _ => M) (x₀ := t)
    (s := ball t 1) (ball_mem_nhds t one_pos) (Filter.Eventually.of_forall fun s => (hc s).aestronglyMeasurable)
    ((hc t).continuousOn.integrableOn_compact hΩ)
    ((continuous_dt hρ).comp (Continuous.prodMk_right t)).aestronglyMeasurable ?_ (integrable_const M) ?_).2
  · refine (ae_restrict_mem hΩ.measurableSet).mono fun x hx s hs => ?_
    exact hM (s, x) ⟨ball_subset_closedBall hs, hx⟩
  · refine Filter.Eventually.of_forall fun x s _ => ?_
    exact ((hρ.differentiable one_ne_zero) (s, x)).hasFDerivAt.comp_hasDerivAt s
      ((hasDerivAt_id s).prodMk (hasDerivAt_const s x))

/-- **Balance in any compact region.** If `∂_t ρ + div j = 0` on the region, the content of the region changes
at the rate minus the integral of `div j` over it. -/
theorem balance_region (ρ : ℝ × (Fin (n + 1) → ℝ) → ℝ) (j : Fin (n + 1) → ℝ × (Fin (n + 1) → ℝ) → ℝ)
    (hρ : ContDiff ℝ 1 ρ) (Ω : Set (Fin (n + 1) → ℝ)) (hΩ : IsCompact Ω) (t : ℝ)
    (hcont : ∀ x ∈ Ω, dt ρ (t, x) + ∑ i, dx i (j i) (t, x) = 0) :
    HasDerivAt (fun s => ∫ x in Ω, ρ (s, x)) (-∫ x in Ω, ∑ i, dx i (j i) (t, x)) t := by
  have h := hasDerivAt_regionIntegral ρ hρ Ω hΩ t
  rwa [setIntegral_congr_fun hΩ.measurableSet (fun x hx => eq_neg_of_add_eq_zero_left (hcont x hx)),
    integral_neg] at h

/-- The outward flux of a vector field through the faces of a box. -/
noncomputable def boxFlux (a b : Fin (n + 1) → ℝ) (w : Fin (n + 1) → (Fin (n + 1) → ℝ) → ℝ) : ℝ :=
  ∑ i : Fin (n + 1),
    ((∫ y in Icc (a ∘ i.succAbove) (b ∘ i.succAbove), w i (i.insertNth (b i) y)) -
      ∫ y in Icc (a ∘ i.succAbove) (b ∘ i.succAbove), w i (i.insertNth (a i) y))

/-- Gauss' theorem on a box for a field at one time. -/
theorem integral_divergence_slice (j : Fin (n + 1) → ℝ × (Fin (n + 1) → ℝ) → ℝ) (hj : ∀ i, ContDiff ℝ 1 (j i))
    (a b : Fin (n + 1) → ℝ) (hab : a ≤ b) (t : ℝ) :
    ∫ x in Icc a b, ∑ i, dx i (j i) (t, x) = boxFlux a b (fun i x => j i (t, x)) := by
  have hd : ∀ (i : Fin (n + 1)) (x : Fin (n + 1) → ℝ), HasFDerivAt (fun y => j i (t, y))
      ((fderiv ℝ (j i) (t, x)).comp (ContinuousLinearMap.inr ℝ ℝ (Fin (n + 1) → ℝ))) x :=
    fun i x => ((hj i).differentiable one_ne_zero (t, x)).hasFDerivAt.comp x (hasFDerivAt_prodMk_right t x)
  exact integral_divergence_of_hasFDerivAt_off_countable' a b hab (fun i x => j i (t, x))
    (fun i x => (fderiv ℝ (j i) (t, x)).comp (ContinuousLinearMap.inr ℝ ℝ (Fin (n + 1) → ℝ))) ∅ countable_empty
    (fun i => ((hj i).continuous.comp (Continuous.prodMk_right t)).continuousOn) (fun x _ i => hd i x)
    ((continuous_finsetSum _ fun i _ => (continuous_dx (hj i) i).comp (Continuous.prodMk_right t)).integrableOn_Icc)

/-- **Balance in a box at rest.** The content of the box changes at the rate minus the outward flux. -/
theorem balance_box (ρ : ℝ × (Fin (n + 1) → ℝ) → ℝ) (j : Fin (n + 1) → ℝ × (Fin (n + 1) → ℝ) → ℝ)
    (hρ : ContDiff ℝ 1 ρ) (hj : ∀ i, ContDiff ℝ 1 (j i)) (a b : Fin (n + 1) → ℝ) (hab : a ≤ b) (t : ℝ)
    (hcont : ∀ x ∈ Icc a b, dt ρ (t, x) + ∑ i, dx i (j i) (t, x) = 0) :
    HasDerivAt (fun s => ∫ x in Icc a b, ρ (s, x)) (-boxFlux a b (fun i x => j i (t, x))) t := by
  rw [← integral_divergence_slice j hj a b hab t]
  exact balance_region ρ j hρ _ isCompact_Icc t hcont

/-- **Balance in a box in uniform translation** with velocity `v`: the content changes at the rate of the flux of
`ρ v - j` through its faces. -/
theorem balance_translating_box (ρ : ℝ × (Fin (n + 1) → ℝ) → ℝ) (j : Fin (n + 1) → ℝ × (Fin (n + 1) → ℝ) → ℝ)
    (hρ : ContDiff ℝ 1 ρ) (hj : ∀ i, ContDiff ℝ 1 (j i)) (v a b : Fin (n + 1) → ℝ) (hab : a ≤ b) (t : ℝ)
    (hcont : ∀ x ∈ Icc a b, dt ρ (t, x + t • v) + ∑ i, dx i (j i) (t, x + t • v) = 0) :
    HasDerivAt (fun s => ∫ x in Icc a b, ρ (s, x + s • v))
      (boxFlux a b (fun i x => v i * ρ (t, x + t • v) - j i (t, x + t • v))) t := by
  let move : ℝ × (Fin (n + 1) → ℝ) → ℝ × (Fin (n + 1) → ℝ) := fun p => (p.1, p.2 + p.1 • v)
  let L : ℝ × (Fin (n + 1) → ℝ) →L[ℝ] ℝ × (Fin (n + 1) → ℝ) :=
    (ContinuousLinearMap.fst ℝ ℝ (Fin (n + 1) → ℝ)).prod
      (ContinuousLinearMap.snd ℝ ℝ (Fin (n + 1) → ℝ)
        + (ContinuousLinearMap.fst ℝ ℝ (Fin (n + 1) → ℝ)).smulRight v)
  have hmove : move = L := rfl
  have cm : ContDiff ℝ 1 move := hmove ▸ L.contDiff
  have shift : ∀ f : ℝ × (Fin (n + 1) → ℝ) → ℝ, ContDiff ℝ 1 f → ∀ p w,
      fderiv ℝ (f ∘ move) p w = fderiv ℝ f (move p) (L w) := by
    intro f hf p w
    have h := ((hf.differentiable one_ne_zero) (move p)).hasFDerivAt.comp p (hmove ▸ L.hasFDerivAt)
    rw [h.fderiv]
    rfl
  have Ldx : ∀ i : Fin (n + 1), L (0, Pi.single i 1) = (0, Pi.single i 1) := by
    intro i
    simp [L]
  have Ldt : L (1, 0) = (1, 0) + ∑ i, v i • ((0, Pi.single i 1) : ℝ × (Fin (n + 1) → ℝ)) := by
    refine Prod.ext ?_ ?_
    · simp [L, Prod.fst_sum]
    · funext k
      simp [L, Prod.snd_sum, Finset.sum_apply, Pi.single_apply]
  set w : Fin (n + 1) → ℝ × (Fin (n + 1) → ℝ) → ℝ := fun i p => v i * ρ (move p) - j i (move p) with hw
  have cw : ∀ i, ContDiff ℝ 1 (w i) := fun i =>
    (contDiff_const.mul (hρ.comp cm)).sub ((hj i).comp cm)
  have dw : ∀ i p, dx i (w i) p = v i * dx i ρ (move p) - dx i (j i) (move p) := by
    intro i p
    have d1 : DifferentiableAt ℝ (ρ ∘ move) p := (hρ.comp cm).differentiable one_ne_zero p
    have d2 : DifferentiableAt ℝ (j i ∘ move) p := ((hj i).comp cm).differentiable one_ne_zero p
    unfold dx
    change fderiv ℝ (fun q => v i * (ρ ∘ move) q - (j i ∘ move) q) p (0, Pi.single i 1) = _
    rw [fderiv_fun_sub (d1.const_mul (v i)) d2, fderiv_const_mul d1, _root_.sub_apply,
      _root_.smul_apply, shift ρ hρ, shift (j i) (hj i), Ldx]
    rfl
  have h := hasDerivAt_regionIntegral (ρ ∘ move) (hρ.comp cm) (Icc a b) isCompact_Icc t
  have e : ∀ x ∈ Icc a b, dt (ρ ∘ move) (t, x) = ∑ i, dx i (w i) (t, x) := by
    intro x hx
    unfold dt
    rw [shift ρ hρ, Ldt, map_add, map_sum]
    simp only [map_smul, smul_eq_mul, dw, Finset.sum_sub_distrib]
    have := hcont x hx
    change dt ρ (move (t, x)) + ∑ i, dx i (j i) (move (t, x)) = 0 at this
    unfold dt at this
    unfold dx at this ⊢
    rw [eq_neg_of_add_eq_zero_left this]
    ring
  rw [setIntegral_congr_fun measurableSet_Icc e, integral_divergence_slice w cw a b hab t] at h
  exact h

/-! The Dirac field in atomic units, electron charge -1, in the frame where `t` and `x` are given. -/

variable {s : Type*} [Fintype s]

/-- The time component `J⁰ = ψ†ψ`, the number density; for an electron the charge density is `-J⁰`. -/
noncomputable def density (ψ : ℝ × (Fin (n + 1) → ℝ) → s → ℂ) (p : ℝ × (Fin (n + 1) → ℝ)) : ℝ :=
  (star (ψ p) ⬝ᵥ ψ p).re

/-- The current `j_k = c ψ†α_k ψ`. -/
noncomputable def current (c : ℝ) (α : Fin (n + 1) → Matrix s s ℂ) (ψ : ℝ × (Fin (n + 1) → ℝ) → s → ℂ)
    (k : Fin (n + 1)) (p : ℝ × (Fin (n + 1) → ℝ)) : ℝ :=
  (c * (star (ψ p) ⬝ᵥ (α k *ᵥ ψ p))).re

/-- The Dirac equation `i ∂_t ψ = (c α·(-i∇ + A/c) + β c² - φ) ψ` at a spacetime point. -/
def DiracAt (c : ℝ) (α : Fin (n + 1) → Matrix s s ℂ) (β : Matrix s s ℂ)
    (A : Fin (n + 1) → ℝ × (Fin (n + 1) → ℝ) → ℝ) (φ : ℝ × (Fin (n + 1) → ℝ) → ℝ)
    (ψ : ℝ × (Fin (n + 1) → ℝ) → s → ℂ) (p : ℝ × (Fin (n + 1) → ℝ)) : Prop :=
  I • dt ψ p = (∑ k, α k *ᵥ ((-(I * c)) • dx k ψ p + (A k p : ℂ) • ψ p))
    + ((c : ℂ) ^ 2) • (β *ᵥ ψ p) - (φ p : ℂ) • ψ p

theorem hasFDerivAt_bilinear (M : Matrix s s ℂ) (ψ : ℝ × (Fin (n + 1) → ℝ) → s → ℂ)
    (p : ℝ × (Fin (n + 1) → ℝ)) (hψ : DifferentiableAt ℝ ψ p) :
    DifferentiableAt ℝ (fun q => star (ψ q) ⬝ᵥ (M *ᵥ ψ q)) p ∧
      ∀ w, fderiv ℝ (fun q => star (ψ q) ⬝ᵥ (M *ᵥ ψ q)) p w
        = star (fderiv ℝ ψ p w) ⬝ᵥ (M *ᵥ ψ p) + star (ψ p) ⬝ᵥ (M *ᵥ fderiv ℝ ψ p w) := by
  have comp : ∀ a, HasFDerivAt (fun q => ψ q a) ((ContinuousLinearMap.proj a).comp (fderiv ℝ ψ p)) p :=
    fun a => hasFDerivAt_pi'.1 hψ.hasFDerivAt a
  have hconj : ∀ a, HasFDerivAt (fun q => conj (ψ q a))
      (conjCLE.toContinuousLinearMap.comp ((ContinuousLinearMap.proj a).comp (fderiv ℝ ψ p))) p :=
    fun a => conjCLE.toContinuousLinearMap.hasFDerivAt.comp p (comp a)
  have h : HasFDerivAt (fun q => ∑ a, conj (ψ q a) * ∑ b, M a b * ψ q b)
      (∑ a, (conj (ψ p a) • (∑ b, M a b • (ContinuousLinearMap.proj b).comp (fderiv ℝ ψ p))
        + (∑ b, M a b * ψ p b) • conjCLE.toContinuousLinearMap.comp ((ContinuousLinearMap.proj a).comp (fderiv ℝ ψ p)))) p := by
    refine HasFDerivAt.fun_sum fun a _ => (hconj a).mul ?_
    exact HasFDerivAt.fun_sum fun b _ => (comp b).const_mul (M a b)
  have form : (fun q => star (ψ q) ⬝ᵥ (M *ᵥ ψ q)) = fun q => ∑ a, conj (ψ q a) * ∑ b, M a b * ψ q b := rfl
  rw [form]
  refine ⟨h.differentiableAt, fun w => ?_⟩
  have f1 : ∀ u v : s → ℂ, star u ⬝ᵥ (M *ᵥ v) = ∑ a, conj (u a) * ∑ b, M a b * v b := fun u v => rfl
  rw [h.fderiv, f1, f1, ← Finset.sum_add_distrib]
  simp only [_root_.sum_apply, ContinuousLinearMap.add_apply, ContinuousLinearMap.smul_apply,
    smul_eq_mul, ContinuousLinearMap.comp_apply, ContinuousLinearMap.proj_apply, ContinuousLinearEquiv.coe_coe,
    conjCLE_apply]
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [add_comm, mul_comm (∑ b, M a b * ψ p b)]

theorem contDiff_bilinear (M : Matrix s s ℂ) (ψ : ℝ × (Fin (n + 1) → ℝ) → s → ℂ) (hψ : ContDiff ℝ 1 ψ) :
    ContDiff ℝ 1 (fun q => star (ψ q) ⬝ᵥ (M *ᵥ ψ q)) := by
  have comp : ∀ a, ContDiff ℝ 1 (fun q => ψ q a) := fun a => contDiff_pi.1 hψ a
  change ContDiff ℝ 1 (fun q => ∑ a, conj (ψ q a) * ∑ b, M a b * ψ q b)
  refine ContDiff.sum fun a _ => ContDiff.mul (conjCLE.toContinuousLinearMap.contDiff.comp (comp a)) ?_
  exact ContDiff.sum fun b _ => contDiff_const.mul (comp b)

variable [DecidableEq s]

theorem density_eq (ψ : ℝ × (Fin (n + 1) → ℝ) → s → ℂ) :
    density ψ = fun p => (star (ψ p) ⬝ᵥ ((1 : Matrix s s ℂ) *ᵥ ψ p)).re := by
  funext p
  rw [Matrix.one_mulVec]
  rfl

theorem contDiff_density (ψ : ℝ × (Fin (n + 1) → ℝ) → s → ℂ) (hψ : ContDiff ℝ 1 ψ) :
    ContDiff ℝ 1 (density ψ) := by
  rw [density_eq]
  exact reCLM.contDiff.comp (contDiff_bilinear 1 ψ hψ)

theorem contDiff_current (c : ℝ) (α : Fin (n + 1) → Matrix s s ℂ) (ψ : ℝ × (Fin (n + 1) → ℝ) → s → ℂ)
    (hψ : ContDiff ℝ 1 ψ) (k : Fin (n + 1)) : ContDiff ℝ 1 (current c α ψ k) :=
  reCLM.contDiff.comp (contDiff_const.mul (contDiff_bilinear (α k) ψ hψ))

/-- Continuity for the Dirac field: with Hermitian `α_k`, `β` and real potentials, `∂_t J⁰ + div j = 0` wherever
the field is differentiable and satisfies the equation. -/
theorem dirac_continuity (c : ℝ) (α : Fin (n + 1) → Matrix s s ℂ) (β : Matrix s s ℂ)
    (hα : ∀ k, (α k)ᴴ = α k) (hβ : βᴴ = β) (A : Fin (n + 1) → ℝ × (Fin (n + 1) → ℝ) → ℝ)
    (φ : ℝ × (Fin (n + 1) → ℝ) → ℝ) (ψ : ℝ × (Fin (n + 1) → ℝ) → s → ℂ) (p : ℝ × (Fin (n + 1) → ℝ))
    (hψ : DifferentiableAt ℝ ψ p) (heq : DiracAt c α β A φ ψ p) :
    dt (density ψ) p + ∑ k, dx k (current c α ψ k) p = 0 := by
  set K : Matrix s s ℂ := (∑ k, (A k p : ℂ) • α k) + ((c : ℂ) ^ 2) • β - (φ p : ℂ) • 1 with hK
  have hKh : Kᴴ = K := by
    simp [hK, conjTranspose_sum, conjTranspose_smul, hα, hβ, ← Complex.ofReal_pow]
  set D : s → ℂ := ∑ k, α k *ᵥ dx k ψ p with hD
  have heq' : dt ψ p = (-I) • ((-(I * c)) • D + K *ᵥ ψ p) := by
    have h : I • dt ψ p = (-(I * c)) • D + K *ᵥ ψ p := by
      rw [heq, hD, hK, Matrix.sub_mulVec, Matrix.add_mulVec, Matrix.sum_mulVec, Matrix.smul_mulVec,
        Matrix.smul_mulVec, Matrix.one_mulVec, Finset.smul_sum]
      simp only [Matrix.mulVec_add, Matrix.mulVec_smul, Finset.sum_add_distrib, Matrix.smul_mulVec]
      abel
    rw [← h, smul_smul, neg_mul, I_mul_I, neg_neg, one_smul]
  have herm : ∀ (M : Matrix s s ℂ), Mᴴ = M → ∀ u v : s → ℂ, star (M *ᵥ u) ⬝ᵥ v = star u ⬝ᵥ (M *ᵥ v) := by
    intro M hM u v
    rw [star_mulVec, hM, ← dotProduct_mulVec]
  have time : fderiv ℝ (fun q => star (ψ q) ⬝ᵥ ((1 : Matrix s s ℂ) *ᵥ ψ q)) p (1, 0)
      = -(c : ℂ) * (star D ⬝ᵥ ψ p + star (ψ p) ⬝ᵥ D) := by
    rw [(hasFDerivAt_bilinear 1 ψ p hψ).2, Matrix.one_mulVec, Matrix.one_mulVec]
    change star (dt ψ p) ⬝ᵥ ψ p + star (ψ p) ⬝ᵥ dt ψ p = _
    rw [heq']
    simp only [star_smul, star_add, smul_dotProduct, add_dotProduct, dotProduct_smul, dotProduct_add,
      smul_add, smul_smul, smul_eq_mul, herm K hKh, star_neg, RCLike.star_def, map_mul, conj_I, conj_ofReal,
      map_neg, neg_neg]
    linear_combination ((c : ℂ) * (star D ⬝ᵥ ψ p + star (ψ p) ⬝ᵥ D)) * I_mul_I
  have space : ∑ k, fderiv ℝ (fun q => (c : ℂ) * (star (ψ q) ⬝ᵥ (α k *ᵥ ψ q))) p (0, Pi.single k 1)
      = (c : ℂ) * (star D ⬝ᵥ ψ p + star (ψ p) ⬝ᵥ D) := by
    have one : ∀ k, fderiv ℝ (fun q => (c : ℂ) * (star (ψ q) ⬝ᵥ (α k *ᵥ ψ q))) p (0, Pi.single k 1)
        = (c : ℂ) * (star (α k *ᵥ dx k ψ p) ⬝ᵥ ψ p + star (ψ p) ⬝ᵥ (α k *ᵥ dx k ψ p)) := by
      intro k
      rw [fderiv_const_mul (hasFDerivAt_bilinear (α k) ψ p hψ).1, _root_.smul_apply,
        (hasFDerivAt_bilinear (α k) ψ p hψ).2, herm (α k) (hα k)]
      rfl
    simp only [one, ← Finset.mul_sum, Finset.sum_add_distrib]
    rw [hD, star_sum, sum_dotProduct, dotProduct_sum]
  have re_d : ∀ f : ℝ × (Fin (n + 1) → ℝ) → ℂ, DifferentiableAt ℝ f p →
      ∀ w, fderiv ℝ (fun q => (f q).re) p w = (fderiv ℝ f p w).re := by
    intro f hf w
    have h : HasFDerivAt (fun q => (f q).re) (reCLM.comp (fderiv ℝ f p)) p :=
      reCLM.hasFDerivAt.comp p hf.hasFDerivAt
    rw [h.fderiv]
    rfl
  have t1 : dt (density ψ) p = (-(c : ℂ) * (star D ⬝ᵥ ψ p + star (ψ p) ⬝ᵥ D)).re := by
    unfold dt
    rw [density_eq, re_d _ (hasFDerivAt_bilinear 1 ψ p hψ).1, time]
  have t2 : ∑ k, dx k (current c α ψ k) p = ((c : ℂ) * (star D ⬝ᵥ ψ p + star (ψ p) ⬝ᵥ D)).re := by
    rw [← space, re_sum]
    refine Finset.sum_congr rfl fun k _ => ?_
    exact re_d _ (((hasFDerivAt_bilinear (α k) ψ p hψ).1).const_mul _) _
  rw [t1, t2, ← add_re, neg_mul, neg_add_cancel, zero_re]

/-- **Charge balance for the Dirac field in a box**: the number of particles in the box changes at the rate minus
the outward flux of `c ψ†α ψ`. -/
theorem dirac_charge_balance_box (c : ℝ) (α : Fin (n + 1) → Matrix s s ℂ) (β : Matrix s s ℂ)
    (hα : ∀ k, (α k)ᴴ = α k) (hβ : βᴴ = β) (A : Fin (n + 1) → ℝ × (Fin (n + 1) → ℝ) → ℝ)
    (φ : ℝ × (Fin (n + 1) → ℝ) → ℝ) (ψ : ℝ × (Fin (n + 1) → ℝ) → s → ℂ) (hψ : ContDiff ℝ 1 ψ)
    (a b : Fin (n + 1) → ℝ) (hab : a ≤ b) (t : ℝ) (heq : ∀ x ∈ Icc a b, DiracAt c α β A φ ψ (t, x)) :
    HasDerivAt (fun τ => ∫ x in Icc a b, density ψ (τ, x))
      (-boxFlux a b (fun k x => current c α ψ k (t, x))) t :=
  balance_box _ _ (contDiff_density ψ hψ) (contDiff_current c α ψ hψ) a b hab t fun x hx =>
    dirac_continuity c α β hα hβ A φ ψ _ (hψ.differentiable one_ne_zero _) (heq x hx)

/-- Charge balance for the Dirac field in a box in uniform translation with velocity `v`. -/
theorem dirac_charge_balance_translating_box (c : ℝ) (α : Fin (n + 1) → Matrix s s ℂ) (β : Matrix s s ℂ)
    (hα : ∀ k, (α k)ᴴ = α k) (hβ : βᴴ = β) (A : Fin (n + 1) → ℝ × (Fin (n + 1) → ℝ) → ℝ)
    (φ : ℝ × (Fin (n + 1) → ℝ) → ℝ) (ψ : ℝ × (Fin (n + 1) → ℝ) → s → ℂ) (hψ : ContDiff ℝ 1 ψ)
    (v a b : Fin (n + 1) → ℝ) (hab : a ≤ b) (t : ℝ) (heq : ∀ x ∈ Icc a b, DiracAt c α β A φ ψ (t, x + t • v)) :
    HasDerivAt (fun τ => ∫ x in Icc a b, density ψ (τ, x + τ • v))
      (boxFlux a b (fun k x => v k * density ψ (t, x + t • v) - current c α ψ k (t, x + t • v))) t :=
  balance_translating_box _ _ (contDiff_density ψ hψ) (contDiff_current c α ψ hψ) v a b hab t fun x hx =>
    dirac_continuity c α β hα hβ A φ ψ _ (hψ.differentiable one_ne_zero _) (heq x hx)

/-- The same in any compact region, in volume form. -/
theorem dirac_charge_balance_region (c : ℝ) (α : Fin (n + 1) → Matrix s s ℂ) (β : Matrix s s ℂ)
    (hα : ∀ k, (α k)ᴴ = α k) (hβ : βᴴ = β) (A : Fin (n + 1) → ℝ × (Fin (n + 1) → ℝ) → ℝ)
    (φ : ℝ × (Fin (n + 1) → ℝ) → ℝ) (ψ : ℝ × (Fin (n + 1) → ℝ) → s → ℂ) (hψ : ContDiff ℝ 1 ψ)
    (Ω : Set (Fin (n + 1) → ℝ)) (hΩ : IsCompact Ω) (t : ℝ) (heq : ∀ x ∈ Ω, DiracAt c α β A φ ψ (t, x)) :
    HasDerivAt (fun τ => ∫ x in Ω, density ψ (τ, x))
      (-∫ x in Ω, ∑ k, dx k (current c α ψ k) (t, x)) t :=
  balance_region _ _ (contDiff_density ψ hψ) Ω hΩ t fun x hx =>
    dirac_continuity c α β hα hβ A φ ψ _ (hψ.differentiable one_ne_zero _) (heq x hx)

end AimProofs.Open

namespace AimProofs.Open

variable {d s : Type*} [Fintype d] [Fintype s] [DecidableEq d]

/-- **The regional Lagrangian of a Dirac solution vanishes**: for every set of spacetime points and every measure
on it, if the field is differentiable and satisfies the Dirac equation at each point of the set, the integral of
the symmetrised first-order Lagrangian density over the set is zero. Natural units, covariant form. -/
theorem dirac_regional_lagrangian_zero [MeasurableSpace (d → ℝ)] (μ : Measure (d → ℝ)) (Ω : Set (d → ℝ))
    (γ0 : Matrix s s ℂ) (γ : d → Matrix s s ℂ) (hγ : ∀ ν, (γ ν)ᴴ * γ0 = γ0 * γ ν) (A : d → (d → ℝ) → ℝ)
    (q m : ℝ) (ψ : (d → ℝ) → s → ℂ) (_hψ : ∀ x ∈ Ω, DifferentiableAt ℝ ψ x)
    (heq : ∀ x ∈ Ω, diracOp γ (fun ν => A ν x) q m (ψ x) (spinorPartial ψ x) = 0) :
    ∫ x in Ω, diracLagrangian γ (fun ν => A ν x) q m (ψ x) (spinorPartial ψ x) (diracBar γ0 (ψ x))
      (fun ν => diracBar γ0 (spinorPartial ψ x ν)) ∂μ = 0 :=
  setIntegral_eq_zero_of_forall_eq_zero fun x hx =>
    diracLagrangian_eq_zero_of_dirac γ0 γ hγ _ q m _ _ (heq x hx)

end AimProofs.Open
