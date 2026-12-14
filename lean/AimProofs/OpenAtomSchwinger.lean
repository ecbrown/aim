/- Copyright (C) 2026 Eric Brown -/
/-
The first variation of the time-dependent Schroedinger action over a family of moving, deforming regions.

`Θ (ε, (t, ξ))` is the point of space at time `t` with label `ξ` in a rectangular box, in the member `ε` of a
family of regions. The trial functions are `u + ε α`, `v + ε β`. The result keeps every term: the change of the
generator `v α - u β` integrated over the region between the two times, and a surface term. No condition is placed
on the variations at the end times or on the boundary. The family of regions is given and is not built from the
density, so no region here is an atom; no statement says that a family satisfying a boundary condition exists.

Register entries (`POSTULATES.md`): B4, B5, C6, E1, F1, F3, F4.
-/
import Mathlib.MeasureTheory.Integral.Prod
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import AimProofs.OpenAtomAction

open MeasureTheory Set Matrix Metric
open AimProofs.Open (dt dx boxFlux)

namespace AimProofs.OpenAtom

variable {n : ℕ}

/-- Differentiation under an integral over a compact set. -/
theorem hasDerivAt_integral_compact {X : Type*} [NormedAddCommGroup X] [NormedSpace ℝ X] [ProperSpace X]
    [MeasurableSpace X] [BorelSpace X] {μ : Measure X} [IsFiniteMeasureOnCompacts μ]
    (H : ℝ × X → ℝ) (hH : ContDiff ℝ 1 H) (K : Set X) (hK : IsCompact K) (s : ℝ) :
    HasDerivAt (fun r => ∫ x in K, H (r, x) ∂μ) (∫ x in K, fderiv ℝ H (s, x) (1, 0) ∂μ) s := by
  have : IsFiniteMeasure (μ.restrict K) := ⟨by simpa using hK.measure_lt_top⟩
  have cd : Continuous (fun p => fderiv ℝ H p (1, 0)) := (hH.continuous_fderiv one_ne_zero).clm_apply continuous_const
  obtain ⟨M, hM⟩ := ((isCompact_closedBall s 1).prod hK).exists_bound_of_continuousOn cd.continuousOn
  have hc : ∀ r : ℝ, Continuous (fun x => H (r, x)) := fun r => hH.continuous.comp (Continuous.prodMk_right r)
  refine (hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := μ.restrict K)
    (F := fun r x => H (r, x)) (F' := fun r x => fderiv ℝ H (r, x) (1, 0)) (bound := fun _ => M) (x₀ := s)
    (s := ball s 1) (ball_mem_nhds s one_pos) (Filter.Eventually.of_forall fun r => (hc r).aestronglyMeasurable)
    ((hc s).continuousOn.integrableOn_compact hK)
    (cd.comp (Continuous.prodMk_right s)).aestronglyMeasurable ?_ (integrable_const M) ?_).2
  · refine (ae_restrict_mem hK.measurableSet).mono fun x hx r hr => ?_
    exact hM (r, x) ⟨ball_subset_closedBall hr, hx⟩
  · refine Filter.Eventually.of_forall fun x r _ => ?_
    exact ((hH.differentiable one_ne_zero) (r, x)).hasFDerivAt.comp_hasDerivAt r
      ((hasDerivAt_id r).prodMk (hasDerivAt_const r x))

theorem boxFlux_sub_sub (a b : Vec n) (A B C : Fin (n + 1) → Vec n → ℝ) (hA : ∀ i, Continuous (A i))
    (hB : ∀ i, Continuous (B i)) (hC : ∀ i, Continuous (C i)) :
    boxFlux a b (fun i x => A i x - B i x - C i x) = boxFlux a b A - boxFlux a b B - boxFlux a b C := by
  rw [boxFlux_sub a b (fun i x => A i x - B i x) C (fun i => (hA i).sub (hB i)) hC, boxFlux_sub a b A B hA hB]

/-- The family of regions at a fixed time, as a function of `(ε, ξ)`. -/
def atTime (Θ : ℝ × (ℝ × Vec n) → Vec n) (t : ℝ) : ℝ × Vec n → Vec n :=
  fun q => Θ (q.1, (t, q.2))

/-- The unvaried region, as a function of `(t, ξ)`. -/
def atZero (Θ : ℝ × (ℝ × Vec n) → Vec n) : ℝ × Vec n → Vec n :=
  fun p => Θ (0, p)

theorem contDiff_atTime {Θ : ℝ × (ℝ × Vec n) → Vec n} {k : WithTop ℕ∞} (hΘ : ContDiff ℝ k Θ) (t : ℝ) :
    ContDiff ℝ k (atTime Θ t) :=
  hΘ.comp (contDiff_fst.prodMk (contDiff_const.prodMk contDiff_snd))

theorem contDiff_atZero {Θ : ℝ × (ℝ × Vec n) → Vec n} {k : WithTop ℕ∞} (hΘ : ContDiff ℝ k Θ) :
    ContDiff ℝ k (atZero Θ) :=
  hΘ.comp (contDiff_prodMk_right 0)

/-- The term of the Lagrangian density linear in the variation. -/
noncomputable def lagLin (W u v α β : ℝ × Vec n → ℝ) : ℝ × Vec n → ℝ :=
  fun p => β p * dt u p + v p * dt α p - α p * dt v p - u p * dt β p
    - ∑ k, (dx k u p * dx k α p + dx k v p * dx k β p) - 2 * W p * (u p * α p + v p * β p)

/-- The generator `v α - u β` whose content appears at the end times. -/
def genDens (u v α β : ℝ × Vec n → ℝ) : ℝ × Vec n → ℝ :=
  fun p => v p * α p - u p * β p

theorem dt_add_mul {f g : ℝ × Vec n → ℝ} {p : ℝ × Vec n} (hf : DifferentiableAt ℝ f p)
    (hg : DifferentiableAt ℝ g p) (r : ℝ) : dt (fun q => f q + r * g q) p = dt f p + r * dt g p := by
  unfold dt
  rw [fderiv_fun_add hf (hg.const_mul r), fderiv_const_mul hg]
  rfl

theorem dx_add_mul {f g : ℝ × Vec n → ℝ} {p : ℝ × Vec n} (hf : DifferentiableAt ℝ f p)
    (hg : DifferentiableAt ℝ g p) (r : ℝ) (k : Fin (n + 1)) :
    dx k (fun q => f q + r * g q) p = dx k f p + r * dx k g p := by
  unfold dx
  rw [fderiv_fun_add hf (hg.const_mul r), fderiv_const_mul hg]
  rfl

theorem lagDens_expand (W : ℝ × Vec n → ℝ) {u v α β : ℝ × Vec n → ℝ} (hu : Differentiable ℝ u)
    (hv : Differentiable ℝ v) (hα : Differentiable ℝ α) (hβ : Differentiable ℝ β) (s : ℝ) (p : ℝ × Vec n) :
    lagDens W (fun q => u q + s * α q) (fun q => v q + s * β q) p
      = lagDens W u v p + s * lagLin W u v α β p + s ^ 2 * lagDens W α β p := by
  unfold lagDens lagLin
  simp only [dt_add_mul (hu p) (hα p), dt_add_mul (hv p) (hβ p), dx_add_mul (hu p) (hα p),
    dx_add_mul (hv p) (hβ p)]
  have : ∑ k, ((dx k u p + s * dx k α p) ^ 2 + (dx k v p + s * dx k β p) ^ 2)
      = ∑ k, (dx k u p ^ 2 + dx k v p ^ 2) + 2 * s * ∑ k, (dx k u p * dx k α p + dx k v p * dx k β p)
        + s ^ 2 * ∑ k, (dx k α p ^ 2 + dx k β p ^ 2) := by
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun k _ => by ring
  rw [this]
  ring

theorem contDiff_lagDens {W u v : ℝ × Vec n → ℝ} (hW : ContDiff ℝ 1 W) (hu : ContDiff ℝ 2 u)
    (hv : ContDiff ℝ 2 v) : ContDiff ℝ 1 (lagDens W u v) := by
  have u1 : ContDiff ℝ 1 u := hu.of_le (by norm_num)
  have v1 : ContDiff ℝ 1 v := hv.of_le (by norm_num)
  have tu : ContDiff ℝ 1 (dt u) := contDiff_dt' hu (by norm_num)
  have tv : ContDiff ℝ 1 (dt v) := contDiff_dt' hv (by norm_num)
  have xu : ∀ k, ContDiff ℝ 1 (dx k u) := fun k => contDiff_dx' hu (by norm_num) k
  have xv : ∀ k, ContDiff ℝ 1 (dx k v) := fun k => contDiff_dx' hv (by norm_num) k
  exact (((v1.mul tu).sub (u1.mul tv)).sub (contDiff_const.mul (ContDiff.sum fun k _ =>
    ((xu k).pow 2).add ((xv k).pow 2)))).sub (hW.mul ((u1.pow 2).add (v1.pow 2)))

theorem contDiff_lagLin {W u v α β : ℝ × Vec n → ℝ} (hW : ContDiff ℝ 1 W) (hu : ContDiff ℝ 2 u)
    (hv : ContDiff ℝ 2 v) (hα : ContDiff ℝ 2 α) (hβ : ContDiff ℝ 2 β) : ContDiff ℝ 1 (lagLin W u v α β) := by
  have o : ∀ f : ℝ × Vec n → ℝ, ContDiff ℝ 2 f → ContDiff ℝ 1 f := fun f hf => hf.of_le (by norm_num)
  have t : ∀ f : ℝ × Vec n → ℝ, ContDiff ℝ 2 f → ContDiff ℝ 1 (dt f) := fun f hf => contDiff_dt' hf (by norm_num)
  have x : ∀ f : ℝ × Vec n → ℝ, ContDiff ℝ 2 f → ∀ k, ContDiff ℝ 1 (dx k f) :=
    fun f hf k => contDiff_dx' hf (by norm_num) k
  exact (((((o β hβ).mul (t u hu)).add ((o v hv).mul (t α hα))).sub ((o α hα).mul (t v hv))).sub
    ((o u hu).mul (t β hβ))).sub (ContDiff.sum fun k _ => ((x u hu k).mul (x α hα k)).add
      ((x v hv k).mul (x β hβ k))) |>.sub ((contDiff_const.mul hW).mul (((o u hu).mul (o α hα)).add
      ((o v hv).mul (o β hβ))))

/-- The spatial vector `α ∇u + β ∇v` at one time. -/
noncomputable def flowx (u v α β : ℝ × Vec n → ℝ) (t : ℝ) : Vec n → Vec n :=
  flowVec (slc u t) (slc v t) (slc α t) (slc β t)

/-- On a solution the linear term is the time derivative of the generator minus a divergence. -/
theorem lagLin_on_solution {W u v α β : ℝ × Vec n → ℝ} (hu : ContDiff ℝ 2 u) (hv : ContDiff ℝ 2 v)
    (hα : ContDiff ℝ 1 α) (hβ : ContDiff ℝ 1 β) {t : ℝ} {x : Vec n} (h : SchrAt W u v (t, x)) :
    lagLin W u v α β (t, x) = dt (genDens u v α β) (t, x) - divg (flowx u v α β t) x := by
  have du := (hu.differentiable two_ne_zero) (t, x)
  have dv := (hv.differentiable two_ne_zero) (t, x)
  have dα := (hα.differentiable one_ne_zero) (t, x)
  have dβ := (hβ.differentiable one_ne_zero) (t, x)
  have gen : dt (genDens u v α β) (t, x)
      = v (t, x) * dt α (t, x) + α (t, x) * dt v (t, x) - (u (t, x) * dt β (t, x) + β (t, x) * dt u (t, x)) := by
    unfold dt genDens
    rw [fderiv_fun_sub (dv.fun_mul dα) (du.fun_mul dβ), fderiv_fun_mul dv dα, fderiv_fun_mul du dβ]
    rfl
  have a : lapx u (t, x) = -2 * (-dt v (t, x) - W (t, x) * u (t, x)) := by linarith [h.2]
  have b : lapx v (t, x) = -2 * (dt u (t, x) - W (t, x) * v (t, x)) := by linarith [h.1]
  unfold flowx
  rw [divg_flowVec (contDiff_slc hu t) (contDiff_slc hv t) (contDiff_slc hα t) (contDiff_slc hβ t),
    lap_slc hu, lap_slc hv, a, b, gen]
  simp only [partialD_slc (hu.differentiable two_ne_zero), partialD_slc (hv.differentiable two_ne_zero),
    partialD_slc (hα.differentiable one_ne_zero), partialD_slc (hβ.differentiable one_ne_zero)]
  unfold lagLin slc
  ring

/-- The regional Lagrangian of the trial function in the member `s` of the family, at time `t`. -/
noncomputable def Lreg (W u v α β : ℝ × Vec n → ℝ) (Θ : ℝ × (ℝ × Vec n) → Vec n) (a b : Vec n) (s t : ℝ) : ℝ :=
  ∫ ξ in Icc a b, jac (slc (atTime Θ t) s) ξ
    * lagDens W (fun q => u q + s * α q) (fun q => v q + s * β q) (t, Θ (s, (t, ξ)))

/-- The surface term of the variation at time `t`, pulled back to the faces. -/
noncomputable def surfTerm (u v α β : ℝ × Vec n → ℝ) (Θ : ℝ × (ℝ × Vec n) → Vec n) (a b : Vec n) (t : ℝ) : ℝ :=
  boxFlux a b (fun i ξ =>
    -(1 / 4) * lapx (rho u v) (t, atZero Θ (t, ξ))
        * pullFlux (slc (atTime Θ t) 0) (vel (atTime Θ t) 0) i ξ
      - pullFlux (slc (atZero Θ) t) (flowx u v α β t ∘ slc (atZero Θ) t) i ξ
      - genDens u v α β (t, atZero Θ (t, ξ)) * pullFlux (slc (atZero Θ) t) (vel (atZero Θ) t) i ξ)

/-- **The first variation of the regional Lagrangian at one time**: the rate of change of the content of the
generator, plus the surface term. -/
theorem hasDerivAt_Lreg {W u v α β : ℝ × Vec n → ℝ} (hW : ContDiff ℝ 1 W) (hu : ContDiff ℝ 2 u)
    (hv : ContDiff ℝ 2 v) (hα : ContDiff ℝ 2 α) (hβ : ContDiff ℝ 2 β) {Θ : ℝ × (ℝ × Vec n) → Vec n}
    (hΘ : ContDiff ℝ 2 Θ) (a b : Vec n) (hab : a ≤ b) (t : ℝ)
    (heq : ∀ ξ ∈ Icc a b, SchrAt W u v (t, Θ (0, (t, ξ)))) :
    ∃ g' : ℝ, HasDerivAt (content (atZero Θ) (genDens u v α β) a b) g' t ∧
      HasDerivAt (fun s => Lreg W u v α β Θ a b s t) (g' + surfTerm u v α β Θ a b t) 0 := by
  have o : ∀ f : ℝ × Vec n → ℝ, ContDiff ℝ 2 f → ContDiff ℝ 1 f := fun f hf => hf.of_le (by norm_num)
  have cg : ContDiff ℝ 1 (genDens u v α β) := ((o v hv).mul (o α hα)).sub ((o u hu).mul (o β hβ))
  have h0 : ContDiff ℝ 2 (atZero Θ) := contDiff_atZero hΘ
  have h1 : ContDiff ℝ 2 (atTime Θ t) := contDiff_atTime hΘ t
  refine ⟨_, transport h0 cg a b hab t, ?_⟩
  set F : ℝ × Vec n → ℝ := fun z => lagDens W u v (t, z.2) + z.1 * lagLin W u v α β (t, z.2)
    + z.1 ^ 2 * lagDens W α β (t, z.2) with hF
  have cF : ContDiff ℝ 1 F :=
    contDiff_quadratic (contDiff_slc (contDiff_lagDens hW hu hv) t)
      (contDiff_slc (contDiff_lagLin hW hu hv hα hβ) t) (contDiff_slc (contDiff_lagDens hW hα hβ) t)
  have e : (fun s => Lreg W u v α β Θ a b s t) = content (atTime Θ t) F a b := by
    funext s
    unfold Lreg content
    refine setIntegral_congr_fun measurableSet_Icc fun ξ _ => ?_
    simp only [hF]
    rw [lagDens_expand W ((o u hu).differentiable one_ne_zero) ((o v hv).differentiable one_ne_zero)
      ((o α hα).differentiable one_ne_zero) ((o β hβ).differentiable one_ne_zero)]
    rfl
  rw [e]
  refine (transport h1 cF a b hab 0).congr_deriv ?_
  have d : ∀ x, dt F (0, x) = lagLin W u v α β (t, x) := fun x =>
    dt_quadratic (p := fun y => lagDens W u v (t, y)) (q := fun y => lagLin W u v α β (t, y))
      (r := fun y => lagDens W α β (t, y)) cF (fun _ _ => rfl) x
  have s0 : slc (atTime Θ t) 0 = slc (atZero Θ) t := rfl
  have s1 : ContDiff ℝ 1 (slc (atZero Θ) t) := (contDiff_slc h0 t).of_le (by norm_num)
  have cfl : ContDiff ℝ 1 (flowx u v α β t) :=
    contDiff_flowVec (contDiff_slc hu t) (contDiff_slc hv t) (contDiff_slc (o α hα) t) (contDiff_slc (o β hβ) t)
  have c1 : Continuous (fun ξ => jac (slc (atZero Θ) t) ξ * dt (genDens u v α β) (t, slc (atZero Θ) t ξ)) :=
    (contDiff_jac (contDiff_slc h0 t)).continuous.mul
      ((AimProofs.Open.continuous_dt cg).comp (continuous_const.prodMk s1.continuous))
  have c2 : Continuous (fun ξ => jac (slc (atZero Θ) t) ξ * divg (flowx u v α β t) (slc (atZero Θ) t ξ)) :=
    continuous_weighted (contDiff_slc h0 t) (continuous_divg cfl)
  have vol : ∫ ξ in Icc a b, jac (slc (atTime Θ t) 0) ξ * dt F (0, slc (atTime Θ t) 0 ξ)
      = (∫ ξ in Icc a b, jac (slc (atZero Θ) t) ξ * dt (genDens u v α β) (t, slc (atZero Θ) t ξ))
        - boxFlux a b (pullFlux (slc (atZero Θ) t) (flowx u v α β t ∘ slc (atZero Θ) t)) := by
    rw [← image_gauss_pulled (contDiff_slc h0 t) cfl a b hab, ← integral_sub c1.integrableOn_Icc c2.integrableOn_Icc]
    refine setIntegral_congr_fun measurableSet_Icc fun ξ hξ => ?_
    have H : SchrAt W u v (t, slc (atZero Θ) t ξ) := heq ξ hξ
    simp only [d, s0]
    rw [lagLin_on_solution hu hv (o α hα) (o β hβ) H]
    ring
  have cA : ∀ i, Continuous (fun ξ => F (0, slc (atTime Θ t) 0 ξ)
      * pullFlux (slc (atTime Θ t) 0) (vel (atTime Θ t) 0) i ξ) := fun i => (contDiff_surface h1 cF 0 i).continuous
  have cB : ∀ i, Continuous (pullFlux (slc (atZero Θ) t) (flowx u v α β t ∘ slc (atZero Θ) t) i) := fun i =>
    (contDiff_pullFlux (contDiff_slc h0 t) (cfl.comp s1) i).continuous
  have cC : ∀ i, Continuous (fun ξ => genDens u v α β (t, slc (atZero Θ) t ξ)
      * pullFlux (slc (atZero Θ) t) (vel (atZero Θ) t) i ξ) := fun i => (contDiff_surface h0 cg t i).continuous
  have surf : surfTerm u v α β Θ a b t
      = boxFlux a b (fun i ξ => F (0, slc (atTime Θ t) 0 ξ) * pullFlux (slc (atTime Θ t) 0) (vel (atTime Θ t) 0) i ξ)
        - boxFlux a b (pullFlux (slc (atZero Θ) t) (flowx u v α β t ∘ slc (atZero Θ) t))
        - boxFlux a b (fun i ξ => genDens u v α β (t, slc (atZero Θ) t ξ)
            * pullFlux (slc (atZero Θ) t) (vel (atZero Θ) t) i ξ) := by
    refine Eq.trans ?_ (boxFlux_sub_sub a b
      (fun i ξ => F (0, slc (atTime Θ t) 0 ξ) * pullFlux (slc (atTime Θ t) 0) (vel (atTime Θ t) 0) i ξ)
      (pullFlux (slc (atZero Θ) t) (flowx u v α β t ∘ slc (atZero Θ) t))
      (fun i ξ => genDens u v α β (t, slc (atZero Θ) t ξ) * pullFlux (slc (atZero Θ) t) (vel (atZero Θ) t) i ξ)
      cA cB cC)
    refine boxFlux_congr_on hab fun i ξ hξ => ?_
    have H : SchrAt W u v (t, slc (atZero Θ) t ξ) := heq ξ hξ
    have z : F (0, slc (atTime Θ t) 0 ξ) = -(1 / 4) * lapx (rho u v) (t, atZero Θ (t, ξ)) := by
      rw [← show slc (atZero Θ) t ξ = atZero Θ (t, ξ) from rfl, ← lagDens_on_solution hu hv H]
      simp [hF, s0]
    rw [z]
    rfl
  rw [vol, surf]
  ring

/-- The action of the trial function over the member `s` of the family of regions, between two times. -/
noncomputable def action (W u v α β : ℝ × Vec n → ℝ) (Θ : ℝ × (ℝ × Vec n) → Vec n) (a b : Vec n)
    (t₁ t₂ s : ℝ) : ℝ :=
  ∫ t in Icc t₁ t₂, Lreg W u v α β Θ a b s t

/-- **The variation of the action over a moving region.** On a solution, for any smooth trial variation and any
smooth family of regions, the first variation is the change between the two times of the content of the generator
`v α - u β`, plus the time integral of the surface term. -/
theorem hasDerivAt_action {W u v α β : ℝ × Vec n → ℝ} (hW : ContDiff ℝ 1 W) (hu : ContDiff ℝ 2 u)
    (hv : ContDiff ℝ 2 v) (hα : ContDiff ℝ 2 α) (hβ : ContDiff ℝ 2 β) {Θ : ℝ × (ℝ × Vec n) → Vec n}
    (hΘ : ContDiff ℝ 2 Θ) (a b : Vec n) (hab : a ≤ b) (t₁ t₂ : ℝ) (ht : t₁ ≤ t₂)
    (heq : ∀ t ∈ Icc t₁ t₂, ∀ ξ ∈ Icc a b, SchrAt W u v (t, Θ (0, (t, ξ)))) :
    HasDerivAt (action W u v α β Θ a b t₁ t₂)
      (content (atZero Θ) (genDens u v α β) a b t₂ - content (atZero Θ) (genDens u v α β) a b t₁
        + ∫ t in Icc t₁ t₂, surfTerm u v α β Θ a b t) 0 := by
  have o : ∀ f : ℝ × Vec n → ℝ, ContDiff ℝ 2 f → ContDiff ℝ 1 f := fun f hf => hf.of_le (by norm_num)
  have cg : ContDiff ℝ 1 (genDens u v α β) := ((o v hv).mul (o α hα)).sub ((o u hu).mul (o β hβ))
  have h0 : ContDiff ℝ 2 (atZero Θ) := contDiff_atZero hΘ
  -- the integrand, jointly in the variation parameter, time and label
  set J : ℝ × (ℝ × Vec n) → ℝ := fun z => jac (slc (atTime Θ z.2.1) z.1) z.2.2 with hJ
  have cJ : ContDiff ℝ 1 J := by
    have col : ∀ z : ℝ × (ℝ × Vec n), cols (slc (atTime Θ z.2.1) z.1) z.2.2
        = fun i => fderiv ℝ Θ z (0, (0, Pi.single i 1)) := by
      intro z
      funext i
      have hm : HasFDerivAt (fun y : Vec n => (z.1, (z.2.1, y)))
          ((0 : Vec n →L[ℝ] ℝ).prod ((0 : Vec n →L[ℝ] ℝ).prod (ContinuousLinearMap.id ℝ (Vec n)))) z.2.2 :=
        (hasFDerivAt_const _ _).prodMk ((hasFDerivAt_const _ _).prodMk (hasFDerivAt_id _))
      have h := (hΘ.differentiable two_ne_zero (z.1, (z.2.1, z.2.2))).hasFDerivAt.comp z.2.2 hm
      unfold cols
      rw [show slc (atTime Θ z.2.1) z.1 = Θ ∘ fun y : Vec n => (z.1, (z.2.1, y)) from rfl, h.fderiv]
      rfl
    have : J = fun z => detCols (fun i => fderiv ℝ Θ z (0, (0, Pi.single i 1))) := by
      funext z
      simp only [hJ, jac, col]
    rw [this]
    exact (detCols (n := n)).contDiff.comp (contDiff_pi.2 fun i =>
      (hΘ.fderiv_right (m := 1) (by norm_num)).clm_apply contDiff_const)
  set H : ℝ × (ℝ × Vec n) → ℝ := fun z => J z * (lagDens W u v (z.2.1, Θ z)
    + z.1 * lagLin W u v α β (z.2.1, Θ z) + z.1 ^ 2 * lagDens W α β (z.2.1, Θ z)) with hH
  have cm : ContDiff ℝ 1 (fun z : ℝ × (ℝ × Vec n) => (z.2.1, Θ z)) :=
    (contDiff_fst.comp contDiff_snd).prodMk (hΘ.of_le (by norm_num))
  have cH : ContDiff ℝ 1 H := cJ.mul ((((contDiff_lagDens hW hu hv).comp cm).add
    (contDiff_fst.mul ((contDiff_lagLin hW hu hv hα hβ).comp cm))).add
    ((contDiff_fst.pow 2).mul ((contDiff_lagDens hW hα hβ).comp cm)))
  have eL : ∀ s t, Lreg W u v α β Θ a b s t = ∫ ξ in Icc a b, H (s, (t, ξ)) := by
    intro s t
    unfold Lreg
    refine setIntegral_congr_fun measurableSet_Icc fun ξ _ => ?_
    simp only [hH, hJ]
    rw [lagDens_expand W ((o u hu).differentiable one_ne_zero) ((o v hv).differentiable one_ne_zero)
      ((o α hα).differentiable one_ne_zero) ((o β hβ).differentiable one_ne_zero)]
  set D : ℝ × Vec n → ℝ := fun p => fderiv ℝ H (0, p) (1, 0) with hD
  have cD : Continuous D :=
    ((cH.continuous_fderiv one_ne_zero).comp (Continuous.prodMk_right 0)).clm_apply continuous_const
  have fub : ∀ f : ℝ × Vec n → ℝ, Continuous f →
      ∫ p in Icc t₁ t₂ ×ˢ Icc a b, f p = ∫ t in Icc t₁ t₂, ∫ ξ in Icc a b, f (t, ξ) := by
    intro f hf
    rw [Measure.volume_eq_prod]
    exact setIntegral_prod f ((hf.continuousOn).integrableOn_compact (isCompact_Icc.prod isCompact_Icc))
  have eA : action W u v α β Θ a b t₁ t₂ = fun s => ∫ p in Icc t₁ t₂ ×ˢ Icc a b, H (s, p) := by
    funext s
    unfold action
    rw [fub _ (show Continuous (fun p => H (s, p)) from cH.continuous.comp (Continuous.prodMk_right s))]
    simp only [eL]
  have dA : HasDerivAt (action W u v α β Θ a b t₁ t₂) (∫ t in Icc t₁ t₂, ∫ ξ in Icc a b, D (t, ξ)) 0 := by
    rw [eA, ← fub D cD]
    exact hasDerivAt_integral_compact (μ := volume) H cH _ (isCompact_Icc.prod isCompact_Icc) 0
  have dL : ∀ t, HasDerivAt (fun s => Lreg W u v α β Θ a b s t) (∫ ξ in Icc a b, D (t, ξ)) 0 := by
    intro t
    have cHt : ContDiff ℝ 1 (fun q : ℝ × Vec n => H (q.1, (t, q.2))) :=
      cH.comp (contDiff_fst.prodMk (contDiff_const.prodMk contDiff_snd))
    have h := hasDerivAt_integral_compact (μ := volume) _ cHt (Icc a b) isCompact_Icc 0
    simp only [eL]
    refine h.congr_deriv (setIntegral_congr_fun measurableSet_Icc fun ξ _ => ?_)
    have hm : HasFDerivAt (fun q : ℝ × Vec n => (q.1, (t, q.2)))
        ((ContinuousLinearMap.fst ℝ ℝ (Vec n)).prod
          ((0 : ℝ × Vec n →L[ℝ] ℝ).prod (ContinuousLinearMap.snd ℝ ℝ (Vec n)))) (0, ξ) :=
      hasFDerivAt_fst.prodMk ((hasFDerivAt_const _ _).prodMk hasFDerivAt_snd)
    have c := ((cH.differentiable one_ne_zero) (0, (t, ξ))).hasFDerivAt.comp (0, ξ) hm
    rw [show (fun q : ℝ × Vec n => H (q.1, (t, q.2))) = H ∘ fun q : ℝ × Vec n => (q.1, (t, q.2)) from rfl,
      c.fderiv]
    rfl
  -- the generator's content and its rate
  set K : ℝ × Vec n → ℝ := fun p => jac (slc (atZero Θ) p.1) p.2 * genDens u v α β (p.1, atZero Θ p) with hK
  have cK : ContDiff ℝ 1 K := contDiff_transported h0 cg
  set K' : ℝ → ℝ := fun t => ∫ ξ in Icc a b, dt K (t, ξ) with hK'
  have dG : ∀ t, HasDerivAt (content (atZero Θ) (genDens u v α β) a b) (K' t) t := fun t =>
    AimProofs.Open.hasDerivAt_regionIntegral K cK (Icc a b) isCompact_Icc t
  have cK' : Continuous K' :=
    continuous_parametric_integral_of_continuous (f := fun t ξ => dt K (t, ξ))
      (AimProofs.Open.continuous_dt cK) isCompact_Icc
  have cD' : Continuous (fun t => ∫ ξ in Icc a b, D (t, ξ)) :=
    continuous_parametric_integral_of_continuous (f := fun t ξ => D (t, ξ)) cD isCompact_Icc
  have surf : ∀ t ∈ Icc t₁ t₂, surfTerm u v α β Θ a b t = (∫ ξ in Icc a b, D (t, ξ)) - K' t := by
    intro t ht'
    obtain ⟨g', hg, hL⟩ := hasDerivAt_Lreg hW hu hv hα hβ hΘ a b hab t (heq t ht')
    have e1 : g' = K' t := hg.unique (dG t)
    have e2 := (dL t).unique hL
    rw [e2, e1]
    ring
  have toInt : ∀ f : ℝ → ℝ, ∫ t in Icc t₁ t₂, f t = ∫ t in t₁..t₂, f t := by
    intro f
    rw [intervalIntegral.integral_of_le ht, integral_Icc_eq_integral_Ioc]
  have ftc : ∫ t in t₁..t₂, K' t
      = content (atZero Θ) (genDens u v α β) a b t₂ - content (atZero Θ) (genDens u v α β) a b t₁ :=
    intervalIntegral.integral_eq_sub_of_hasDerivAt (fun t _ => dG t) (cK'.intervalIntegrable _ _)
  refine dA.congr_deriv ?_
  rw [setIntegral_congr_fun measurableSet_Icc surf, toInt, toInt,
    intervalIntegral.integral_sub (cD'.intervalIntegrable _ _) (cK'.intervalIntegrable _ _), ftc]
  ring

/-- The integral of `∇²ρ` of the trial function over the member `s` of the family at time `t`. -/
noncomputable def Nreg (u v α β : ℝ × Vec n → ℝ) (Θ : ℝ × (ℝ × Vec n) → Vec n) (a b : Vec n) (t s : ℝ) : ℝ :=
  Nval (slc u t) (slc v t) (slc α t) (slc β t) (atTime Θ t) a b s

/-- **The net-flux condition in the time-dependent case.** At each time the surface term of the action's variation is
minus the flux of the generator current, minus the generator carried by the moving boundary, minus a quarter of the
first variation of the net flux of `∇ρ`. -/
theorem surfTerm_eq_current_net_flux {u v α β : ℝ × Vec n → ℝ} (hu : ContDiff ℝ 3 u) (hv : ContDiff ℝ 3 v)
    (hα : ContDiff ℝ 3 α) (hβ : ContDiff ℝ 3 β) {Θ : ℝ × (ℝ × Vec n) → Vec n} (hΘ : ContDiff ℝ 2 Θ)
    (a b : Vec n) (hab : a ≤ b) (t : ℝ) :
    ∃ N' : ℝ, HasDerivAt (Nreg u v α β Θ a b t) N' 0 ∧
      surfTerm u v α β Θ a b t
        = -boxFlux a b (pullFlux (slc (atZero Θ) t)
              (halfCur (slc u t) (slc v t) (slc α t) (slc β t) ∘ slc (atZero Θ) t))
          - boxFlux a b (fun i ξ => genDens u v α β (t, atZero Θ (t, ξ))
              * pullFlux (slc (atZero Θ) t) (vel (atZero Θ) t) i ξ)
          - (1 / 4) * N' := by
  have cut : ∀ f : ℝ × Vec n → ℝ, ContDiff ℝ 3 f → ContDiff ℝ 3 (slc f t) := fun f hf => contDiff_slc hf t
  have two : ∀ f : Vec n → ℝ, ContDiff ℝ 3 f → ContDiff ℝ 2 f := fun f hf => hf.of_le (by norm_num)
  have one : ∀ f : Vec n → ℝ, ContDiff ℝ 3 f → ContDiff ℝ 1 f := fun f hf => hf.of_le (by norm_num)
  have h0 : ContDiff ℝ 2 (atZero Θ) := contDiff_atZero hΘ
  have h1 : ContDiff ℝ 2 (atTime Θ t) := contDiff_atTime hΘ t
  have s0 : slc (atTime Θ t) 0 = slc (atZero Θ) t := rfl
  have s1 : ContDiff ℝ 1 (slc (atZero Θ) t) := (contDiff_slc h0 t).of_le (by norm_num)
  have du := hasDerivAt_Nval (cut u hu) (cut v hv) (cut α hα) (cut β hβ) h1 a b hab
  refine ⟨_, du, ?_⟩
  set U := slc u t
  set V := slc v t
  set A := slc α t
  set B := slc β t
  have cU : ContDiff ℝ 3 U := cut u hu
  have cV : ContDiff ℝ 3 V := cut v hv
  have cA : ContDiff ℝ 3 A := cut α hα
  have cB : ContDiff ℝ 3 B := cut β hβ
  have cd : ContDiff ℝ 3 (deltaRhoS U V A B) := contDiff_const.mul ((cU.mul cA).add (cV.mul cB))
  have cl : ContDiff ℝ 1 (lap (rhoS U V)) := by
    refine ContDiff.sum fun k _ => ?_
    have h2 : ContDiff ℝ 2 (partialD k (rhoS U V)) :=
      ((contDiff_rhoS cU cV).fderiv_right (m := 2) (by norm_num)).clm_apply contDiff_const
    exact contDiff_partialD h2 k
  have el : ∀ x, lapx (rho u v) (t, x) = lap (rhoS U V) x := by
    intro x
    rw [← lap_slc (contDiff_rho (hu.of_le (by norm_num)) (hv.of_le (by norm_num)))]
    rfl
  have ch : ContDiff ℝ 1 (halfCur U V A B) := by
    refine contDiff_pi.2 fun k => contDiff_const.mul ?_
    exact ((((one A cA).mul (contDiff_partialD (two U cU) k)).sub ((one U cU).mul (contDiff_partialD (two A cA) k))).add
      ((one B cB).mul (contDiff_partialD (two V cV) k))).sub ((one V cV).mul (contDiff_partialD (two B cB) k))
  set P := slc (atZero Θ) t with hP
  set X : Fin (n + 1) → Vec n → ℝ := fun i ξ => lap (rhoS U V) (P ξ) * pullFlux P (vel (atTime Θ t) 0) i ξ with hX
  set Y : Fin (n + 1) → Vec n → ℝ := fun i => pullFlux P (gradVec (deltaRhoS U V A B) ∘ P) i with hY
  set Z : Fin (n + 1) → Vec n → ℝ := fun i => pullFlux P (halfCur U V A B ∘ P) i with hZ
  set G : Fin (n + 1) → Vec n → ℝ :=
    fun i ξ => genDens u v α β (t, atZero Θ (t, ξ)) * pullFlux P (vel (atZero Θ) t) i ξ with hG
  have kX : ∀ i, Continuous (X i) := fun i => (cl.continuous.comp s1.continuous).mul
    (contDiff_pullFlux (contDiff_slc h0 t) (contDiff_vel h1 0) i).continuous
  have kY : ∀ i, Continuous (Y i) := fun i =>
    (contDiff_pullFlux (contDiff_slc h0 t) ((contDiff_gradVec (two _ cd)).comp s1) i).continuous
  have kZ : ∀ i, Continuous (Z i) := fun i => (contDiff_pullFlux (contDiff_slc h0 t) (ch.comp s1) i).continuous
  have cg : ContDiff ℝ 1 (genDens u v α β) :=
    ((hv.of_le (by norm_num)).mul (hα.of_le (by norm_num))).sub ((hu.of_le (by norm_num)).mul (hβ.of_le (by norm_num)))
  have kG : ∀ i, Continuous (G i) := fun i => (contDiff_surface h0 cg t i).continuous
  have split : ∀ i ξ, pullFlux P (flowx u v α β t ∘ P) i ξ = Z i ξ + (1 / 4) * Y i ξ := by
    intro i ξ
    have w : flowx u v α β t ∘ P
        = fun y => (halfCur U V A B ∘ P) y + (1 / 4 : ℝ) • (gradVec (deltaRhoS U V A B) ∘ P) y := by
      funext y k
      have d1 := (one U cU).differentiable one_ne_zero (P y)
      have d2 := (one V cV).differentiable one_ne_zero (P y)
      have d3 := (one A cA).differentiable one_ne_zero (P y)
      have d4 := (one B cB).differentiable one_ne_zero (P y)
      have g : partialD k (deltaRhoS U V A B) (P y)
          = 2 * (U (P y) * partialD k A (P y) + A (P y) * partialD k U (P y)
            + (V (P y) * partialD k B (P y) + B (P y) * partialD k V (P y))) := by
        have s : partialD k (deltaRhoS U V A B) (P y)
            = 2 * (partialD k (fun z => U z * A z) (P y) + partialD k (fun z => V z * B z) (P y)) := by
          unfold partialD deltaRhoS
          have m1 : DifferentiableAt ℝ (fun z => U z * A z) (P y) := d1.mul d3
          have m2 : DifferentiableAt ℝ (fun z => V z * B z) (P y) := d2.mul d4
          rw [fderiv_const_mul (m1.fun_add m2), fderiv_fun_add m1 m2]
          rfl
        rw [s, partialD_mul' d1 d3, partialD_mul' d2 d4]
      change A (P y) * partialD k U (P y) + B (P y) * partialD k V (P y)
        = halfCur U V A B (P y) k + (1 / 4) * partialD k (deltaRhoS U V A B) (P y)
      rw [g]
      unfold halfCur
      ring
    rw [w, pullFlux_add, pullFlux_smul]
  have k1 : ∀ i, Continuous (fun ξ => -(1 / 4) * X i ξ) := fun i => continuous_const.mul (kX i)
  have k2 : ∀ i, Continuous (fun ξ => Z i ξ + (1 / 4) * Y i ξ) := fun i => (kZ i).add (continuous_const.mul (kY i))
  have lhs : surfTerm u v α β Θ a b t
      = boxFlux a b (fun i ξ => (-(1 / 4) * X i ξ - (Z i ξ + (1 / 4) * Y i ξ)) - G i ξ) := by
    refine boxFlux_congr_on hab fun i ξ _ => ?_
    rw [el, s0, split]
    simp only [hX, hG]
    rw [show P ξ = atZero Θ (t, ξ) from rfl]
    ring
  have main : boxFlux a b (fun i ξ => (-(1 / 4) * X i ξ - (Z i ξ + (1 / 4) * Y i ξ)) - G i ξ)
      = -(1 / 4) * boxFlux a b X - (boxFlux a b Z + (1 / 4) * boxFlux a b Y) - boxFlux a b G := by
    rw [boxFlux_sub_sub a b (fun i ξ => -(1 / 4) * X i ξ) (fun i ξ => Z i ξ + (1 / 4) * Y i ξ) G k1 k2 kG,
      boxFlux_add a b Z (fun i ξ => (1 / 4) * Y i ξ) kZ (fun i => continuous_const.mul (kY i)),
      boxFlux_const_mul, boxFlux_const_mul]
  rw [lhs, main, s0]
  change -(1 / 4) * boxFlux a b X - (boxFlux a b Z + (1 / 4) * boxFlux a b Y) - boxFlux a b G
    = -boxFlux a b Z - boxFlux a b G - (1 / 4) * (boxFlux a b Y + boxFlux a b X)
  ring

end AimProofs.OpenAtom
