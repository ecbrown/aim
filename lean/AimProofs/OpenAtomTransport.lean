/- Copyright (C) 2026 Eric Brown -/
/-
Reynolds transport for the image of a rectangular box under a one-parameter family of maps, and the balance law
for a region that moves and deforms in this way.

`Φ (s, ξ)` is the point at parameter value `s` (a time, or the size of a variation) of the material label `ξ` in the
box. `Φ` is twice and the integrand once continuously differentiable, jointly in `(s, ξ)` and `(s, x)`. The
surface terms are pulled back to the faces of the box (`pullFlux`); no surface measure is used. The family is
given, not derived: nothing here follows a boundary that is defined by the state itself.
-/
import AimProofs.OpenAtomBoxImage

open MeasureTheory Set Matrix
open AimProofs.Open (dt dx boxFlux)

namespace AimProofs.OpenAtom

variable {n : ℕ}

/-- The map of the box at parameter value `s`. -/
def slc {F : Type*} (Φ : ℝ × Vec n → F) (s : ℝ) : Vec n → F :=
  fun ξ => Φ (s, ξ)

/-- The velocity of the labelled point. -/
noncomputable def vel (Φ : ℝ × Vec n → Vec n) (s : ℝ) : Vec n → Vec n :=
  fun ξ => dt Φ (s, ξ)

/-- The integral over the moving region of the field `F`, written on the box. -/
noncomputable def content (Φ : ℝ × Vec n → Vec n) (F : ℝ × Vec n → ℝ) (a b : Vec n) (s : ℝ) : ℝ :=
  ∫ ξ in Icc a b, jac (slc Φ s) ξ * F (s, slc Φ s ξ)

theorem contDiff_slc {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] {Φ : ℝ × Vec n → F}
    {k : WithTop ℕ∞} (hΦ : ContDiff ℝ k Φ) (s : ℝ) : ContDiff ℝ k (slc Φ s) :=
  hΦ.comp (contDiff_prodMk_right s)

theorem fderiv_slc {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] {f : ℝ × Vec n → F} (s : ℝ) (x : Vec n)
    (hf : DifferentiableAt ℝ f (s, x)) (v : Vec n) : fderiv ℝ (slc f s) x v = fderiv ℝ f (s, x) (0, v) := by
  have h : HasFDerivAt (slc f s) ((fderiv ℝ f (s, x)).comp (ContinuousLinearMap.inr ℝ ℝ (Vec n))) x :=
    hf.hasFDerivAt.comp x (hasFDerivAt_prodMk_right s x)
  rw [h.fderiv]
  rfl

theorem contDiff_vel {Φ : ℝ × Vec n → Vec n} (hΦ : ContDiff ℝ 2 Φ) (s : ℝ) : ContDiff ℝ 1 (vel Φ s) :=
  ((hΦ.fderiv_right (m := 1) (by norm_num)).clm_apply contDiff_const).comp (contDiff_prodMk_right s)

/-- The Jacobian columns of the family, jointly in parameter and label. -/
theorem cols_slc {Φ : ℝ × Vec n → Vec n} (hΦ : Differentiable ℝ Φ) (s : ℝ) (ξ : Vec n) (i : Fin (n + 1)) :
    cols (slc Φ s) ξ i = fderiv ℝ Φ (s, ξ) (0, Pi.single i 1) :=
  fderiv_slc s ξ (hΦ _) _

theorem contDiff_jointCols {Φ : ℝ × Vec n → Vec n} (hΦ : ContDiff ℝ 2 Φ) :
    ContDiff ℝ 1 (fun p : ℝ × Vec n => cols (slc Φ p.1) p.2) := by
  refine contDiff_pi.2 fun i => ?_
  have : (fun p : ℝ × Vec n => cols (slc Φ p.1) p.2 i) = fun p => fderiv ℝ Φ p (0, Pi.single i 1) := by
    funext p
    exact cols_slc (hΦ.differentiable two_ne_zero) p.1 p.2 i
  rw [this]
  exact (hΦ.fderiv_right (m := 1) (by norm_num)).clm_apply contDiff_const

theorem contDiff_jointJac {Φ : ℝ × Vec n → Vec n} (hΦ : ContDiff ℝ 2 Φ) :
    ContDiff ℝ 1 (fun p : ℝ × Vec n => jac (slc Φ p.1) p.2) :=
  (detCols (n := n)).contDiff.comp (contDiff_jointCols hΦ)

/-- The derivative of a column in the parameter is the derivative of the velocity along the label. -/
theorem fderiv_jointCols_param {Φ : ℝ × Vec n → Vec n} (hΦ : ContDiff ℝ 2 Φ) (s : ℝ) (ξ : Vec n)
    (i : Fin (n + 1)) :
    fderiv ℝ (fun p => cols (slc Φ p.1) p.2 i) (s, ξ) (1, 0) = fderiv ℝ (vel Φ s) ξ (Pi.single i 1) := by
  have hd : DifferentiableAt ℝ (fderiv ℝ Φ) (s, ξ) :=
    (hΦ.fderiv_right (m := 1) (by norm_num)).differentiable one_ne_zero _
  have e : ∀ v w : ℝ × Vec n, fderiv ℝ (fun q => fderiv ℝ Φ q v) (s, ξ) w = fderiv ℝ (fderiv ℝ Φ) (s, ξ) w v := by
    intro v w
    rw [fderiv_clm_apply hd (differentiableAt_const _)]
    simp
  have sym : IsSymmSndFDerivAt ℝ Φ (s, ξ) := hΦ.contDiffAt.isSymmSndFDerivAt (by simp)
  have l : (fun p => cols (slc Φ p.1) p.2 i) = fun q => fderiv ℝ Φ q (0, Pi.single i 1) := by
    funext p
    exact cols_slc (hΦ.differentiable two_ne_zero) p.1 p.2 i
  have dv : DifferentiableAt ℝ (fun q => fderiv ℝ Φ q (1, 0)) (s, ξ) :=
    hd.clm_apply (differentiableAt_const _)
  have r : fderiv ℝ (vel Φ s) ξ (Pi.single i 1)
      = fderiv ℝ (fun q => fderiv ℝ Φ q (1, 0)) (s, ξ) (0, Pi.single i 1) :=
    fderiv_slc (f := fun q => fderiv ℝ Φ q (1, 0)) s ξ dv _
  rw [l, r, e, e]
  exact sym _ _

/-- The derivative of the Jacobian determinant in the parameter (Jacobi's formula in column form). -/
theorem dt_jointJac {Φ : ℝ × Vec n → Vec n} (hΦ : ContDiff ℝ 2 Φ) (s : ℝ) (ξ : Vec n) :
    dt (fun p => jac (slc Φ p.1) p.2) (s, ξ)
      = ∑ i, detCols (Function.update (cols (slc Φ s) ξ) i (fderiv ℝ (vel Φ s) ξ (Pi.single i 1))) := by
  unfold dt jac
  rw [fderiv_detCols (fun p : ℝ × Vec n => cols (slc Φ p.1) p.2) (s, ξ)
    (fun j => (contDiff_pi.1 (contDiff_jointCols hΦ) j).differentiable one_ne_zero _)]
  exact Finset.sum_congr rfl fun i _ => by rw [fderiv_jointCols_param hΦ]

/-- The derivative of the transported integrand: the partial derivative of the field times the Jacobian, plus a
divergence on the box. -/
theorem dt_transported {Φ : ℝ × Vec n → Vec n} {F : ℝ × Vec n → ℝ} (hΦ : ContDiff ℝ 2 Φ) (hF : ContDiff ℝ 1 F)
    (s : ℝ) (ξ : Vec n) :
    dt (fun p => jac (slc Φ p.1) p.2 * F (p.1, Φ p)) (s, ξ)
      = jac (slc Φ s) ξ * dt F (s, Φ (s, ξ))
        + ∑ i, partialD i (fun y => F (s, slc Φ s y) * pullFlux (slc Φ s) (vel Φ s) i y) ξ := by
  have hΦ1 : Differentiable ℝ Φ := hΦ.differentiable two_ne_zero
  have dJ : DifferentiableAt ℝ (fun p => jac (slc Φ p.1) p.2) (s, ξ) :=
    (contDiff_jointJac hΦ).differentiable one_ne_zero _
  have hm : HasFDerivAt (fun p : ℝ × Vec n => (p.1, Φ p))
      ((ContinuousLinearMap.fst ℝ ℝ (Vec n)).prod (fderiv ℝ Φ (s, ξ))) (s, ξ) :=
    hasFDerivAt_fst.prodMk (hΦ1 _).hasFDerivAt
  have hc : HasFDerivAt (fun p : ℝ × Vec n => F (p.1, Φ p))
      ((fderiv ℝ F (s, Φ (s, ξ))).comp ((ContinuousLinearMap.fst ℝ ℝ (Vec n)).prod (fderiv ℝ Φ (s, ξ)))) (s, ξ) :=
    ((hF.differentiable one_ne_zero) (s, Φ (s, ξ))).hasFDerivAt.comp (s, ξ) hm
  have chain : fderiv ℝ (fun p : ℝ × Vec n => F (p.1, Φ p)) (s, ξ) (1, 0)
      = dt F (s, Φ (s, ξ)) + fderiv ℝ (slc F s) (Φ (s, ξ)) (vel Φ s ξ) := by
    rw [hc.fderiv, fderiv_slc s _ (hF.differentiable one_ne_zero _)]
    unfold dt vel dt
    rw [ContinuousLinearMap.comp_apply, ← map_add]
    congr 1
    simp
  have piola : ∑ i, partialD i (fun y => F (s, slc Φ s y) * pullFlux (slc Φ s) (vel Φ s) i y) ξ
      = jac (slc Φ s) ξ * fderiv ℝ (slc F s) (Φ (s, ξ)) (vel Φ s ξ)
        + F (s, Φ (s, ξ)) * ∑ i, detCols (Function.update (cols (slc Φ s) ξ) i (fderiv ℝ (vel Φ s) ξ (Pi.single i 1))) :=
    sum_partialD_mul_pullFlux (contDiff_slc hΦ s) (contDiff_vel hΦ s) (contDiff_slc hF s) ξ
  rw [piola]
  change fderiv ℝ (fun p => jac (slc Φ p.1) p.2 * F (p.1, Φ p)) (s, ξ) (1, 0) = _
  rw [fderiv_fun_mul dJ hc.differentiableAt, _root_.add_apply, _root_.smul_apply, _root_.smul_apply, chain]
  change jac (slc Φ s) ξ * _ + F (s, Φ (s, ξ)) * dt (fun p => jac (slc Φ p.1) p.2) (s, ξ) = _
  rw [dt_jointJac hΦ]
  ring

theorem contDiff_transported {Φ : ℝ × Vec n → Vec n} {F : ℝ × Vec n → ℝ} (hΦ : ContDiff ℝ 2 Φ)
    (hF : ContDiff ℝ 1 F) : ContDiff ℝ 1 (fun p => jac (slc Φ p.1) p.2 * F (p.1, Φ p)) :=
  (contDiff_jointJac hΦ).mul (hF.comp (contDiff_fst.prodMk (hΦ.of_le (by norm_num))))

theorem contDiff_surface {Φ : ℝ × Vec n → Vec n} {F : ℝ × Vec n → ℝ} (hΦ : ContDiff ℝ 2 Φ) (hF : ContDiff ℝ 1 F)
    (s : ℝ) (i : Fin (n + 1)) :
    ContDiff ℝ 1 (fun y => F (s, slc Φ s y) * pullFlux (slc Φ s) (vel Φ s) i y) := by
  have h1 : ContDiff ℝ 1 (slc Φ s) := (contDiff_slc hΦ s).of_le (by norm_num)
  exact ((contDiff_slc hF s).comp h1).mul (contDiff_pullFlux (contDiff_slc hΦ s) (contDiff_vel hΦ s) i)

theorem continuous_weighted {Φ : Vec n → Vec n} {g : Vec n → ℝ} (hΦ : ContDiff ℝ 2 Φ) (hg : Continuous g) :
    Continuous (fun ξ => jac Φ ξ * g (Φ ξ)) :=
  (contDiff_jac hΦ).continuous.mul (hg.comp hΦ.continuous)

/-- **Reynolds transport on a smooth image of a box.** The rate of change of the content is the content of the
partial derivative of the field plus the flux of the field times the velocity of the boundary. -/
theorem transport {Φ : ℝ × Vec n → Vec n} {F : ℝ × Vec n → ℝ} (hΦ : ContDiff ℝ 2 Φ) (hF : ContDiff ℝ 1 F)
    (a b : Vec n) (hab : a ≤ b) (s : ℝ) :
    HasDerivAt (content Φ F a b)
      ((∫ ξ in Icc a b, jac (slc Φ s) ξ * dt F (s, slc Φ s ξ))
        + boxFlux a b (fun i ξ => F (s, slc Φ s ξ) * pullFlux (slc Φ s) (vel Φ s) i ξ)) s := by
  have h := AimProofs.Open.hasDerivAt_regionIntegral _ (contDiff_transported hΦ hF) (Icc a b) isCompact_Icc s
  refine h.congr_deriv ?_
  have c1 : Continuous (fun ξ => jac (slc Φ s) ξ * dt F (s, slc Φ s ξ)) :=
    (contDiff_jac (contDiff_slc hΦ s)).continuous.mul
      ((AimProofs.Open.continuous_dt hF).comp (continuous_const.prodMk (contDiff_slc hΦ s).continuous))
  have c2 : Continuous (fun ξ => ∑ i, partialD i
      (fun y => F (s, slc Φ s y) * pullFlux (slc Φ s) (vel Φ s) i y) ξ) :=
    continuous_finsetSum _ fun i _ => ((contDiff_surface hΦ hF s i).continuous_fderiv one_ne_zero).clm_apply
      continuous_const
  rw [← box_gauss _ (contDiff_surface hΦ hF s) a b hab, ← integral_add c1.integrableOn_Icc c2.integrableOn_Icc]
  refine setIntegral_congr_fun measurableSet_Icc fun ξ _ => ?_
  exact dt_transported hΦ hF s ξ

theorem boxFlux_sub (a b : Vec n) (F G : Fin (n + 1) → Vec n → ℝ) (hF : ∀ i, Continuous (F i))
    (hG : ∀ i, Continuous (G i)) :
    boxFlux a b (fun i x => F i x - G i x) = boxFlux a b F - boxFlux a b G := by
  unfold boxFlux
  rw [← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  have c : ∀ (H : Vec n → ℝ), Continuous H → ∀ z : ℝ,
      IntegrableOn (fun y : Fin n → ℝ => H (i.insertNth z y)) (Icc (a ∘ i.succAbove) (b ∘ i.succAbove)) :=
    fun H hH z => (hH.comp (Continuous.finInsertNth i continuous_const continuous_id)).integrableOn_Icc
  rw [integral_sub (c _ (hF i) _) (c _ (hG i) _), integral_sub (c _ (hF i) _) (c _ (hG i) _)]
  ring

theorem boxFlux_add (a b : Vec n) (F G : Fin (n + 1) → Vec n → ℝ) (hF : ∀ i, Continuous (F i))
    (hG : ∀ i, Continuous (G i)) :
    boxFlux a b (fun i x => F i x + G i x) = boxFlux a b F + boxFlux a b G := by
  unfold boxFlux
  rw [← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => ?_
  have c : ∀ (H : Vec n → ℝ), Continuous H → ∀ z : ℝ,
      IntegrableOn (fun y : Fin n → ℝ => H (i.insertNth z y)) (Icc (a ∘ i.succAbove) (b ∘ i.succAbove)) :=
    fun H hH z => (hH.comp (Continuous.finInsertNth i continuous_const continuous_id)).integrableOn_Icc
  rw [integral_add (c _ (hF i) _) (c _ (hG i) _), integral_add (c _ (hF i) _) (c _ (hG i) _)]
  ring

theorem boxFlux_const_mul (a b : Vec n) (r : ℝ) (F : Fin (n + 1) → Vec n → ℝ) :
    boxFlux a b (fun i x => r * F i x) = r * boxFlux a b F := by
  unfold boxFlux
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [integral_const_mul, integral_const_mul, mul_sub]

/-- The current field as a vector at one time. -/
def curAt (j : Fin (n + 1) → ℝ × Vec n → ℝ) (t : ℝ) : Vec n → Vec n :=
  fun x k => j k (t, x)

theorem contDiff_curAt {j : Fin (n + 1) → ℝ × Vec n → ℝ} (hj : ∀ k, ContDiff ℝ 1 (j k)) (t : ℝ) :
    ContDiff ℝ 1 (curAt j t) :=
  contDiff_pi.2 fun k => contDiff_slc (hj k) t

theorem divg_curAt {j : Fin (n + 1) → ℝ × Vec n → ℝ} (hj : ∀ k, ContDiff ℝ 1 (j k)) (t : ℝ) (x : Vec n) :
    divg (curAt j t) x = ∑ k, dx k (j k) (t, x) := by
  unfold divg
  refine Finset.sum_congr rfl fun k _ => ?_
  have hd : ∀ i, DifferentiableAt ℝ (fun y => curAt j t y i) x :=
    fun i => (contDiff_slc (hj i) t).differentiable one_ne_zero x
  have : fderiv ℝ (curAt j t) x = ContinuousLinearMap.pi fun i => fderiv ℝ (fun y => curAt j t y i) x :=
    (hasFDerivAt_pi.2 fun i => (hd i).hasFDerivAt).fderiv
  rw [this, ContinuousLinearMap.pi_apply]
  exact fderiv_slc t x ((hj k).differentiable one_ne_zero _) _

/-- **Continuity for a moving, deforming region.** If `∂_t ρ + div j = 0` on the region at time `t`, its content
changes at the rate of the pulled-back flux of `ρ v - j`, `v` the velocity of the boundary. -/
theorem balance_moving_image {Φ : ℝ × Vec n → Vec n} {ρ : ℝ × Vec n → ℝ} {j : Fin (n + 1) → ℝ × Vec n → ℝ}
    (hΦ : ContDiff ℝ 2 Φ) (hρ : ContDiff ℝ 1 ρ) (hj : ∀ k, ContDiff ℝ 1 (j k)) (a b : Vec n) (hab : a ≤ b)
    (t : ℝ) (hcont : ∀ ξ ∈ Icc a b, dt ρ (t, Φ (t, ξ)) + ∑ k, dx k (j k) (t, Φ (t, ξ)) = 0) :
    HasDerivAt (content Φ ρ a b)
      (boxFlux a b (fun i ξ => ρ (t, slc Φ t ξ) * pullFlux (slc Φ t) (vel Φ t) i ξ
        - pullFlux (slc Φ t) (curAt j t ∘ slc Φ t) i ξ)) t := by
  have h := transport hΦ hρ a b hab t
  refine h.congr_deriv ?_
  have e : ∫ ξ in Icc a b, jac (slc Φ t) ξ * dt ρ (t, slc Φ t ξ)
      = -∫ ξ in Icc a b, jac (slc Φ t) ξ * divg (curAt j t) (slc Φ t ξ) := by
    rw [← integral_neg]
    refine setIntegral_congr_fun measurableSet_Icc fun ξ hξ => ?_
    have := hcont ξ hξ
    rw [divg_curAt hj]
    change jac (slc Φ t) ξ * dt ρ (t, Φ (t, ξ)) = -(jac (slc Φ t) ξ * ∑ k, dx k (j k) (t, Φ (t, ξ)))
    rw [eq_neg_of_add_eq_zero_left this, mul_neg]
  have cj : ∀ i, Continuous (pullFlux (slc Φ t) (curAt j t ∘ slc Φ t) i) := fun i =>
    (contDiff_pullFlux (contDiff_slc hΦ t)
      ((contDiff_curAt hj t).comp ((contDiff_slc hΦ t).of_le (by norm_num))) i).continuous
  rw [e, image_gauss_pulled (contDiff_slc hΦ t) (contDiff_curAt hj t) a b hab,
    boxFlux_sub a b _ _ (fun i => (contDiff_surface hΦ hρ t i).continuous) cj]
  ring

/-- Where each map near `s` is injective on the box with non-negative Jacobian determinant, the content is the
integral over the image set, so transport holds for the integral over the moving set itself. -/
theorem transport_image_set {Φ : ℝ × Vec n → Vec n} {F : ℝ × Vec n → ℝ} (hΦ : ContDiff ℝ 2 Φ)
    (hF : ContDiff ℝ 1 F) (a b : Vec n) (hab : a ≤ b) (s : ℝ)
    (hgood : ∀ᶠ r in nhds s, InjOn (slc Φ r) (Icc a b) ∧ ∀ ξ ∈ Icc a b, 0 ≤ jac (slc Φ r) ξ) :
    HasDerivAt (fun r => ∫ x in slc Φ r '' Icc a b, F (r, x))
      ((∫ x in slc Φ s '' Icc a b, dt F (s, x))
        + boxFlux a b (fun i ξ => F (s, slc Φ s ξ) * pullFlux (slc Φ s) (vel Φ s) i ξ)) s := by
  have e : ∀ r, InjOn (slc Φ r) (Icc a b) → (∀ ξ ∈ Icc a b, 0 ≤ jac (slc Φ r) ξ) → ∀ g : Vec n → ℝ,
      ∫ x in slc Φ r '' Icc a b, g x = ∫ ξ in Icc a b, jac (slc Φ r) ξ * g (slc Φ r ξ) :=
    fun r h1 h2 g => integral_image_box ((contDiff_slc hΦ r).differentiable two_ne_zero) a b h1 h2 g
  have hs := hgood.self_of_nhds
  rw [e s hs.1 hs.2]
  refine (transport hΦ hF a b hab s).congr_of_eventuallyEq ?_
  filter_upwards [hgood] with r hr
  exact e r hr.1 hr.2 _

end AimProofs.OpenAtom
