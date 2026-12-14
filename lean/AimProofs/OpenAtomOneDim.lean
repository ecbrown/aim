/- Copyright (C) 2026 Eric Brown -/
/-
Open systems in one dimension: intervals whose two end points move independently as continuously differentiable
functions of a parameter. Leibniz' rule, continuity, the regional Lagrangian of a solution, the first variation
with the net-flux term, an explicit solution showing that a vanishing net flux does not pick out the ends, and the
virial identity of an interval.

Atomic units, one particle of unit mass, a real multiplicative potential, `ψ = u + i v`. Intervals are oriented:
the end points need not be ordered. Smooth fields exclude point nuclei. An interval chosen in advance is not an
atom: no critical point of a density is constructed here.

Register entries (`POSTULATES.md`): B4, B5, C6, E1, F1, F3, F4.
-/
import Mathlib.MeasureTheory.Integral.IntervalIntegral.IntegrationByParts
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import AimProofs.OpenAtomSchwinger

open MeasureTheory Set intervalIntegral

namespace AimProofs.OpenAtom.Line

/-- Derivative in the first variable (time or variation parameter). -/
noncomputable def dT (f : ℝ × ℝ → ℝ) (p : ℝ × ℝ) : ℝ :=
  fderiv ℝ f p (1, 0)

/-- Derivative in the point of the line. -/
noncomputable def dX (f : ℝ × ℝ → ℝ) (p : ℝ × ℝ) : ℝ :=
  fderiv ℝ f p (0, 1)

theorem contDiff_dT {f : ℝ × ℝ → ℝ} {m k : WithTop ℕ∞} (hf : ContDiff ℝ k f) (h : m + 1 ≤ k) :
    ContDiff ℝ m (dT f) :=
  (hf.fderiv_right (m := m) h).clm_apply contDiff_const

theorem contDiff_dX {f : ℝ × ℝ → ℝ} {m k : WithTop ℕ∞} (hf : ContDiff ℝ k f) (h : m + 1 ≤ k) :
    ContDiff ℝ m (dX f) :=
  (hf.fderiv_right (m := m) h).clm_apply contDiff_const

theorem hasDerivAt_dX {f : ℝ × ℝ → ℝ} {t x : ℝ} (hf : DifferentiableAt ℝ f (t, x)) :
    HasDerivAt (fun y => f (t, y)) (dX f (t, x)) x :=
  hf.hasFDerivAt.comp_hasDerivAt x ((hasDerivAt_const x t).prodMk (hasDerivAt_id x))

theorem hasDerivAt_dT {f : ℝ × ℝ → ℝ} {t x : ℝ} (hf : DifferentiableAt ℝ f (t, x)) :
    HasDerivAt (fun s => f (s, x)) (dT f (t, x)) t :=
  hf.hasFDerivAt.comp_hasDerivAt t ((hasDerivAt_id t).prodMk (hasDerivAt_const t x))

/-- The derivative of `f` along a curve `(s, c s)`. -/
theorem hasDerivAt_along {f : ℝ × ℝ → ℝ} {c : ℝ → ℝ} {s c' : ℝ} (hf : DifferentiableAt ℝ f (s, c s))
    (hc : HasDerivAt c c' s) : HasDerivAt (fun r => f (r, c r)) (dT f (s, c s) + c' * dX f (s, c s)) s := by
  have q : HasDerivAt (fun r => (r, c r)) (1, c') s := (hasDerivAt_id s).prodMk hc
  have h := hf.hasFDerivAt.comp_hasDerivAt s q
  refine h.congr_deriv ?_
  have e : ((1, c') : ℝ × ℝ) = (1, 0) + c' • (0, 1) := by
    ext <;> simp
  rw [e, map_add, map_smul, smul_eq_mul]
  rfl

/-- **Leibniz' rule with both end points moving.** -/
theorem hasDerivAt_moving_interval {f : ℝ × ℝ → ℝ} (hf : ContDiff ℝ 1 f) {a b : ℝ → ℝ} (ha : ContDiff ℝ 1 a)
    (hb : ContDiff ℝ 1 b) (s : ℝ) :
    HasDerivAt (fun r => ∫ x in (a r)..(b r), f (r, x))
      ((∫ x in (a s)..(b s), dT f (s, x)) + f (s, b s) * deriv b s - f (s, a s) * deriv a s) s := by
  set H : ℝ × ℝ → ℝ := fun z => (b z.1 - a z.1) * f (z.1, a z.1 + (b z.1 - a z.1) * z.2) with hH
  have ca : ContDiff ℝ 1 (fun z : ℝ × ℝ => a z.1) := ha.comp contDiff_fst
  have cb : ContDiff ℝ 1 (fun z : ℝ × ℝ => b z.1) := hb.comp contDiff_fst
  have cH : ContDiff ℝ 1 H :=
    (cb.sub ca).mul (hf.comp (contDiff_fst.prodMk (ca.add ((cb.sub ca).mul contDiff_snd))))
  have sub : ∀ (g : ℝ → ℝ) (r : ℝ), ∫ ξ in (0 : ℝ)..1, (b r - a r) * g (a r + (b r - a r) * ξ)
      = ∫ x in (a r)..(b r), g x := by
    intro g r
    rw [intervalIntegral.integral_const_mul, ← smul_eq_mul, intervalIntegral.smul_integral_comp_add_mul]
    simp
  have toI : ∀ g : ℝ → ℝ, ∫ ξ in Icc (0 : ℝ) 1, g ξ = ∫ ξ in (0 : ℝ)..1, g ξ := by
    intro g
    rw [intervalIntegral.integral_of_le zero_le_one, integral_Icc_eq_integral_Ioc]
  have e : (fun r => ∫ x in (a r)..(b r), f (r, x)) = fun r => ∫ ξ in Icc (0 : ℝ) 1, H (r, ξ) := by
    funext r
    rw [toI]
    exact (sub (fun x => f (r, x)) r).symm
  rw [e]
  refine (hasDerivAt_integral_compact (μ := volume) H cH _ isCompact_Icc s).congr_deriv ?_
  set w : ℝ → ℝ := fun ξ => deriv a s + (deriv b s - deriv a s) * ξ with hw
  set pt : ℝ → ℝ := fun ξ => a s + (b s - a s) * ξ with hpt
  set Q : ℝ → ℝ := fun ξ => f (s, pt ξ) * w ξ with hQ
  set Q' : ℝ → ℝ := fun ξ => (b s - a s) * dX f (s, pt ξ) * w ξ + f (s, pt ξ) * (deriv b s - deriv a s) with hQ'
  have ha' : HasDerivAt a (deriv a s) s := (ha.differentiable one_ne_zero s).hasDerivAt
  have hb' : HasDerivAt b (deriv b s) s := (hb.differentiable one_ne_zero s).hasDerivAt
  have dH : ∀ ξ, fderiv ℝ H (s, ξ) (1, 0) = (b s - a s) * dT f (s, pt ξ) + Q' ξ := by
    intro ξ
    have q : HasDerivAt (fun r : ℝ => (r, ξ)) (1, 0) s := (hasDerivAt_id s).prodMk (hasDerivAt_const s ξ)
    have h1 : HasDerivAt (fun r => H (r, ξ)) (fderiv ℝ H (s, ξ) (1, 0)) s := by
      have h0 := (cH.differentiable one_ne_zero (s, ξ)).hasFDerivAt.comp_hasDerivAt s q
      exact h0
    have c : HasDerivAt (fun r => a r + (b r - a r) * ξ) (w ξ) s := ha'.add ((hb'.sub ha').mul_const ξ)
    have h2 : HasDerivAt (fun r => H (r, ξ))
        ((deriv b s - deriv a s) * f (s, pt ξ) + (b s - a s) * (dT f (s, pt ξ) + w ξ * dX f (s, pt ξ))) s :=
      (hb'.sub ha').mul (hasDerivAt_along (c := fun r => a r + (b r - a r) * ξ)
        (hf.differentiable one_ne_zero _) c)
    rw [h1.unique h2, hQ']
    ring
  have cpt : Continuous pt := continuous_const.add (continuous_const.mul continuous_id)
  have cw : Continuous w := continuous_const.add (continuous_const.mul continuous_id)
  have cf : Continuous (fun ξ => f (s, pt ξ)) := hf.continuous.comp (continuous_const.prodMk cpt)
  have cT : Continuous (fun ξ => (b s - a s) * dT f (s, pt ξ)) :=
    continuous_const.mul ((contDiff_dT hf (m := 0) (by norm_num)).continuous.comp (continuous_const.prodMk cpt))
  have cX : Continuous (fun ξ => dX f (s, pt ξ)) :=
    (contDiff_dX hf (m := 0) (by norm_num)).continuous.comp (continuous_const.prodMk cpt)
  have cQ' : Continuous Q' := ((continuous_const.mul cX).mul cw).add (cf.mul continuous_const)
  have dQ : ∀ ξ, HasDerivAt Q (Q' ξ) ξ := by
    intro ξ
    have p : HasDerivAt pt (b s - a s) ξ := by
      exact (((hasDerivAt_id ξ).const_mul (b s - a s)).const_add (a s)).congr_deriv (mul_one _)
    have q : HasDerivAt w (deriv b s - deriv a s) ξ := by
      exact (((hasDerivAt_id ξ).const_mul (deriv b s - deriv a s)).const_add (deriv a s)).congr_deriv (mul_one _)
    have fp : HasDerivAt (fun y => f (s, pt y)) (dX f (s, pt ξ) * (b s - a s)) ξ :=
      (hasDerivAt_dX (hf.differentiable one_ne_zero (s, pt ξ))).comp ξ p
    exact (fp.mul q).congr_deriv (by simp only [hQ']; ring)
  have ftc : ∫ ξ in (0 : ℝ)..1, Q' ξ = Q 1 - Q 0 :=
    intervalIntegral.integral_eq_sub_of_hasDerivAt (fun ξ _ => dQ ξ) (cQ'.intervalIntegrable _ _)
  have q1 : Q 1 = f (s, b s) * deriv b s := by simp [hQ, hpt, hw]
  have q0 : Q 0 = f (s, a s) * deriv a s := by simp [hQ, hpt, hw]
  rw [toI]
  simp only [dH]
  rw [intervalIntegral.integral_add (cT.intervalIntegrable _ _) (cQ'.intervalIntegrable _ _), ftc, q1, q0,
    sub (fun x => dT f (s, x)) s]
  ring

/-- **Continuity for a moving interval**: if `∂_t ρ + ∂_x j = 0` between the ends, the content changes at the rate
`[ρ ẋ - j]` taken between the two ends. -/
theorem balance_moving_interval {ρ j : ℝ × ℝ → ℝ} (hρ : ContDiff ℝ 1 ρ) (hj : ContDiff ℝ 1 j) {a b : ℝ → ℝ}
    (ha : ContDiff ℝ 1 a) (hb : ContDiff ℝ 1 b) (t : ℝ)
    (hcont : ∀ x ∈ uIcc (a t) (b t), dT ρ (t, x) + dX j (t, x) = 0) :
    HasDerivAt (fun r => ∫ x in (a r)..(b r), ρ (r, x))
      ((ρ (t, b t) * deriv b t - j (t, b t)) - (ρ (t, a t) * deriv a t - j (t, a t))) t := by
  refine (hasDerivAt_moving_interval hρ ha hb t).congr_deriv ?_
  have cX : Continuous (fun x => dX j (t, x)) :=
    (contDiff_dX hj (m := 0) (by norm_num)).continuous.comp (continuous_const.prodMk continuous_id)
  have ftc : ∫ x in (a t)..(b t), dX j (t, x) = j (t, b t) - j (t, a t) :=
    intervalIntegral.integral_eq_sub_of_hasDerivAt (fun x _ => hasDerivAt_dX (hj.differentiable one_ne_zero _))
      (cX.intervalIntegrable _ _)
  have e : ∫ x in (a t)..(b t), dT ρ (t, x) = -∫ x in (a t)..(b t), dX j (t, x) := by
    rw [← intervalIntegral.integral_neg]
    exact intervalIntegral.integral_congr fun x hx => eq_neg_of_add_eq_zero_left (hcont x hx)
  rw [e, ftc]
  ring

/-! ### The regional Lagrangian -/

/-- `ρ = u² + v²`. -/
def rho (u v : ℝ × ℝ → ℝ) : ℝ × ℝ → ℝ :=
  fun p => u p ^ 2 + v p ^ 2

/-- `v ∂_t u - u ∂_t v - (1/2)|∂_x ψ|² - W |ψ|²`. -/
noncomputable def lagDens (W u v : ℝ × ℝ → ℝ) : ℝ × ℝ → ℝ :=
  fun p => v p * dT u p - u p * dT v p - (1 / 2) * (dX u p ^ 2 + dX v p ^ 2) - W p * (u p ^ 2 + v p ^ 2)

/-- `i ∂_t ψ = -(1/2) ∂_x² ψ + W ψ` at a point. -/
def SchrAt (W u v : ℝ × ℝ → ℝ) (p : ℝ × ℝ) : Prop :=
  dT u p = -(1 / 2) * dX (dX v) p + W p * v p ∧ -dT v p = -(1 / 2) * dX (dX u) p + W p * u p

theorem dX_rho {u v : ℝ × ℝ → ℝ} {p : ℝ × ℝ} (hu : DifferentiableAt ℝ u p) (hv : DifferentiableAt ℝ v p) :
    dX (rho u v) p = 2 * (u p * dX u p + v p * dX v p) := by
  have e : rho u v = fun q => u q * u q + v q * v q := by
    funext q
    unfold rho
    ring
  unfold dX
  rw [e, fderiv_fun_add (hu.fun_mul hu) (hv.fun_mul hv), fderiv_fun_mul hu hu, fderiv_fun_mul hv hv]
  simp only [_root_.add_apply, _root_.smul_apply, smul_eq_mul]
  ring

theorem dX_dX_rho {u v : ℝ × ℝ → ℝ} (hu : ContDiff ℝ 2 u) (hv : ContDiff ℝ 2 v) (p : ℝ × ℝ) :
    dX (dX (rho u v)) p = 2 * (dX u p ^ 2 + dX v p ^ 2) + 2 * (u p * dX (dX u) p + v p * dX (dX v) p) := by
  have du := hu.differentiable two_ne_zero
  have dv := hv.differentiable two_ne_zero
  have xu : Differentiable ℝ (dX u) := (contDiff_dX hu (m := 1) (by norm_num)).differentiable one_ne_zero
  have xv : Differentiable ℝ (dX v) := (contDiff_dX hv (m := 1) (by norm_num)).differentiable one_ne_zero
  have e : dX (rho u v) = fun q => 2 * (u q * dX u q + v q * dX v q) := by
    funext q
    exact dX_rho (du q) (dv q)
  rw [e]
  obtain ⟨t, x⟩ := p
  have h : HasDerivAt (fun y => 2 * (u (t, y) * dX u (t, y) + v (t, y) * dX v (t, y)))
      (2 * ((dX u (t, x) * dX u (t, x) + u (t, x) * dX (dX u) (t, x))
        + (dX v (t, x) * dX v (t, x) + v (t, x) * dX (dX v) (t, x)))) x :=
    (((hasDerivAt_dX (du _)).mul (hasDerivAt_dX (xu _))).add
      ((hasDerivAt_dX (dv _)).mul (hasDerivAt_dX (xv _)))).const_mul 2
  have d : DifferentiableAt ℝ (fun q => 2 * (u q * dX u q + v q * dX v q)) (t, x) :=
    ((((du _).fun_mul (xu _)).fun_add ((dv _).fun_mul (xv _))).const_mul 2)
  rw [(hasDerivAt_dX d).unique h]
  ring

/-- On a solution the Lagrangian density is `-(1/4) ∂_x² ρ`. -/
theorem lagDens_on_solution {W u v : ℝ × ℝ → ℝ} (hu : ContDiff ℝ 2 u) (hv : ContDiff ℝ 2 v) {p : ℝ × ℝ}
    (h : SchrAt W u v p) : lagDens W u v p = -(1 / 4) * dX (dX (rho u v)) p := by
  have b : dT v p = -(-(1 / 2) * dX (dX u) p + W p * u p) := by linarith [h.2]
  rw [dX_dX_rho hu hv]
  unfold lagDens
  rw [h.1, b]
  ring

/-- **The Lagrangian of an interval** for a solution, at one time: `-(1/4)` times the difference of `∂_x ρ`
between the ends. -/
theorem regional_lagrangian {W u v : ℝ × ℝ → ℝ} (hu : ContDiff ℝ 2 u) (hv : ContDiff ℝ 2 v) (a b t : ℝ)
    (heq : ∀ x ∈ uIcc a b, SchrAt W u v (t, x)) :
    ∫ x in a..b, lagDens W u v (t, x) = -(1 / 4) * (dX (rho u v) (t, b) - dX (rho u v) (t, a)) := by
  have cr : ContDiff ℝ 2 (rho u v) := (hu.pow 2).add (hv.pow 2)
  have c1 : ContDiff ℝ 1 (dX (rho u v)) := contDiff_dX cr (by norm_num)
  have c : Continuous (fun x => dX (dX (rho u v)) (t, x)) :=
    (contDiff_dX c1 (m := 0) (by norm_num)).continuous.comp (continuous_const.prodMk continuous_id)
  have ftc : ∫ x in a..b, dX (dX (rho u v)) (t, x) = dX (rho u v) (t, b) - dX (rho u v) (t, a) :=
    intervalIntegral.integral_eq_sub_of_hasDerivAt (fun x _ => hasDerivAt_dX (c1.differentiable one_ne_zero _))
      (c.intervalIntegrable _ _)
  rw [← ftc, ← intervalIntegral.integral_const_mul]
  exact intervalIntegral.integral_congr fun x hx => lagDens_on_solution hu hv (heq x hx)

/-- The Lagrangian of an interval vanishes **exactly when** `∂_x ρ` is the same at the two ends. -/
theorem regional_lagrangian_zero_iff_net_flux {W u v : ℝ × ℝ → ℝ} (hu : ContDiff ℝ 2 u) (hv : ContDiff ℝ 2 v)
    (a b t : ℝ) (heq : ∀ x ∈ uIcc a b, SchrAt W u v (t, x)) :
    ∫ x in a..b, lagDens W u v (t, x) = 0 ↔ dX (rho u v) (t, a) = dX (rho u v) (t, b) := by
  rw [regional_lagrangian hu hv a b t heq]
  constructor <;> intro h <;> linarith

/-! ### An explicit solution: net flux does not pick out the ends -/

/-- The real part of `sin x · exp(-i t / 2)`. -/
noncomputable def waveU : ℝ × ℝ → ℝ :=
  fun p => Real.cos (p.1 / 2) * Real.sin p.2

/-- The imaginary part of `sin x · exp(-i t / 2)`. -/
noncomputable def waveV : ℝ × ℝ → ℝ :=
  fun p => -(Real.sin (p.1 / 2) * Real.sin p.2)

theorem contDiff_waveU : ContDiff ℝ 2 waveU :=
  (Real.contDiff_cos.comp (contDiff_fst.div_const 2)).mul (Real.contDiff_sin.comp contDiff_snd)

theorem contDiff_waveV : ContDiff ℝ 2 waveV :=
  ((Real.contDiff_sin.comp (contDiff_fst.div_const 2)).mul (Real.contDiff_sin.comp contDiff_snd)).neg

theorem wave_solves (p : ℝ × ℝ) : SchrAt (fun _ => 0) waveU waveV p := by
  have du := contDiff_waveU.differentiable two_ne_zero
  have dv := contDiff_waveV.differentiable two_ne_zero
  have xu : dX waveU = fun q => Real.cos (q.1 / 2) * Real.cos q.2 := by
    funext ⟨t, x⟩
    exact (hasDerivAt_dX (du (t, x))).unique ((Real.hasDerivAt_sin x).const_mul (Real.cos (t / 2)))
  have xv : dX waveV = fun q => -(Real.sin (q.1 / 2) * Real.cos q.2) := by
    funext ⟨t, x⟩
    exact (hasDerivAt_dX (dv (t, x))).unique ((Real.hasDerivAt_sin x).const_mul (Real.sin (t / 2))).neg
  have xxu : dX (dX waveU) p = -waveU p := by
    obtain ⟨t, x⟩ := p
    have d : DifferentiableAt ℝ (dX waveU) (t, x) :=
      (contDiff_dX contDiff_waveU (m := 1) (by norm_num)).differentiable one_ne_zero _
    have h : HasDerivAt (fun y => dX waveU (t, y)) (Real.cos (t / 2) * -Real.sin x) x := by
      simp only [xu]
      exact (Real.hasDerivAt_cos x).const_mul _
    rw [(hasDerivAt_dX d).unique h]
    unfold waveU
    ring
  have xxv : dX (dX waveV) p = -waveV p := by
    obtain ⟨t, x⟩ := p
    have d : DifferentiableAt ℝ (dX waveV) (t, x) :=
      (contDiff_dX contDiff_waveV (m := 1) (by norm_num)).differentiable one_ne_zero _
    have h : HasDerivAt (fun y => dX waveV (t, y)) (-(Real.sin (t / 2) * -Real.sin x)) x := by
      simp only [xv]
      exact ((Real.hasDerivAt_cos x).const_mul _).neg
    rw [(hasDerivAt_dX d).unique h]
    unfold waveV
    ring
  obtain ⟨t, x⟩ := p
  have half : HasDerivAt (fun s : ℝ => s / 2) (1 / 2) t := (hasDerivAt_id t).div_const 2
  have hu : HasDerivAt (fun s => waveU (s, x)) (-Real.sin (t / 2) * (1 / 2) * Real.sin x) t := by
    have c : HasDerivAt (fun s : ℝ => Real.cos (s / 2)) (-Real.sin (t / 2) * (1 / 2)) t := half.cos
    exact c.mul_const (Real.sin x)
  have hv : HasDerivAt (fun s => waveV (s, x)) (-(Real.cos (t / 2) * (1 / 2) * Real.sin x)) t := by
    have c : HasDerivAt (fun s : ℝ => Real.sin (s / 2)) (Real.cos (t / 2) * (1 / 2)) t := half.sin
    exact (c.mul_const (Real.sin x)).neg
  have tu : dT waveU (t, x) = -Real.sin (t / 2) * (1 / 2) * Real.sin x := (hasDerivAt_dT (du (t, x))).unique hu
  have tv : dT waveV (t, x) = -(Real.cos (t / 2) * (1 / 2) * Real.sin x) := (hasDerivAt_dT (dv (t, x))).unique hv
  constructor
  · rw [tu, xxv]
    unfold waveV
    ring
  · rw [tv, xxu]
    unfold waveU
    ring

theorem dX_rho_wave (t x : ℝ) : dX (rho waveU waveV) (t, x) = 2 * Real.sin x * Real.cos x := by
  have cr : ContDiff ℝ 2 (rho waveU waveV) := (contDiff_waveU.pow 2).add (contDiff_waveV.pow 2)
  have e : (fun y => rho waveU waveV (t, y)) = fun y => Real.sin y ^ 2 := by
    funext y
    unfold rho waveU waveV
    linear_combination (Real.sin y ^ 2) * Real.sin_sq_add_cos_sq (t / 2)
  have h : HasDerivAt (fun y => rho waveU waveV (t, y)) (2 * Real.sin x * Real.cos x) x := by
    rw [e]
    exact ((Real.hasDerivAt_sin x).pow 2).congr_deriv (by simp)
  exact (hasDerivAt_dX (cr.differentiable two_ne_zero _)).unique h

/-- **A vanishing net flux does not pick out the ends.** For the solution `sin x · exp(-i t/2)` of the free
equation, every interval of length π has a vanishing Lagrangian at every time, yet for the one starting at π/4 the
derivative of the density is 1 at both ends. -/
theorem net_flux_does_not_select :
    (∀ p, SchrAt (fun _ => 0) waveU waveV p) ∧
      (∀ c t : ℝ, ∫ x in c..(c + Real.pi), lagDens (fun _ => 0) waveU waveV (t, x) = 0) ∧
      ∀ t : ℝ, dX (rho waveU waveV) (t, Real.pi / 4) = 1 ∧
        dX (rho waveU waveV) (t, Real.pi / 4 + Real.pi) = 1 := by
  have at4 : 2 * Real.sin (Real.pi / 4) * Real.cos (Real.pi / 4) = 1 := by
    rw [← Real.sin_two_mul, show 2 * (Real.pi / 4) = Real.pi / 2 by ring, Real.sin_pi_div_two]
  have per : ∀ x : ℝ, 2 * Real.sin (x + Real.pi) * Real.cos (x + Real.pi) = 2 * Real.sin x * Real.cos x := by
    intro x
    rw [Real.sin_add_pi, Real.cos_add_pi]
    ring
  refine ⟨wave_solves, fun c t => ?_, fun t => ?_⟩
  · rw [regional_lagrangian_zero_iff_net_flux contDiff_waveU contDiff_waveV c (c + Real.pi) t
      fun x _ => wave_solves _, dX_rho_wave, dX_rho_wave, per]
  · rw [dX_rho_wave, dX_rho_wave, per]
    exact ⟨at4, at4⟩

/-! ### Stationary variation with moving ends -/

/-- `ρ = u² + v²` for a stationary state. -/
def rhoS (u v : ℝ → ℝ) : ℝ → ℝ :=
  fun x => u x ^ 2 + v x ^ 2

/-- `(1/2)|ψ'|² + W |ψ|²`, `W` the potential energy minus the energy. -/
noncomputable def gDens (W u v : ℝ → ℝ) : ℝ → ℝ :=
  fun x => (1 / 2) * (deriv u x ^ 2 + deriv v x ^ 2) + W x * (u x ^ 2 + v x ^ 2)

/-- `-(1/2) ψ'' + W ψ = 0` at a point. -/
def StatAt (W u v : ℝ → ℝ) (x : ℝ) : Prop :=
  -(1 / 2) * deriv (deriv u) x + W x * u x = 0 ∧ -(1 / 2) * deriv (deriv v) x + W x * v x = 0

/-- `(1/2)(α u' - u α' + β v' - v β')`. -/
noncomputable def halfCur (u v α β : ℝ → ℝ) : ℝ → ℝ :=
  fun x => (1 / 2) * (α x * deriv u x - u x * deriv α x + β x * deriv v x - v x * deriv β x)

theorem contDiff_deriv' {f : ℝ → ℝ} {m k : WithTop ℕ∞} (hf : ContDiff ℝ k f) (h : m + 1 ≤ k) :
    ContDiff ℝ m (deriv f) :=
  (hf.of_le h).deriv'

theorem hasDerivAt_of_contDiff {f : ℝ → ℝ} {k : WithTop ℕ∞} (hf : ContDiff ℝ k f) (h : k ≠ 0) (x : ℝ) :
    HasDerivAt f (deriv f x) x :=
  (hf.differentiable h x).hasDerivAt

theorem deriv_add_mul {f g : ℝ → ℝ} (hf : Differentiable ℝ f) (hg : Differentiable ℝ g) (s : ℝ) :
    deriv (fun y => f y + s * g y) = fun x => deriv f x + s * deriv g x := by
  funext x
  exact ((hf x).hasDerivAt.add ((hg x).hasDerivAt.const_mul s)).deriv

theorem deriv_rhoS {u v : ℝ → ℝ} (hu : Differentiable ℝ u) (hv : Differentiable ℝ v) :
    deriv (rhoS u v) = fun x => 2 * (u x * deriv u x + v x * deriv v x) := by
  funext x
  have h := (((hu x).hasDerivAt.pow 2).add ((hv x).hasDerivAt.pow 2))
  exact (h.congr_deriv (by simp; ring)).deriv

theorem hasDerivAt_deriv_rhoS {u v : ℝ → ℝ} (hu : ContDiff ℝ 2 u) (hv : ContDiff ℝ 2 v) (x : ℝ) :
    HasDerivAt (deriv (rhoS u v))
      (2 * (deriv u x ^ 2 + deriv v x ^ 2) + 2 * (u x * deriv (deriv u) x + v x * deriv (deriv v) x)) x := by
  rw [deriv_rhoS (hu.differentiable two_ne_zero) (hv.differentiable two_ne_zero)]
  have a := hasDerivAt_of_contDiff hu two_ne_zero x
  have b := hasDerivAt_of_contDiff hv two_ne_zero x
  have a' := hasDerivAt_of_contDiff (contDiff_deriv' hu (m := 1) (by norm_num)) one_ne_zero x
  have b' := hasDerivAt_of_contDiff (contDiff_deriv' hv (m := 1) (by norm_num)) one_ne_zero x
  exact (((a.mul a').add (b.mul b')).const_mul 2).congr_deriv (by ring)

/-- The functional of the trial function `ψ + s η` over the interval `[a s, b s]`. -/
noncomputable def Gval (W u v α β a b : ℝ → ℝ) (s : ℝ) : ℝ :=
  ∫ x in (a s)..(b s), gDens W (fun y => u y + s * α y) (fun y => v y + s * β y) x

/-- The net flux of the trial density out of that interval. -/
noncomputable def Nval (u v α β a b : ℝ → ℝ) (s : ℝ) : ℝ :=
  deriv (rhoS (fun y => u y + s * α y) (fun y => v y + s * β y)) (b s)
    - deriv (rhoS (fun y => u y + s * α y) (fun y => v y + s * β y)) (a s)

/-- **The variation of an interval with moving ends**: on a stationary solution the first variation of `G` is the
difference of the generator current between the ends plus a quarter of the first variation of the net flux. -/
theorem variation_eq_current_add_net_flux {W u v α β a b : ℝ → ℝ} (hW : ContDiff ℝ 1 W) (hu : ContDiff ℝ 3 u)
    (hv : ContDiff ℝ 3 v) (hα : ContDiff ℝ 3 α) (hβ : ContDiff ℝ 3 β) (ha : ContDiff ℝ 1 a)
    (hb : ContDiff ℝ 1 b) (heq : ∀ x ∈ uIcc (a 0) (b 0), StatAt W u v x) :
    ∃ N' : ℝ, HasDerivAt (Nval u v α β a b) N' 0 ∧
      HasDerivAt (Gval W u v α β a b)
        (halfCur u v α β (b 0) - halfCur u v α β (a 0) + (1 / 4) * N') 0 := by
  have two : ∀ f : ℝ → ℝ, ContDiff ℝ 3 f → ContDiff ℝ 2 f := fun f hf => hf.of_le (by norm_num)
  have one : ∀ f : ℝ → ℝ, ContDiff ℝ 3 f → ContDiff ℝ 1 f := fun f hf => hf.of_le (by norm_num)
  have d : ∀ f : ℝ → ℝ, ContDiff ℝ 3 f → Differentiable ℝ f := fun f hf => (one f hf).differentiable one_ne_zero
  have d1 : ∀ f : ℝ → ℝ, ContDiff ℝ 3 f → ContDiff ℝ 1 (deriv f) := fun f hf => contDiff_deriv' (two f hf) (by norm_num)
  set g1 : ℝ → ℝ := fun x => deriv u x * deriv α x + deriv v x * deriv β x + 2 * W x * (u x * α x + v x * β x)
    with hg1
  have c0 : ContDiff ℝ 1 (gDens W u v) :=
    (contDiff_const.mul (((d1 u hu).pow 2).add ((d1 v hv).pow 2))).add
      (hW.mul (((one u hu).pow 2).add ((one v hv).pow 2)))
  have c1 : ContDiff ℝ 1 g1 := (((d1 u hu).mul (d1 α hα)).add ((d1 v hv).mul (d1 β hβ))).add
    ((contDiff_const.mul hW).mul (((one u hu).mul (one α hα)).add ((one v hv).mul (one β hβ))))
  have c2 : ContDiff ℝ 1 (gDens W α β) :=
    (contDiff_const.mul (((d1 α hα).pow 2).add ((d1 β hβ).pow 2))).add
      (hW.mul (((one α hα).pow 2).add ((one β hβ).pow 2)))
  set F : ℝ × ℝ → ℝ := fun z => gDens W u v z.2 + z.1 * g1 z.2 + z.1 ^ 2 * gDens W α β z.2 with hF
  have cF : ContDiff ℝ 1 F := ((c0.comp contDiff_snd).add (contDiff_fst.mul (c1.comp contDiff_snd))).add
    ((contDiff_fst.pow 2).mul (c2.comp contDiff_snd))
  have eG : Gval W u v α β a b = fun s => ∫ x in (a s)..(b s), F (s, x) := by
    funext s
    unfold Gval
    refine intervalIntegral.integral_congr fun x _ => ?_
    unfold gDens
    rw [deriv_add_mul (d u hu) (d α hα), deriv_add_mul (d v hv) (d β hβ)]
    simp only [hF, hg1, gDens]
    ring
  have dF : ∀ x, dT F (0, x) = g1 x := by
    intro x
    exact (hasDerivAt_dT (cF.differentiable one_ne_zero (0, x))).unique
      (hasDerivAt_quadratic (gDens W u v x) (g1 x) (gDens W α β x))
  set P : ℝ → ℝ := fun x => α x * deriv u x + β x * deriv v x with hP
  have dP : ∀ x, HasDerivAt P (deriv α x * deriv u x + α x * deriv (deriv u) x
      + (deriv β x * deriv v x + β x * deriv (deriv v) x)) x := by
    intro x
    exact ((hasDerivAt_of_contDiff (one α hα) one_ne_zero x).mul (hasDerivAt_of_contDiff (d1 u hu) one_ne_zero x)).add
      ((hasDerivAt_of_contDiff (one β hβ) one_ne_zero x).mul (hasDerivAt_of_contDiff (d1 v hv) one_ne_zero x))
  have vol : ∫ x in (a 0)..(b 0), g1 x = P (b 0) - P (a 0) := by
    refine intervalIntegral.integral_eq_sub_of_hasDerivAt (fun x hx => (dP x).congr_deriv ?_)
      (c1.continuous.intervalIntegrable _ _)
    have h := heq x hx
    have e1 : deriv (deriv u) x = 2 * (W x * u x) := by linarith [h.1]
    have e2 : deriv (deriv v) x = 2 * (W x * v x) := by linarith [h.2]
    simp only [hg1, e1, e2]
    ring
  have ends : ∀ x ∈ uIcc (a 0) (b 0), F (0, x) = (1 / 4) * deriv (deriv (rhoS u v)) x := by
    intro x hx
    have h := heq x hx
    have e1 : deriv (deriv u) x = 2 * (W x * u x) := by linarith [h.1]
    have e2 : deriv (deriv v) x = 2 * (W x * v x) := by linarith [h.2]
    rw [(hasDerivAt_deriv_rhoS (two u hu) (two v hv) x).deriv, e1, e2]
    simp only [hF, gDens]
    ring
  have hG : HasDerivAt (Gval W u v α β a b) (P (b 0) - P (a 0)
      + (1 / 4) * deriv (deriv (rhoS u v)) (b 0) * deriv b 0
      - (1 / 4) * deriv (deriv (rhoS u v)) (a 0) * deriv a 0) 0 := by
    rw [eG]
    refine (hasDerivAt_moving_interval cF ha hb 0).congr_deriv ?_
    simp only [dF]
    rw [vol, ends _ right_mem_uIcc, ends _ left_mem_uIcc]
  -- the net flux
  set δ : ℝ → ℝ := fun x => 2 * (u x * α x + v x * β x) with hδ
  have cδ : ContDiff ℝ 3 δ := contDiff_const.mul ((hu.mul hα).add (hv.mul hβ))
  have cr : ContDiff ℝ 3 (rhoS u v) := (hu.pow 2).add (hv.pow 2)
  have cq : ContDiff ℝ 3 (rhoS α β) := (hα.pow 2).add (hβ.pow 2)
  have er : ∀ s x, deriv (rhoS (fun y => u y + s * α y) (fun y => v y + s * β y)) x
      = deriv (rhoS u v) x + s * deriv δ x + s ^ 2 * deriv (rhoS α β) x := by
    intro s x
    have e : rhoS (fun y => u y + s * α y) (fun y => v y + s * β y)
        = fun y => (rhoS u v y + s * δ y) + s ^ 2 * rhoS α β y := by
      funext y
      simp only [rhoS, hδ]
      ring
    rw [e, deriv_add_mul ((d _ cr).fun_add ((d _ cδ).const_mul s)) (d _ cq), deriv_add_mul (d _ cr) (d _ cδ)]
  have end' : ∀ c : ℝ → ℝ, ContDiff ℝ 1 c → HasDerivAt
      (fun s => deriv (rhoS (fun y => u y + s * α y) (fun y => v y + s * β y)) (c s))
      (deriv (deriv (rhoS u v)) (c 0) * deriv c 0 + deriv δ (c 0)) 0 := by
    intro c hc
    have c' := hasDerivAt_of_contDiff hc one_ne_zero 0
    have comp : ∀ f : ℝ → ℝ, ContDiff ℝ 3 f → HasDerivAt (fun s => deriv f (c s)) (deriv (deriv f) (c 0) * deriv c 0) 0 :=
      fun f hf => (hasDerivAt_of_contDiff (d1 f hf) one_ne_zero (c 0)).comp 0 c'
    have h := ((comp _ cr).add ((hasDerivAt_id (0 : ℝ)).mul (comp _ cδ))).add
      ((hasDerivAt_pow 2 (0 : ℝ)).mul (comp _ cq))
    simp only [er]
    exact h.congr_deriv (by simp)
  have hN : HasDerivAt (Nval u v α β a b)
      ((deriv (deriv (rhoS u v)) (b 0) * deriv b 0 + deriv δ (b 0))
        - (deriv (deriv (rhoS u v)) (a 0) * deriv a 0 + deriv δ (a 0))) 0 :=
    (end' b hb).sub (end' a ha)
  refine ⟨_, hN, hG.congr_deriv ?_⟩
  have key : ∀ x, P x = halfCur u v α β x + (1 / 4) * deriv δ x := by
    intro x
    have a1 := hasDerivAt_of_contDiff (one u hu) one_ne_zero x
    have a2 := hasDerivAt_of_contDiff (one v hv) one_ne_zero x
    have a3 := hasDerivAt_of_contDiff (one α hα) one_ne_zero x
    have a4 := hasDerivAt_of_contDiff (one β hβ) one_ne_zero x
    have h : HasDerivAt δ (2 * (deriv u x * α x + u x * deriv α x + (deriv v x * β x + v x * deriv β x))) x :=
      ((a1.mul a3).add (a2.mul a4)).const_mul 2
    rw [h.deriv]
    simp only [hP, halfCur]
    ring
  rw [key, key]
  ring

/-! ### The virial identity of an interval -/

/-- The stress of a stationary state on the line: `(1/4) ρ'' - |ψ'|²`. -/
noncomputable def stress (u v : ℝ → ℝ) : ℝ → ℝ :=
  fun x => (1 / 4) * deriv (deriv (rhoS u v)) x - (deriv u x ^ 2 + deriv v x ^ 2)

/-- **The virial identity of an interval** for a stationary solution of `-(1/2)ψ'' + V ψ = E ψ`. -/
theorem virial_interval {V u v : ℝ → ℝ} (E : ℝ) (hV : ContDiff ℝ 1 V) (hu : ContDiff ℝ 3 u) (hv : ContDiff ℝ 3 v)
    (a b : ℝ) (heq : ∀ x, StatAt (fun y => V y - E) u v x) :
    ∫ x in a..b, (deriv u x ^ 2 + deriv v x ^ 2 - x * deriv V x * rhoS u v x)
      = (1 / 4) * (deriv (rhoS u v) b - deriv (rhoS u v) a) - (b * stress u v b - a * stress u v a) := by
  have two : ∀ f : ℝ → ℝ, ContDiff ℝ 3 f → ContDiff ℝ 2 f := fun f hf => hf.of_le (by norm_num)
  have one : ∀ f : ℝ → ℝ, ContDiff ℝ 3 f → ContDiff ℝ 1 f := fun f hf => hf.of_le (by norm_num)
  have d1 : ∀ f : ℝ → ℝ, ContDiff ℝ 3 f → ContDiff ℝ 1 (deriv f) := fun f hf => contDiff_deriv' (two f hf) (by norm_num)
  have d2 : ∀ f : ℝ → ℝ, ContDiff ℝ 3 f → ContDiff ℝ 2 (deriv f) := fun f hf => contDiff_deriv' hf (by norm_num)
  have e2 : ∀ f : ℝ → ℝ, (∀ x, -(1 / 2) * deriv (deriv f) x + (V x - E) * f x = 0) →
      deriv (deriv f) = fun x => 2 * ((V x - E) * f x) := by
    intro f h
    funext x
    linarith [h x]
  have uu := e2 u fun x => (heq x).1
  have vv := e2 v fun x => (heq x).2
  have s : stress u v = fun x => (V x - E) * (u x ^ 2 + v x ^ 2) - (1 / 2) * (deriv u x ^ 2 + deriv v x ^ 2) := by
    funext x
    unfold stress
    rw [(hasDerivAt_deriv_rhoS (two u hu) (two v hv) x).deriv, uu, vv]
    ring
  have ds : ∀ x, HasDerivAt (stress u v) (deriv V x * rhoS u v x) x := by
    intro x
    rw [s]
    have a1 := hasDerivAt_of_contDiff (one u hu) one_ne_zero x
    have a2 := hasDerivAt_of_contDiff (one v hv) one_ne_zero x
    have b1 := hasDerivAt_of_contDiff (d1 u hu) one_ne_zero x
    have b2 := hasDerivAt_of_contDiff (d1 v hv) one_ne_zero x
    have w := (hasDerivAt_of_contDiff hV one_ne_zero x).sub_const E
    refine ((w.mul ((a1.pow 2).add (a2.pow 2))).sub (((b1.pow 2).add (b2.pow 2)).const_mul (1 / 2))).congr_deriv ?_
    simp only [uu, vv, rhoS, Pi.add_apply, Pi.pow_apply]
    push_cast
    ring
  have cr : ContDiff ℝ 3 (rhoS u v) := (hu.pow 2).add (hv.pow 2)
  have cst : Continuous (stress u v) := continuous_iff_continuousAt.2 fun x => (ds x).continuousAt
  have dall : ∀ x, HasDerivAt (fun y => (1 / 4) * deriv (rhoS u v) y - y * stress u v y)
      (deriv u x ^ 2 + deriv v x ^ 2 - x * deriv V x * rhoS u v x) x := by
    intro x
    have r := hasDerivAt_of_contDiff (d1 _ cr) one_ne_zero x
    refine ((r.const_mul (1 / 4)).sub ((hasDerivAt_id x).mul (ds x))).congr_deriv ?_
    simp only [stress, id_eq]
    ring
  have c : Continuous (fun x => deriv u x ^ 2 + deriv v x ^ 2 - x * deriv V x * rhoS u v x) :=
    (((d1 u hu).continuous.pow 2).add ((d1 v hv).continuous.pow 2)).sub
      ((continuous_id.mul (contDiff_deriv' hV (m := 0) (by norm_num)).continuous).mul cr.continuous)
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun x _ => dall x) (c.intervalIntegrable _ _)]
  ring

/-- With zero derivative of the density at both ends, the virial identity keeps only the surface virial
`-[x σ]`. -/
theorem virial_interval_zero_flux {V u v : ℝ → ℝ} (E : ℝ) (hV : ContDiff ℝ 1 V) (hu : ContDiff ℝ 3 u)
    (hv : ContDiff ℝ 3 v) (a b : ℝ) (heq : ∀ x, StatAt (fun y => V y - E) u v x)
    (ha : deriv (rhoS u v) a = 0) (hb : deriv (rhoS u v) b = 0) :
    ∫ x in a..b, (deriv u x ^ 2 + deriv v x ^ 2 - x * deriv V x * rhoS u v x)
      = -(b * stress u v b - a * stress u v a) := by
  rw [virial_interval E hV hu hv a b heq, ha, hb]
  ring

end AimProofs.OpenAtom.Line
