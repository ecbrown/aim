/- Copyright (C) 2026 Eric Brown -/
/-
A Gaussian nuclear charge distribution: its potential energy is smooth and satisfies the Poisson equation; it is
dominated by the point-nucleus potential and tends to it; integrals against it tend to the point-nucleus integrals
under domination.

The potential energy of an electron is written as `-Z (2/√π) ∫₀^a exp(-t² r²) dt` (this is `-Z erf(a r)/r`; the
error function itself is not used). `a² ` is the Gaussian exponent of the charge.

Convergence of wave functions or densities with `a` is never proved here: where they vary, their convergence is a
hypothesis.

Register entries: C4, C5, F1.
-/
import AimProofs.CuspsExamples
import Mathlib.Analysis.SpecialFunctions.Gaussian.GaussianIntegral
import Mathlib.Analysis.Calculus.ParametricIntervalIntegral
import Mathlib.MeasureTheory.Integral.IntegralEqImproper

open MeasureTheory Filter Set Real
open scoped Topology
open AimProofs.Core

namespace AimProofs.Cusps

/-- `∫₀^a (-t²)^k exp(-t² s) dt`. -/
noncomputable def gaussMoment (a : ℝ) (k : ℕ) (s : ℝ) : ℝ := ∫ t in (0 : ℝ)..a, (-t ^ 2) ^ k * Real.exp (-t ^ 2 * s)

theorem hasDerivAt_gaussMoment (a : ℝ) (k : ℕ) (s : ℝ) :
    HasDerivAt (gaussMoment a k) (gaussMoment a (k + 1) s) s := by
  have c : ∀ (j : ℕ) (u : ℝ), Continuous fun t : ℝ => (-t ^ 2) ^ j * Real.exp (-t ^ 2 * u) := fun j u => by fun_prop
  have bc : Continuous fun t : ℝ => (t ^ 2) ^ (k + 1) * Real.exp (t ^ 2 * (|s| + 1)) := by fun_prop
  refine (intervalIntegral.hasDerivAt_integral_of_dominated_loc_of_deriv_le
    (F := fun u t => (-t ^ 2) ^ k * Real.exp (-t ^ 2 * u))
    (F' := fun u t => (-t ^ 2) ^ (k + 1) * Real.exp (-t ^ 2 * u))
    (bound := fun t => (t ^ 2) ^ (k + 1) * Real.exp (t ^ 2 * (|s| + 1)))
    (Metric.ball_mem_nhds s one_pos) (Eventually.of_forall fun u => (c k u).aestronglyMeasurable)
    ((c k s).intervalIntegrable _ _) (c (k + 1) s).aestronglyMeasurable (Eventually.of_forall fun t _ u hu => ?_)
    (bc.intervalIntegrable _ _) (Eventually.of_forall fun t _ u _ => ?_)).2
  · rw [norm_mul, norm_pow, norm_neg, Real.norm_of_nonneg (sq_nonneg t), Real.norm_of_nonneg (Real.exp_pos _).le]
    refine mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 ?_) (by positivity)
    rw [Metric.mem_ball, Real.dist_eq] at hu
    have : -u ≤ |s| + 1 := by
      have := (abs_lt.1 hu).1
      have := neg_le_abs s
      linarith
    rw [neg_mul, ← mul_neg]
    exact mul_le_mul_of_nonneg_left this (sq_nonneg t)
  · have := (((hasDerivAt_id u).const_mul (-t ^ 2)).exp).const_mul ((-t ^ 2) ^ k)
    exact this.congr_deriv (by simp only [id_eq]; ring)

theorem contDiff_gaussMoment (a : ℝ) (m : ℕ) : ∀ k, ContDiff ℝ m (gaussMoment a k) := by
  induction m with
  | zero =>
    intro k
    exact contDiff_zero.2 (continuous_iff_continuousAt.2 fun s => (hasDerivAt_gaussMoment a k s).continuousAt)
  | succ m ih =>
    intro k
    push_cast
    refine contDiff_succ_iff_deriv.2 ⟨fun s => (hasDerivAt_gaussMoment a k s).differentiableAt, by simp, ?_⟩
    rw [show deriv (gaussMoment a k) = gaussMoment a (k + 1) from
      funext fun s => (hasDerivAt_gaussMoment a k s).deriv]
    exact ih (k + 1)

/-- Potential energy of one electron in the field of a Gaussian nuclear charge of exponent `a²`. -/
noncomputable def nucleusPot (p : Pt 2) (Z a : ℝ) (x : Pt 2) : ℝ :=
  -Z * (2 / Real.sqrt π) * gaussMoment a 0 (sqDist p x)

/-- **The finite-nucleus potential is infinitely differentiable on all of space.** -/
theorem contDiff_nucleusPot (p : Pt 2) (Z a : ℝ) (m : ℕ) : ContDiff ℝ m (nucleusPot p Z a) :=
  contDiff_const.mul ((contDiff_gaussMoment a m 0).comp (contDiff_sqDist p))

theorem pd_gaussMoment_sqDist (p : Pt 2) (a : ℝ) (k : ℕ) (x : Pt 2) (i : Fin 3) :
    pd i (fun y => gaussMoment a k (sqDist p y)) x = gaussMoment a (k + 1) (sqDist p x) * (2 * (x i - p i)) := by
  have d : DifferentiableAt ℝ (sqDist p) x := (contDiff_sqDist p (m := 1)).differentiable one_ne_zero x
  have h := ((hasDerivAt_gaussMoment a k (sqDist p x)).comp_hasFDerivAt x d.hasFDerivAt).fderiv
  unfold pd
  rw [show (fun y => gaussMoment a k (sqDist p y)) = gaussMoment a k ∘ sqDist p from rfl, h]
  change gaussMoment a (k + 1) (sqDist p x) * pd i (sqDist p) x = _
  rw [pd_sqDist]

theorem differentiable_gaussMoment_sqDist (p : Pt 2) (a : ℝ) (k : ℕ) :
    Differentiable ℝ (fun y => gaussMoment a k (sqDist p y)) :=
  ((contDiff_gaussMoment a 1 k).comp (contDiff_sqDist p)).differentiable (by simp)

theorem pd_nucleusPot (p : Pt 2) (Z a : ℝ) (x : Pt 2) (i : Fin 3) :
    pd i (nucleusPot p Z a) x
      = -Z * (2 / Real.sqrt π) * (gaussMoment a 1 (sqDist p x) * (2 * (x i - p i))) := by
  unfold nucleusPot
  rw [pd_const_mul (differentiable_gaussMoment_sqDist p a 0 x), pd_gaussMoment_sqDist]

/-- **Poisson equation**: `∇²V = 4π Z (a²/π)^(3/2) exp(-a² r²)` everywhere, written with `(a²/π)^(3/2) = a³/π^(3/2)`.
The charge is Gaussian of total charge `Z`. -/
theorem lap_nucleusPot (p : Pt 2) (Z a : ℝ) (x : Pt 2) :
    lap (nucleusPot p Z a) x = 4 * π * Z * (a ^ 3 / (π * Real.sqrt π)) * Real.exp (-a ^ 2 * sqDist p x) := by
  set C := -Z * (2 / Real.sqrt π) with hC
  set s := sqDist p x with hs
  have second : ∀ i : Fin 3, pd i (pd i (nucleusPot p Z a)) x
      = C * (gaussMoment a 2 s * (4 * (x i - p i) ^ 2) + 2 * gaussMoment a 1 s) := by
    intro i
    have e : pd i (nucleusPot p Z a) = fun y => C * (gaussMoment a 1 (sqDist p y) * (2 * (y i - p i))) :=
      funext fun y => pd_nucleusPot p Z a y i
    have d1 := differentiable_gaussMoment_sqDist p a 1 x
    have d2 : DifferentiableAt ℝ (fun y : Pt 2 => y i - p i) x :=
      ((contDiff_coord i (m := 1)).differentiable one_ne_zero x).sub_const _
    have pc : pd i (fun y : Pt 2 => y i - p i) x = 1 := by
      unfold pd
      rw [fderiv_sub_const,
        show (fun y : Pt 2 => y i) = ⇑(ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) i) from rfl,
        ContinuousLinearMap.fderiv]
      simp
    have d3 : DifferentiableAt ℝ (fun y : Pt 2 => 2 * (y i - p i)) x := d2.const_mul 2
    have d4 : DifferentiableAt ℝ (fun y => gaussMoment a 1 (sqDist p y) * (2 * (y i - p i))) x := d1.mul d3
    rw [e, pd_const_mul d4, pd_mul d1 d3, pd_const_mul d2, pc, pd_gaussMoment_sqDist, ← hs]
    ring
  have s3 : (x 0 - p 0) ^ 2 + (x 1 - p 1) ^ 2 + (x 2 - p 2) ^ 2 = s := by
    rw [hs, sqDist, Fin.sum_univ_three]
  have total : lap (nucleusPot p Z a) x = C * (4 * s * gaussMoment a 2 s + 6 * gaussMoment a 1 s) := by
    change ∑ i : Fin 3, pd i (pd i (nucleusPot p Z a)) x = _
    simp only [second]
    rw [Fin.sum_univ_three, ← s3]
    ring
  have ftc : 4 * s * gaussMoment a 2 s + 6 * gaussMoment a 1 s = -2 * a ^ 3 * Real.exp (-a ^ 2 * s) := by
    have c : ∀ k : ℕ, IntervalIntegrable (fun t : ℝ => (-t ^ 2) ^ k * Real.exp (-t ^ 2 * s)) volume 0 a := fun k =>
      (by fun_prop : Continuous fun t : ℝ => (-t ^ 2) ^ k * Real.exp (-t ^ 2 * s)).intervalIntegrable _ _
    unfold gaussMoment
    rw [← intervalIntegral.integral_const_mul, ← intervalIntegral.integral_const_mul,
      ← intervalIntegral.integral_add ((c 2).const_mul _) ((c 1).const_mul _)]
    have D : ∀ t : ℝ, HasDerivAt (fun t : ℝ => -2 * t ^ 3 * Real.exp (-t ^ 2 * s))
        (4 * s * ((-t ^ 2) ^ 2 * Real.exp (-t ^ 2 * s)) + 6 * ((-t ^ 2) ^ 1 * Real.exp (-t ^ 2 * s))) t := by
      intro t
      have u := ((hasDerivAt_pow 3 t).const_mul (-2))
      have v := (((hasDerivAt_pow 2 t).neg).mul_const s).exp
      refine (u.mul v).congr_deriv ?_
      simp only [Pi.neg_apply]
      push_cast
      ring
    rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun t _ => D t)
      (((c 2).const_mul _).add ((c 1).const_mul _))]
    ring
  rw [total, ftc, hC]
  have sp : Real.sqrt π ≠ 0 := (Real.sqrt_pos.2 pi_pos).ne'
  field_simp
  ring

theorem integral_gauss_Ioi {r : ℝ} (hr : 0 < r) : ∫ t in Ioi (0 : ℝ), Real.exp (-t ^ 2 * r ^ 2) = Real.sqrt π / (2 * r) := by
  have e : (fun t : ℝ => Real.exp (-t ^ 2 * r ^ 2)) = fun t => Real.exp (-r ^ 2 * t ^ 2) := by
    funext t
    ring_nf
  rw [e, integral_gaussian_Ioi, Real.sqrt_div pi_pos.le, Real.sqrt_sq hr.le]
  ring

theorem integrableOn_gauss_Ioi {r : ℝ} (hr : 0 < r) : IntegrableOn (fun t : ℝ => Real.exp (-t ^ 2 * r ^ 2)) (Ioi 0) := by
  have e : (fun t : ℝ => Real.exp (-t ^ 2 * r ^ 2)) = fun t => Real.exp (-r ^ 2 * t ^ 2) := by
    funext t
    ring_nf
  rw [e]
  exact (integrable_exp_neg_mul_sq (by positivity)).integrableOn

theorem sqMoment_Ioi {r : ℝ} (hr : 0 < r) :
    IntegrableOn (fun t : ℝ => t ^ 2 * Real.exp (-t ^ 2 * r ^ 2)) (Ioi 0) ∧
      ∫ t in Ioi (0 : ℝ), t ^ 2 * Real.exp (-t ^ 2 * r ^ 2) = Real.sqrt π / (4 * r ^ 3) := by
  have b : (0 : ℝ) < r ^ 2 := by positivity
  have e : EqOn (fun t : ℝ => t ^ 2 * Real.exp (-t ^ 2 * r ^ 2))
      (fun t => t ^ (2 : ℝ) * Real.exp (-r ^ 2 * t ^ (2 : ℝ))) (Ioi 0) := by
    intro t _
    simp only [Real.rpow_two]
    ring_nf
  have int : IntegrableOn (fun t : ℝ => t ^ (2 : ℝ) * Real.exp (-r ^ 2 * t ^ (2 : ℝ))) (Ioi 0) :=
    integrableOn_rpow_mul_exp_neg_mul_rpow (by norm_num) (by norm_num) b
  refine ⟨int.congr_fun e.symm measurableSet_Ioi, ?_⟩
  rw [setIntegral_congr_fun measurableSet_Ioi e,
    integral_rpow_mul_exp_neg_mul_rpow (by norm_num) (by norm_num) b]
  have g : Real.Gamma ((2 + 1) / 2) = Real.sqrt π / 2 := by
    rw [show ((2 : ℝ) + 1) / 2 = 1 / 2 + 1 by norm_num, Real.Gamma_add_one (by norm_num), Real.Gamma_one_half_eq]
    ring
  have pw : (r ^ 2) ^ (-((2 : ℝ) + 1) / 2) = (r ^ 3)⁻¹ := by
    rw [← Real.rpow_two, ← Real.rpow_mul hr.le, show (2 : ℝ) * (-(2 + 1) / 2) = -((3 : ℕ) : ℝ) by norm_num,
      Real.rpow_neg hr.le, Real.rpow_natCast]
  rw [g, pw]
  field_simp
  ring

theorem intervalIntegral_le_Ioi {f : ℝ → ℝ} (hf : IntegrableOn f (Ioi 0)) (nn : ∀ t, 0 ≤ f t) {a : ℝ} (ha : 0 ≤ a) :
    0 ≤ ∫ t in (0 : ℝ)..a, f t ∧ ∫ t in (0 : ℝ)..a, f t ≤ ∫ t in Ioi (0 : ℝ), f t := by
  rw [intervalIntegral.integral_of_le ha]
  exact ⟨integral_nonneg nn, setIntegral_mono_set hf (Eventually.of_forall nn)
    (Eventually.of_forall fun t (ht : t ∈ Ioc 0 a) => ht.1)⟩

/-- **The finite nucleus is dominated by the point nucleus**: `|V_a| ≤ |Z| / r` and `|∂_i V_a| ≤ |Z| / r²`, for
every `a ≥ 0`, away from the centre. -/
theorem nucleusPot_bounds {p x : Pt 2} (hx : x ≠ p) (Z : ℝ) {a : ℝ} (ha : 0 ≤ a) :
    |nucleusPot p Z a x| ≤ |Z| / rad p x ∧ ∀ i, |pd i (nucleusPot p Z a) x| ≤ |Z| / rad p x ^ 2 := by
  have r := rad_pos hx
  have sp : 0 < Real.sqrt π := Real.sqrt_pos.2 pi_pos
  have cst : |-Z * (2 / Real.sqrt π)| = |Z| * (2 / Real.sqrt π) := by
    rw [abs_mul, abs_neg, abs_of_pos (div_pos two_pos sp)]
  constructor
  · have e : gaussMoment a 0 (sqDist p x) = ∫ t in (0 : ℝ)..a, Real.exp (-t ^ 2 * rad p x ^ 2) := by
      simp [gaussMoment, sqDist_eq_rad_sq]
    have b := intervalIntegral_le_Ioi (integrableOn_gauss_Ioi r) (fun t => (Real.exp_pos _).le) ha
    rw [integral_gauss_Ioi r] at b
    unfold nucleusPot
    rw [abs_mul, cst, e, abs_of_nonneg b.1]
    refine (mul_le_mul_of_nonneg_left b.2 (by positivity)).trans_eq ?_
    field_simp
  · intro i
    have e : gaussMoment a 1 (sqDist p x) = -∫ t in (0 : ℝ)..a, t ^ 2 * Real.exp (-t ^ 2 * rad p x ^ 2) := by
      rw [← intervalIntegral.integral_neg]
      simp [gaussMoment, sqDist_eq_rad_sq]
    have b := intervalIntegral_le_Ioi (sqMoment_Ioi r).1 (fun t => mul_nonneg (sq_nonneg t) (Real.exp_pos _).le) ha
    rw [(sqMoment_Ioi r).2] at b
    rw [pd_nucleusPot, abs_mul, cst, e, abs_mul, abs_neg, abs_of_nonneg b.1, abs_mul, abs_two]
    have := mul_le_mul b.2 (mul_le_mul_of_nonneg_left (abs_sub_le_rad p x i) zero_le_two)
      (by positivity) (by positivity)
    refine (mul_le_mul_of_nonneg_left this (by positivity)).trans_eq ?_
    field_simp
    ring

theorem pd_coulomb {p x : Pt 2} (hx : x ≠ p) (Z : ℝ) (i : Fin 3) :
    pd i (coulomb p Z) x = Z * (x i - p i) / rad p x ^ 3 := by
  have r := rad_pos hx
  have dr := differentiableAt_rad hx
  have e : coulomb p Z = fun y => -Z * rad p y ^ (-1 : ℝ) := by
    funext y
    rw [coulomb, Real.rpow_neg_one, div_eq_mul_inv]
  rw [e, pd_const_mul (dr.rpow_const (Or.inl r.ne')), pd_rad_rpow_nucleus hx, show (-1 : ℝ) - 2 = -((3 : ℕ) : ℝ) by
    norm_num, Real.rpow_neg r.le, Real.rpow_natCast]
  field_simp
where
  pd_rad_rpow_nucleus {p x : Pt 2} (hx : x ≠ p) {q : ℝ} {i : Fin 3} :
      pd i (fun y => rad p y ^ q) x = q * rad p x ^ (q - 2) * (x i - p i) := by
    have r := rad_pos hx
    have dr := differentiableAt_rad hx
    have h := (dr.hasFDerivAt.rpow_const (p := q) (Or.inl r.ne')).fderiv
    unfold pd
    rw [h]
    change q * rad p x ^ (q - 1) * pd i (rad p) x = _
    rw [pd_rad hx, show q - 1 = (q - 2) + 1 by ring, Real.rpow_add_one r.ne']
    field_simp

/-- **Pointwise limit**: as `a → ∞` the finite-nucleus potential and its gradient tend to the point-nucleus ones at
every point other than the centre. -/
theorem tendsto_nucleusPot {p x : Pt 2} (hx : x ≠ p) (Z : ℝ) :
    Tendsto (fun a => nucleusPot p Z a x) atTop (𝓝 (coulomb p Z x)) ∧
      ∀ i, Tendsto (fun a => pd i (nucleusPot p Z a) x) atTop (𝓝 (pd i (coulomb p Z) x)) := by
  have r := rad_pos hx
  have sp : Real.sqrt π ≠ 0 := (Real.sqrt_pos.2 pi_pos).ne'
  constructor
  · have l := intervalIntegral_tendsto_integral_Ioi 0 (integrableOn_gauss_Ioi r) tendsto_id
    rw [integral_gauss_Ioi r] at l
    have := l.const_mul (-Z * (2 / Real.sqrt π))
    have v : -Z * (2 / Real.sqrt π) * (Real.sqrt π / (2 * rad p x)) = coulomb p Z x := by
      unfold coulomb
      field_simp
    rw [v] at this
    refine this.congr fun a => ?_
    simp [nucleusPot, gaussMoment, sqDist_eq_rad_sq]
  · intro i
    have l := intervalIntegral_tendsto_integral_Ioi 0 (sqMoment_Ioi r).1 tendsto_id
    rw [(sqMoment_Ioi r).2] at l
    have := (l.neg.mul_const (2 * (x i - p i))).const_mul (-Z * (2 / Real.sqrt π))
    have v : -Z * (2 / Real.sqrt π) * (-(Real.sqrt π / (4 * rad p x ^ 3)) * (2 * (x i - p i)))
        = pd i (coulomb p Z) x := by
      rw [pd_coulomb hx]
      field_simp
      ring
    rw [v] at this
    refine this.congr fun a => ?_
    rw [pd_nucleusPot, show gaussMoment a 1 (sqDist p x)
        = -∫ t in (0 : ℝ)..a, t ^ 2 * Real.exp (-t ^ 2 * rad p x ^ 2) by
      rw [← intervalIntegral.integral_neg]
      simp [gaussMoment, sqDist_eq_rad_sq]]
    rfl

theorem ae_ne_point (p : Pt 2) (Ω : Set (Pt 2)) : ∀ᵐ x ∂volume.restrict Ω, x ≠ p :=
  ae_restrict_of_ae (measure_eq_zero_iff_ae_notMem.1 (measure_singleton p))

/-- **Finite-to-point limit of potential-energy integrals** over any set `Ω`: if densities `f_a` tend to `f` almost
everywhere on `Ω`, are bounded by `g`, and `g / r` is integrable on `Ω`, then `∫ f_a V_a → ∫ f V` for the point
nucleus. **Conditional** on the convergence of `f_a`, which is not proved for any family of states; with `f_a = f`
it is unconditional.

Register: C4, C5, F1. -/
theorem tendsto_integral_nucleusPot (p : Pt 2) (Z : ℝ) (Ω : Set (Pt 2)) (fa : ℝ → Pt 2 → ℝ) (f g : Pt 2 → ℝ)
    (meas : ∀ᶠ a in atTop, AEStronglyMeasurable (fa a) (volume.restrict Ω))
    (bound : ∀ᶠ a in atTop, ∀ᵐ x ∂volume.restrict Ω, |fa a x| ≤ g x)
    (conv : ∀ᵐ x ∂volume.restrict Ω, Tendsto (fun a => fa a x) atTop (𝓝 (f x)))
    (int : IntegrableOn (fun x => g x / rad p x) Ω) :
    Tendsto (fun a => ∫ x in Ω, fa a x * nucleusPot p Z a x) atTop (𝓝 (∫ x in Ω, f x * coulomb p Z x)) := by
  refine tendsto_integral_filter_of_dominated_convergence (fun x => |Z| * (g x / rad p x)) ?_ ?_
    (int.const_mul |Z|) ?_
  · exact meas.mono fun a h => h.mul (contDiff_nucleusPot p Z a 0).continuous.aestronglyMeasurable
  · filter_upwards [bound, eventually_ge_atTop (0 : ℝ)] with a h a0
    filter_upwards [h, ae_ne_point p Ω] with x hx ne
    rw [Real.norm_eq_abs, abs_mul]
    refine (mul_le_mul hx (nucleusPot_bounds ne Z a0).1 (abs_nonneg _) ((abs_nonneg _).trans hx)).trans_eq ?_
    ring
  · filter_upwards [conv, ae_ne_point p Ω] with x hx ne
    exact hx.mul (tendsto_nucleusPot ne Z).1

/-- The same for the force integrals `∫ f_a ∂_i V_a`, with `g / r²` integrable. **Conditional** in the same way.

Register: C4, C5, F1. -/
theorem tendsto_integral_nucleusForce (p : Pt 2) (Z : ℝ) (i : Fin 3) (Ω : Set (Pt 2)) (fa : ℝ → Pt 2 → ℝ)
    (f g : Pt 2 → ℝ) (meas : ∀ᶠ a in atTop, AEStronglyMeasurable (fa a) (volume.restrict Ω))
    (bound : ∀ᶠ a in atTop, ∀ᵐ x ∂volume.restrict Ω, |fa a x| ≤ g x)
    (conv : ∀ᵐ x ∂volume.restrict Ω, Tendsto (fun a => fa a x) atTop (𝓝 (f x)))
    (int : IntegrableOn (fun x => g x / rad p x ^ 2) Ω) :
    Tendsto (fun a => ∫ x in Ω, fa a x * pd i (nucleusPot p Z a) x) atTop
      (𝓝 (∫ x in Ω, f x * pd i (coulomb p Z) x)) := by
  refine tendsto_integral_filter_of_dominated_convergence (fun x => |Z| * (g x / rad p x ^ 2)) ?_ ?_
    (int.const_mul |Z|) ?_
  · exact meas.mono fun a h => h.mul
      (contDiff_pd (m := 0) (contDiff_nucleusPot p Z a 1) (by norm_num) i).continuous.aestronglyMeasurable
  · filter_upwards [bound, eventually_ge_atTop (0 : ℝ)] with a h a0
    filter_upwards [h, ae_ne_point p Ω] with x hx ne
    rw [Real.norm_eq_abs, abs_mul]
    refine (mul_le_mul hx ((nucleusPot_bounds ne Z a0).2 i) (abs_nonneg _) ((abs_nonneg _).trans hx)).trans_eq ?_
    ring
  · filter_upwards [conv, ae_ne_point p Ω] with x hx ne
    exact hx.mul ((tendsto_nucleusPot ne Z).2 i)

/-- The domination hypotheses are met on every box by every continuous bound. -/
theorem integrableOn_div_rad_sq (p : Pt 2) {g : Pt 2 → ℝ} (hg : Continuous g) (a b : Pt 2) :
    IntegrableOn (fun x => g x / rad p x ^ 2) (Icc a b) ∧ IntegrableOn (fun x => g x / rad p x) (Icc a b) := by
  have gb : SingBound {p} 0 g := SingBound.of_continuous fun _ _ => hg.continuousAt
  have pw : ∀ α : ℝ, SingBound {p} α (fun x => rad p x ^ (-α)) := by
    intro α q hq
    rw [Finset.mem_singleton.1 hq]
    refine ⟨1, Eventually.of_forall fun x => ?_⟩
    rw [one_mul, Real.norm_of_nonneg (Real.rpow_nonneg (rad_nonneg _ _) _)]
  have main : ∀ k : ℕ, k < 3 → IntegrableOn (fun x => g x / rad p x ^ k) (Icc a b) := by
    intro k hk
    have e : (fun x => g x / rad p x ^ k) = fun x => g x * rad p x ^ (-(k : ℝ)) := by
      funext x
      rw [Real.rpow_neg (rad_nonneg _ _), Real.rpow_natCast, div_eq_mul_inv]
    rw [e]
    have lt : (k : ℝ) < ((2 : ℕ) : ℝ) + 1 := by exact_mod_cast hk
    refine integrableOn_of_singBound {p} (α := (k : ℝ)) (Nat.cast_nonneg k) lt _ (fun x hx => ?_) ?_ a b
    · have ne : x ≠ p := fun h => hx (Finset.mem_singleton.2 h)
      exact hg.continuousAt.mul ((continuous_rad p).continuousAt.rpow_const (Or.inl (rad_pos ne).ne'))
    · have := gb.mul (pw k)
      rwa [zero_add] at this
  refine ⟨main 2 (by norm_num), ?_⟩
  have := main 1 (by norm_num)
  simpa only [pow_one] using this

end AimProofs.Cusps
