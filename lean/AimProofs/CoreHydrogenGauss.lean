/- Copyright (C) 2026 Eric Brown -/
/-
Gauss' theorem for the density of the hydrogen 1s function on a box containing the nucleus.

The function is `ρ(x) = exp (-2 r) / π`, `r = |x|`, written down here as a formula; that it is the ground-state
density of the hydrogen atom is not proved here. At the nucleus `ρ` is not differentiable (the cusp). The
statement is that no extra term arises there: the integral of the Laplacian over the box equals the flux of the
gradient through the faces. The value Lean gives to derivatives at the nucleus does not matter, as one point has
measure zero.

Register entries (`POSTULATES.md`): C4 and C6 (a clamped point nucleus, here only through the formula), F1.
-/
import Mathlib.Analysis.SpecialFunctions.Integrability.Basic
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.MeasureTheory.Integral.Pi
import AimProofs.CoreBoxGauss

open Filter MeasureTheory Set Real
open scoped Topology
open AimProofs.Open (boxFlux)

namespace AimProofs.Core

/-- The distance from the origin in three dimensions. -/
noncomputable def radius3 (x : Pt 2) : ℝ :=
  Real.sqrt (∑ k, x k ^ 2)

/-- The density of the hydrogen 1s function, `exp (-2 r) / π`. -/
noncomputable def hydrogenDensity (x : Pt 2) : ℝ :=
  Real.exp (-2 * radius3 x) / Real.pi

theorem sumSq_pos {x : Pt 2} (hx : x ≠ 0) : 0 < ∑ k, x k ^ 2 := by
  obtain ⟨k, hk⟩ := Function.ne_iff.1 hx
  exact Finset.sum_pos' (fun i _ => sq_nonneg _) ⟨k, Finset.mem_univ _, by
    have : x k ≠ 0 := hk
    positivity⟩

theorem radius3_pos {x : Pt 2} (hx : x ≠ 0) : 0 < radius3 x :=
  Real.sqrt_pos.2 (sumSq_pos hx)

theorem abs_le_radius3 (x : Pt 2) (k : Fin 3) : |x k| ≤ radius3 x := by
  rw [← Real.sqrt_sq_eq_abs]
  exact Real.sqrt_le_sqrt (Finset.single_le_sum (f := fun i => x i ^ 2) (fun i _ => sq_nonneg _) (Finset.mem_univ k))

theorem contDiffAt_radius3 {x : Pt 2} (hx : x ≠ 0) {m : WithTop ℕ∞} : ContDiffAt ℝ m radius3 x := by
  have s : ContDiff ℝ m (fun y : Pt 2 => ∑ k, y k ^ 2) :=
    ContDiff.sum fun k _ => (contDiff_coord k).pow 2
  exact s.contDiffAt.sqrt (sumSq_pos hx).ne'

theorem contDiffAt_hydrogen {x : Pt 2} (hx : x ≠ 0) {m : WithTop ℕ∞} : ContDiffAt ℝ m hydrogenDensity x :=
  ((contDiffAt_const.mul (contDiffAt_radius3 hx)).exp).div_const _

theorem differentiableAt_coord (k : Fin 3) (x : Pt 2) : DifferentiableAt ℝ (fun y : Pt 2 => y k) x :=
  (contDiff_coord k (m := 1)).differentiable one_ne_zero x

theorem pd_coord (k i : Fin 3) (x : Pt 2) : pd i (fun y : Pt 2 => y k) x = if k = i then 1 else 0 := by
  unfold pd
  rw [show (fun y : Pt 2 => y k) = ⇑(ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) k) from rfl,
    ContinuousLinearMap.fderiv]
  simp [Pi.single_apply]

theorem pd_radius3 {x : Pt 2} (hx : x ≠ 0) (i : Fin 3) : pd i radius3 x = x i / radius3 x := by
  have s : DifferentiableAt ℝ (fun y : Pt 2 => ∑ k, y k ^ 2) x :=
    DifferentiableAt.fun_sum fun k _ => (differentiableAt_coord k x).pow 2
  have ds : pd i (fun y : Pt 2 => ∑ k, y k ^ 2) x = 2 * x i := by
    rw [pd_sum (f := fun k (y : Pt 2) => y k ^ 2) Finset.univ (fun k _ => (differentiableAt_coord k x).pow 2)]
    have : ∀ k, pd i (fun y : Pt 2 => y k ^ 2) x = if k = i then 2 * x i else 0 := by
      intro k
      have : (fun y : Pt 2 => y k ^ 2) = fun y => y k * y k := by
        funext y
        ring
      rw [this, pd_mul (differentiableAt_coord k x) (differentiableAt_coord k x), pd_coord]
      split_ifs with h
      · subst h
        ring
      · ring
    simp [this]
  have h := (s.hasFDerivAt.sqrt (sumSq_pos hx).ne').fderiv
  change fderiv ℝ (fun y : Pt 2 => Real.sqrt (∑ k, y k ^ 2)) x (Pi.single i 1) = _
  rw [h]
  change (1 / (2 * Real.sqrt (∑ k, x k ^ 2))) * pd i (fun y : Pt 2 => ∑ k, y k ^ 2) x = _
  rw [ds]
  unfold radius3
  field_simp

theorem pd_hydrogen {x : Pt 2} (hx : x ≠ 0) (i : Fin 3) :
    pd i hydrogenDensity x = -2 * (x i / radius3 x) * hydrogenDensity x := by
  have dr : DifferentiableAt ℝ radius3 x := (contDiffAt_radius3 hx (m := 1)).differentiableAt one_ne_zero
  have e : hydrogenDensity = fun y => Real.pi⁻¹ * Real.exp (-2 * radius3 y) := by
    funext y
    unfold hydrogenDensity
    rw [div_eq_inv_mul]
  have de : DifferentiableAt ℝ (fun y => Real.exp (-2 * radius3 y)) x := (dr.const_mul _).exp
  have h := ((dr.const_mul (-2)).hasFDerivAt.exp).fderiv
  have p : pd i (fun y => Real.exp (-2 * radius3 y)) x = Real.exp (-2 * radius3 x) * (-2 * pd i radius3 x) := by
    unfold pd
    rw [h, fderiv_const_mul dr]
    rfl
  rw [e, pd_const_mul de, p, pd_radius3 hx]
  ring

theorem lap_hydrogen {x : Pt 2} (hx : x ≠ 0) :
    lap hydrogenDensity x = (4 - 4 / radius3 x) * hydrogenDensity x := by
  have r0 := (radius3_pos hx).ne'
  have dr : DifferentiableAt ℝ radius3 x := (contDiffAt_radius3 hx (m := 1)).differentiableAt one_ne_zero
  have dρ : DifferentiableAt ℝ hydrogenDensity x := (contDiffAt_hydrogen hx (m := 1)).differentiableAt one_ne_zero
  have second : ∀ i, pd i (pd i hydrogenDensity) x
      = -2 * (1 / radius3 x - x i ^ 2 / radius3 x ^ 3) * hydrogenDensity x
        + 4 * (x i ^ 2 / radius3 x ^ 2) * hydrogenDensity x := by
    intro i
    have ev : pd i hydrogenDensity =ᶠ[𝓝 x] fun y => -2 * (y i * (radius3 y)⁻¹ * hydrogenDensity y) := by
      filter_upwards [isOpen_ne.mem_nhds hx] with y hy
      rw [pd_hydrogen hy]
      ring
    have di : DifferentiableAt ℝ (fun y => (radius3 y)⁻¹) x := dr.inv r0
    have pinv : pd i (fun y => (radius3 y)⁻¹) x = -(x i / radius3 x) / radius3 x ^ 2 := by
      have h := (hasDerivAt_inv r0).comp_hasFDerivAt x dr.hasFDerivAt
      unfold pd
      rw [show (fun y => (radius3 y)⁻¹) = Inv.inv ∘ radius3 from rfl, h.fderiv]
      change -(radius3 x ^ 2)⁻¹ * pd i radius3 x = _
      rw [pd_radius3 hx]
      ring
    have dm : DifferentiableAt ℝ (fun y : Pt 2 => y i * (radius3 y)⁻¹) x := (differentiableAt_coord i x).mul di
    have dp : DifferentiableAt ℝ (fun y : Pt 2 => y i * (radius3 y)⁻¹ * hydrogenDensity y) x := dm.mul dρ
    rw [pd_congr ev, pd_const_mul dp, pd_mul dm dρ, pd_mul (differentiableAt_coord i x) di, pd_coord, ite_eq_left rfl,
      pinv, pd_hydrogen hx]
    field_simp
    ring
  have sq : ∑ i, x i ^ 2 = radius3 x ^ 2 := (Real.sq_sqrt (sumSq_pos hx).le).symm
  have s3 : x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2 = radius3 x ^ 2 := by
    rw [← sq, Fin.sum_univ_three]
  change ∑ i : Fin 3, pd i (pd i hydrogenDensity) x = _
  simp only [second]
  rw [Fin.sum_univ_three]
  have e2 : x 2 ^ 2 = radius3 x ^ 2 - x 0 ^ 2 - x 1 ^ 2 := by linarith
  rw [e2]
  field_simp
  ring

theorem hydrogenDensity_le (x : Pt 2) : 0 ≤ hydrogenDensity x ∧ hydrogenDensity x ≤ 1 / Real.pi := by
  refine ⟨div_nonneg (Real.exp_nonneg _) Real.pi_pos.le, ?_⟩
  refine div_le_div_of_nonneg_right ?_ Real.pi_pos.le
  rw [Real.exp_le_one_iff]
  have : 0 ≤ radius3 x := Real.sqrt_nonneg _
  linarith

theorem norm_pd_hydrogen_le {x : Pt 2} (hx : x ≠ 0) (i : Fin 3) : ‖pd i hydrogenDensity x‖ ≤ 2 / Real.pi := by
  rw [pd_hydrogen hx, Real.norm_eq_abs, abs_mul, abs_mul, abs_of_nonneg (hydrogenDensity_le x).1]
  have a : |x i / radius3 x| ≤ 1 := by
    rw [abs_div, abs_of_pos (radius3_pos hx), div_le_one (radius3_pos hx)]
    exact abs_le_radius3 x i
  have e : (2 : ℝ) / Real.pi = |(-2 : ℝ)| * 1 * (1 / Real.pi) := by
    rw [abs_neg, abs_two]
    ring
  rw [e]
  exact mul_le_mul (mul_le_mul_of_nonneg_left a (abs_nonneg _)) (hydrogenDensity_le x).2
    (hydrogenDensity_le x).1 (by positivity)

theorem integrableOn_abs_rpow_third (a b : ℝ) :
    IntegrableOn (fun t : ℝ => |t| ^ (-(1 / 3) : ℝ)) (Icc a b) := by
  rcases le_or_gt a b with hab | hab
  swap
  · rw [Icc_eq_empty (not_le.2 hab)]
    exact integrableOn_empty
  have h : IntegrableOn (fun t : ℝ => t ^ (-(1 / 3) : ℝ)) (Icc a b) :=
    (intervalIntegrable_iff_integrableOn_Icc_of_le hab).1
      (intervalIntegral.intervalIntegrable_rpow' (by norm_num))
  refine (h.norm.const_mul 2).mono' ((continuous_abs.measurable.pow_const _).aestronglyMeasurable) (Eventually.of_forall fun t => ?_)
  rw [Real.norm_of_nonneg (Real.rpow_nonneg (abs_nonneg _) _), Real.norm_eq_abs]
  rcases lt_trichotomy t 0 with ht | ht | ht
  · have c : Real.cos (-(1 / 3) * Real.pi) = 1 / 2 := by
      rw [neg_mul, Real.cos_neg, one_div_mul_eq_div, Real.cos_pi_div_three]
    rw [Real.rpow_def_of_neg ht, c, abs_mul, abs_of_pos (Real.exp_pos _), abs_of_pos (by norm_num : (0:ℝ) < 1 / 2),
      Real.rpow_def_of_pos (abs_pos.2 ht.ne), Real.log_abs]
    linarith [Real.exp_pos (Real.log t * (-(1 / 3)))]
  · subst ht
    rw [abs_zero, Real.zero_rpow (by norm_num)]
    simp
  · rw [abs_of_pos ht, abs_of_nonneg (Real.rpow_nonneg ht.le _)]
    linarith [Real.rpow_nonneg ht.le (-(1 / 3) : ℝ)]

/-- `1 / r` is bounded by an integrable product away from the coordinate planes. -/
theorem inv_radius3_le {x : Pt 2} (hx : ∀ k, x k ≠ 0) :
    1 / radius3 x ≤ ∏ k, |x k| ^ (-(1 / 3) : ℝ) := by
  have x0 : x ≠ 0 := fun h => hx 0 (by rw [h]; rfl)
  have r := radius3_pos x0
  have each : ∀ k : Fin 3, radius3 x ^ (-(1 / 3) : ℝ) ≤ |x k| ^ (-(1 / 3) : ℝ) := fun k =>
    Real.rpow_le_rpow_of_nonpos (abs_pos.2 (hx k)) (abs_le_radius3 x k) (by norm_num)
  have e : 1 / radius3 x = ∏ _k : Fin 3, radius3 x ^ (-(1 / 3) : ℝ) := by
    rw [Finset.prod_const, Finset.card_univ, Fintype.card_fin, ← Real.rpow_natCast, ← Real.rpow_mul r.le, one_div,
      ← Real.rpow_neg_one]
    norm_num
  rw [e]
  exact Finset.prod_le_prod₀ (fun _ _ => Real.rpow_nonneg r.le _) fun k _ => each k

theorem ae_coords_ne_zero : ∀ᵐ x : Pt 2, ∀ k, x k ≠ 0 := by
  refine ae_all_iff.2 fun k => ?_
  have z : volume {x : Pt 2 | x k = 0} = 0 := by
    rw [volume_pi]
    exact Measure.pi_hyperplane (fun _ : Fin 3 => (volume : Measure ℝ)) k 0
  exact measure_eq_zero_iff_ae_notMem.1 z

theorem integrableOn_lap_hydrogen (a b : Pt 2) : IntegrableOn (lap hydrogenDensity) (Icc a b) := by
  have prod : IntegrableOn (fun x : Pt 2 => ∏ k, |x k| ^ (-(1 / 3) : ℝ)) (Icc a b) := by
    rw [IntegrableOn, ← pi_univ_Icc, volume_pi, Measure.restrict_pi_pi]
    exact Integrable.fintype_prod (f := fun _ t => |t| ^ (-(1 / 3) : ℝ))
      fun k => integrableOn_abs_rpow_third (a k) (b k)
  have major : IntegrableOn (fun x : Pt 2 => (4 + 4 * ∏ k, |x k| ^ (-(1 / 3) : ℝ)) * (1 / Real.pi)) (Icc a b) := by
    have c : IntegrableOn (fun _ : Pt 2 => (4 : ℝ)) (Icc a b) := continuous_const.integrableOn_Icc
    exact (c.add (prod.const_mul 4)).mul_const _
  have meas : Measurable (lap hydrogenDensity) := by
    unfold lap partialD
    exact Finset.measurable_sum _ fun i _ => measurable_fderiv_apply_const ℝ _ _
  refine major.mono' meas.aestronglyMeasurable (ae_restrict_of_ae ?_)
  filter_upwards [ae_coords_ne_zero] with x hx
  have x0 : x ≠ 0 := fun h => hx 0 (by rw [h]; rfl)
  have r := radius3_pos x0
  rw [lap_hydrogen x0, norm_mul, Real.norm_of_nonneg (hydrogenDensity_le x).1]
  refine mul_le_mul ?_ (hydrogenDensity_le x).2 (hydrogenDensity_le x).1 ?_
  · have h := inv_radius3_le hx
    have q : 4 / radius3 x = 4 * (1 / radius3 x) := by ring
    have p : 0 ≤ 1 / radius3 x := by positivity
    rw [Real.norm_eq_abs, abs_le, q]
    constructor <;> linarith
  · have : 0 ≤ ∏ k, |x k| ^ (-(1 / 3) : ℝ) := Finset.prod_nonneg fun _ _ => Real.rpow_nonneg (abs_nonneg _) _
    linarith

/-- **Gauss' theorem for the hydrogen 1s density on a box around the nucleus**: the integral of the Laplacian,
which is integrable although it diverges as `-1/r`, equals the flux of the gradient through the faces.

Hypotheses: `ha`, `hb` put the nucleus strictly inside the box. C4 and C6 (clamped point nucleus) enter only through the formula for `ρ`; F1 is proved here, not assumed.
Register: C4, C6, F1. -/
theorem hydrogen_box_gauss (a b : Pt 2) (ha : ∀ k, a k < 0) (hb : ∀ k, 0 < b k) :
    IntegrableOn (lap hydrogenDensity) (Icc a b) ∧
      ∫ x in Icc a b, lap hydrogenDensity x = boxFlux a b (fun i => pd i hydrogenDensity) := by
  refine ⟨integrableOn_lap_hydrogen a b, ?_⟩
  exact box_gauss_bounded_singularity (fun i => pd i hydrogenDensity) a b 0 (fun k => ⟨ha k, hb k⟩)
    (fun i x _ hx => contDiffAt_pd (m := 1) (contDiffAt_hydrogen hx (m := 2)) (by norm_num) i)
    (2 / Real.pi) (Eventually.of_forall fun x hx i => norm_pd_hydrogen_le hx i)
    (integrableOn_lap_hydrogen a b)

end AimProofs.Core
