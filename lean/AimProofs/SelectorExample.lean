/- Copyright (C) 2026 Eric Brown -/
/-
A selector whose property S3 is proved, so that the general theorems are not empty: a flow with two attractors,
`V x = (x₀ - x₀³, -x₁, -x₂)`. It is a mathematical example, not built from a quantum state.
-/
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Prod
import Mathlib.Analysis.Calculus.ContDiff.Operations
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import AimProofs.Selector

open MeasureTheory Filter Set
open scoped Topology

namespace AimProofs.Select

/-- The example flow. -/
def wellFlow (x : Space) : Space :=
  ![x 0 - x 0 ^ 3, -x 1, -x 2]

/-- Its two attractors, `(1,0,0)` and `(-1,0,0)`. -/
def wellAttractor : Fin 2 → Space :=
  ![![1, 0, 0], ![-1, 0, 0]]

/-- The explicit trajectory through `x` for `x 0 ≠ 0`. -/
noncomputable def wellPath (x : Space) (t : ℝ) : Space :=
  ![x 0 / √(x 0 ^ 2 + (1 - x 0 ^ 2) * Real.exp (-(2 * t))), x 1 * Real.exp (-t), x 2 * Real.exp (-t)]

theorem wellRadicand_pos {u t : ℝ} (hu : u ≠ 0) (ht : 0 ≤ t) :
    0 < u ^ 2 + (1 - u ^ 2) * Real.exp (-(2 * t)) := by
  have h1 : Real.exp (-(2 * t)) ≤ 1 := Real.exp_le_one_iff.2 (by linarith)
  have h2 : 0 < Real.exp (-(2 * t)) := Real.exp_pos _
  have h3 : 0 < u ^ 2 := by positivity
  nlinarith [mul_nonneg h3.le (sub_nonneg.2 h1)]

theorem wellPath_zero (x : Space) : wellPath x 0 = x := by
  funext k
  fin_cases k <;> simp [wellPath]

theorem wellPath_hasDerivAt (x : Space) (hx : x 0 ≠ 0) (t : ℝ) (ht : 0 ≤ t) :
    HasDerivAt (wellPath x) (wellFlow (wellPath x t)) t := by
  have pos := wellRadicand_pos hx ht
  have sq : √(x 0 ^ 2 + (1 - x 0 ^ 2) * Real.exp (-(2 * t))) ≠ 0 := (Real.sqrt_pos.2 pos).ne'
  refine hasDerivAt_pi.2 fun k => ?_
  have ex : HasDerivAt (fun τ : ℝ => Real.exp (-τ)) (-Real.exp (-t)) t := by
    exact ((hasDerivAt_neg t).exp).congr_deriv (by ring)
  fin_cases k
  · have e2 : HasDerivAt (fun τ : ℝ => Real.exp (-(2 * τ))) (Real.exp (-(2 * t)) * (-2)) t := by
      have : HasDerivAt (fun τ : ℝ => -(2 * τ)) (-2) t := by
        exact (((hasDerivAt_id t).const_mul (2 : ℝ)).neg).congr_deriv (by ring)
      exact this.exp
    have r : HasDerivAt (fun τ => x 0 ^ 2 + (1 - x 0 ^ 2) * Real.exp (-(2 * τ)))
        ((1 - x 0 ^ 2) * (Real.exp (-(2 * t)) * (-2))) t := (e2.const_mul _).const_add _
    have q := (hasDerivAt_const t (x 0)).div (r.sqrt pos.ne') sq
    refine q.congr_deriv ?_
    change _ = x 0 / √(x 0 ^ 2 + (1 - x 0 ^ 2) * Real.exp (-(2 * t)))
      - (x 0 / √(x 0 ^ 2 + (1 - x 0 ^ 2) * Real.exp (-(2 * t)))) ^ 3
    have hs := Real.sq_sqrt pos.le
    set R := √(x 0 ^ 2 + (1 - x 0 ^ 2) * Real.exp (-(2 * t))) with hR
    have he : (1 - x 0 ^ 2) * Real.exp (-(2 * t)) = R ^ 2 - x 0 ^ 2 := by
      rw [hs]
      ring
    rw [show (1 - x 0 ^ 2) * (Real.exp (-(2 * t)) * -2) = -2 * (R ^ 2 - x 0 ^ 2) by rw [← he]; ring]
    field_simp
    ring
  · refine (ex.const_mul (x 1)).congr_deriv ?_
    change x 1 * -Real.exp (-t) = -(x 1 * Real.exp (-t))
    ring
  · refine (ex.const_mul (x 2)).congr_deriv ?_
    change x 2 * -Real.exp (-t) = -(x 2 * Real.exp (-t))
    ring

theorem wellPath_tendsto (x : Space) (hx : x 0 ≠ 0) :
    Tendsto (wellPath x) atTop (𝓝 ![x 0 / |x 0|, 0, 0]) := by
  refine tendsto_pi_nhds.2 fun k => ?_
  have e1 : Tendsto (fun t : ℝ => Real.exp (-t)) atTop (𝓝 0) := Real.tendsto_exp_neg_atTop_nhds_zero
  fin_cases k
  · have e2 : Tendsto (fun t : ℝ => Real.exp (-(2 * t))) atTop (𝓝 0) :=
      Real.tendsto_exp_neg_atTop_nhds_zero.comp (tendsto_id.const_mul_atTop two_pos)
    have r : Tendsto (fun t => x 0 ^ 2 + (1 - x 0 ^ 2) * Real.exp (-(2 * t))) atTop (𝓝 (x 0 ^ 2)) := by
      simpa using (e2.const_mul (1 - x 0 ^ 2)).const_add (x 0 ^ 2)
    have s := r.sqrt
    rw [Real.sqrt_sq_eq_abs] at s
    exact tendsto_const_nhds.div s (abs_ne_zero.2 hx)
  · have := e1.const_mul (x 1)
    rw [mul_zero] at this
    exact this
  · have := e1.const_mul (x 2)
    rw [mul_zero] at this
    exact this

/-- Along a trajectory the first coordinate keeps the sign of its starting value, in the weak sense. -/
theorem wellFlow_sign (γ : ℝ → Space) (h : ∀ t, 0 ≤ t → HasDerivAt γ (wellFlow (γ t)) t) (hneg : γ 0 0 ≤ 0)
    (T : ℝ) (hT : 0 ≤ T) : γ T 0 ≤ 0 := by
  set u : ℝ → ℝ := fun t => γ t 0 with hu
  have du : ∀ t, 0 ≤ t → HasDerivAt u (u t - u t ^ 3) t := fun t ht => hasDerivAt_pi.1 (h t ht) 0
  have cu : ContinuousOn u (Icc 0 T) := fun t ht => (du t ht.1).continuousAt.continuousWithinAt
  set g : ℝ → ℝ := fun t => 1 - u (max 0 (min t T)) ^ 2 with hg
  have cg : Continuous g := by
    refine continuous_const.sub (Continuous.pow ?_ 2)
    refine cu.comp_continuous (continuous_const.max (continuous_id.min continuous_const)) fun t => ?_
    exact ⟨le_max_left _ _, max_le hT (min_le_right _ _)⟩
  set P : ℝ → ℝ := fun t => ∫ τ in (0 : ℝ)..t, g τ with hP
  have dP : ∀ t, HasDerivAt P (g t) t := fun t => cg.integral_hasStrictDerivAt 0 t |>.hasDerivAt
  have dq : ∀ t ∈ Icc (0 : ℝ) T, HasDerivAt (fun τ => u τ * Real.exp (-P τ)) 0 t := by
    intro t ht
    have eg : g t = 1 - u t ^ 2 := by
      change 1 - u (max 0 (min t T)) ^ 2 = _
      rw [min_eq_left ht.2, max_eq_right ht.1]
    refine ((du t ht.1).mul (dP t).neg.exp).congr_deriv ?_
    rw [eg]
    simp only [Pi.neg_apply]
    ring
  have const := constant_of_has_deriv_right_zero (a := 0) (b := T) (f := fun τ => u τ * Real.exp (-P τ))
    (fun t ht => (dq t ht).continuousAt.continuousWithinAt)
    (fun t ht => (dq t (Ico_subset_Icc_self ht)).hasDerivWithinAt) T (right_mem_Icc.2 hT)
  have P0 : P 0 = 0 := intervalIntegral.integral_same
  rw [P0, neg_zero, Real.exp_zero, mul_one] at const
  have : u T * Real.exp (-P T) ≤ 0 := const ▸ hneg
  exact nonpos_of_mul_nonpos_left this (Real.exp_pos _)

theorem wellFlow_neg (x : Space) : wellFlow (-x) = -wellFlow x := by
  funext k
  fin_cases k <;> simp [wellFlow] <;> ring

/-- The two basins are the open half-spaces. -/
theorem well_basins :
    basinOf wellFlow (wellAttractor 0) = {x | 0 < x 0} ∧ basinOf wellFlow (wellAttractor 1) = {x | x 0 < 0} := by
  have right : basinOf wellFlow (wellAttractor 0) = {x | 0 < x 0} := by
    ext x
    constructor
    · rintro ⟨γ, h0, hd, hl⟩
      by_contra hc
      have hx : γ 0 0 ≤ 0 := by
        rw [h0]
        exact not_lt.1 hc
      have lim : Tendsto (fun t => γ t 0) atTop (𝓝 (1 : ℝ)) := tendsto_pi_nhds.1 hl 0
      have : (1 : ℝ) ≤ 0 :=
        le_of_tendsto lim ((eventually_ge_atTop 0).mono fun T hT => wellFlow_sign γ hd hx T hT)
      exact absurd this (by norm_num)
    · intro hx
      have hx' : 0 < x 0 := hx
      refine ⟨wellPath x, wellPath_zero x, wellPath_hasDerivAt x hx'.ne', ?_⟩
      have := wellPath_tendsto x hx'.ne'
      rwa [abs_of_pos hx', div_self hx'.ne'] at this
  refine ⟨right, ?_⟩
  have att : wellAttractor 1 = -wellAttractor 0 := by
    funext k
    fin_cases k <;> simp [wellAttractor]
  have mirror : ∀ (a x : Space), x ∈ basinOf wellFlow a → -x ∈ basinOf wellFlow (-a) := by
    rintro a x ⟨γ, h0, hd, hl⟩
    refine ⟨fun t => -γ t, by simp [h0], fun t ht => ?_, hl.neg⟩
    rw [wellFlow_neg]
    exact (hd t ht).neg
  ext x
  constructor
  · intro hx
    have := mirror _ _ hx
    rw [att, neg_neg, right] at this
    have h' : 0 < -(x 0) := this
    exact neg_pos.1 h'
  · intro hx
    have hx' : x 0 < 0 := hx
    have : -x ∈ basinOf wellFlow (wellAttractor 0) := by
      rw [right]
      exact neg_pos.2 hx'
    have := mirror _ _ this
    rwa [neg_neg, ← att] at this

/-- Reflection of the first coordinate. -/
def flip0 (x : Space) : Space :=
  ![-x 0, x 1, x 2]

/-- The example as a selector. -/
noncomputable def wellSelector : Selector Unit Unit Unit (Fin 2) where
  V _ := wellFlow
  attractor _ := wellAttractor
  gaugeAct _ s := s
  s1_flow _ _ := rfl
  s1_attractor _ _ := rfl
  singular _ := ∅
  s2_regular _ x _ := by
    refine contDiffAt_pi.2 fun k => ?_
    have c : ∀ i : Fin 3, ContDiffAt ℝ 1 (fun y : Space => y i) x :=
      fun i => contDiffAt_apply ℝ (fun _ : Fin 3 => ℝ) i x
    fin_cases k
    · exact (c 0).sub ((c 0).pow 3)
    · exact (c 1).neg
    · exact (c 2).neg
  s2_null _ := measure_empty
  frameName := "the coordinates of the example"
  moveState _ s := s
  movePoint _ := flip0
  moveVector _ := flip0
  s4_frame _ _ x := by
    funext k
    fin_cases k <;> simp [wellFlow, flip0] <;> ring
  LimitData := Unit
  admissible _ _ := True
  limitV _ := wellFlow
  s5_limit _ _ _ _ := tendsto_const_nhds
  s5_nonempty := ⟨fun _ => (), (), trivial⟩
  nodes _ := {x | x 0 = 0}
  nodeLaw _ _ v := v 0 = 0
  s6_nodes _ x hx _ := by
    have h : x 0 = 0 := hx
    simp [wellFlow, h]

/-- **S3 holds for the example**, so the hypothesis of the additivity theorems can be met by a selector with two
atoms of infinite volume separated by the plane `x₀ = 0`. -/
theorem well_partition : wellSelector.Partition () := by
  have b0 : wellSelector.basin () 0 = {x | 0 < x 0} := well_basins.1
  have b1 : wellSelector.basin () 1 = {x | x 0 < 0} := well_basins.2
  have m0 : MeasurableSet {x : Space | 0 < x 0} := measurableSet_lt measurable_const (measurable_pi_apply 0)
  have m1 : MeasurableSet {x : Space | x 0 < 0} := measurableSet_lt (measurable_pi_apply 0) measurable_const
  have dis : Disjoint {x : Space | 0 < x 0} {x : Space | x 0 < 0} :=
    disjoint_left.2 fun x (h1 : 0 < x 0) (h2 : x 0 < 0) => lt_asymm h1 h2
  refine ⟨fun i => ?_, fun i j hij => ?_, ?_⟩
  · fin_cases i
    · exact b0 ▸ m0
    · exact b1 ▸ m1
  · refine Disjoint.aedisjoint ?_
    fin_cases i <;> fin_cases j
    · exact absurd rfl hij
    · exact b0 ▸ b1 ▸ dis
    · exact b0 ▸ b1 ▸ dis.symm
    · exact absurd rfl hij
  · have null : volume {x : Space | x 0 = 0} = 0 := by
      have := Measure.pi_hyperplane (fun _ : Fin 3 => (volume : Measure ℝ)) 0 (0 : ℝ)
      exact this
    rw [ae_iff]
    refine measure_mono_null (fun x hx => ?_) null
    by_contra h
    rcases lt_or_gt_of_ne (show x 0 ≠ 0 from h) with h' | h'
    · exact hx ⟨1, b1 ▸ h'⟩
    · exact hx ⟨0, b0 ▸ h'⟩

/-- The interatomic plane has zero flux: the flow has no normal component on it. -/
theorem well_zero_flux (x : Space) (h : x 0 = 0) : wellFlow x 0 = 0 := by
  simp [wellFlow, h]

end AimProofs.Select
