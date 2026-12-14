/- Copyright (C) 2026 Eric Brown -/
import Mathlib.Analysis.Calculus.Deriv.Inverse
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Topology.Order.MonotoneContinuity
import Mathlib.Analysis.SpecialFunctions.Trigonometric.InverseDeriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Arctan
import AimProofs.SurfaceLawLevel

/-!
# The surface law, part 3: a variable angle still has two atoms (the profile)

For a Gaussian the angle between the normal of a boundary and the gradient is prescribed at each frontier point as a
function `ã(r)` of the distance `r` from the peak. This module builds, from a continuous function `ã` with values in
`[c, ᾱ] ⊂ (0, π/2)` on an interval of radii, a family of star-shaped regions `{‖x‖ < R_τ(ϑ)}` about an axis whose boundary
makes the angle `ã(‖x‖)` with the radial direction at every point where the boundary is smooth. The profile solves
`R' = ± R tan (ã (R))` piecewise: `R_τ(ϑ) = ψ (τ + T(ϑ))`, where `ψ` solves `ψ' = κ(ψ)` for the continuous function
`κ(ρ) = ρ tan (ã ρ)` and `T` is the triangle wave `arccos (cos (N ϑ)) / N`, which has slope `±1` off its creases.

* `exists_flow`: a strictly increasing global solution of `ψ' = κ(ψ)` when `κ` is continuous and bounded between two
  positive numbers.
* `triWave` and its derivatives: continuity, bounds, slope `±1` and smoothness off the creases.
* `inner_eq_cos_of_tendsto`: the radial-angle identity passes to the limit along points that tend to a frontier point.
* `radialAngle_varProfile`: the radial angle of the profile region at every frontier point, the creases and the poles
  included, from the identity at the smooth points.
-/

open Filter Set InnerProductGeometry InnerProductSpace
open scoped Topology Real InnerProductSpace

namespace AimProofs.SurfaceLaw

/-! ### A solution of `ψ' = κ ∘ ψ` -/

section Flow

/-- A strictly increasing solution of `ψ' = κ ∘ ψ` with `ψ 0 = u₀`, for a continuous `κ` bounded between two positive
numbers. It is the inverse of the quadrature `s ↦ ∫ (κ u)⁻¹` from `u₀` to `s`. -/
theorem exists_flow {κ : ℝ → ℝ} (hκ : Continuous κ) {m M : ℝ} (hm : 0 < m) (hmκ : ∀ u, m ≤ κ u)
    (hκM : ∀ u, κ u ≤ M) (u₀ : ℝ) :
    ∃ ψ : ℝ → ℝ, ψ 0 = u₀ ∧ StrictMono ψ ∧ ∀ τ, HasDerivAt ψ (κ (ψ τ)) τ := by
  have hκpos : ∀ u, 0 < κ u := fun u => lt_of_lt_of_le hm (hmκ u)
  have hMpos : 0 < M := lt_of_lt_of_le hm ((hmκ 0).trans (hκM 0))
  set W : ℝ → ℝ := fun s => ∫ u in u₀..s, (κ u)⁻¹ with hW
  have hinv : Continuous fun u => (κ u)⁻¹ := hκ.inv₀ fun u => (hκpos u).ne'
  have hW' : ∀ s, HasDerivAt W (κ s)⁻¹ s := fun s => (hinv.integral_hasStrictDerivAt u₀ s).hasDerivAt
  have hWcont : Continuous W := continuous_iff_continuousAt.2 fun s => (hW' s).continuousAt
  have hW0 : W u₀ = 0 := by simp [hW]
  have hWmono : StrictMono W := by
    refine strictMono_of_deriv_pos fun s => ?_
    rw [(hW' s).deriv]
    exact inv_pos.2 (hκpos s)
  have hd : ∀ s, HasDerivAt (fun s => W s - s / M) ((κ s)⁻¹ - 1 / M) s := fun s =>
    (hW' s).sub ((hasDerivAt_id' s).div_const M)
  have hmono : Monotone fun s => W s - s / M := by
    refine monotone_of_deriv_nonneg (fun s => (hd s).differentiableAt) fun s => ?_
    rw [(hd s).deriv, sub_nonneg, one_div]
    exact inv_anti₀ (hκpos s) (hκM s)
  have hup : ∀ s, u₀ ≤ s → (s - u₀) / M ≤ W s := by
    intro s hs
    have h2 : W u₀ - u₀ / M ≤ W s - s / M := hmono hs
    rw [hW0] at h2
    have : (s - u₀) / M = s / M - u₀ / M := sub_div s u₀ M
    linarith
  have hdown : ∀ s, s ≤ u₀ → W s ≤ (s - u₀) / M := by
    intro s hs
    have h2 : W s - s / M ≤ W u₀ - u₀ / M := hmono hs
    rw [hW0] at h2
    have : (s - u₀) / M = s / M - u₀ / M := sub_div s u₀ M
    linarith
  have htop : Tendsto W atTop atTop := by
    refine tendsto_atTop_mono' atTop (f₁ := fun s => (s - u₀) / M) ?_ ?_
    · filter_upwards [eventually_ge_atTop u₀] with s hs using hup s hs
    · have h1 : Tendsto (fun s : ℝ => s - u₀) atTop atTop := by
        simpa [sub_eq_add_neg] using tendsto_atTop_add_const_right atTop (-u₀) tendsto_id
      exact h1.atTop_div_const hMpos
  have hbot : Tendsto W atBot atBot := by
    refine tendsto_atBot_mono' atBot (f₁ := fun s => (s - u₀) / M) ?_ ?_
    · filter_upwards [eventually_le_atBot u₀] with s hs using hdown s hs
    · have h1 : Tendsto (fun s : ℝ => s - u₀) atBot atBot := by
        simpa [sub_eq_add_neg] using tendsto_atBot_add_const_right atBot (-u₀) tendsto_id
      exact h1.atBot_div_const hMpos
  have hsurj : Function.Surjective W := hWcont.surjective htop hbot
  set e : ℝ ≃o ℝ := StrictMono.orderIsoOfSurjective W hWmono hsurj with he
  refine ⟨e.symm, ?_, e.symm.strictMono, fun τ => ?_⟩
  · rw [OrderIso.symm_apply_eq]
    exact hW0.symm
  · have hcont : ContinuousAt e.symm τ := e.symm.continuous.continuousAt
    have hf : HasDerivAt W (κ (e.symm τ))⁻¹ (e.symm τ) := hW' _
    have hfg : ∀ᶠ y in 𝓝 τ, W (e.symm y) = y := Eventually.of_forall fun y => by
      change e (e.symm y) = y
      exact e.apply_symm_apply y
    have := HasDerivAt.of_local_left_inverse hcont hf (inv_ne_zero (hκpos _).ne') hfg
    simpa using this

/-- A solution of `ψ' = κ ∘ ψ` is continuously differentiable when `κ` is continuous. -/
theorem contDiff_flow {κ ψ : ℝ → ℝ} (hκ : Continuous κ) (hψ : ∀ τ, HasDerivAt ψ (κ (ψ τ)) τ) :
    ContDiff ℝ 1 ψ := by
  rw [contDiff_one_iff_deriv]
  refine ⟨fun τ => (hψ τ).differentiableAt, ?_⟩
  have : deriv ψ = fun τ => κ (ψ τ) := funext fun τ => (hψ τ).deriv
  rw [this]
  exact hκ.comp (continuous_iff_continuousAt.2 fun τ => (hψ τ).continuousAt)

end Flow

/-! ### The triangle wave -/

section TriWave

/-- The triangle wave of period `2 π / N`, with values in `[0, π / N]` and slope `±1` away from its creases, the
multiples of `π / N`. -/
noncomputable def triWave (N : ℕ) (ϑ : ℝ) : ℝ := Real.arccos (Real.cos (N * ϑ)) / N

theorem continuous_triWave (N : ℕ) : Continuous (triWave N) := by
  unfold triWave
  fun_prop

theorem triWave_nonneg (N : ℕ) (ϑ : ℝ) : 0 ≤ triWave N ϑ :=
  div_nonneg (Real.arccos_nonneg _) (Nat.cast_nonneg N)

theorem triWave_le (N : ℕ) (ϑ : ℝ) : triWave N ϑ ≤ π / N := by
  unfold triWave
  exact div_le_div_of_nonneg_right (Real.arccos_le_pi _) (Nat.cast_nonneg N)

theorem cos_ne_one_of_sin_ne_zero {x : ℝ} (hs : Real.sin x ≠ 0) : Real.cos x ≠ 1 := by
  intro h
  apply hs
  have h1 := Real.sin_sq_add_cos_sq x
  rw [h] at h1
  have h2 : Real.sin x ^ 2 = 0 := by linarith
  exact pow_eq_zero_iff two_ne_zero |>.1 h2

theorem cos_ne_neg_one_of_sin_ne_zero {x : ℝ} (hs : Real.sin x ≠ 0) : Real.cos x ≠ -1 := by
  intro h
  apply hs
  have h1 := Real.sin_sq_add_cos_sq x
  rw [h] at h1
  have h2 : Real.sin x ^ 2 = 0 := by linarith
  exact pow_eq_zero_iff two_ne_zero |>.1 h2

/-- Away from the creases the triangle wave has slope `±1`. -/
theorem hasDerivAt_triWave {N : ℕ} (hN : 0 < N) {ϑ : ℝ} (hs : Real.sin (N * ϑ) ≠ 0) :
    HasDerivAt (triWave N) (Real.sin (N * ϑ) / |Real.sin (N * ϑ)|) ϑ := by
  have hN' : (N : ℝ) ≠ 0 := Nat.cast_ne_zero.2 hN.ne'
  have hcos1 := cos_ne_one_of_sin_ne_zero hs
  have hcos2 := cos_ne_neg_one_of_sin_ne_zero hs
  have h1 : HasDerivAt (fun x : ℝ => Real.cos (N * x)) (-Real.sin (N * ϑ) * N) ϑ :=
    ((Real.hasDerivAt_cos (N * ϑ)).comp ϑ ((hasDerivAt_id' ϑ).const_mul (N : ℝ))).congr_deriv (by ring)
  have h2 := HasDerivAt.comp (h := fun x : ℝ => Real.cos (N * x)) ϑ
    (Real.hasDerivAt_arccos hcos2 hcos1) h1
  have h3 : HasDerivAt (triWave N)
      (-(1 / √(1 - Real.cos (N * ϑ) ^ 2)) * (-Real.sin (N * ϑ) * N) / N) ϑ := h2.div_const (N : ℝ)
  have hsq : √(1 - Real.cos (N * ϑ) ^ 2) = |Real.sin (N * ϑ)| := by
    rw [show 1 - Real.cos (N * ϑ) ^ 2 = Real.sin (N * ϑ) ^ 2 by linarith [Real.sin_sq_add_cos_sq (N * ϑ)],
      Real.sqrt_sq_eq_abs]
  refine h3.congr_deriv ?_
  rw [hsq]
  have : |Real.sin (N * ϑ)| ≠ 0 := abs_ne_zero.2 hs
  field_simp

/-- The slope of the triangle wave away from the creases has square one. -/
theorem sq_div_abs_sin (x : ℝ) (hs : Real.sin x ≠ 0) : (Real.sin x / |Real.sin x|) ^ 2 = 1 := by
  rw [div_pow, sq_abs]
  field_simp

/-- The triangle wave is smooth away from its creases. -/
theorem contDiffAt_triWave {N : ℕ} {ϑ : ℝ} (hs : Real.sin (N * ϑ) ≠ 0) {m : WithTop ℕ∞} :
    ContDiffAt ℝ m (triWave N) ϑ := by
  have hcos1 := cos_ne_one_of_sin_ne_zero hs
  have hcos2 := cos_ne_neg_one_of_sin_ne_zero hs
  have hc : ContDiffAt ℝ m (fun x : ℝ => Real.cos (N * x)) ϑ :=
    Real.contDiff_cos.contDiffAt.comp ϑ ((contDiff_const.mul contDiff_id).contDiffAt)
  have := ContDiffAt.comp (f := fun x : ℝ => Real.cos (N * x)) ϑ (Real.contDiffAt_arccos hcos2 hcos1 (n := m)) hc
  exact this.div_const _

end TriWave

/-! ### The radial angle passes to a limit -/

section Limit

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- Near `x`, a defining function at `x` is a defining function at every frontier point. -/
theorem IsDefiningAt.eventually_isDefiningAt {Ω : Set E} {g : E → ℝ} {x : E} (hg : IsDefiningAt Ω g x) :
    ∀ᶠ z in 𝓝 x, z ∈ frontier Ω → IsDefiningAt Ω g z := by
  filter_upwards [hg.1.eventually (by simp), hg.eventually_frontier_eq_zero, hg.2.2.eventually_nhds] with
    z h1 h2 h3 hz
  exact ⟨h1, h2 hz, h3⟩

/-- **The radial-angle identity passes to a limit.** If a field of vectors `G` is continuous at `x`, the angle
function `a` is continuous at `‖x‖`, and the identity `⟨G z, z⟩ = cos (a ‖z‖) ‖G z‖ ‖z‖` holds along points `z`
tending to `x`, it holds at `x`. -/
theorem inner_eq_cos_of_tendsto {G : E → E} {a : ℝ → ℝ} {x : E} (hG : ContinuousAt G x)
    (ha : ContinuousAt a ‖x‖) {l : Filter ℝ} [l.NeBot] {z : ℝ → E} (hz : Tendsto z l (𝓝 x))
    (hid : ∀ᶠ s in l, ⟪G (z s), z s⟫_ℝ = Real.cos (a ‖z s‖) * (‖G (z s)‖ * ‖z s‖)) :
    ⟪G x, x⟫_ℝ = Real.cos (a ‖x‖) * (‖G x‖ * ‖x‖) := by
  have hnorm : ContinuousAt (fun y : E => ‖y‖) x := continuous_norm.continuousAt
  have h1 : ContinuousAt (fun y : E => ⟪G y, y⟫_ℝ) x := hG.inner continuousAt_id
  have h2 : ContinuousAt (fun y : E => Real.cos (a ‖y‖) * (‖G y‖ * ‖y‖)) x :=
    (Real.continuous_cos.continuousAt.comp (ha.comp hnorm)).mul (hG.norm.mul hnorm)
  exact tendsto_nhds_unique_of_eventuallyEq (h1.tendsto.comp hz) (h2.tendsto.comp hz) hid

/-- **Every point is on a meridian.** For a unit vector `e` and a unit vector orthogonal to it, every point `x` is
`‖x‖ (cos ϑ e + sin ϑ w)` for some unit vector `w` orthogonal to `e`, where `ϑ` is the angle between `e` and `x`. -/
theorem exists_unit_repr {e : E} (he : ‖e‖ = 1) (hv : ∃ v : E, ‖v‖ = 1 ∧ ⟪e, v⟫_ℝ = 0) (x : E) :
    ∃ w : E, ‖w‖ = 1 ∧ ⟪e, w⟫_ℝ = 0 ∧
      x = ‖x‖ • (Real.cos (angle e x) • e + Real.sin (angle e x) • w) := by
  set ϑ := angle e x with hϑ
  have hcos : Real.cos ϑ * ‖x‖ = ⟪e, x⟫_ℝ := by
    have := cos_angle_mul_norm_mul_norm e x
    rw [he, one_mul] at this
    exact this
  have hsin0 : 0 ≤ Real.sin ϑ := sin_angle_nonneg e x
  set y := x - ⟪e, x⟫_ℝ • e with hy
  have hey : ⟪e, y⟫_ℝ = 0 := by
    rw [hy, inner_sub_right, real_inner_smul_right, real_inner_self_eq_norm_sq, he]
    ring
  have hxe : ⟪x, e⟫_ℝ = ⟪e, x⟫_ℝ := real_inner_comm e x
  have hny : ‖y‖ = Real.sin ϑ * ‖x‖ := by
    have e1 : ‖y‖ ^ 2 = ‖x‖ ^ 2 - ⟪e, x⟫_ℝ ^ 2 := by
      rw [hy, norm_sub_sq_real, real_inner_smul_right, norm_smul, he, hxe, Real.norm_eq_abs, mul_one, sq_abs]
      ring
    have h2 : ‖y‖ ^ 2 = (Real.sin ϑ * ‖x‖) ^ 2 := by
      rw [e1, ← hcos]
      nlinarith [Real.sin_sq_add_cos_sq ϑ]
    exact (pow_left_inj₀ (norm_nonneg _) (mul_nonneg hsin0 (norm_nonneg _)) two_ne_zero).1 h2
  have hx : x = ⟪e, x⟫_ℝ • e + y := by
    rw [hy]
    abel
  by_cases hy0 : y = 0
  · obtain ⟨v, hv1, hv2⟩ := hv
    refine ⟨v, hv1, hv2, ?_⟩
    have h0 : ‖x‖ * Real.sin ϑ = 0 := by rw [mul_comm, ← hny, hy0, norm_zero]
    rw [hy0, add_zero] at hx
    calc x = ⟪e, x⟫_ℝ • e := hx
      _ = ‖x‖ • (Real.cos ϑ • e + Real.sin ϑ • v) := by
        rw [smul_add, smul_smul, smul_smul, h0, zero_smul, add_zero, ← hcos, mul_comm]
  · have hyn : ‖y‖ ≠ 0 := norm_ne_zero_iff.2 hy0
    refine ⟨‖y‖⁻¹ • y, ?_, ?_, ?_⟩
    · rw [norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ hyn]
    · rw [real_inner_smul_right, hey, mul_zero]
    · have h3 : ‖x‖ * Real.sin ϑ * ‖y‖⁻¹ = 1 := by
        rw [mul_comm ‖x‖ (Real.sin ϑ), ← hny]
        exact mul_inv_cancel₀ hyn
      calc x = ⟪e, x⟫_ℝ • e + y := hx
        _ = (‖x‖ * Real.cos ϑ) • e + (‖x‖ * Real.sin ϑ * ‖y‖⁻¹) • y := by
          rw [h3, one_smul, ← hcos, mul_comm]
        _ = ‖x‖ • (Real.cos ϑ • e + Real.sin ϑ • (‖y‖⁻¹ • y)) := by
          rw [smul_add, smul_smul, smul_smul, smul_smul, mul_assoc]

end Limit

section LimitGradient

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [CompleteSpace E]

/-- The gradient of a local defining function is continuous at the point. -/
theorem IsDefiningAt.continuousAt_gradient {Ω : Set E} {g : E → ℝ} {x : E} (hg : IsDefiningAt Ω g x) :
    ContinuousAt (gradient g) x := by
  have h1 : ContinuousAt (fderiv ℝ g) x := (hg.1.fderiv_right (m := 0) (by norm_num)).continuousAt
  have h2 : gradient g = fun y => (toDual ℝ E).symm (fderiv ℝ g y) := rfl
  rw [h2]
  exact (toDual ℝ E).symm.continuous.continuousAt.comp h1

/-- If `sin ϑ = 0` then `sin (N ϑ) = 0`. -/
theorem sin_nat_mul_eq_zero {N : ℕ} {ϑ : ℝ} (h : Real.sin ϑ = 0) : Real.sin (N * ϑ) = 0 := by
  obtain ⟨k, hk⟩ := Real.sin_eq_zero_iff.1 h
  rw [← hk, ← mul_assoc, show (N : ℝ) * k = ((N * k : ℤ) : ℝ) by push_cast; ring]
  exact Real.sin_int_mul_pi _

/-- **The radial-angle identity at a smooth frontier point.** At a frontier point of a profile region where the
profile is continuously differentiable, with `(R'/R)² = tan² (a R)`, every local defining function has a gradient
that makes the angle `a ‖x‖` with the radial direction. -/
theorem radialIdentity_regular {e x : E} (he : ‖e‖ = 1) {R : ℝ → ℝ} (hRc : Continuous R)
    (hpos : ∀ t, 0 < R t) {N : ℕ} {a : ℝ → ℝ}
    (hsm : ∀ ϑ, Real.sin (N * ϑ) ≠ 0 → ContDiffAt ℝ 1 R ϑ)
    (hslope : ∀ ϑ, Real.sin (N * ϑ) ≠ 0 → (deriv R ϑ / R ϑ) ^ 2 = Real.tan (a (R ϑ)) ^ 2)
    (hrange : ∀ ϑ, 0 ≤ a (R ϑ) ∧ a (R ϑ) < π / 2)
    (hx : x ∈ frontier (profile e R)) (hN : Real.sin (N * angle e x) ≠ 0) {g : E → ℝ}
    (hg : IsDefiningAt (profile e R) g x) :
    ⟪gradient g x, x⟫_ℝ = Real.cos (a ‖x‖) * (‖gradient g x‖ * ‖x‖) := by
  have he0 : e ≠ 0 := by
    intro h
    rw [h, norm_zero] at he
    exact zero_ne_one he
  rw [frontier_profile he0 hRc hpos] at hx
  obtain ⟨hx0, hxn⟩ := hx
  have hsin : Real.sin (angle e x) ≠ 0 := fun h => hN (sin_nat_mul_eq_zero h)
  have hcosp : 0 < Real.cos (a (R (angle e x))) :=
    Real.cos_pos_of_mem_Ioo ⟨by linarith [(hrange (angle e x)).1, Real.pi_pos], (hrange _).2⟩
  have hcosx : 1 / √(1 + Real.tan (a (R (angle e x))) ^ 2) = Real.cos (a ‖x‖) := by
    rw [hxn, one_div, Real.inv_sqrt_one_add_tan_sq hcosp]
  rw [profile_normal_angle he hpos hxn hx0 hsin (hsm _ hN) hg, hslope _ hN, hcosx]

/-- **The radial angle of a profile region with creases.** Let the profile be smooth away from the creases, the
angles `ϑ` with `sin (N ϑ) = 0`, with `(R'/R)² = tan² (a R)` there and `a R ∈ [0, π/2)`. Then at every frontier point,
the creases and the poles included, the gradient of every local defining function makes the angle `a ‖x‖` with the
radial direction: at a crease or a pole the identity is the limit of the identities at smooth frontier points on a
meridian. -/
theorem radialAngle_varProfile {e : E} (he : ‖e‖ = 1) (hv : ∃ v : E, ‖v‖ = 1 ∧ ⟪e, v⟫_ℝ = 0) {R : ℝ → ℝ}
    (hRc : Continuous R) (hpos : ∀ t, 0 < R t) {N : ℕ} (hN : 0 < N) {a : ℝ → ℝ}
    (ha : ∀ r, 0 < r → ContinuousAt a r) (hsm : ∀ ϑ, Real.sin (N * ϑ) ≠ 0 → ContDiffAt ℝ 1 R ϑ)
    (hslope : ∀ ϑ, Real.sin (N * ϑ) ≠ 0 → (deriv R ϑ / R ϑ) ^ 2 = Real.tan (a (R ϑ)) ^ 2)
    (hrange : ∀ ϑ, 0 ≤ a (R ϑ) ∧ a (R ϑ) < π / 2) :
    RadialAngle (profile e R) (fun x => a ‖x‖) := by
  intro x₀ hx₀ g hg
  by_cases hreg : Real.sin (N * angle e x₀) ≠ 0
  · exact radialIdentity_regular he hRc hpos hsm hslope hrange hx₀ hreg hg
  rw [not_not] at hreg
  have he0 : e ≠ 0 := by
    intro h
    rw [h, norm_zero] at he
    exact zero_ne_one he
  have hx₀' := hx₀
  rw [frontier_profile he0 hRc hpos] at hx₀'
  obtain ⟨hx00, hxn⟩ := hx₀'
  set ϑ₀ := angle e x₀ with hϑ₀
  obtain ⟨v₀, hv₀, hev₀, hxrep⟩ := exists_unit_repr he hv x₀
  have hxM : x₀ = R ϑ₀ • (Real.cos ϑ₀ • e + Real.sin ϑ₀ • v₀) := by
    have := hxrep
    rw [hxn] at this
    exact this
  obtain ⟨j, hj⟩ := Real.sin_eq_zero_iff.1 hreg
  -- the side from which the meridian approaches the point
  obtain ⟨σ, hσ, hroom⟩ : ∃ σ : ℝ, (σ = 1 ∨ σ = -1) ∧
      ∀ᶠ s in 𝓝[>] (0 : ℝ), 0 ≤ ϑ₀ + σ * s ∧ ϑ₀ + σ * s ≤ π := by
    rcases (angle_le_pi e x₀).lt_or_eq with h | h
    · refine ⟨1, Or.inl rfl, ?_⟩
      filter_upwards [Ioo_mem_nhdsGT (sub_pos.2 h)] with s hs
      constructor <;> nlinarith [angle_nonneg e x₀, hs.1, hs.2]
    · refine ⟨-1, Or.inr rfl, ?_⟩
      filter_upwards [Ioo_mem_nhdsGT Real.pi_pos] with s hs
      constructor <;> nlinarith [angle_nonneg e x₀, hs.1, hs.2]
  set M : ℝ → E := fun t => R t • (Real.cos t • e + Real.sin t • v₀) with hM
  have hMc : Continuous M := by
    refine hRc.smul ?_
    exact (Real.continuous_cos.smul continuous_const).add (Real.continuous_sin.smul continuous_const)
  have hMx : M ϑ₀ = x₀ := hxM.symm
  set z : ℝ → E := fun s => M (ϑ₀ + σ * s) with hz
  have hlim : Tendsto (fun s : ℝ => ϑ₀ + σ * s) (𝓝[>] (0 : ℝ)) (𝓝 ϑ₀) := by
    have h0 : Tendsto (fun s : ℝ => ϑ₀ + σ * s) (𝓝 (0 : ℝ)) (𝓝 (ϑ₀ + σ * 0)) :=
      (continuous_const.add (continuous_const.mul continuous_id)).continuousAt.tendsto
    simpa using h0.mono_left nhdsWithin_le_nhds
  have hzx : Tendsto z (𝓝[>] (0 : ℝ)) (𝓝 x₀) := by
    have := (hMc.tendsto ϑ₀).comp hlim
    rwa [hMx] at this
  have hzf : ∀ᶠ s in 𝓝[>] (0 : ℝ), z s ∈ frontier (profile e R) := by
    filter_upwards [hroom] with s hs
    exact meridian_mem_frontier he hv₀ hev₀ hRc hpos hs.1 hs.2
  have hang : ∀ᶠ s in 𝓝[>] (0 : ℝ), angle e (z s) = ϑ₀ + σ * s := by
    filter_upwards [hroom] with s hs
    obtain ⟨h1, -⟩ := angle_meridian he hv₀ hev₀ hs.1 hs.2
    change angle e (R (ϑ₀ + σ * s) • _) = _
    rw [angle_smul_right_of_pos _ _ (hpos _), h1]
  have hsinN : ∀ᶠ s in 𝓝[>] (0 : ℝ), Real.sin (N * (ϑ₀ + σ * s)) ≠ 0 := by
    have hNpos : (0 : ℝ) < N := Nat.cast_pos.2 hN
    filter_upwards [Ioo_mem_nhdsGT (div_pos Real.pi_pos hNpos)] with s hs
    have hNs : 0 < (N : ℝ) * s := mul_pos hNpos hs.1
    have hNs2 : (N : ℝ) * s < π := by
      have := (lt_div_iff₀ hNpos).1 hs.2
      linarith
    have hpos' : 0 < Real.sin (N * s) := Real.sin_pos_of_pos_of_lt_pi hNs hNs2
    have e1 : (N : ℝ) * (ϑ₀ + σ * s) = σ * (N * s) + j * π := by
      rw [mul_add, ← hj]
      ring
    rw [e1, Real.sin_add_int_mul_pi]
    refine mul_ne_zero (zpow_ne_zero _ (by norm_num)) ?_
    rcases hσ with h | h
    · rw [h, one_mul]
      exact hpos'.ne'
    · rw [h, neg_one_mul, Real.sin_neg]
      exact neg_ne_zero.2 hpos'.ne'
  have hid : ∀ᶠ s in 𝓝[>] (0 : ℝ), ⟪gradient g (z s), z s⟫_ℝ =
      Real.cos (a ‖z s‖) * (‖gradient g (z s)‖ * ‖z s‖) := by
    filter_upwards [hzf, hzx.eventually hg.eventually_isDefiningAt, hang, hsinN] with s hzs hdef hangs hsn
    refine radialIdentity_regular he hRc hpos hsm hslope hrange hzs ?_ (hdef hzs)
    rw [hangs]
    exact hsn
  exact inner_eq_cos_of_tendsto hg.continuousAt_gradient (ha _ (norm_pos_iff.2 hx00)) hzx hid

end LimitGradient

/-! ### The profile `ψ (τ + T ϑ)` -/

section Radius

/-- The profile `ϑ ↦ ψ (τ + T_N ϑ)`: the solution `ψ` of the radial equation, run along the triangle wave. -/
noncomputable def varRadius (ψ : ℝ → ℝ) (N : ℕ) (τ ϑ : ℝ) : ℝ := ψ (τ + triWave N ϑ)

theorem continuous_varRadius {ψ : ℝ → ℝ} (hψ : Continuous ψ) (N : ℕ) (τ : ℝ) :
    Continuous (varRadius ψ N τ) :=
  hψ.comp (continuous_const.add (continuous_triWave N))

/-- The profile lies between `ψ 0` and `ψ ε` when `0 ≤ τ` and `τ + π / N ≤ ε`. -/
theorem varRadius_mem {ψ : ℝ → ℝ} (hψ : StrictMono ψ) (N : ℕ) {τ ε : ℝ} (hτ : 0 ≤ τ) (hε : τ + π / N ≤ ε)
    (ϑ : ℝ) : ψ 0 ≤ varRadius ψ N τ ϑ ∧ varRadius ψ N τ ϑ ≤ ψ ε :=
  ⟨hψ.monotone (by linarith [triWave_nonneg N ϑ]), hψ.monotone (by linarith [triWave_le N ϑ])⟩

/-- The profile is strictly increasing in `τ`. -/
theorem varRadius_lt {ψ : ℝ → ℝ} (hψ : StrictMono ψ) (N : ℕ) {τ τ' : ℝ} (h : τ < τ') (ϑ : ℝ) :
    varRadius ψ N τ ϑ < varRadius ψ N τ' ϑ :=
  hψ (by linarith)

/-- Away from the creases the profile has derivative `κ (R) · (±1)`. -/
theorem hasDerivAt_varRadius {ψ κ : ℝ → ℝ} (hψ : ∀ τ, HasDerivAt ψ (κ (ψ τ)) τ) {N : ℕ} (hN : 0 < N) {τ ϑ : ℝ}
    (hs : Real.sin (N * ϑ) ≠ 0) :
    HasDerivAt (varRadius ψ N τ) (κ (varRadius ψ N τ ϑ) * (Real.sin (N * ϑ) / |Real.sin (N * ϑ)|)) ϑ := by
  have h1 : HasDerivAt (fun ϑ => τ + triWave N ϑ) (Real.sin (N * ϑ) / |Real.sin (N * ϑ)|) ϑ :=
    (hasDerivAt_triWave hN hs).const_add τ
  exact HasDerivAt.comp (h := fun ϑ => τ + triWave N ϑ) ϑ (hψ (τ + triWave N ϑ)) h1

/-- Away from the creases the profile is continuously differentiable. -/
theorem contDiffAt_varRadius {ψ κ : ℝ → ℝ} (hκ : Continuous κ) (hψ : ∀ τ, HasDerivAt ψ (κ (ψ τ)) τ) {N : ℕ}
    {τ ϑ : ℝ} (hs : Real.sin (N * ϑ) ≠ 0) : ContDiffAt ℝ 1 (varRadius ψ N τ) ϑ :=
  ContDiffAt.comp (f := fun ϑ => τ + triWave N ϑ) ϑ (contDiff_flow hκ hψ).contDiffAt
    (contDiffAt_const.add (contDiffAt_triWave hs))

/-- The squared logarithmic slope of the profile away from its creases: `(R' / R)² = (κ R / R)²`. -/
theorem varRadius_slope_sq {ψ κ : ℝ → ℝ} (hψ : ∀ τ, HasDerivAt ψ (κ (ψ τ)) τ) {N : ℕ} (hN : 0 < N) {τ ϑ : ℝ}
    (hs : Real.sin (N * ϑ) ≠ 0) :
    (deriv (varRadius ψ N τ) ϑ / varRadius ψ N τ ϑ) ^ 2 =
      (κ (varRadius ψ N τ ϑ) / varRadius ψ N τ ϑ) ^ 2 := by
  rw [(hasDerivAt_varRadius hψ hN hs).deriv, mul_div_right_comm, mul_pow, sq_div_abs_sin _ hs, mul_one]

end Radius

end AimProofs.SurfaceLaw
