/- Copyright (C) 2026 Eric Brown -/
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.Calculus.FDeriv.Pow
import AimProofs.SurfaceLawRegion
import AimProofs.BasinsPartition
import AimProofs.BasinIntFlow

/-!
# The surface law, part 3: the Gaussian fields

The Gaussian `A exp (-a |x|²)` on coordinate space `Fin n → ℝ` is the test field of the rigidity statement. Its only
critical point is a peak at the origin, its gradient field is bounded and globally Lipschitz (it is tame), and its
gradient points along the radius. This module proves the facts about it that the counterexamples to determination and
the determination statement use.

* `gauss A a`: the field `x ↦ A exp (-(a Σᵢ xᵢ²))`.
* `gauss_contDiff`, `gauss_pos`, `gauss_tendsto_cocompact`: it is smooth, positive when `A > 0`, and tends to zero at
  infinity when `a > 0`.
* `gauss_gradient`, `gauss_egrad`: the coordinate gradient at `x` is `-2 a gauss(x) x`; the Euclidean gradient vector
  is the same multiple of `x`. `gauss_eq_norm` writes the field with the Euclidean norm.
* `gauss_criticalSet`, `gauss_peaks`: the origin is the only critical point and the only peak. The coordinate Hessian
  there is `-2 a A` times the identity (`gauss_hessian_mulVec`).
* `gauss_tame`: the gradient field is once continuously differentiable, bounded and globally Lipschitz.
* `gauss_egrad_radial`, `gauss_egrad_ne_zero`, `gauss_norm_egrad`, `gauss_exists_values`: the gradient vector is a
  negative multiple of the position vector, it is not zero off the origin, its length is `2 a gauss(x) |x|`, and every
  pair of a positive field value and a positive gradient length is attained by a Gaussian.
-/

open Filter Set
open scoped Topology Matrix NNReal

namespace AimProofs.SurfaceLaw

variable {n : ℕ}

/-- The Gaussian `A exp (-a |x|²)` on coordinate space, with `|x|²` the sum of the squares of the coordinates. -/
noncomputable def gauss (A a : ℝ) (x : Fin n → ℝ) : ℝ := A * Real.exp (-(a * ∑ i, x i ^ 2))

/-- The Gaussian is positive when its coefficient is. -/
theorem gauss_pos {A a : ℝ} (hA : 0 < A) (x : Fin n → ℝ) : 0 < gauss A a x :=
  mul_pos hA (Real.exp_pos _)

/-- The Gaussian is smooth of every order, analytic included. -/
theorem gauss_contDiff {m : WithTop ℕ∞} (A a : ℝ) : ContDiff ℝ m (gauss (n := n) A a) := by
  unfold gauss
  refine contDiff_const.mul (Real.contDiff_exp.comp (contDiff_const.mul ?_).neg)
  exact ContDiff.sum fun i _ => ((contDiff_pi.1 contDiff_id) i).pow 2

/-- The sum of squares of the coordinates has the derivative `v ↦ Σᵢ 2 xᵢ vᵢ`. -/
theorem gauss_sumSq_hasFDerivAt (x : Fin n → ℝ) :
    HasFDerivAt (fun y : Fin n → ℝ => ∑ i, y i ^ 2)
      (∑ i, (2 * x i) • (ContinuousLinearMap.proj i : (Fin n → ℝ) →L[ℝ] ℝ)) x := by
  have h : ∀ i ∈ (Finset.univ : Finset (Fin n)), HasFDerivAt (fun y : Fin n → ℝ => y i ^ 2)
      ((2 * x i) • (ContinuousLinearMap.proj i : (Fin n → ℝ) →L[ℝ] ℝ)) x := by
    intro i _
    have h1 : HasFDerivAt (fun y : Fin n → ℝ => y i)
        (ContinuousLinearMap.proj i : (Fin n → ℝ) →L[ℝ] ℝ) x := hasFDerivAt_apply i x
    have := h1.pow 2
    convert this using 1
    ext v
    simp
  exact HasFDerivAt.fun_sum h

/-- The derivative of the Gaussian: `v ↦ -a gauss(x) Σᵢ 2 xᵢ vᵢ`. -/
theorem gauss_hasFDerivAt (A a : ℝ) (x : Fin n → ℝ) :
    HasFDerivAt (gauss A a) ((-a * gauss A a x) •
      ∑ i, (2 * x i) • (ContinuousLinearMap.proj i : (Fin n → ℝ) →L[ℝ] ℝ)) x := by
  have h1 := ((gauss_sumSq_hasFDerivAt x).const_mul a).neg.exp.const_mul A
  refine (h1 : HasFDerivAt (gauss A a) _ x).congr_fderiv ?_
  ext v
  simp [gauss]
  ring

/-- The derivative of the Gaussian at `x` along `v` is `-2 a gauss(x) Σᵢ xᵢ vᵢ`. -/
theorem gauss_fderiv_apply (A a : ℝ) (x v : Fin n → ℝ) :
    fderiv ℝ (gauss A a) x v = -(2 * a) * gauss A a x * ∑ i, x i * v i := by
  rw [(gauss_hasFDerivAt A a x).fderiv]
  simp [Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  ring

/-- The coordinates of the gradient of the Gaussian: `-2 a gauss(x) xₖ`. -/
theorem gauss_gradient_apply (A a : ℝ) (x : Fin n → ℝ) (k : Fin n) :
    AimProofs.Basins.gradient (gauss A a) x k = -(2 * a) * gauss A a x * x k := by
  unfold AimProofs.Basins.gradient
  rw [gauss_fderiv_apply]
  simp [Pi.single_apply]

/-- The gradient of the Gaussian is the multiple `-2 a gauss(x)` of the position vector. -/
theorem gauss_gradient (A a : ℝ) (x : Fin n → ℝ) :
    AimProofs.Basins.gradient (gauss A a) x = (-(2 * a) * gauss A a x) • x := by
  ext k
  rw [gauss_gradient_apply]
  simp

/-- The Euclidean gradient vector of the Gaussian is the multiple `-2 a gauss(x)` of the position vector. -/
theorem gauss_egrad (A a : ℝ) (x : Fin n → ℝ) :
    egrad (gauss A a) x = (-(2 * a) * gauss A a x) • WithLp.toLp 2 x := by
  unfold egrad
  rw [gauss_gradient]
  rfl

/-- The Gaussian is a function of the Euclidean norm: `A exp (-(a |x|²))`. -/
theorem gauss_eq_norm (A a : ℝ) (x : Fin n → ℝ) :
    gauss A a x = A * Real.exp (-(a * ‖WithLp.toLp 2 x‖ ^ 2)) := by
  rw [EuclideanSpace.norm_sq_eq]
  simp [gauss]

/-- The square of the largest coordinate in absolute value is at most the sum of the squares of the coordinates. -/
theorem gauss_norm_sq_le_sum_sq (x : Fin n → ℝ) : ‖x‖ ^ 2 ≤ ∑ i, x i ^ 2 := by
  have hS : 0 ≤ ∑ i, x i ^ 2 := Finset.sum_nonneg fun i _ => sq_nonneg _
  have h : ‖x‖ ≤ Real.sqrt (∑ i, x i ^ 2) := by
    refine (pi_norm_le_iff_of_nonneg (Real.sqrt_nonneg _)).2 fun i => ?_
    rw [Real.norm_eq_abs]
    exact Real.abs_le_sqrt (Finset.single_le_sum (f := fun i => x i ^ 2) (fun j _ => sq_nonneg _)
      (Finset.mem_univ i))
  calc ‖x‖ ^ 2 ≤ Real.sqrt (∑ i, x i ^ 2) ^ 2 := pow_le_pow_left₀ (norm_nonneg _) h 2
    _ = ∑ i, x i ^ 2 := Real.sq_sqrt hS

/-- **The Gaussian vanishes at infinity.** For `a > 0` it tends to zero along the filter of complements of compact
sets. -/
theorem gauss_tendsto_cocompact (A : ℝ) {a : ℝ} (ha : 0 < a) :
    Tendsto (gauss (n := n) A a) (cocompact (Fin n → ℝ)) (𝓝 0) := by
  have hb : ∀ x : Fin n → ℝ, ‖gauss A a x‖ ≤ |A| * Real.exp (-(a * ‖x‖ ^ 2)) := by
    intro x
    rw [Real.norm_eq_abs, gauss, abs_mul, abs_of_pos (Real.exp_pos _)]
    refine mul_le_mul_of_nonneg_left (Real.exp_le_exp.2 ?_) (abs_nonneg _)
    have := gauss_norm_sq_le_sum_sq x
    nlinarith
  have h1 : Tendsto (fun x : Fin n → ℝ => ‖x‖) (cocompact (Fin n → ℝ)) atTop := tendsto_norm_cocompact_atTop
  have h2 : Tendsto (fun x : Fin n → ℝ => ‖x‖ ^ 2) (cocompact (Fin n → ℝ)) atTop :=
    (tendsto_pow_atTop two_ne_zero).comp h1
  have h3 : Tendsto (fun x : Fin n → ℝ => a * ‖x‖ ^ 2) (cocompact (Fin n → ℝ)) atTop := h2.const_mul_atTop ha
  have h4 : Tendsto (fun x : Fin n → ℝ => -(a * ‖x‖ ^ 2)) (cocompact (Fin n → ℝ)) atBot :=
    tendsto_neg_atTop_atBot.comp h3
  have h5 := (Real.tendsto_exp_atBot.comp h4).const_mul |A|
  rw [mul_zero] at h5
  exact squeeze_zero_norm hb h5

/-- **The origin is the only critical point of the Gaussian where it is positive.** -/
theorem gauss_criticalSet {A a : ℝ} (hA : 0 < A) (ha : 0 < a) :
    AimProofs.Basins.criticalSet (gauss (n := n) A a) = {0} := by
  ext p
  rw [Set.mem_singleton_iff]
  constructor
  · rintro ⟨h1, h2⟩
    rw [gauss_gradient] at h1
    have hc : -(2 * a) * gauss A a p ≠ 0 :=
      mul_ne_zero (neg_ne_zero.2 (mul_ne_zero two_ne_zero ha.ne')) h2.ne'
    exact (smul_eq_zero.1 h1).resolve_left hc
  · rintro rfl
    refine ⟨?_, gauss_pos hA 0⟩
    rw [gauss_gradient, smul_zero]

/-- The set of critical points of the Gaussian where it is positive is countable. -/
theorem gauss_criticalSet_countable {A a : ℝ} (hA : 0 < A) (ha : 0 < a) :
    (AimProofs.Basins.criticalSet (gauss (n := n) A a)).Countable := by
  rw [gauss_criticalSet hA ha]
  exact Set.countable_singleton 0

/-- **The coordinate Hessian of the Gaussian at the origin is `-2 a A` times the identity.** -/
theorem gauss_hessian_mulVec (A a : ℝ) (v : Fin n → ℝ) :
    AimProofs.Basins.hessian (gauss A a) 0 *ᵥ v = (-(2 * a) * A) • v := by
  rw [← AimProofs.Basins.fderiv_gradient]
  have hV : AimProofs.Basins.gradient (gauss (n := n) A a) = fun x => (-(2 * a) * gauss A a x) • x :=
    funext (gauss_gradient A a)
  have h : HasFDerivAt (fun x : Fin n → ℝ => (-(2 * a) * gauss A a x) • x)
      ((-(2 * a) * gauss (n := n) A a 0) • ContinuousLinearMap.id ℝ (Fin n → ℝ)) 0 := by
    have := ((gauss_hasFDerivAt A a 0).const_mul (-(2 * a))).smul (hasFDerivAt_id (0 : Fin n → ℝ))
    refine (this : HasFDerivAt (fun x : Fin n → ℝ => (-(2 * a) * gauss A a x) • x) _ 0).congr_fderiv ?_
    ext w
    simp
  rw [hV, h.fderiv]
  simp [gauss]

/-- **The origin is a peak of the Gaussian**: it is a critical point where the Gaussian is positive, and no direction
has positive curvature there. -/
theorem gauss_zero_mem_peaks {A a : ℝ} (hA : 0 < A) (ha : 0 < a) :
    (0 : Fin n → ℝ) ∈ AimProofs.Basins.peaks (gauss A a) := by
  have hmem : (0 : Fin n → ℝ) ∈ AimProofs.Basins.criticalSet (gauss A a) := by
    rw [gauss_criticalSet hA ha]
    rfl
  refine ⟨hmem, ?_⟩
  rintro ⟨v, hv⟩
  rw [gauss_hessian_mulVec, dotProduct_smul, smul_eq_mul] at hv
  have h0 : 0 ≤ v ⬝ᵥ v := Finset.sum_nonneg fun i _ => mul_self_nonneg (v i)
  have hc : -(2 * a) * A ≤ 0 := by nlinarith
  nlinarith

/-- **The Gaussian has one peak, the origin.** -/
theorem gauss_peaks {A a : ℝ} (hA : 0 < A) (ha : 0 < a) :
    AimProofs.Basins.peaks (gauss (n := n) A a) = {0} := by
  ext p
  constructor
  · intro hp
    have : p ∈ AimProofs.Basins.criticalSet (gauss (n := n) A a) := hp.1
    rwa [gauss_criticalSet hA ha] at this
  · intro hp
    rw [Set.mem_singleton_iff] at hp
    rw [hp]
    exact gauss_zero_mem_peaks hA ha

/-- For every real `u`, `u exp (-u) ≤ 1`. -/
theorem gauss_mul_exp_neg_le_one (u : ℝ) : u * Real.exp (-u) ≤ 1 := by
  have h1 : u + 1 ≤ Real.exp u := Real.add_one_le_exp u
  have h2 : 0 < Real.exp (-u) := Real.exp_pos _
  have h3 : Real.exp u * Real.exp (-u) = 1 := by rw [← Real.exp_add, add_neg_cancel, Real.exp_zero]
  nlinarith

/-- The product of the absolute values of two coordinates is at most the sum of the squares of all coordinates. -/
theorem gauss_abs_mul_abs_le (x : Fin n → ℝ) (i j : Fin n) : |x i| * |x j| ≤ ∑ k, x k ^ 2 := by
  have hi : x i ^ 2 ≤ ∑ k, x k ^ 2 :=
    Finset.single_le_sum (f := fun k => x k ^ 2) (fun k _ => sq_nonneg _) (Finset.mem_univ i)
  have hj : x j ^ 2 ≤ ∑ k, x k ^ 2 :=
    Finset.single_le_sum (f := fun k => x k ^ 2) (fun k _ => sq_nonneg _) (Finset.mem_univ j)
  nlinarith [sq_nonneg (|x i| - |x j|), sq_abs (x i), sq_abs (x j), abs_nonneg (x i), abs_nonneg (x j)]

/-- The gradient field of the Gaussian is bounded: no coordinate exceeds `A (a + 1)`. -/
theorem gauss_field_bound {A a : ℝ} (hA : 0 < A) (ha : 0 < a) (x : Fin n → ℝ) :
    ‖AimProofs.Basins.gradient (gauss A a) x‖ ≤ A * (a + 1) := by
  rw [gauss_gradient]
  refine (pi_norm_le_iff_of_nonneg (by positivity)).2 fun i => ?_
  set s : ℝ := ∑ k, x k ^ 2 with hs
  have hs0 : 0 ≤ s := Finset.sum_nonneg fun k _ => sq_nonneg _
  have hxi : |x i| ≤ (1 + s) / 2 := by
    have h1 : x i ^ 2 ≤ s :=
      Finset.single_le_sum (f := fun k => x k ^ 2) (fun k _ => sq_nonneg _) (Finset.mem_univ i)
    nlinarith [sq_nonneg (|x i| - 1), sq_abs (x i)]
  set E : ℝ := Real.exp (-(a * s)) with hE
  have hE0 : 0 < E := Real.exp_pos _
  have hE1 : E ≤ 1 := Real.exp_le_one_iff.2 (by nlinarith)
  have hu : a * s * E ≤ 1 := gauss_mul_exp_neg_le_one (a * s)
  have hg : gauss A a x = A * E := rfl
  rw [Pi.smul_apply, smul_eq_mul, Real.norm_eq_abs, hg]
  simp only [abs_mul, abs_neg, abs_of_pos hA, abs_of_pos hE0, abs_two, abs_of_pos ha]
  calc 2 * a * (A * E) * |x i| ≤ 2 * a * (A * E) * ((1 + s) / 2) := by
        apply mul_le_mul_of_nonneg_left hxi
        positivity
    _ = a * A * E + A * (a * s * E) := by ring
    _ ≤ a * A * 1 + A * 1 := by
        apply add_le_add
        · exact mul_le_mul_of_nonneg_left hE1 (by positivity)
        · exact mul_le_mul_of_nonneg_left hu hA.le
    _ = A * (a + 1) := by ring

/-- The derivative of the gradient field of the Gaussian, as a sum of a multiple of the identity and a rank-one
map. -/
theorem gauss_field_hasFDerivAt (A a : ℝ) (x : Fin n → ℝ) :
    HasFDerivAt (AimProofs.Basins.gradient (gauss A a))
      ((-(2 * a) * gauss A a x) • ContinuousLinearMap.id ℝ (Fin n → ℝ) +
        (-(2 * a) • fderiv ℝ (gauss A a) x).smulRight x) x := by
  have hV : AimProofs.Basins.gradient (gauss (n := n) A a) = fun x => (-(2 * a) * gauss A a x) • x :=
    funext (gauss_gradient A a)
  rw [hV]
  have hg : HasFDerivAt (gauss A a) (fderiv ℝ (gauss A a) x) x :=
    ((gauss_contDiff A a : ContDiff ℝ 1 (gauss (n := n) A a)).differentiable one_ne_zero x).hasFDerivAt
  exact (hg.const_mul (-(2 * a))).smul (hasFDerivAt_id x)

/-- The derivative of the gradient field of the Gaussian at `x` along `v`. -/
theorem gauss_field_fderiv_apply (A a : ℝ) (x v : Fin n → ℝ) :
    fderiv ℝ (AimProofs.Basins.gradient (gauss A a)) x v =
      (-(2 * a) * gauss A a x) • v + (-(2 * a) * fderiv ℝ (gauss A a) x v) • x := by
  rw [(gauss_field_hasFDerivAt A a x).fderiv]
  simp

/-- The derivative of the gradient field of the Gaussian has operator norm at most `2 a A (1 + 2 n)` for the
supremum norm on coordinate space. -/
theorem gauss_field_fderiv_bound {A a : ℝ} (hA : 0 < A) (ha : 0 < a) (x v : Fin n → ℝ) :
    ‖fderiv ℝ (AimProofs.Basins.gradient (gauss A a)) x v‖ ≤ 2 * a * A * (1 + 2 * n) * ‖v‖ := by
  rw [gauss_field_fderiv_apply, gauss_fderiv_apply]
  refine (pi_norm_le_iff_of_nonneg (by positivity)).2 fun i => ?_
  set s : ℝ := ∑ k, x k ^ 2 with hs
  set S : ℝ := ∑ j, x j * v j with hS
  have hs0 : 0 ≤ s := Finset.sum_nonneg fun k _ => sq_nonneg _
  set E : ℝ := Real.exp (-(a * s)) with hE
  have hE0 : 0 < E := Real.exp_pos _
  have hE1 : E ≤ 1 := Real.exp_le_one_iff.2 (by nlinarith)
  have hu : a * s * E ≤ 1 := gauss_mul_exp_neg_le_one (a * s)
  have hg : gauss A a x = A * E := rfl
  have hvi : |v i| ≤ ‖v‖ := by
    have := norm_le_pi_norm v i
    rwa [Real.norm_eq_abs] at this
  have hv0 : 0 ≤ ‖v‖ := norm_nonneg v
  have hSx : |S| * |x i| ≤ n * s * ‖v‖ := by
    calc |S| * |x i| ≤ (∑ j, |x j * v j|) * |x i| :=
          mul_le_mul_of_nonneg_right (Finset.abs_sum_le_sum_abs _ _) (abs_nonneg _)
      _ = ∑ j, |x i| * |x j| * |v j| := by
          rw [Finset.sum_mul]
          refine Finset.sum_congr rfl fun j _ => ?_
          rw [abs_mul]
          ring
      _ ≤ ∑ _j : Fin n, s * ‖v‖ := by
          refine Finset.sum_le_sum fun j _ => ?_
          have hj : |v j| ≤ ‖v‖ := by
            have := norm_le_pi_norm v j
            rwa [Real.norm_eq_abs] at this
          exact mul_le_mul (gauss_abs_mul_abs_le x i j) hj (abs_nonneg _) hs0
      _ = n * s * ‖v‖ := by
          rw [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
          ring
  have e1 : (-(2 * a) * gauss A a x) • v + (-(2 * a) * (-(2 * a) * gauss A a x * S)) • x =
      fun k => -(2 * a * A * E) * v k + (4 * a ^ 2 * A * E) * (S * x k) := by
    funext k
    rw [hg]
    simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul]
    ring
  rw [e1, Real.norm_eq_abs]
  calc |-(2 * a * A * E) * v i + (4 * a ^ 2 * A * E) * (S * x i)|
      ≤ |-(2 * a * A * E) * v i| + |(4 * a ^ 2 * A * E) * (S * x i)| := abs_add_le _ _
    _ = 2 * a * A * E * |v i| + 4 * a ^ 2 * A * E * (|S| * |x i|) := by
        have h1 : |-(2 * a * A * E) * v i| = 2 * a * A * E * |v i| := by
          rw [abs_mul, abs_neg, abs_of_pos (by positivity : 0 < 2 * a * A * E)]
        have h2 : |(4 * a ^ 2 * A * E) * (S * x i)| = 4 * a ^ 2 * A * E * (|S| * |x i|) := by
          rw [abs_mul (4 * a ^ 2 * A * E), abs_of_pos (by positivity : 0 < 4 * a ^ 2 * A * E), abs_mul S]
        rw [h1, h2]
    _ ≤ 2 * a * A * E * ‖v‖ + 4 * a ^ 2 * A * E * (n * s * ‖v‖) :=
        add_le_add (mul_le_mul_of_nonneg_left hvi (by positivity))
          (mul_le_mul_of_nonneg_left hSx (by positivity))
    _ = 2 * a * A * E * ‖v‖ + 4 * a * n * A * (a * s * E) * ‖v‖ := by ring
    _ ≤ 2 * a * A * 1 * ‖v‖ + 4 * a * n * A * 1 * ‖v‖ := by
        have h1 : 2 * a * A * E * ‖v‖ ≤ 2 * a * A * 1 * ‖v‖ :=
          mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hE1 (by positivity)) hv0
        have h2 : 4 * a * n * A * (a * s * E) * ‖v‖ ≤ 4 * a * n * A * 1 * ‖v‖ :=
          mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_left hu (by positivity)) hv0
        exact add_le_add h1 h2
    _ = 2 * a * A * (1 + 2 * n) * ‖v‖ := by ring

/-- **The gradient field of the Gaussian is tame**: once continuously differentiable, bounded, and Lipschitz on
all of coordinate space. -/
theorem gauss_tame {A a : ℝ} (hA : 0 < A) (ha : 0 < a) :
    AimProofs.BasinInt.Tame (AimProofs.Basins.gradient (gauss (n := n) A a)) := by
  have hsm : ContDiff ℝ 1 (AimProofs.Basins.gradient (gauss (n := n) A a)) :=
    AimProofs.Basins.contDiff_gradient (gauss_contDiff A a)
  refine ⟨hsm, ⟨A * (a + 1), gauss_field_bound hA ha⟩, ⟨Real.toNNReal (2 * a * A * (1 + 2 * n)), ?_⟩⟩
  refine lipschitzWith_of_nnNorm_fderiv_le (hsm.differentiable one_ne_zero) fun x => ?_
  rw [← NNReal.coe_le_coe, coe_nnNorm, Real.coe_toNNReal _ (by positivity)]
  exact ContinuousLinearMap.opNorm_le_bound _ (by positivity) (gauss_field_fderiv_bound hA ha x)

/-- **The gradient vector of the Gaussian is a negative multiple of the position vector.** -/
theorem gauss_egrad_radial {A a : ℝ} (hA : 0 < A) (ha : 0 < a) (x : Fin n → ℝ) :
    ∃ c : ℝ, c < 0 ∧ egrad (gauss A a) x = c • WithLp.toLp 2 x := by
  have hg := gauss_pos (a := a) hA x
  refine ⟨-(2 * a) * gauss A a x, ?_, gauss_egrad A a x⟩
  have : 0 < 2 * a * gauss A a x := by positivity
  linarith

/-- The gradient vector of the Gaussian is not zero off the origin. -/
theorem gauss_egrad_ne_zero {A a : ℝ} (hA : 0 < A) (ha : 0 < a) {x : Fin n → ℝ} (hx : x ≠ 0) :
    egrad (gauss A a) x ≠ 0 := by
  obtain ⟨c, hc, h⟩ := gauss_egrad_radial hA ha x
  rw [h]
  refine smul_ne_zero hc.ne ?_
  intro h0
  apply hx
  have : WithLp.toLp 2 x = WithLp.toLp 2 (0 : Fin n → ℝ) := by simpa using h0
  exact WithLp.toLp_injective 2 this

/-- The Euclidean length of the gradient vector of the Gaussian is `2 a gauss(x) |x|`. -/
theorem gauss_norm_egrad {A a : ℝ} (hA : 0 < A) (ha : 0 < a) (x : Fin n → ℝ) :
    ‖egrad (gauss A a) x‖ = 2 * a * gauss A a x * ‖WithLp.toLp 2 x‖ := by
  rw [gauss_egrad, norm_smul, Real.norm_eq_abs, abs_mul, abs_neg, abs_of_pos (by positivity : 0 < 2 * a),
    abs_of_pos (gauss_pos (a := a) hA x)]

/-- The Euclidean norm of a coordinate vector with one nonzero entry is the absolute value of that entry. -/
theorem gauss_norm_toLp_single (i : Fin n) (r : ℝ) : ‖WithLp.toLp 2 (Pi.single i r : Fin n → ℝ)‖ = |r| := by
  have : WithLp.toLp 2 (Pi.single i r : Fin n → ℝ) = EuclideanSpace.single i r := rfl
  rw [this, PiLp.norm_single, Real.norm_eq_abs]

/-- **Every pair of values is attained.** In positive dimension, for every `a > 0`, every field value `s > 0` and every
gradient length `γ > 0`, some coefficient `A > 0` gives a Gaussian that takes the value `s` at a point of Euclidean
norm `γ / (2 a s)`, where its gradient vector has length `γ`. -/
theorem gauss_exists_values {a : ℝ} (ha : 0 < a) (hn : 0 < n) {s γ : ℝ} (hs : 0 < s) (hγ : 0 < γ) :
    ∃ A : ℝ, 0 < A ∧ ∃ x : Fin n → ℝ, ‖WithLp.toLp 2 x‖ = γ / (2 * a * s) ∧ gauss A a x = s ∧
      ‖egrad (gauss A a) x‖ = γ := by
  set r : ℝ := γ / (2 * a * s) with hr
  have hr0 : 0 < r := by positivity
  have hA : 0 < s * Real.exp (a * r ^ 2) := by positivity
  have hnorm : ‖WithLp.toLp 2 (Pi.single (⟨0, hn⟩ : Fin n) r : Fin n → ℝ)‖ = r := by
    rw [gauss_norm_toLp_single, abs_of_pos hr0]
  have hx : gauss (s * Real.exp (a * r ^ 2)) a (Pi.single (⟨0, hn⟩ : Fin n) r) = s := by
    rw [gauss_eq_norm, hnorm, mul_assoc, ← Real.exp_add]
    simp
  refine ⟨s * Real.exp (a * r ^ 2), hA, Pi.single ⟨0, hn⟩ r, hnorm, hx, ?_⟩
  rw [gauss_norm_egrad hA ha, hx, hnorm, hr]
  field_simp

end AimProofs.SurfaceLaw
