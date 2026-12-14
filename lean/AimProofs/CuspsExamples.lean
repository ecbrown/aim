/- Copyright (C) 2026 Eric Brown -/
/-
Slater-type functions satisfy the classes of the other files; the dominance condition for a nucleus to attract;
the hydrogen 1s orbital in the Coulomb potential; and a two-centre Slater sum, whose two nuclear atoms partition
space.

The two-centre sum is a mathematical density, not the density of a solution of any wave equation.
Departure from the approved default (`POSTULATES.md` C4, C5): point nuclei.

Register entries: C4, C6, E3, F1, F3.
-/
import AimProofs.CuspsFlow
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Sqrt

open Complex MeasureTheory Filter Set Metric Matrix
open scoped Topology
open AimProofs.Open (boxFlux)
open AimProofs.Core
open AimProofs.Basins

namespace AimProofs.Cusps

variable {n : ℕ} {S : Finset (Pt n)} {β ζ : ℝ} {p : Pt n}

/-! ### Enlarging the set of singular points -/

theorem singBound_of_enlarge {E : Type*} [NormedAddCommGroup E] {T : Finset (Pt n)} {α : ℝ} {f : Pt n → E}
    (h : SingBound T α f) (hα : 0 ≤ α) (cont : ∀ x, x ∉ T → ContinuousAt f x) : SingBound S α f := by
  intro q _
  by_cases hq : q ∈ T
  · exact h q hq
  have : SingBound {q} 0 f := SingBound.of_continuous fun r hr => by
    rw [Finset.mem_singleton.1 hr]
    exact cont q hq
  exact (this.weaken hα) q (Finset.mem_singleton_self q)

theorem Singular.enlarge {T : Finset (Pt n)} {ρ : Pt n → ℝ} (h : Singular T β ρ) (sub : T ⊆ S) (hβ : 0 ≤ β) :
    Singular S β ρ := by
  have out : ∀ x, x ∉ S → x ∉ T := fun x hx c => hx (sub c)
  refine ⟨fun x hx => h.smooth x (out x hx), fun i => ?_, fun i j => ?_⟩
  · exact singBound_of_enlarge (h.grad i) hβ fun x hx => (h.contDiffAt_grad hx i).continuousAt
  · exact singBound_of_enlarge (h.hess i j) (by linarith) fun x hx =>
      (contDiffAt_pd (m := 0) (h.contDiffAt_grad hx j) (by norm_num) i).continuousAt

theorem SingBound.norm {E : Type*} [NormedAddCommGroup E] {α : ℝ} {f : Pt n → E} (h : SingBound S α f) :
    SingBound S α (fun x => ‖f x‖) :=
  h.of_le 1 zero_le_one fun x _ => by rw [norm_norm, one_mul]

/-! ### One Slater function -/

/-- `exp (-ζ |x - p|)`. -/
noncomputable def slater (p : Pt n) (ζ : ℝ) (x : Pt n) : ℝ := Real.exp (-ζ * rad p x)

theorem contDiffAt_rad {x : Pt n} (hx : x ≠ p) {m : WithTop ℕ∞} : ContDiffAt ℝ m (rad p) x :=
  (contDiff_sqDist p).contDiffAt.sqrt (sumSq_sub_pos hx).ne'

theorem contDiffAt_slater {x : Pt n} (hx : x ≠ p) {m : WithTop ℕ∞} : ContDiffAt ℝ m (slater p ζ) x :=
  (contDiffAt_const.mul (contDiffAt_rad hx)).exp

theorem continuous_slater (p : Pt n) (ζ : ℝ) : Continuous (slater p ζ) :=
  Real.continuous_exp.comp (continuous_const.mul (continuous_rad p))

theorem differentiableAt_rad {x : Pt n} (hx : x ≠ p) : DifferentiableAt ℝ (rad p) x :=
  (contDiffAt_rad hx (m := 1)).differentiableAt one_ne_zero

theorem pd_rad {x : Pt n} (hx : x ≠ p) (i : Fin (n + 1)) : pd i (rad p) x = (x i - p i) / rad p x := by
  have s : DifferentiableAt ℝ (sqDist p) x := (contDiff_sqDist p (m := 1)).differentiable one_ne_zero x
  have h := (s.hasFDerivAt.sqrt (sumSq_sub_pos hx).ne').fderiv
  change fderiv ℝ (fun y => Real.sqrt (sqDist p y)) x (Pi.single i 1) = _
  rw [h]
  change (1 / (2 * Real.sqrt (sqDist p x))) * pd i (sqDist p) x = _
  rw [pd_sqDist, show Real.sqrt (sqDist p x) = rad p x from rfl]
  have := (rad_pos hx).ne'
  field_simp

theorem pd_slater {x : Pt n} (hx : x ≠ p) (i : Fin (n + 1)) :
    pd i (slater p ζ) x = -ζ * ((x i - p i) / rad p x) * slater p ζ x := by
  have dr := differentiableAt_rad hx
  have h := ((dr.const_mul (-ζ)).hasFDerivAt.exp).fderiv
  unfold pd slater
  rw [h, fderiv_const_mul dr]
  change Real.exp (-ζ * rad p x) * (-ζ * pd i (rad p) x) = _
  rw [pd_rad hx]
  ring

theorem pd_pd_slater {x : Pt n} (hx : x ≠ p) (i j : Fin (n + 1)) :
    pd i (pd j (slater p ζ)) x
      = (ζ ^ 2 * ((x i - p i) * (x j - p j) / rad p x ^ 2)
          - ζ * ((if j = i then 1 else 0) / rad p x - (x i - p i) * (x j - p j) / rad p x ^ 3))
        * slater p ζ x := by
  have r0 := (rad_pos hx).ne'
  have ev : pd j (slater p ζ) =ᶠ[𝓝 x] fun y => -ζ * ((y j - p j) * (rad p y)⁻¹ * slater p ζ y) := by
    filter_upwards [isOpen_ne.mem_nhds hx] with y hy
    rw [pd_slater hy]
    ring
  have dr := differentiableAt_rad hx
  have di : DifferentiableAt ℝ (fun y => (rad p y)⁻¹) x := dr.inv r0
  have pinv : pd i (fun y => (rad p y)⁻¹) x = -((x i - p i) / rad p x) / rad p x ^ 2 := by
    have h := (hasDerivAt_inv r0).comp_hasFDerivAt x dr.hasFDerivAt
    unfold pd
    rw [show (fun y => (rad p y)⁻¹) = Inv.inv ∘ rad p from rfl, h.fderiv]
    change -(rad p x ^ 2)⁻¹ * pd i (rad p) x = _
    rw [pd_rad hx]
    ring
  have dc : DifferentiableAt ℝ (fun y : Pt n => y j - p j) x :=
    ((contDiff_coord j (m := 1)).differentiable one_ne_zero x).sub_const _
  have pc : pd i (fun y : Pt n => y j - p j) x = if j = i then 1 else 0 := by
    unfold pd
    rw [fderiv_sub_const,
      show (fun y : Pt n => y j) = ⇑(ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin (n + 1) => ℝ) j) from rfl,
      ContinuousLinearMap.fderiv]
    simp [Pi.single_apply]
  have dm : DifferentiableAt ℝ (fun y : Pt n => (y j - p j) * (rad p y)⁻¹) x := dc.mul di
  have ds : DifferentiableAt ℝ (slater p ζ) x := (contDiffAt_slater hx (m := 1)).differentiableAt one_ne_zero
  have dp : DifferentiableAt ℝ (fun y : Pt n => (y j - p j) * (rad p y)⁻¹ * slater p ζ y) x := dm.mul ds
  rw [pd_congr ev, pd_const_mul dp, pd_mul dm ds, pd_mul dc di, pc, pinv, pd_slater hx]
  field_simp
  ring

theorem abs_coord_div_rad {x : Pt n} (hx : x ≠ p) (i : Fin (n + 1)) : |(x i - p i) / rad p x| ≤ 1 := by
  rw [abs_div, abs_of_pos (rad_pos hx), div_le_one (rad_pos hx)]
  exact abs_sub_le_rad p x i

/-- A Slater function belongs to the cusp class with its centre as the one singular point. -/
theorem singular_slater (p : Pt n) (ζ : ℝ) : Singular {p} 0 (slater p ζ) := by
  have out : ∀ x : Pt n, x ∉ ({p} : Finset (Pt n)) → x ≠ p := fun x h c => h (Finset.mem_singleton.2 c)
  have sb : SingBound {p} 0 (slater p ζ) := SingBound.of_continuous fun _ _ => (continuous_slater p ζ).continuousAt
  refine ⟨fun x hx => contDiffAt_slater (out x hx), fun i => ?_, fun i j => ?_⟩
  · refine sb.of_le |ζ| (abs_nonneg _) fun x hx => ?_
    rw [pd_slater (out x hx), norm_mul, norm_mul, norm_neg, Real.norm_eq_abs, Real.norm_eq_abs]
    exact mul_le_mul_of_nonneg_right (mul_le_of_le_one_right (abs_nonneg _) (abs_coord_div_rad (out x hx) i))
      (norm_nonneg _)
  · rw [zero_add]
    have first : SingBound {p} 1 (fun x => ζ ^ 2 * slater p ζ x) :=
      (sb.const_mul (ζ ^ 2)).weaken zero_le_one
    have second : SingBound {p} 1 (fun x => 2 * |ζ| * (slater p ζ x * rad p x ^ (-1 : ℝ))) := by
      have inv : SingBound {p} 1 (fun x => rad p x ^ (-1 : ℝ)) := by
        intro q hq
        rw [Finset.mem_singleton.1 hq]
        refine ⟨1, Eventually.of_forall fun x => ?_⟩
        rw [one_mul, Real.norm_of_nonneg (Real.rpow_nonneg (rad_nonneg _ _) _)]
      have := sb.mul inv
      rw [zero_add] at this
      exact this.const_mul (2 * |ζ|)
    refine (first.norm.add second.norm).of_le 1 zero_le_one fun x hx => ?_
    have ne := out x hx
    have r := rad_pos ne
    have s : 0 < slater p ζ x := Real.exp_pos _
    rw [pd_pd_slater ne, one_mul,
      Real.norm_of_nonneg (show (0:ℝ) ≤ ‖ζ ^ 2 * slater p ζ x‖ + ‖2 * |ζ| * (slater p ζ x * rad p x ^ (-1 : ℝ))‖
        by positivity),
      Real.norm_of_nonneg (show (0:ℝ) ≤ ζ ^ 2 * slater p ζ x by positivity),
      Real.norm_of_nonneg (show (0:ℝ) ≤ 2 * |ζ| * (slater p ζ x * rad p x ^ (-1 : ℝ)) from
        mul_nonneg (by positivity) (mul_nonneg s.le (Real.rpow_nonneg r.le _))),
      Real.rpow_neg_one, Real.norm_eq_abs, abs_mul, abs_of_pos s]
    have ai := abs_coord_div_rad ne i
    have aj := abs_coord_div_rad ne j
    have pr : |(x i - p i) / rad p x * ((x j - p j) / rad p x)| ≤ 1 := by
      rw [abs_mul]
      exact mul_le_one₀ ai (abs_nonneg _) aj
    have e1 : (x i - p i) * (x j - p j) / rad p x ^ 2
        = (x i - p i) / rad p x * ((x j - p j) / rad p x) := by
      field_simp
    have e2 : (if j = i then (1:ℝ) else 0) / rad p x - (x i - p i) * (x j - p j) / rad p x ^ 3
        = ((if j = i then (1:ℝ) else 0) - (x i - p i) / rad p x * ((x j - p j) / rad p x)) * (rad p x)⁻¹ := by
      field_simp
    have d : |(if j = i then (1:ℝ) else 0) - (x i - p i) / rad p x * ((x j - p j) / rad p x)| ≤ 2 := by
      refine (abs_sub _ _).trans ?_
      have : |(if j = i then (1:ℝ) else 0)| ≤ 1 := by split_ifs <;> norm_num
      linarith
    rw [e1, e2]
    have A : |ζ ^ 2 * ((x i - p i) / rad p x * ((x j - p j) / rad p x))| ≤ ζ ^ 2 := by
      rw [abs_mul, abs_of_nonneg (sq_nonneg ζ)]
      exact mul_le_of_le_one_right (sq_nonneg _) pr
    have B : |ζ * (((if j = i then (1:ℝ) else 0) - (x i - p i) / rad p x * ((x j - p j) / rad p x))
        * (rad p x)⁻¹)| ≤ 2 * |ζ| * (rad p x)⁻¹ := by
      rw [abs_mul, abs_mul, abs_of_pos (inv_pos.2 r)]
      have := mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_right d (inv_pos.2 r).le) (abs_nonneg ζ)
      linarith
    refine (mul_le_mul_of_nonneg_right ((abs_sub _ _).trans (add_le_add A B)) s.le).trans (le_of_eq ?_)
    ring

theorem rad_ge_dist (p x : Pt n) : dist x p ≤ rad p x := by
  refine (dist_pi_le_iff (rad_nonneg p x)).2 fun k => ?_
  rw [Real.dist_eq]
  exact abs_sub_le_rad p x k

theorem tendsto_slater (p : Pt n) (hζ : 0 < ζ) : Tendsto (slater p ζ) (cocompact (Pt n)) (𝓝 0) := by
  have far : Tendsto (rad p) (cocompact (Pt n)) atTop :=
    tendsto_atTop_mono (rad_ge_dist p) (tendsto_dist_right_cocompact_atTop p)
  have := Real.tendsto_exp_atBot.comp (far.const_mul_atTop_of_neg (neg_neg_of_pos hζ))
  exact this

/-! ### Sums of Slater functions -/

/-- `Σ_A c_A exp (-2 ζ_A |x - R_A|)`. -/
noncomputable def slaterSum {I : Type*} [Fintype I] (c ζ : I → ℝ) (R : I → Pt n) (x : Pt n) : ℝ :=
  ∑ A, c A * slater (R A) (2 * ζ A) x

/-- Every finite Slater sum whose centres are listed in `S` belongs to the cusp class. -/
theorem singular_slaterSum {I : Type*} [Fintype I] (c ζ : I → ℝ) (R : I → Pt n) (h : ∀ A, R A ∈ S) :
    Singular S 0 (slaterSum c ζ R) :=
  Singular.sum_const_mul c fun A =>
    (singular_slater (R A) (2 * ζ A)).enlarge (Finset.singleton_subset_iff.2 (h A)) le_rfl

/-! ### When does a nucleus attract? -/

theorem sum_mul_le_sqrt (u v : Fin (n + 1) → ℝ) :
    ∑ k, u k * v k ≤ Real.sqrt (∑ k, u k ^ 2) * Real.sqrt (∑ k, v k ^ 2) :=
  Real.sum_mul_le_sqrt_mul_sqrt Finset.univ u v

/-- **A Slater cusp dominates a smooth background** when `|∇g(p)| < ζ c`: the nucleus of
`c exp(-ζ r) + g` then satisfies the dominance condition.

Hypotheses: `hg` is F1; `small` is the dominance of the cusp over the background. Register: F1. -/
theorem dominantCusp_of_slater {ρ g : Pt n → ℝ} {c : ℝ} (e : ∀ x, ρ x = c * slater p ζ x + g x)
    (hg : ContDiffAt ℝ 1 g p) (small : Real.sqrt (∑ k, pd k g p ^ 2) < ζ * c) :
    ∃ c' : ℝ, DominantCusp ρ p c' := by
  set b := Real.sqrt (∑ k, pd k g p ^ 2) with hb
  set c' := (ζ * c - b) / 2 with hc'
  have c'0 : 0 < c' := half_pos (sub_pos.2 small)
  refine ⟨c', c'0, ?_⟩
  have cont : ContinuousAt (fun x => ζ * c * slater p ζ x - Real.sqrt (∑ k, pd k g x ^ 2)) p := by
    refine (continuousAt_const.mul (continuous_slater p ζ).continuousAt).sub
      (Real.continuous_sqrt.continuousAt.comp (tendsto_finsetSum _ fun k _ => ?_))
    exact ((contDiffAt_pd (m := 0) hg (by norm_num) k).continuousAt).pow 2
  have val : ζ * c * slater p ζ p - Real.sqrt (∑ k, pd k g p ^ 2) = ζ * c - b := by
    rw [slater, rad_self, mul_zero, Real.exp_zero, mul_one]
  have big : ∀ᶠ x in 𝓝 p, c' < ζ * c * slater p ζ x - Real.sqrt (∑ k, pd k g x ^ 2) :=
    cont.eventually_const_lt (by
      change c' < ζ * c * slater p ζ p - Real.sqrt (∑ k, pd k g p ^ 2)
      rw [val]
      exact half_lt_self (sub_pos.2 small))
  have dg : ∀ᶠ x in 𝓝 p, DifferentiableAt ℝ g x :=
    eventually_differentiableAt hg (le_refl 1)
  filter_upwards [(big.and dg).filter_mono nhdsWithin_le_nhds, self_mem_nhdsWithin] with x ⟨h1, h2⟩ (ne : x ≠ p)
  have r := rad_pos ne
  have ds : DifferentiableAt ℝ (slater p ζ) x := (contDiffAt_slater ne (m := 1)).differentiableAt one_ne_zero
  have grad : ∀ k, pd k ρ x = c * (-ζ * ((x k - p k) / rad p x) * slater p ζ x) + pd k g x := by
    intro k
    rw [show ρ = fun y => c * slater p ζ y + g y from funext e, pd_add (ds.const_mul _) h2, pd_const_mul ds,
      pd_slater ne]
  have radial : ∑ k, (x k - p k) / rad p x * (x k - p k) = rad p x := by
    have : ∑ k, (x k - p k) / rad p x * (x k - p k) = sqDist p x / rad p x := by
      rw [sqDist, Finset.sum_div]
      exact Finset.sum_congr rfl fun k _ => by ring
    rw [this, sqDist_eq_rad_sq]
    field_simp
  have split : ∑ k, pd k ρ x * (x k - p k)
      = -(ζ * c * slater p ζ x) * rad p x + ∑ k, pd k g x * (x k - p k) := by
    conv_rhs => rw [← radial]
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [grad]
    ring
  have cs : ∑ k, pd k g x * (x k - p k) ≤ Real.sqrt (∑ k, pd k g x ^ 2) * rad p x :=
    sum_mul_le_sqrt _ _
  rw [split]
  have := mul_le_mul_of_nonneg_right h1.le r.le
  nlinarith

/-- **Without dominance the nucleus need not be a maximum**: if `|∇g(p)| > ζ c`, the density
`c exp(-ζ r) + g` takes values above its value at `p` arbitrarily close to `p`, although it has a cusp there.

Hypotheses: `hg` is F1; `big` is the reverse of dominance. Register: F1. -/
theorem not_isLocalMax_of_slater {ρ g : Pt n → ℝ} {c : ℝ} (e : ∀ x, ρ x = c * slater p ζ x + g x)
    (hg : ContDiffAt ℝ 1 g p) (hζ : 0 ≤ ζ * c) (big : ζ * c < Real.sqrt (∑ k, pd k g p ^ 2)) :
    ¬ IsLocalMax ρ p := by
  intro max
  set b := Real.sqrt (∑ k, pd k g p ^ 2) with hb
  have b0 : 0 < b := lt_of_le_of_lt hζ big
  have bsq : b ^ 2 = ∑ k, pd k g p ^ 2 := Real.sq_sqrt (Finset.sum_nonneg fun _ _ => sq_nonneg _)
  set v : Pt n := fun k => pd k g p / b with hv
  have unit : ∑ k, v k ^ 2 = 1 := by
    simp only [hv, div_pow]
    rw [← Finset.sum_div, ← bsq, div_self (pow_ne_zero 2 b0.ne')]
  have rv : ∀ t : ℝ, 0 ≤ t → rad p (p + t • v) = t := by
    intro t ht
    unfold rad
    have : ∑ k, ((p + t • v) k - p k) ^ 2 = t ^ 2 := by
      simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, add_sub_cancel_left, mul_pow]
      rw [← Finset.mul_sum, unit, mul_one]
    rw [this, Real.sqrt_sq ht]
  have line : HasDerivAt (fun t : ℝ => p + t • v) v 0 := by
    have := ((hasDerivAt_id (0 : ℝ)).smul_const v).const_add p
    simpa using this
  have dg : HasDerivAt (fun t : ℝ => g (p + t • v)) b 0 := by
    have p0 : p + (0 : ℝ) • v = p := by simp
    have d : HasFDerivAt g (fderiv ℝ g p) (p + (0 : ℝ) • v) := by
      rw [p0]
      exact (hg.differentiableAt one_ne_zero).hasFDerivAt
    refine (d.comp_hasDerivAt (0 : ℝ) line).congr_deriv ?_
    have : fderiv ℝ g p v = ∑ k, v k * pd k g p := fderiv_apply_eq_sum g p v
    rw [this]
    have : ∑ k, v k * pd k g p = (∑ k, pd k g p ^ 2) / b := by
      rw [Finset.sum_div]
      exact Finset.sum_congr rfl fun k _ => by
        simp only [hv]
        ring
    rw [this, ← bsq]
    field_simp
  have ds : HasDerivAt (fun t : ℝ => c * Real.exp (-ζ * t) + g (p + t • v)) (-(ζ * c) + b) 0 := by
    have a := (((hasDerivAt_id (0 : ℝ)).const_mul (-ζ)).exp).const_mul c
    refine (a.add dg).congr_deriv ?_
    simp [mul_comm]
  have pos : 0 < -(ζ * c) + b := by linarith
  have inc : ∀ᶠ t in 𝓝[>] (0 : ℝ), ρ p < ρ (p + t • v) := by
    have slope : Tendsto (slope (fun t : ℝ => c * Real.exp (-ζ * t) + g (p + t • v)) 0) (𝓝[>] 0)
        (𝓝 (-(ζ * c) + b)) :=
      (hasDerivAt_iff_tendsto_slope.1 ds).mono_left (nhdsWithin_mono 0 fun t (ht : 0 < t) => ne_of_gt ht)
    filter_upwards [slope.eventually (lt_mem_nhds pos), self_mem_nhdsWithin] with t h (t0 : 0 < t)
    rw [slope_def_field, sub_zero] at h
    have := (div_pos_iff_of_pos_right t0).1 h
    have e0 : ρ p = c * Real.exp (-ζ * 0) + g (p + (0 : ℝ) • v) := by
      rw [e, slater, rad_self]
      simp
    have et : ρ (p + t • v) = c * Real.exp (-ζ * t) + g (p + t • v) := by
      rw [e, slater, rv t t0.le]
    rw [e0, et]
    linarith
  have tp : Tendsto (fun t : ℝ => p + t • v) (𝓝[>] 0) (𝓝 p) := by
    have := line.continuousAt.tendsto
    rw [zero_smul, add_zero] at this
    exact this.mono_left nhdsWithin_le_nhds
  obtain ⟨t, a, b'⟩ := ((tp.eventually max).and inc).exists
  exact absurd (lt_of_lt_of_le b' a) (lt_irrefl _)

/-! ### The hydrogen-like atom -/

theorem pd_slater_ne_zero (hζ : ζ ≠ 0) {x : Pt n} (hx : x ≠ p) : gradient (slater p ζ) x ≠ 0 := by
  intro h
  obtain ⟨k, hk⟩ := Function.ne_iff.1 hx
  have : pd k (slater p ζ) x = 0 := congrFun h k
  rw [pd_slater hx] at this
  exact (mul_ne_zero (mul_ne_zero (neg_ne_zero.2 hζ) (div_ne_zero (sub_ne_zero.2 hk) (rad_pos hx).ne'))
    (Real.exp_pos _).ne') this

/-- **The atom of a single Slater density is all of space.** -/
theorem slater_atom_univ (p : Pt n) (hζ : 0 < ζ) : cuspAtom {p} (slater p ζ) p = univ :=
  eq_univ_of_forall fun _ => atom_of_unimodal (singular_slater p ζ) (by norm_num) (tendsto_slater p hζ)
    (fun _ hx => pd_slater_ne_zero hζ.ne' hx) (Real.exp_pos _)

/-- The hydrogen-like 1s orbital without its normalisation factor. -/
noncomputable def orbital1s (p : Pt n) (Z : ℝ) (x : Pt n) : ℂ := (slater p Z x : ℂ)

/-- The potential energy of one electron at a point nucleus of charge `Z`. -/
noncomputable def coulomb (p : Pt n) (Z : ℝ) (x : Pt n) : ℝ := -Z / rad p x

theorem pd_ofReal_eventually {f : Pt n → ℝ} {x : Pt n} (hf : ContDiffAt ℝ 2 f x) (i : Fin (n + 1)) :
    pd i (fun y => (f y : ℂ)) =ᶠ[𝓝 x] fun y => ((pd i f y : ℝ) : ℂ) := by
  filter_upwards [eventually_differentiableAt hf (by norm_num)] with y hy
  exact pd_ofReal hy i

theorem pd_pd_ofReal {f : Pt n → ℝ} {x : Pt n} (hf : ContDiffAt ℝ 2 f x) (i j : Fin (n + 1)) :
    pd i (pd j (fun y => (f y : ℂ))) x = ((pd i (pd j f) x : ℝ) : ℂ) := by
  rw [pd_congr (pd_ofReal_eventually hf j),
    pd_ofReal ((contDiffAt_pd (m := 1) hf (by norm_num) j).differentiableAt one_ne_zero)]

theorem cuspOrbital_1s (p : Pt n) (Z : ℝ) (k : ℕ) : CuspOrbital {p} k (orbital1s p Z) := by
  have out : ∀ x : Pt n, x ∉ ({p} : Finset (Pt n)) → x ≠ p := fun x h c => h (Finset.mem_singleton.2 c)
  have s := singular_slater p Z
  have sm : ∀ x : Pt n, x ≠ p → ContDiffAt ℝ 2 (slater p Z) x := fun x hx => contDiffAt_slater hx
  have lift : ∀ {α : ℝ} {f : Pt n → ℝ}, SingBound {p} α f → SingBound {p} α (fun x => (f x : ℂ)) := fun h =>
    h.of_le 1 zero_le_one fun x _ => by rw [Complex.norm_real, one_mul]
  refine ⟨fun x hx => ofRealCLM.contDiff.contDiffAt.comp x (contDiffAt_slater (out x hx)), ?_, fun i => ?_,
    fun i j => ?_⟩
  · exact lift (SingBound.of_continuous fun _ _ => (continuous_slater p Z).continuousAt)
  · refine (lift (s.grad i)).congr fun x hx => ?_
    change pd i (fun y => ((slater p Z y : ℝ) : ℂ)) x = ((pd i (slater p Z) x : ℝ) : ℂ)
    exact (pd_ofReal_eventually (sm x (out x hx)) i).self_of_nhds
  · have := s.hess i j
    rw [zero_add] at this
    refine (lift this).congr fun x hx => ?_
    change pd i (pd j (fun y => ((slater p Z y : ℝ) : ℂ))) x = ((pd i (pd j (slater p Z)) x : ℝ) : ℂ)
    exact pd_pd_ofReal (sm x (out x hx)) i j

theorem coulombLike (p : Pt n) (Z : ℝ) : CoulombLike {p} (coulomb p Z) := by
  have out : ∀ x : Pt n, x ∉ ({p} : Finset (Pt n)) → x ≠ p := fun x h c => h (Finset.mem_singleton.2 c)
  have sm : ∀ x : Pt n, x ≠ p → ContDiffAt ℝ 1 (coulomb p Z) x := fun x hx =>
    contDiffAt_const.div (contDiffAt_rad hx) (rad_pos hx).ne'
  refine ⟨fun x hx => sm x (out x hx), fun k => ?_⟩
  have inv : SingBound {p} 2 (fun x => rad p x ^ (-2 : ℝ)) := by
    intro q hq
    rw [Finset.mem_singleton.1 hq]
    refine ⟨1, Eventually.of_forall fun x => ?_⟩
    rw [one_mul, Real.norm_of_nonneg (Real.rpow_nonneg (rad_nonneg _ _) _)]
  refine inv.of_le |Z| (abs_nonneg _) fun x hx => ?_
  have ne := out x hx
  have r := rad_pos ne
  have dr := differentiableAt_rad ne
  have e : coulomb p Z = fun y => -Z * (rad p y)⁻¹ := by
    funext y
    unfold coulomb
    rw [div_eq_mul_inv]
  have h := (hasDerivAt_inv r.ne').comp_hasFDerivAt x dr.hasFDerivAt
  have pinv : pd k (fun y => (rad p y)⁻¹) x = -(rad p x ^ 2)⁻¹ * ((x k - p k) / rad p x) := by
    unfold pd
    rw [show (fun y => (rad p y)⁻¹) = Inv.inv ∘ rad p from rfl, h.fderiv]
    change -(rad p x ^ 2)⁻¹ * pd k (rad p) x = _
    rw [pd_rad ne]
  rw [e, pd_const_mul (f := fun y => (rad p y)⁻¹) (dr.fun_inv r.ne'), pinv, norm_mul, norm_mul, norm_neg, norm_neg,
    Real.norm_of_nonneg (Real.rpow_nonneg r.le _), Real.rpow_neg r.le, Real.rpow_two, Real.norm_eq_abs,
    Real.norm_of_nonneg (show (0:ℝ) ≤ (rad p x ^ 2)⁻¹ by positivity), Real.norm_eq_abs]
  exact mul_le_mul_of_nonneg_left (mul_le_of_le_one_right (by positivity) (abs_coord_div_rad ne k))
    (abs_nonneg _)

/-- **The hydrogen-like orbital solves `H ψ = -(Z²/2) ψ` away from the point nucleus**, in three dimensions. That
it is the ground state is not claimed. -/
theorem ham_1s (p : Pt 2) (Z : ℝ) {x : Pt 2} (hx : x ≠ p) :
    ham (coulomb p Z) (orbital1s p Z) x = ((-(Z ^ 2) / 2 : ℝ) : ℂ) * orbital1s p Z x := by
  have r := (rad_pos hx).ne'
  have sm : ContDiffAt ℝ 2 (slater p Z) x := contDiffAt_slater hx
  have lapl : ∑ l, pd l (pd l (slater p Z)) x = (Z ^ 2 - 2 * Z / rad p x) * slater p Z x := by
    simp only [pd_pd_slater hx, if_true]
    rw [Fin.sum_univ_three]
    have s3 : (x 0 - p 0) ^ 2 + (x 1 - p 1) ^ 2 + (x 2 - p 2) ^ 2 = rad p x ^ 2 := by
      rw [← sqDist_eq_rad_sq, sqDist, Fin.sum_univ_three]
    have e : (x 2 - p 2) * (x 2 - p 2) = rad p x ^ 2 - (x 0 - p 0) ^ 2 - (x 1 - p 1) ^ 2 := by
      rw [← s3]
      ring
    rw [e]
    field_simp
    ring
  unfold ham orbital1s
  simp only [pd_pd_ofReal sm]
  rw [← ofReal_sum, lapl]
  unfold coulomb
  push_cast
  ring

/-- **Force and virial balances of a box around a point nucleus for the hydrogen-like orbital**: an instance of
`point_box_force` and `point_box_virial` with every hypothesis met.

Register: C4, C6, E4, F1. -/
theorem hydrogen_box_force_virial (p : Pt 2) (Z : ℝ) (a b : Pt 2) (ha : ∀ k, a k < p k) (hb : ∀ k, p k < b k) :
    (∀ k, -(∫ x in Icc a b, Complex.normSq (orbital1s p Z x) * pd k (coulomb p Z) x)
        + boxFlux a b (fun l => stress k l (orbital1s p Z)) = 0) ∧
      (∫ x in Icc a b, (2 * gradKinetic (orbital1s p Z) x
          - Complex.normSq (orbital1s p Z x) * ∑ k, x k * pd k (coulomb p Z) x))
        - (1 / 4) * boxFlux a b (fun l => pd l (fun y => Complex.normSq (orbital1s p Z y)))
        + boxFlux a b (virialFlux (orbital1s p Z)) = 0 := by
  have hab : a ≤ b := fun k => ((ha k).trans (hb k)).le
  have off : OffBoundary {p} a b := fun q hq _ k => by
    rw [Finset.mem_singleton.1 hq]
    exact ⟨ha k, hb k⟩
  have heq : ∀ x, x ∉ ({p} : Finset (Pt 2)) →
      ham (coulomb p Z) (orbital1s p Z) x = ((-(Z ^ 2) / 2 : ℝ) : ℂ) * orbital1s p Z x :=
    fun x hx => ham_1s p Z fun c => hx (Finset.mem_singleton.2 c)
  exact ⟨fun k => (point_box_force le_rfl (cuspOrbital_1s p Z 3) (coulombLike p Z) heq k a b hab off).2,
    (point_box_virial le_rfl (cuspOrbital_1s p Z 3) (coulombLike p Z) heq a b hab off).2⟩

/-! ### Two centres -/

/-- The two centres `(±1, 0, 0)`. -/
def centre (s : Bool) : Pt 2 := ![cond s 1 (-1), 0, 0]

/-- `exp(-2|x - A|) + exp(-2|x - B|)`. -/
noncomputable def twoSlater : Pt 2 → ℝ := slaterSum (fun _ : Bool => 1) (fun _ => 1) centre

/-- The set of the two centres. -/
noncomputable def centres : Finset (Pt 2) := {centre true, centre false}

theorem centre_ne : centre true ≠ centre false := by
  intro h
  have := congrFun h 0
  simp [centre] at this
  norm_num at this

theorem centre_mem (s : Bool) : centre s ∈ centres := by
  cases s <;> simp [centres]

theorem twoSlater_apply (x : Pt 2) : twoSlater x = slater (centre true) 2 x + slater (centre false) 2 x := by
  simp [twoSlater, slaterSum]

theorem singular_twoSlater : Singular centres 0 twoSlater := singular_slaterSum _ _ _ centre_mem

theorem pd_twoSlater {x : Pt 2} (h1 : x ≠ centre true) (h2 : x ≠ centre false) (i : Fin 3) :
    pd i twoSlater x = pd i (slater (centre true) 2) x + pd i (slater (centre false) 2) x := by
  rw [show twoSlater = fun y => slater (centre true) 2 y + slater (centre false) 2 y from funext twoSlater_apply]
  exact pd_add ((contDiffAt_slater h1 (m := 1)).differentiableAt one_ne_zero)
    ((contDiffAt_slater h2 (m := 1)).differentiableAt one_ne_zero) i

theorem notMem_centres {x : Pt 2} (hx : x ∉ centres) : x ≠ centre true ∧ x ≠ centre false :=
  ⟨fun c => hx (c ▸ centre_mem true), fun c => hx (c ▸ centre_mem false)⟩

/-- Away from the centres the only critical point of the two-centre sum is the midpoint. -/
theorem critical_twoSlater {x : Pt 2} (hx : x ∉ centres) (h : gradient twoSlater x = 0) : x = 0 := by
  obtain ⟨h1, h2⟩ := notMem_centres hx
  have r1 := rad_pos h1
  have r2 := rad_pos h2
  set u := slater (centre true) 2 x / rad (centre true) x with hu
  set v := slater (centre false) 2 x / rad (centre false) x with hv
  have u0 : 0 < u := div_pos (Real.exp_pos _) r1
  have v0 : 0 < v := div_pos (Real.exp_pos _) r2
  have eq : ∀ i, u * (x i - centre true i) + v * (x i - centre false i) = 0 := by
    intro i
    have : pd i twoSlater x = 0 := congrFun h i
    rw [pd_twoSlater h1 h2, pd_slater h1, pd_slater h2] at this
    have e : -2 * ((x i - centre true i) / rad (centre true) x) * slater (centre true) 2 x
        + -2 * ((x i - centre false i) / rad (centre false) x) * slater (centre false) 2 x
        = -2 * (u * (x i - centre true i) + v * (x i - centre false i)) := by
      rw [hu, hv]
      field_simp
      ring
    rw [e] at this
    linarith
  have z : ∀ i, centre true i = 0 → centre false i = 0 → x i = 0 := by
    intro i a b
    have := eq i
    rw [a, b, sub_zero, ← add_mul] at this
    exact (mul_eq_zero.1 this).resolve_left (add_pos u0 v0).ne'
  have x1 : x 1 = 0 := z 1 rfl rfl
  have x2 : x 2 = 0 := z 2 rfl rfl
  have c1 : centre true 0 = 1 := rfl
  have c2 : centre false 0 = -1 := rfl
  have e0 : u * (x 0 - 1) + v * (x 0 + 1) = 0 := by
    have := eq 0
    rw [c1, c2, sub_neg_eq_add] at this
    exact this
  have radA : ∀ (s : Bool), rad (centre s) x = |x 0 - centre s 0| := by
    intro s
    unfold rad
    rw [Fin.sum_univ_three, x1, x2, show centre s 1 = 0 from rfl, show centre s 2 = 0 from rfl]
    simp [Real.sqrt_sq_eq_abs]
  have rA : rad (centre true) x = |x 0 - 1| := radA true
  have rB : rad (centre false) x = |x 0 + 1| := by
    rw [radA false, c2, sub_neg_eq_add]
  have abs_eq : slater (centre true) 2 x * |x 0 - 1| / (x 0 - 1)
      = u * (x 0 - 1) := by
    have ne : x 0 - 1 ≠ 0 := abs_pos.1 (rA ▸ r1)
    rw [hu, rA]
    have : |x 0 - 1| ^ 2 = (x 0 - 1) ^ 2 := sq_abs _
    have a0 : |x 0 - 1| ≠ 0 := (abs_pos.2 ne).ne'
    field_simp
    rw [this]
  have ne1 : x 0 - 1 ≠ 0 := abs_pos.1 (rA ▸ r1)
  have ne2 : x 0 + 1 ≠ 0 := abs_pos.1 (rB ▸ r2)
  -- inside the segment
  have between : -1 < x 0 ∧ x 0 < 1 := by
    constructor
    · by_contra c
      have a : x 0 + 1 < 0 := lt_of_le_of_ne (by linarith [not_lt.1 c]) ne2
      have := mul_neg_of_pos_of_neg v0 a
      have := mul_neg_of_pos_of_neg u0 (show x 0 - 1 < 0 by linarith)
      linarith
    · by_contra c
      have a : 0 < x 0 - 1 := lt_of_le_of_ne (by linarith [not_lt.1 c]) ne1.symm
      have := mul_pos u0 a
      have := mul_pos v0 (show 0 < x 0 + 1 by linarith)
      linarith
  have sA : rad (centre true) x = 1 - x 0 := by
    rw [rA, abs_of_neg (by linarith [between.2])]
    ring
  have sB : rad (centre false) x = x 0 + 1 := by
    rw [rB, abs_of_pos (by linarith [between.1])]
  have eqs : slater (centre true) 2 x = slater (centre false) 2 x := by
    have a : u * (x 0 - 1) = -slater (centre true) 2 x := by
      rw [hu, sA]
      have : (1 - x 0) ≠ 0 := by linarith [between.2]
      field_simp
      ring
    have b : v * (x 0 + 1) = slater (centre false) 2 x := by
      rw [hv, sB]
      field_simp
    rw [a, b] at e0
    linarith
  have rr : rad (centre true) x = rad (centre false) x := by
    have := Real.exp_injective eqs
    linarith
  rw [sA, sB] at rr
  have x0 : x 0 = 0 := by linarith
  funext i
  fin_cases i
  · exact x0
  · exact x1
  · exact x2

theorem rad_centre_zero (s : Bool) : rad (centre s) 0 = 1 := by
  unfold rad
  rw [Fin.sum_univ_three]
  cases s <;> simp [centre]

theorem zero_ne_centre (s : Bool) : (0 : Pt 2) ≠ centre s := by
  intro h
  have := rad_centre_zero s
  rw [← h, rad_self] at this
  exact zero_ne_one this

/-- At the midpoint the density increases along the axis. -/
theorem unstable_midpoint : ∃ v, 0 < v ⬝ᵥ hessian twoSlater 0 *ᵥ v := by
  refine ⟨Pi.single 0 1, ?_⟩
  have e : Pi.single 0 1 ⬝ᵥ hessian twoSlater 0 *ᵥ Pi.single 0 1 = pd 0 (pd 0 twoSlater) 0 := by
    rw [mulVec_single_one, single_one_dotProduct]
    have g : DifferentiableAt ℝ (gradient twoSlater) 0 := by
      refine (contDiffAt_gradient_away singular_twoSlater ?_).differentiableAt one_ne_zero
      simp only [centres, Finset.mem_insert, Finset.mem_singleton, not_or]
      exact ⟨zero_ne_centre _, zero_ne_centre _⟩
    have c : fderiv ℝ (fun y => gradient twoSlater y 0) 0
        = (ContinuousLinearMap.proj 0).comp (fderiv ℝ (gradient twoSlater) 0) :=
      ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) 0).hasFDerivAt.comp 0 g.hasFDerivAt).fderiv
    change _ = fderiv ℝ (fun y => gradient twoSlater y 0) 0 (Pi.single 0 1)
    rw [c]
    rfl
  rw [e]
  have a := zero_ne_centre true
  have b := zero_ne_centre false
  have ev : pd 0 twoSlater =ᶠ[𝓝 0] fun y => pd 0 (slater (centre true) 2) y + pd 0 (slater (centre false) 2) y := by
    filter_upwards [isOpen_ne.mem_nhds a, isOpen_ne.mem_nhds b] with y h1 h2
    exact pd_twoSlater h1 h2 0
  have d : ∀ s, (0 : Pt 2) ≠ centre s → DifferentiableAt ℝ (pd 0 (slater (centre s) 2)) 0 := fun s h =>
    (contDiffAt_pd (m := 1) (contDiffAt_slater h (m := 2)) (by norm_num) 0).differentiableAt one_ne_zero
  have val : ∀ s, (0 : Pt 2) ≠ centre s → pd 0 (pd 0 (slater (centre s) 2)) 0 = 4 * Real.exp (-2) := by
    intro s h
    rw [pd_pd_slater h, rad_centre_zero, ite_eq_left rfl]
    have : (0 : Pt 2) 0 - centre s 0 = -(centre s 0) := by simp
    rw [this]
    have one : centre s 0 * centre s 0 = 1 := by cases s <;> simp [centre]
    rw [neg_mul_neg, one, slater, rad_centre_zero]
    norm_num
  rw [pd_congr ev, pd_add (d true a) (d false b), val true a, val false b]
  positivity

theorem tendsto_twoSlater : Tendsto twoSlater (cocompact (Pt 2)) (𝓝 0) := by
  have := (tendsto_slater (centre true) two_pos).add (tendsto_slater (centre false) two_pos)
  rw [add_zero] at this
  exact this.congr fun x => (twoSlater_apply x).symm

theorem dominant_twoSlater (s : Bool) : ∃ c : ℝ, DominantCusp twoSlater (centre s) c := by
  have ne : centre s ≠ centre (!s) := by
    cases s
    · exact centre_ne.symm
    · exact centre_ne
  refine dominantCusp_of_slater (ζ := 2) (c := 1) (g := slater (centre (!s)) 2) (fun x => ?_)
    (contDiffAt_slater ne) ?_
  · rw [twoSlater_apply, one_mul]
    cases s
    · simp [add_comm]
    · simp
  have grad : ∑ k, pd k (slater (centre (!s)) 2) (centre s) ^ 2
      = 4 * slater (centre (!s)) 2 (centre s) ^ 2 := by
    simp only [pd_slater ne]
    have r := (rad_pos ne).ne'
    have s3 : ∑ k, (centre s k - centre (!s) k) ^ 2 = rad (centre (!s)) (centre s) ^ 2 :=
      sqDist_eq_rad_sq _ _
    have : ∀ k, (-2 * ((centre s k - centre (!s) k) / rad (centre (!s)) (centre s))
          * slater (centre (!s)) 2 (centre s)) ^ 2
        = (centre s k - centre (!s) k) ^ 2
          * (4 * slater (centre (!s)) 2 (centre s) ^ 2 / rad (centre (!s)) (centre s) ^ 2) := fun k => by ring
    simp only [this]
    rw [← Finset.sum_mul, s3]
    field_simp
  rw [grad]
  have lt : slater (centre (!s)) 2 (centre s) < 1 := by
    unfold slater
    rw [Real.exp_lt_one_iff]
    have := rad_pos ne
    linarith
  have pos : 0 < slater (centre (!s)) 2 (centre s) := Real.exp_pos _
  rw [show (4 : ℝ) * slater (centre (!s)) 2 (centre s) ^ 2 = (2 * slater (centre (!s)) 2 (centre s)) ^ 2 by ring,
    Real.sqrt_sq (by positivity)]
  linarith

/-- **Two atoms with cusps partition space.** For the two-centre Slater sum, the two nuclear atoms are Borel,
disjoint, of positive volume, and cover almost every point. A mathematical density, not a solution of a wave
equation.

Register: E3, F1. -/
theorem twoSlater_partition :
    BasinPartition (regField centres twoSlater) centre ∧
      ∀ s, 0 < volume (cuspAtom centres twoSlater (centre s)) := by
  have h := singular_twoSlater
  have pos : ∀ x, 0 < twoSlater x := fun x => by
    rw [twoSlater_apply]
    exact add_pos (Real.exp_pos _) (Real.exp_pos _)
  have count : (critAway centres twoSlater).Countable :=
    (countable_singleton (0 : Pt 2)).mono fun x hx => critical_twoSlater hx.1 hx.2.1
  have inj : Function.Injective centre := by
    intro a b e
    cases a <;> cases b
    · rfl
    · exact absurd e centre_ne.symm
    · exact absurd e centre_ne
    · rfl
  refine ⟨atom_partition h (by norm_num) (Eventually.of_forall pos) tendsto_twoSlater count inj ?_, fun s => ?_⟩
  · rintro p (hp | hp)
    · simp only [centres, Finset.mem_insert, Finset.mem_singleton] at hp
      rcases hp with rfl | rfl
      · exact ⟨true, rfl⟩
      · exact ⟨false, rfl⟩
    · have z := critical_twoSlater hp.1.1 hp.1.2.1
      exact absurd (z ▸ unstable_midpoint) hp.2
  · obtain ⟨c, hc⟩ := dominant_twoSlater s
    exact volume_atom_pos h (by norm_num) (centre_mem s) hc

end AimProofs.Cusps
