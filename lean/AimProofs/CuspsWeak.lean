/- Copyright (C) 2026 Eric Brown -/
/-
Gauss' theorem on a box for fields with finitely many singular points inside, when the field grows more slowly
than `r^-(d-1)` at each of them (`d` the dimension) and its divergence is integrable. This generalises the bounded
case of `AimProofs/Core/BoxGauss.lean`.

A box is not an atomic basin. Register entries: F1 only.
-/
import Mathlib.Analysis.SpecialFunctions.Integrability.Basic
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.MeasureTheory.Integral.Pi
import Mathlib.MeasureTheory.Function.LocallyIntegrable
import AimProofs.CoreHydrogenGauss

open Filter MeasureTheory Set Real
open scoped Topology
open AimProofs.Open (boxFlux)
open AimProofs.Core

namespace AimProofs.Cusps

variable {n : ℕ}

/-- The Euclidean distance between two points of coordinate space (the norm on `Pt n` itself is the largest
coordinate). -/
noncomputable def rad (p x : Pt n) : ℝ :=
  Real.sqrt (∑ k, (x k - p k) ^ 2)

theorem rad_nonneg (p x : Pt n) : 0 ≤ rad p x := Real.sqrt_nonneg _

theorem abs_sub_le_rad (p x : Pt n) (k : Fin (n + 1)) : |x k - p k| ≤ rad p x := by
  rw [← Real.sqrt_sq_eq_abs]
  exact Real.sqrt_le_sqrt (Finset.single_le_sum (f := fun i => (x i - p i) ^ 2) (fun i _ => sq_nonneg _)
    (Finset.mem_univ k))

theorem sumSq_sub_pos {p x : Pt n} (h : x ≠ p) : 0 < ∑ k, (x k - p k) ^ 2 := by
  obtain ⟨k, hk⟩ := Function.ne_iff.1 h
  have : x k - p k ≠ 0 := sub_ne_zero.2 hk
  exact Finset.sum_pos' (fun i _ => sq_nonneg _) ⟨k, Finset.mem_univ _, by positivity⟩

theorem rad_pos {p x : Pt n} (h : x ≠ p) : 0 < rad p x := Real.sqrt_pos.2 (sumSq_sub_pos h)

theorem rad_self (p : Pt n) : rad p p = 0 := by simp [rad]

theorem continuous_rad (p : Pt n) : Continuous (rad p) := by
  unfold rad
  fun_prop

theorem tendsto_rad (p : Pt n) : Tendsto (rad p) (𝓝 p) (𝓝 0) := by
  have := (continuous_rad p).tendsto p
  rwa [rad_self] at this

/-- `g` grows at most like `r^-α` at each point of `S`. -/
def SingBound {E : Type*} [Norm E] (S : Finset (Pt n)) (α : ℝ) (g : Pt n → E) : Prop :=
  ∀ p ∈ S, ∃ M : ℝ, ∀ᶠ x in 𝓝[≠] p, ‖g x‖ ≤ M * rad p x ^ (-α)

theorem integrableOn_abs_sub_rpow (c : ℝ) {β : ℝ} (hβ : β < 1) (a b : ℝ) :
    IntegrableOn (fun t : ℝ => |t - c| ^ (-β)) (Icc a b) := by
  rcases le_or_gt a b with hab | hab
  swap
  · rw [Icc_eq_empty (not_le.2 hab)]
    exact integrableOn_empty
  set M : ℝ := |a - c| + |b - c| with hM
  have M0 : 0 ≤ M := by positivity
  have pos : IntervalIntegrable (fun t : ℝ => |t| ^ (-β)) volume 0 M := by
    refine (intervalIntegral.intervalIntegrable_rpow' (a := 0) (b := M) (r := -β) (by linarith)).congr ?_
    intro t ht
    rw [uIoc_of_le M0] at ht
    simp only [abs_of_pos ht.1]
  have neg : IntervalIntegrable (fun t : ℝ => |t| ^ (-β)) volume (-M) 0 := by
    have := ((IntervalIntegrable.iff_comp_neg (by simp)).1 pos).symm
    simpa only [abs_neg, neg_zero] using this
  have all := (neg.trans pos).comp_sub_right c
  have le : -M + c ≤ M + c := by linarith
  refine ((intervalIntegrable_iff_integrableOn_Icc_of_le le).1 all).mono_set (Icc_subset_Icc ?_ ?_)
  · have := neg_abs_le (a - c)
    have := abs_nonneg (b - c)
    linarith
  · have := le_abs_self (b - c)
    have := abs_nonneg (a - c)
    linarith

theorem ae_coords_ne (p : Pt n) : ∀ᵐ x : Pt n, ∀ k, x k ≠ p k := by
  refine ae_all_iff.2 fun k => ?_
  have z : volume {x : Pt n | x k = p k} = 0 := by
    rw [volume_pi]
    exact Measure.pi_hyperplane (fun _ : Fin (n + 1) => (volume : Measure ℝ)) k (p k)
  exact measure_eq_zero_iff_ae_notMem.1 z

/-- A negative power of the distance is bounded by a product over the coordinates. -/
theorem rad_rpow_le_prod {p x : Pt n} (hx : ∀ k, x k ≠ p k) {α : ℝ} (hα : 0 ≤ α) :
    rad p x ^ (-α) ≤ ∏ k, |x k - p k| ^ (-(α / (n + 1))) := by
  have x0 : x ≠ p := fun h => hx 0 (by rw [h])
  have r := rad_pos x0
  have e : rad p x ^ (-α) = ∏ _k : Fin (n + 1), rad p x ^ (-(α / (n + 1))) := by
    rw [Finset.prod_const, Finset.card_univ, Fintype.card_fin, ← Real.rpow_natCast, ← Real.rpow_mul r.le]
    congr 1
    push_cast
    field_simp
  rw [e]
  refine Finset.prod_le_prod₀ (fun _ _ => Real.rpow_nonneg r.le _) fun k _ => ?_
  refine Real.rpow_le_rpow_of_nonpos (abs_pos.2 (sub_ne_zero.2 (hx k))) (abs_sub_le_rad p x k) ?_
  have : 0 ≤ α / (n + 1) := by positivity
  linarith

/-- **`r^-α` is integrable over every box** when `α` is below the dimension. -/
theorem integrableOn_rad_rpow (p : Pt n) {α : ℝ} (h0 : 0 ≤ α) (hα : α < n + 1) (a b : Pt n) :
    IntegrableOn (fun x => rad p x ^ (-α)) (Icc a b) := by
  have prod : IntegrableOn (fun x : Pt n => ∏ k, |x k - p k| ^ (-(α / (n + 1)))) (Icc a b) := by
    rw [IntegrableOn, ← pi_univ_Icc, volume_pi, Measure.restrict_pi_pi]
    refine Integrable.fintype_prod (f := fun k t => |t - p k| ^ (-(α / (n + 1)))) fun k => ?_
    refine integrableOn_abs_sub_rpow (p k) ?_ (a k) (b k)
    rw [div_lt_one (by positivity)]
    exact hα
  have meas : Measurable (fun x => rad p x ^ (-α)) := (continuous_rad p).measurable.pow_const _
  refine prod.mono' meas.aestronglyMeasurable (ae_restrict_of_ae ?_)
  filter_upwards [ae_coords_ne p] with x hx
  rw [Real.norm_of_nonneg (Real.rpow_nonneg (rad_nonneg _ _) _)]
  exact rad_rpow_le_prod hx h0

/-- **Integrability from the singularity bound**: continuous away from `S` and `O(r^-α)` there, with `α` below the
dimension, gives integrability over every box. -/
theorem integrableOn_of_singBound {E : Type*} [NormedAddCommGroup E] (S : Finset (Pt n)) {α : ℝ} (h0 : 0 ≤ α)
    (hα : α < n + 1) (g : Pt n → E) (hc : ∀ x, x ∉ S → ContinuousAt g x) (hg : SingBound S α g) (a b : Pt n) :
    IntegrableOn g (Icc a b) := by
  have opn : IsOpen ((S : Set (Pt n))ᶜ) := S.finite_toSet.isClosed.isOpen_compl
  have conton : ContinuousOn g ((S : Set (Pt n))ᶜ) := fun x hx => (hc x hx).continuousWithinAt
  have meas : AEStronglyMeasurable g volume := by
    have h := conton.aestronglyMeasurable (μ := volume) opn.measurableSet
    rwa [Measure.restrict_eq_self_of_ae_mem] at h
    exact measure_eq_zero_iff_ae_notMem.1 (S.finite_toSet.measure_zero volume) |>.mono fun x hx => hx
  refine (show LocallyIntegrable g volume from fun x => ?_).integrableOn_isCompact isCompact_Icc
  by_cases hx : x ∈ S
  swap
  · obtain ⟨r, r0, sub⟩ := Metric.isOpen_iff.1 opn x hx
    have sub' : Metric.closedBall x (r / 2) ⊆ (S : Set (Pt n))ᶜ :=
      (Metric.closedBall_subset_ball (half_lt_self r0)).trans sub
    exact ⟨_, Metric.closedBall_mem_nhds x (half_pos r0),
      (conton.mono sub').integrableOn_compact (isCompact_closedBall _ _)⟩
  obtain ⟨M, hM⟩ := hg x hx
  rw [eventually_nhdsWithin_iff] at hM
  obtain ⟨δ, δ0, hδ⟩ := Metric.eventually_nhds_iff.1 hM
  set lo : Pt n := x - fun _ => δ / 2 with hlo
  set hi : Pt n := x + fun _ => δ / 2 with hhi
  have nb : Icc lo hi ∈ 𝓝 x := by
    rw [← pi_univ_Icc]
    refine set_pi_mem_nhds finite_univ fun k _ => Icc_mem_nhds ?_ ?_
    · simp only [hlo, Pi.sub_apply]
      linarith
    · simp only [hhi, Pi.add_apply]
      linarith
  refine ⟨Icc lo hi, nb, ?_⟩
  refine ((integrableOn_rad_rpow x h0 hα lo hi).const_mul M).mono' meas.restrict ?_
  have ne : ∀ᵐ y : Pt n, y ≠ x := measure_eq_zero_iff_ae_notMem.1 (measure_singleton x)
  filter_upwards [ae_restrict_mem measurableSet_Icc, ae_restrict_of_ae ne] with y hy hne
  refine hδ ?_ hne
  refine lt_of_le_of_lt ((dist_pi_le_iff (by positivity)).2 fun k => ?_) (half_lt_self δ0)
  have l := hy.1 k
  have u := hy.2 k
  simp only [hlo, hhi, Pi.sub_apply, Pi.add_apply] at l u
  rw [Real.dist_eq, abs_le]
  constructor <;> linarith

/-- **A weak singularity sends no flux**: a field of size `O(r^-α)`, `α < d - 1`, sends no flux through a cube
shrinking to the point. -/
theorem boxFlux_cube_tendsto_zero_rpow (w : Fin (n + 1) → Pt n → ℝ) (p : Pt n) {α : ℝ} (h0 : 0 ≤ α)
    (hα : α < n) (M : ℝ) (hM : ∀ᶠ x in 𝓝 p, x ≠ p → ∀ i, ‖w i x‖ ≤ M * rad p x ^ (-α)) :
    Tendsto (fun ε : ℝ => boxFlux (p - fun _ => ε) (p + fun _ => ε) w) (𝓝[>] 0) (𝓝 0) := by
  obtain ⟨δ, δ0, hδ⟩ := Metric.eventually_nhds_iff.1 hM
  set M' := max M 0 with hM'
  have bound : ∀ᶠ ε in 𝓝[>] (0 : ℝ),
      ‖boxFlux (p - fun _ => ε) (p + fun _ => ε) w‖
        ≤ ∑ _i : Fin (n + 1), 2 * (M' * 2 ^ n * ε ^ ((n : ℝ) - α)) := by
    filter_upwards [Ioo_mem_nhdsGT δ0] with ε hε
    unfold boxFlux
    refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i _ => ?_)
    set a : Pt n := p - fun _ => ε with ha
    set b : Pt n := p + fun _ => ε with hb
    have vol : volume.real (Icc (a ∘ i.succAbove) (b ∘ i.succAbove)) = (2 * ε) ^ n := by
      have le : a ∘ i.succAbove ≤ b ∘ i.succAbove := by
        intro k
        simp only [Function.comp, ha, hb, Pi.sub_apply, Pi.add_apply]
        linarith [hε.1]
      have e : ∀ k, (b ∘ i.succAbove) k - (a ∘ i.succAbove) k = 2 * ε := by
        intro k
        simp only [Function.comp, ha, hb, Pi.sub_apply, Pi.add_apply]
        ring
      rw [measureReal_def, Real.volume_Icc_pi_toReal le]
      simp only [e]
      rw [Finset.prod_const, Finset.card_univ, Fintype.card_fin]
    have key : M' * ε ^ (-α) * (2 * ε) ^ n = M' * 2 ^ n * ε ^ ((n : ℝ) - α) := by
      rw [sub_eq_add_neg, Real.rpow_add hε.1, Real.rpow_natCast, mul_pow]
      ring
    have face : ∀ t : ℝ, (t = p i - ε ∨ t = p i + ε) →
        ‖∫ y in Icc (a ∘ i.succAbove) (b ∘ i.succAbove), w i (i.insertNth t y)‖
          ≤ M' * 2 ^ n * ε ^ ((n : ℝ) - α) := by
      intro t ht
      rw [← key, ← vol]
      refine norm_setIntegral_le_of_norm_le_const isCompact_Icc.measure_lt_top fun y hy => ?_
      have onface : |i.insertNth (α := fun _ => ℝ) t y i - p i| = ε := by
        rw [Fin.insertNth_apply_same]
        rcases ht with rfl | rfl <;> simp [abs_of_pos hε.1]
      have near : ∀ k, |i.insertNth (α := fun _ => ℝ) t y k - p k| ≤ ε := by
        intro k
        rcases eq_or_ne k i with rfl | hk
        · exact onface.le
        · obtain ⟨k', rfl⟩ := Fin.exists_succAbove_eq hk
          rw [Fin.insertNth_apply_succAbove]
          have l := hy.1 k'
          have u := hy.2 k'
          simp only [Function.comp, ha, hb, Pi.sub_apply, Pi.add_apply] at l u
          rw [abs_le]
          constructor <;> linarith
      have ne : i.insertNth (α := fun _ => ℝ) t y ≠ p := by
        intro h
        rw [h, sub_self, abs_zero] at onface
        exact hε.1.ne onface
      have far : ε ≤ rad p (i.insertNth (α := fun _ => ℝ) t y) := onface ▸ abs_sub_le_rad _ _ i
      have close : dist (i.insertNth (α := fun _ => ℝ) t y) p < δ := by
        refine lt_of_le_of_lt ((dist_pi_le_iff hε.1.le).2 fun k => ?_) hε.2
        rw [Real.dist_eq]
        exact near k
      have h1 := hδ close ne i
      have pw : rad p (i.insertNth (α := fun _ => ℝ) t y) ^ (-α) ≤ ε ^ (-α) :=
        Real.rpow_le_rpow_of_nonpos hε.1 far (by linarith)
      exact h1.trans ((mul_le_mul_of_nonneg_right (le_max_left M 0)
        (Real.rpow_nonneg (rad_nonneg _ _) _)).trans (mul_le_mul_of_nonneg_left pw (le_max_right M 0)))
    have e1 : b i = p i + ε := rfl
    have e2 : a i = p i - ε := rfl
    rw [e1, e2, two_mul]
    exact (norm_sub_le _ _).trans (add_le_add (face _ (Or.inr rfl)) (face _ (Or.inl rfl)))
  refine squeeze_zero_norm' bound ?_
  have pos : (0 : ℝ) < (n : ℝ) - α := sub_pos.2 hα
  have c : Continuous (fun ε : ℝ => ∑ _i : Fin (n + 1), 2 * (M' * 2 ^ n * ε ^ ((n : ℝ) - α))) :=
    continuous_finsetSum _ fun _ _ => continuous_const.mul (continuous_const.mul
      (Real.continuous_rpow_const pos.le))
  have := c.tendsto 0
  simp only [Real.zero_rpow pos.ne', mul_zero, Finset.sum_const_zero] at this
  exact this.mono_left nhdsWithin_le_nhds

/-- **Gauss around one weak singularity**: the integral of the divergence over the box is the flux through its
faces.

Hypotheses: `hw`, `hM`, `hint` are F1; `hp` places the point strictly inside. Register: F1. -/
theorem box_gauss_one_singularity (w : Fin (n + 1) → Pt n → ℝ) (a b p : Pt n)
    (hp : ∀ k, a k < p k ∧ p k < b k) (hw : ∀ i, ∀ x ∈ Icc a b, x ≠ p → ContDiffAt ℝ 1 (w i) x)
    {α : ℝ} (h0 : 0 ≤ α) (hα : α < n) (M : ℝ) (hM : ∀ᶠ x in 𝓝 p, x ≠ p → ∀ i, ‖w i x‖ ≤ M * rad p x ^ (-α))
    (hint : IntegrableOn (fun x => ∑ i, pd i (w i) x) (Icc a b)) :
    ∫ x in Icc a b, ∑ i, pd i (w i) x = boxFlux a b w := by
  set g : Pt n → ℝ := fun x => ∑ i, pd i (w i) x with hg
  have lim : Tendsto (fun ε : ℝ => ∫ x in Icc a b \ Icc (p - fun _ => ε) (p + fun _ => ε), g x)
      (𝓝[>] 0) (𝓝 (boxFlux a b w)) := by
    have lim := (boxFlux_cube_tendsto_zero_rpow w p h0 hα M hM).const_sub (boxFlux a b w)
    rw [sub_zero] at lim
    refine lim.congr' ?_
    have small : ∀ᶠ ε in 𝓝 (0 : ℝ), ∀ k, ε < p k - a k ∧ ε < b k - p k :=
      eventually_all.2 fun k => (eventually_lt_nhds (sub_pos.2 (hp k).1)).and
        (eventually_lt_nhds (sub_pos.2 (hp k).2))
    filter_upwards [small.filter_mono nhdsWithin_le_nhds, self_mem_nhdsWithin] with ε h (ε0 : 0 < ε)
    refine (punctured_box_gauss w a b _ _ (fun k => ?_) (fun k => ?_) (fun k => ?_) fun i x hx out => ?_).symm
    · simp only [Pi.sub_apply]
      linarith [(h k).1]
    · simp only [Pi.sub_apply, Pi.add_apply]
      linarith
    · simp only [Pi.add_apply]
      linarith [(h k).2]
    · refine hw i x hx fun e => out ?_
      subst e
      intro k _
      simp only [Pi.sub_apply, Pi.add_apply]
      exact ⟨by linarith, by linarith⟩
  refine tendsto_nhds_unique ?_ lim
  have e : ∀ ε : ℝ, ∫ x in Icc a b \ Icc (p - fun _ => ε) (p + fun _ => ε), g x
      = ∫ x in Icc a b, (Icc (p - fun _ => ε) (p + fun _ => ε))ᶜ.indicator g x := by
    intro ε
    rw [setIntegral_indicator measurableSet_Icc.compl, Set.sdiff_eq]
  simp only [e]
  refine tendsto_integral_filter_of_dominated_convergence (fun x => ‖g x‖)
    (Eventually.of_forall fun ε => hint.aestronglyMeasurable.indicator measurableSet_Icc.compl)
    (Eventually.of_forall fun ε => Eventually.of_forall fun x => norm_indicator_le_norm_self _ _) hint.norm ?_
  have z : volume ({p} : Set (Pt n)) = 0 := measure_singleton p
  filter_upwards [ae_restrict_of_ae (measure_eq_zero_iff_ae_notMem.1 z)] with x hx
  have : x ≠ p := hx
  obtain ⟨k, hk⟩ := Function.ne_iff.1 this
  refine tendsto_const_nhds.congr' ?_
  have small : ∀ᶠ ε in 𝓝 (0 : ℝ), ε < |x k - p k| := eventually_lt_nhds (abs_pos.2 (sub_ne_zero.2 hk))
  filter_upwards [small.filter_mono nhdsWithin_le_nhds] with ε h
  refine (indicator_of_mem (fun hm => ?_) g).symm
  have l := hm.1 k
  have u := hm.2 k
  simp only [Pi.sub_apply, Pi.add_apply] at l u
  exact absurd h (not_lt.2 (abs_le.2 ⟨by linarith, by linarith⟩))

/-- No point of `S` lies on the boundary of the box: each is strictly inside or outside the closed box. -/
def OffBoundary (S : Finset (Pt n)) (a b : Pt n) : Prop :=
  ∀ p ∈ S, p ∈ Icc a b → ∀ k, a k < p k ∧ p k < b k

/-- **Gauss on a box with finitely many weak singularities inside.** The field is continuously differentiable on the
box except at points of `S`, at each of which it is `O(r^-α)` with `α < d - 1`; the divergence is integrable; no
point of `S` is on the boundary. Then the integral of the divergence is the flux through the faces: the points
contribute nothing.

Hypotheses: `hw`, `hM`, `hint` are F1; `off` restricts the box. Register: F1. -/
theorem box_gauss_finite (S : Finset (Pt n)) (w : Fin (n + 1) → Pt n → ℝ) {α : ℝ} (h0 : 0 ≤ α) (hα : α < n)
    (hM : ∀ i, SingBound S α (w i)) (a b : Pt n) (hab : a ≤ b) (off : OffBoundary S a b)
    (hw : ∀ i, ∀ x ∈ Icc a b, x ∉ S → ContDiffAt ℝ 1 (w i) x)
    (hint : IntegrableOn (fun x => ∑ i, pd i (w i) x) (Icc a b)) :
    ∫ x in Icc a b, ∑ i, pd i (w i) x = boxFlux a b w := by
  classical
  induction hN : (S.filter fun p => p ∈ Icc a b).card using Nat.strong_induction_on generalizing a b with
  | _ N ih =>
    set T := S.filter fun p => p ∈ Icc a b with hT
    have memT : ∀ p, p ∈ T ↔ p ∈ S ∧ p ∈ Icc a b := fun p => Finset.mem_filter
    rcases Nat.lt_or_ge T.card 2 with small | big
    · rcases Finset.eq_empty_or_nonempty T with e | ⟨p, hp⟩
      · refine box_gauss_at w a b hab fun i x hx => hw i x hx fun h => ?_
        have : x ∈ T := (memT x).2 ⟨h, hx⟩
        rw [e] at this
        exact absurd this (Finset.notMem_empty x)
      · have pS := (memT p).1 hp
        have only : ∀ q ∈ T, q = p := fun q hq => Finset.card_le_one.1 (by omega) q hq p hp
        have bnd : ∀ᶠ x in 𝓝 p, x ≠ p → ∀ i, ‖w i x‖ ≤ (∑ i, |(hM i p pS.1).choose|) * rad p x ^ (-α) := by
          have each : ∀ i, ∀ᶠ x in 𝓝 p, x ≠ p → ‖w i x‖ ≤ (∑ i, |(hM i p pS.1).choose|) * rad p x ^ (-α) := by
            intro i
            have h := (hM i p pS.1).choose_spec
            rw [eventually_nhdsWithin_iff] at h
            filter_upwards [h] with x hx ne
            refine (hx ne).trans (mul_le_mul_of_nonneg_right ?_ (Real.rpow_nonneg (rad_nonneg _ _) _))
            exact (le_abs_self _).trans (Finset.single_le_sum (f := fun i => |(hM i p pS.1).choose|)
              (fun _ _ => abs_nonneg _) (Finset.mem_univ i))
          filter_upwards [eventually_all.2 each] with x hx ne i
          exact hx i ne
        refine box_gauss_one_singularity w a b p (off p pS.1 pS.2) (fun i x hx ne => hw i x hx fun h => ?_)
          h0 hα _ bnd hint
        exact ne (only x ((memT x).2 ⟨h, hx⟩))
    · obtain ⟨p, hp, q, hq, ne⟩ := Finset.one_lt_card.1 big
      obtain ⟨j, hj⟩ := Function.ne_iff.1 ne
      -- order the two points along coordinate `j`
      obtain ⟨p, hp, q, hq, lt⟩ : ∃ p ∈ T, ∃ q ∈ T, p j < q j := by
        rcases lt_or_gt_of_ne hj with h | h
        · exact ⟨p, hp, q, hq, h⟩
        · exact ⟨q, hq, p, hp, h⟩
      have pS := (memT p).1 hp
      have qS := (memT q).1 hq
      obtain ⟨s, hs, avoid⟩ : ∃ s ∈ Ioo (p j) (q j), s ∉ S.image fun r => r j :=
        ((Ioo_infinite lt).sdiff (S.image fun r => r j).finite_toSet).nonempty.imp fun s h => ⟨h.1, h.2⟩
      have avoid' : ∀ r ∈ S, r j ≠ s := fun r hr e => avoid (Finset.mem_image.2 ⟨r, hr, e⟩)
      have s1 : a j ≤ s := (pS.2.1 j).trans hs.1.le
      have s2 : s ≤ b j := hs.2.le.trans (qS.2.2 j)
      set b' : Pt n := Function.update b j s with hb'
      set a' : Pt n := Function.update a j s with ha'
      have lower : Icc a b' ⊆ Icc a b := by
        refine Icc_subset_Icc le_rfl fun k => ?_
        rcases eq_or_ne k j with rfl | h
        · simpa [hb'] using s2
        · simp [hb', h]
      have upper : Icc a' b ⊆ Icc a b := by
        refine Icc_subset_Icc (fun k => ?_) le_rfl
        rcases eq_or_ne k j with rfl | h
        · simpa [ha'] using s1
        · simp [ha', h]
      have ab' : a ≤ b' := by
        intro k
        rcases eq_or_ne k j with rfl | h
        · simpa [hb'] using s1
        · simpa [hb', h] using hab k
      have a'b : a' ≤ b := by
        intro k
        rcases eq_or_ne k j with rfl | h
        · simpa [ha'] using s2
        · simpa [ha', h] using hab k
      have off1 : OffBoundary S a b' := by
        intro r hr mem k
        have h := off r hr (lower mem) k
        rcases eq_or_ne k j with rfl | hk
        · have u := mem.2 k
          simp only [hb', Function.update_self] at u ⊢
          exact ⟨h.1, lt_of_le_of_ne u (avoid' r hr)⟩
        · simpa [hb', hk] using h
      have off2 : OffBoundary S a' b := by
        intro r hr mem k
        have h := off r hr (upper mem) k
        rcases eq_or_ne k j with rfl | hk
        · have l := mem.1 k
          simp only [ha', Function.update_self] at l ⊢
          exact ⟨lt_of_le_of_ne l (avoid' r hr).symm, h.2⟩
        · simpa [ha', hk] using h
      have c1 : (S.filter fun r => r ∈ Icc a b').card < N := by
        rw [← hN]
        refine Finset.card_lt_card ⟨fun r hr => ?_, fun sub => ?_⟩
        · have h := Finset.mem_filter.1 hr
          exact (memT r).2 ⟨h.1, lower h.2⟩
        · have u := (Finset.mem_filter.1 (sub hq)).2.2 j
          simp only [hb', Function.update_self] at u
          exact absurd (lt_of_lt_of_le hs.2 u) (lt_irrefl _)
      have c2 : (S.filter fun r => r ∈ Icc a' b).card < N := by
        rw [← hN]
        refine Finset.card_lt_card ⟨fun r hr => ?_, fun sub => ?_⟩
        · have h := Finset.mem_filter.1 hr
          exact (memT r).2 ⟨h.1, upper h.2⟩
        · have l := (Finset.mem_filter.1 (sub hp)).2.1 j
          simp only [ha', Function.update_self] at l
          exact absurd (lt_of_le_of_lt l hs.1) (lt_irrefl _)
      have g1 := ih _ c1 a b' ab' off1 (fun i x hx => hw i x (lower hx)) (hint.mono_set lower) rfl
      have g2 := ih _ c2 a' b a'b off2 (fun i x hx => hw i x (upper hx)) (hint.mono_set upper) rfl
      have faces : ∀ i, i ≠ j →
          ContinuousOn (fun y => w i (i.insertNth (a i) y)) (Icc (a ∘ i.succAbove) (b ∘ i.succAbove)) ∧
          ContinuousOn (fun y => w i (i.insertNth (b i) y)) (Icc (a ∘ i.succAbove) (b ∘ i.succAbove)) := by
        intro i _
        have key : ∀ t : ℝ, (t = a i ∨ t = b i) →
            ContinuousOn (fun y => w i (i.insertNth t y)) (Icc (a ∘ i.succAbove) (b ∘ i.succAbove)) := by
          intro t ht y hy
          have mem : i.insertNth t y ∈ Icc a b := by
            refine Fin.insertNth_mem_Icc.2 ⟨?_, hy⟩
            rcases ht with rfl | rfl
            · exact ⟨le_rfl, hab i⟩
            · exact ⟨hab i, le_rfl⟩
          have out : i.insertNth t y ∉ S := by
            intro hm
            have := off _ hm mem i
            rw [Fin.insertNth_apply_same] at this
            rcases ht with rfl | rfl
            · exact lt_irrefl _ this.1
            · exact lt_irrefl _ this.2
          have cw := (hw i _ mem out).continuousAt
          have ci : Continuous (fun y : Fin n → ℝ => i.insertNth (α := fun _ => ℝ) t y) :=
            Continuous.finInsertNth i continuous_const continuous_id
          exact (cw.comp (f := fun y : Fin n → ℝ => i.insertNth (α := fun _ => ℝ) t y)
            ci.continuousAt).continuousWithinAt
        exact ⟨key _ (Or.inl rfl), key _ (Or.inr rfl)⟩
      rw [integral_box_split a b j s s1 s2 _ hint, boxFlux_split w a b j s s1 s2 faces, g1, g2]

end AimProofs.Cusps
