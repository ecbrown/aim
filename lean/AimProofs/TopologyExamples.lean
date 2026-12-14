/- Copyright (C) 2026 Eric Brown -/
/-
Instances: a density with two maxima and one bond point, which shows that the hypotheses of the counting relation can
be met and that a list satisfying the relation need not be complete; and a periodic function on any torus.
-/
import AimProofs.TopologySymmetry
import AimProofs.TopologyBondPath
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv

open MeasureTheory Set Filter Matrix
open scoped Topology

namespace AimProofs.Topo

variable {n : ℕ}

/-- The number of negative eigenvalues of a diagonal matrix is the number of negative entries. -/
lemma numNeg_diagonal {m : Type*} [Fintype m] [DecidableEq m] (d : m → ℝ) (h : (diagonal d).IsHermitian) :
    numNeg h = (Finset.univ.filter fun i => d i < 0).card := by
  rw [← sigNeg_eq_numNeg, toQuadraticForm_diagonal,
    QuadraticForm.sigNeg_of_equiv_weightedSumSquares (QuadraticMap.Equivalent.refl _),
    ← Set.ncard_coe_finset]
  simp

lemma negIndex_of_diagonal {f : Pt n → ℝ} {x : Pt n} (d : Fin (n + 1) → ℝ) (h : hess f x = diagonal d) :
    negIndex f x = (Finset.univ.filter fun i => d i < 0).card := by
  have hH : (hess f x).IsHermitian := h ▸ isHermitian_diagonal d
  rw [negIndex, dite_eq_left hH, ← numNeg_diagonal d (isHermitian_diagonal d)]
  congr 1

/-- The Hessian of a function whose gradient has components depending on their own coordinate only. -/
lemma hess_of_separate {f : Pt n → ℝ} (g g' : Fin (n + 1) → ℝ → ℝ)
    (hg : grad f = fun x i => g i (x i)) (hd : ∀ i s, HasDerivAt (g i) (g' i s) s) (x : Pt n) :
    hess f x = diagonal fun i => g' i (x i) := by
  have h : HasFDerivAt (grad f)
      (ContinuousLinearMap.pi fun i => g' i (x i) • (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin (n + 1) => ℝ) i)) x := by
    rw [hg]
    exact hasFDerivAt_pi.2 fun i => (hd i (x i)).comp_hasFDerivAt x (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin (n + 1) => ℝ) i).hasFDerivAt
  ext r c
  rw [hess, jac, Matrix.of_apply, h.fderiv]
  by_cases hrc : r = c
  · subst hrc; simp
  · simp [hrc]

/-- Two maxima on the first axis with one bond point between them. -/
def pairDensity (x : Pt 2) : ℝ := -(x 0 ^ 2 - 1) ^ 2 - x 1 ^ 2 - x 2 ^ 2

/-- Its gradient, component by component. -/
def pairSlope : Fin 3 → ℝ → ℝ := ![fun s => -4 * s * (s ^ 2 - 1), fun s => -2 * s, fun s => -2 * s]

/-- The point `(s, 0, 0)`. -/
def onAxis (s : ℝ) : Pt 2 := ![s, 0, 0]

lemma contDiff_pairDensity : ContDiff ℝ 3 pairDensity := by
  unfold pairDensity
  have h : ∀ i : Fin 3, ContDiff ℝ 3 fun x : Pt 2 => x i := fun i => contDiff_pi.1 contDiff_id i
  exact (((((h 0).pow 2).sub contDiff_const).pow 2).neg.sub ((h 1).pow 2)).sub ((h 2).pow 2)

lemma grad_pairDensity : grad pairDensity = fun x i => pairSlope i (x i) := by
  funext x i
  have h : ∀ j : Fin 3, HasFDerivAt (fun y : Pt 2 => y j) (ContinuousLinearMap.proj j) x :=
    fun j => (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin (2 + 1) => ℝ) j).hasFDerivAt
  have hd := (((((h 0).pow 2).sub_const 1).pow 2).neg.sub ((h 1).pow 2)).sub ((h 2).pow 2)
  have e : fderiv ℝ pairDensity x = _ := hd.fderiv
  rw [grad, e]
  fin_cases i <;> simp [pairSlope] ; ring

lemma hess_pairDensity (x : Pt 2) :
    hess pairDensity x = diagonal ![-12 * x 0 ^ 2 + 4, -2, -2] := by
  rw [hess_of_separate pairSlope ![fun s => -12 * s ^ 2 + 4, fun _ => -2, fun _ => -2] grad_pairDensity]
  · congr 1
    funext i
    fin_cases i <;> rfl
  · intro i s
    have h1 : HasDerivAt (fun s : ℝ => -4 * s * (s ^ 2 - 1)) (-12 * s ^ 2 + 4) s := by
      have := ((hasDerivAt_id s).const_mul (-4)).mul (((hasDerivAt_id s).pow 2).sub_const 1)
      refine this.congr_deriv ?_
      simp
      ring
    have h2 : HasDerivAt (fun s : ℝ => -2 * s) (-2) s := by
      simpa using (hasDerivAt_id s).const_mul (-2 : ℝ)
    fin_cases i
    · exact h1
    · exact h2
    · exact h2

lemma inward_pairDensity : InwardAtInfinity (grad pairDensity) := by
  refine ⟨2, fun x hx => ?_⟩
  have h3 : ∀ f : Fin (2 + 1) → ℝ, ∑ i, f i = f 0 + f 1 + f 2 := fun f => Fin.sum_univ_three f
  rw [grad_pairDensity]
  unfold sq at hx
  rw [h3] at hx ⊢
  change -4 * x 0 * (x 0 ^ 2 - 1) * x 0 + -2 * x 1 * x 1 + -2 * x 2 * x 2 < 0
  rcases le_or_gt 2 (x 0 ^ 2) with h | h
  · nlinarith [mul_le_mul_of_nonneg_right h (_root_.sq_nonneg (x 0)), _root_.sq_nonneg (x 1),
      _root_.sq_nonneg (x 2)]
  · nlinarith [_root_.sq_nonneg (2 * x 0 ^ 2 - 1)]

/-- The three critical points, and no others. -/
theorem critical_pairDensity (x : Pt 2) :
    grad pairDensity x = 0 ↔ x ∈ ({onAxis (-1), onAxis 0, onAxis 1} : Finset (Pt 2)) := by
  have hax : ∀ s, x = onAxis s ↔ x 0 = s ∧ x 1 = 0 ∧ x 2 = 0 := by
    intro s
    constructor
    · rintro rfl
      simp [onAxis]
    · rintro ⟨h0, h1, h2⟩
      funext i
      fin_cases i <;> simpa [onAxis]
  have hg : grad pairDensity x = 0 ↔ (x 0 = -1 ∨ x 0 = 0 ∨ x 0 = 1) ∧ x 1 = 0 ∧ x 2 = 0 := by
    have hz : -4 * x 0 * (x 0 ^ 2 - 1) = 0 ↔ x 0 = -1 ∨ x 0 = 0 ∨ x 0 = 1 := by
      rw [mul_eq_zero, mul_eq_zero, sub_eq_zero, sq_eq_one_iff]
      norm_num
      tauto
    rw [grad_pairDensity, ← hz, funext_iff]
    simp [Fin.forall_fin_succ, pairSlope]
  simp only [Finset.mem_insert, Finset.mem_singleton, hax, hg]
  tauto

lemma data_pairDensity (s : ℝ) (hs : s = -1 ∨ s = 0 ∨ s = 1) :
    (hess pairDensity (onAxis s)).det ≠ 0
      ∧ negIndex pairDensity (onAxis s) = if s = 0 then 2 else 3 := by
  have h := hess_pairDensity (onAxis s)
  have h0 : onAxis s 0 = s := rfl
  rw [h0] at h
  refine ⟨?_, ?_⟩
  · rw [h, det_diagonal, Fin.prod_univ_three]
    rcases hs with rfl | rfl | rfl <;> norm_num
  · rw [negIndex_of_diagonal _ h, Finset.card_filter, Fin.sum_univ_three]
    rcases hs with rfl | rfl | rfl <;> norm_num

/-- **The relation does not prove completeness.** There is a smooth function on three-space, meeting every
hypothesis of the counting relation, with a list of its critical points that satisfies `n - b + r - c = 1` and
omits two of them: a maximum and a bond point, which cancel. -/
theorem relation_does_not_prove_completeness :
    ∃ (ρ : Pt 2 → ℝ) (S T : Finset (Pt 2)),
      ContDiff ℝ 3 ρ ∧ InwardAtInfinity (grad ρ) ∧ (∀ x, grad ρ x = 0 ↔ x ∈ S) ∧ (∀ z ∈ S, (hess ρ z).det ≠ 0)
      ∧ T ⊆ S ∧ T.card = 1 ∧ S.card = 3
      ∧ (countType ρ S 3 = 2 ∧ countType ρ S 2 = 1 ∧ countType ρ S 1 = 0 ∧ countType ρ S 0 = 0)
      ∧ (countType ρ T 3 : ℤ) - countType ρ T 2 + countType ρ T 1 - countType ρ T 0 = 1 := by
  have hne : ∀ s t : ℝ, s ≠ t → onAxis s ≠ onAxis t := fun s t h e => h (congrFun e 0)
  have d1 := data_pairDensity (-1) (Or.inl rfl)
  have d2 := data_pairDensity 0 (Or.inr (Or.inl rfl))
  have d3 := data_pairDensity 1 (Or.inr (Or.inr rfl))
  rw [ite_eq_right (by norm_num : (-1 : ℝ) ≠ 0)] at d1
  rw [ite_eq_left rfl] at d2
  rw [ite_eq_right (one_ne_zero)] at d3
  refine ⟨pairDensity, {onAxis (-1), onAxis 0, onAxis 1}, {onAxis 1}, contDiff_pairDensity,
    inward_pairDensity, critical_pairDensity, ?_, ?_, rfl, ?_, ?_, ?_⟩
  · intro z hz
    simp only [Finset.mem_insert, Finset.mem_singleton] at hz
    rcases hz with rfl | rfl | rfl
    exacts [d1.1, d2.1, d3.1]
  · simp
  · rw [Finset.card_insert_of_notMem, Finset.card_pair (hne _ _ (by norm_num))]
    simp only [Finset.mem_insert, Finset.mem_singleton, not_or]
    exact ⟨hne _ _ (by norm_num), hne _ _ (by norm_num)⟩
  · have h12 : onAxis (-1) ≠ onAxis 0 := hne _ _ (by norm_num)
    have h13 : onAxis (-1) ≠ onAxis 1 := hne _ _ (by norm_num)
    have h23 : onAxis 0 ≠ onAxis 1 := hne _ _ (by norm_num)
    have : ∀ k, countType pairDensity {onAxis (-1), onAxis 0, onAxis 1} k
        = (if 3 = k then 1 else 0) + ((if 2 = k then 1 else 0) + (if 3 = k then 1 else 0)) := by
      intro k
      rw [countType, Finset.card_filter, Finset.sum_insert (by simp [h12, h13]), Finset.sum_pair h23,
        d1.2, d2.2, d3.2]
    simp [this]
  · have : ∀ k, countType pairDensity {onAxis 1} k = if 3 = k then 1 else 0 := by
      intro k
      rw [countType, Finset.card_filter, Finset.sum_singleton, d3.2]
    simp [this]

/-- In the same example, gradient paths run along the axis from the bond point to each maximum. -/
theorem bondPath_pairDensity :
    AscentPath pairDensity ((fun s : ℝ => (0 : Pt 2) + s • onAxis 1) '' Ioo (-1) 0) (onAxis 0) (onAxis (-1))
      ∧ AscentPath pairDensity ((fun s : ℝ => (0 : Pt 2) + s • onAxis 1) '' Ioo 0 1) (onAxis 0) (onAxis 1) := by
  have hax : ∀ s : ℝ, (0 : Pt 2) + s • onAxis 1 = onAxis s := by
    intro s
    funext i
    fin_cases i <;> simp [onAxis]
  have h := bondPath_on_line (ρ := pairDensity) (p := 0) (v := onAxis 1) (g := fun s => -4 * s * (s ^ 2 - 1))
    (by fun_prop)
    (fun s => by
      rw [hax, grad_pairDensity]
      funext i
      fin_cases i <;> simp [onAxis, pairSlope])
    (a := -1) (c := 0) (b := 1) (by norm_num) one_pos (by norm_num) (by norm_num) (by norm_num)
    (fun s hs => by
      have h1 : s ^ 2 - 1 < 0 := by nlinarith [hs.1, hs.2]
      exact mul_neg_of_pos_of_neg (by linarith [hs.2]) h1)
    (fun s hs => by
      have h1 : s ^ 2 - 1 < 0 := by nlinarith [hs.1, hs.2]
      exact mul_pos_of_neg_of_neg (by linarith [hs.1]) h1)
  simpa only [hax] using h

/-! ### A periodic instance -/

/-- The sum of `cos (2 pi x_i)`. -/
noncomputable def cosDensity (x : Pt n) : ℝ := ∑ i, Real.cos (2 * Real.pi * x i)

lemma grad_cosDensity :
    grad (cosDensity (n := n)) = fun x i => -(2 * Real.pi) * Real.sin (2 * Real.pi * x i) := by
  funext x i
  have h : HasFDerivAt (cosDensity (n := n))
      (∑ j, (-Real.sin (2 * Real.pi * x j) * (2 * Real.pi)) • (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin (n + 1) => ℝ) j)) x := by
    unfold cosDensity
    refine HasFDerivAt.fun_sum fun j _ => ?_
    have h1 : HasDerivAt (fun s => Real.cos (2 * Real.pi * s)) (-Real.sin (2 * Real.pi * x j) * (2 * Real.pi)) (x j) := by
      simpa using ((hasDerivAt_id (x j)).const_mul (2 * Real.pi)).cos
    exact h1.comp_hasFDerivAt x (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin (n + 1) => ℝ) j).hasFDerivAt
  rw [grad, h.fderiv]
  simp [Pi.single_apply]
  ring

lemma hess_cosDensity (x : Pt n) :
    hess cosDensity x = diagonal fun i => -(2 * Real.pi) ^ 2 * Real.cos (2 * Real.pi * x i) := by
  refine hess_of_separate (fun _ s => -(2 * Real.pi) * Real.sin (2 * Real.pi * s))
    (fun _ s => -(2 * Real.pi) ^ 2 * Real.cos (2 * Real.pi * s)) grad_cosDensity (fun _ s => ?_) x
  have := (((hasDerivAt_id s).const_mul (2 * Real.pi)).sin).const_mul (-(2 * Real.pi))
  refine this.congr_deriv ?_
  simp
  ring

/-- The point with coordinates `1/2` where `b` holds and `0` elsewhere. -/
noncomputable def halfPoint (b : Fin (n + 1) → Bool) : Pt n := fun i => if b i then 1 / 2 else 0

/-- **The periodic hypotheses can be met**: `cosDensity` has, up to integer translations, the `2^(n+1)` critical
points with coordinates `0` or `1/2`, all nondegenerate, and their Jacobian signs sum to zero. -/
theorem periodic_instance :
    ∃ T : Finset (Pt n), T.card = 2 ^ (n + 1) ∧ ContDiff ℝ 3 (cosDensity (n := n))
      ∧ UnitPeriodic (grad (cosDensity (n := n)))
      ∧ (∀ t ∈ T, grad cosDensity t = 0) ∧ (∀ x, grad cosDensity x = 0 → ∃ t ∈ T, ∃ k, x = shift t k)
      ∧ (∀ s ∈ T, ∀ t ∈ T, ∀ k, s = shift t k → s = t) ∧ (∀ t ∈ T, (hess cosDensity t).det ≠ 0)
      ∧ ∑ t ∈ T, Real.sign (hess cosDensity t).det = 0 := by
  classical
  have hinj : Function.Injective (halfPoint (n := n)) := by
    intro a b h
    funext i
    have := congrFun h i
    unfold halfPoint at this
    cases ha : a i <;> cases hb : b i <;> simp [ha, hb] at this ⊢
  set T : Finset (Pt n) := Finset.univ.image halfPoint with hT
  have hmem : ∀ t ∈ T, ∃ b, t = halfPoint b := fun t ht => by
    obtain ⟨b, _, rfl⟩ := Finset.mem_image.1 ht
    exact ⟨b, rfl⟩
  have hs : ContDiff ℝ 3 (cosDensity (n := n)) := by
    unfold cosDensity
    exact ContDiff.sum fun i _ => (contDiff_const.mul (contDiff_pi.1 contDiff_id i)).cos
  have hper : UnitPeriodic (grad (cosDensity (n := n))) := by
    intro i x
    rw [grad_cosDensity]
    funext j
    rcases eq_or_ne j i with rfl | h
    · simp only [Pi.add_apply, Pi.single_eq_same, mul_add, mul_one, Real.sin_add_two_pi]
    · simp [h]
  have hcrit : ∀ t ∈ T, grad cosDensity t = 0 := by
    intro t ht
    obtain ⟨b, rfl⟩ := hmem t ht
    rw [grad_cosDensity]
    funext i
    have : Real.sin (2 * Real.pi * halfPoint b i) = 0 := by
      unfold halfPoint
      split_ifs
      · rw [show 2 * Real.pi * (1 / 2) = Real.pi by ring, Real.sin_pi]
      · rw [mul_zero, Real.sin_zero]
    simp [this]
  have hcover : ∀ x : Pt n, grad cosDensity x = 0 → ∃ t ∈ T, ∃ k, x = shift t k := by
    intro x hx
    have : ∀ i, ∃ m : ℤ, (m : ℝ) = 2 * x i := by
      intro i
      have h := congrFun hx i
      rw [grad_cosDensity] at h
      have h0 : Real.sin (2 * Real.pi * x i) = 0 :=
        (mul_eq_zero.1 h).resolve_left (neg_ne_zero.2 (mul_ne_zero two_ne_zero Real.pi_ne_zero))
      obtain ⟨m, hm⟩ := Real.sin_eq_zero_iff.1 h0
      refine ⟨m, mul_right_cancel₀ Real.pi_ne_zero ?_⟩
      rw [hm]; ring
    choose m hm using this
    refine ⟨halfPoint fun i => decide (m i % 2 = 1), Finset.mem_image_of_mem _ (Finset.mem_univ _),
      fun i => m i / 2, funext fun i => ?_⟩
    have hdm : (m i : ℝ) = ((m i % 2 : ℤ) : ℝ) + 2 * ((m i / 2 : ℤ) : ℝ) := by
      exact_mod_cast (Int.emod_add_mul_ediv (m i) 2).symm
    have hx2 := hm i
    unfold shift halfPoint
    rcases Int.emod_two_eq_zero_or_one (m i) with h | h
    · rw [h, Int.cast_zero] at hdm
      simp [h]; linarith
    · rw [h, Int.cast_one] at hdm
      simp [h]; linarith
  have hdist : ∀ s ∈ T, ∀ t ∈ T, ∀ k, s = shift t k → s = t := by
    intro s hs' t ht k h
    obtain ⟨a, rfl⟩ := hmem s hs'
    obtain ⟨b, rfl⟩ := hmem t ht
    funext i
    have hi := congrFun h i
    have hbound : ∀ c : Fin (n + 1) → Bool, 0 ≤ halfPoint c i ∧ halfPoint c i ≤ 1 / 2 := by
      intro c
      unfold halfPoint
      split_ifs <;> norm_num
    unfold shift at hi
    have h1 : (-1 : ℝ) < (k i : ℝ) := by linarith [(hbound a).1, (hbound b).2]
    have h2 : (k i : ℝ) < 1 := by linarith [(hbound a).2, (hbound b).1]
    have h3 : (-1 : ℤ) < k i := by exact_mod_cast h1
    have h4 : k i < (1 : ℤ) := by exact_mod_cast h2
    have : k i = 0 := by omega
    rw [hi, this, Int.cast_zero, add_zero]
  have hnd : ∀ t ∈ T, (hess cosDensity t).det ≠ 0 := by
    intro t ht
    obtain ⟨b, rfl⟩ := hmem t ht
    rw [hess_cosDensity, det_diagonal]
    refine Finset.prod_ne_zero_iff.2 fun i _ => mul_ne_zero ?_ ?_
    · exact neg_ne_zero.2 (pow_ne_zero 2 (mul_ne_zero two_ne_zero Real.pi_ne_zero))
    · unfold halfPoint
      split_ifs
      · rw [show 2 * Real.pi * (1 / 2) = Real.pi by ring, Real.cos_pi]; norm_num
      · rw [mul_zero, Real.cos_zero]; exact one_ne_zero
  refine ⟨T, ?_, hs, hper, hcrit, hcover, hdist, hnd, ?_⟩
  · rw [hT, Finset.card_image_of_injective _ hinj, Finset.card_univ, Fintype.card_fun, Fintype.card_bool,
      Fintype.card_fin]
  · exact sum_sign_det_of_periodic (contDiff_grad hs) hper T hcrit hcover hdist hnd

end AimProofs.Topo
