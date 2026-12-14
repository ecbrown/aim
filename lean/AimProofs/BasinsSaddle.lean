/- Copyright (C) 2026 Eric Brown -/
/-
The measure-theoretic substitute for the stable manifold theorem. Let `V` be once continuously differentiable and
let its derivative at `p` be a symmetric matrix with a positive direction. A cone estimate shows that the points
whose trajectory stays near `p` for all later times lie on a Lipschitz graph over a proper subspace; hence they
form a null set, and so does the set of all points whose trajectory tends to such a `p`, even for uncountably many
`p` at once. No nondegeneracy is needed.
-/
import Mathlib.Analysis.Matrix.Spectrum
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.Calculus.ContDiff.RCLike
import Mathlib.Analysis.Calculus.InverseFunctionTheorem.ApproximatesLinearOn
import Mathlib.MeasureTheory.Measure.Hausdorff
import Mathlib.MeasureTheory.Measure.Lebesgue.EqHaar
import AimProofs.BasinsFlow

open MeasureTheory Filter Set Metric Matrix
open scoped Topology NNReal ENNReal

namespace AimProofs.Basins

variable {n : ℕ}

/-- A set that a map into a null set cannot contract by more than a fixed factor is null. -/
theorem volume_zero_of_expansive {S N : Set (Fin n → ℝ)} (f : (Fin n → ℝ) → (Fin n → ℝ)) (hf : MapsTo f S N)
    (hN : volume N = 0) (C : ℝ≥0) (h : ∀ x ∈ S, ∀ y ∈ S, dist x y ≤ C * dist (f x) (f y)) : volume S = 0 := by
  have inj : InjOn f S := fun x hx y hy e => by
    have := h x hx y hy
    rw [e, dist_self, mul_zero] at this
    exact dist_le_zero.1 this
  set g := Function.invFunOn f S with hg
  have left : ∀ x ∈ S, g (f x) = x := fun x hx => inj.leftInvOn_invFunOn hx
  have lip : LipschitzOnWith C g (f '' S) := by
    refine LipschitzOnWith.of_dist_le_mul ?_
    rintro _ ⟨x, hx, rfl⟩ _ ⟨y, hy, rfl⟩
    rw [left x hx, left y hy]
    exact h x hx y hy
  have sub : S ⊆ g '' (f '' S) := fun x hx => ⟨f x, mem_image_of_mem f hx, left x hx⟩
  have H : (μH[(n : ℝ)] : Measure (Fin n → ℝ)) = volume := by
    have := MeasureTheory.hausdorffMeasure_pi_real (ι := Fin n)
    rwa [Fintype.card_fin] at this
  have zero : volume (f '' S) = 0 := measure_mono_null (image_subset_iff.2 hf) hN
  refine measure_mono_null sub ?_
  have bound := lip.hausdorffMeasure_image_le (d := (n : ℝ)) (Nat.cast_nonneg n)
  rw [H, zero, mul_zero] at bound
  exact le_antisymm bound bot_le

theorem sq_norm_le_sum (z : Fin n → ℝ) : ‖z‖ ^ 2 ≤ ∑ k, z k ^ 2 := by
  have h : ‖z‖ ≤ √(∑ k, z k ^ 2) := by
    refine (pi_norm_le_iff_of_nonneg (Real.sqrt_nonneg _)).2 fun k => ?_
    rw [Real.norm_eq_abs, ← Real.sqrt_sq_eq_abs]
    exact Real.sqrt_le_sqrt (Finset.single_le_sum (fun i _ => sq_nonneg (z i)) (Finset.mem_univ k))
  have := pow_le_pow_left₀ (norm_nonneg z) h 2
  rwa [Real.sq_sqrt (Finset.sum_nonneg fun _ _ => sq_nonneg _)] at this

theorem sum_sq_le_norm (z : Fin n → ℝ) : ∑ k, z k ^ 2 ≤ n * ‖z‖ ^ 2 := by
  have : ∀ k ∈ Finset.univ, z k ^ 2 ≤ ‖z‖ ^ 2 := fun k _ => by
    rw [← sq_abs, ← Real.norm_eq_abs]
    exact pow_le_pow_left₀ (norm_nonneg _) (norm_le_pi_norm z k) 2
  refine (Finset.sum_le_sum this).trans ?_
  simp

/-- An orthonormal basis that diagonalises a real symmetric matrix, in coordinates. -/
theorem exists_diagonal (A : Matrix (Fin n) (Fin n) ℝ) (hA : A.IsSymm) :
    ∃ (u : Fin n → Fin n → ℝ) (μ : Fin n → ℝ),
      (∀ i j, u i ⬝ᵥ u j = if i = j then 1 else 0) ∧
      (∀ y z, ∑ j, (u j ⬝ᵥ y) * (u j ⬝ᵥ z) = y ⬝ᵥ z) ∧
      (∀ j z, u j ⬝ᵥ A *ᵥ z = μ j * (u j ⬝ᵥ z)) ∧
      (∀ j, A *ᵥ u j = μ j • u j) := by
  have hH : A.IsHermitian := by
    rw [Matrix.IsHermitian, conjTranspose_eq_transpose_of_trivial]
    exact hA
  set b := hH.eigenvectorBasis with hb
  have inner_eq : ∀ y z : EuclideanSpace ℝ (Fin n), inner ℝ y z = y.ofLp ⬝ᵥ z.ofLp := by
    intro y z
    rw [EuclideanSpace.inner_eq_star_dotProduct, star_trivial, dotProduct_comm]
  have ev : ∀ j, A *ᵥ (b j).ofLp = hH.eigenvalues j • (b j).ofLp := fun j => hH.mulVec_eigenvectorBasis j
  refine ⟨fun j => (b j).ofLp, hH.eigenvalues, fun i j => ?_, fun y z => ?_, fun j z => ?_, ev⟩
  · rw [← inner_eq]
    exact orthonormal_iff_ite.1 b.orthonormal i j
  · have := b.sum_inner_mul_inner (WithLp.toLp 2 y) (WithLp.toLp 2 z)
    simp only [inner_eq] at this
    rw [← this]
    exact Finset.sum_congr rfl fun j _ => by rw [dotProduct_comm y]
  · rw [dotProduct_mulVec, ← mulVec_transpose, hA.eq, ev, smul_dotProduct, smul_eq_mul]

/-- **Local stable sets are null.** If the derivative of `V` at `p` is a symmetric matrix `A` with `v · A v > 0`
for some `v`, then for some `r > 0` the points having a trajectory that stays in the ball of radius `r` about `p`
form a set of measure zero. -/
theorem exists_null_trapped {V : (Fin n → ℝ) → (Fin n → ℝ)} (hV : ContDiff ℝ 1 V) (p : Fin n → ℝ)
    (A : Matrix (Fin n) (Fin n) ℝ) (hA : A.IsSymm) (hJ : ∀ v, fderiv ℝ V p v = A *ᵥ v)
    (hpos : ∃ v, 0 < v ⬝ᵥ A *ᵥ v) :
    ∃ r > 0, volume {x | ∃ γ, Traj V x γ ∧ ∀ t, 0 ≤ t → γ t ∈ ball p r} = 0 := by
  obtain ⟨u, μ, orth, par, diag, _⟩ := exists_diagonal A hA
  -- coordinates in the eigenbasis
  have sq : ∀ z, ∑ j, (u j ⬝ᵥ z) ^ 2 = ∑ k, z k ^ 2 := by
    intro z
    simp only [sq]
    exact par z z
  have some_pos : ∃ j, 0 < μ j := by
    by_contra h
    push Not at h
    obtain ⟨v, hv⟩ := hpos
    have : v ⬝ᵥ A *ᵥ v ≤ 0 := by
      rw [← par]
      refine Finset.sum_nonpos fun j _ => ?_
      rw [diag, mul_left_comm]
      exact mul_nonpos_of_nonpos_of_nonneg (h j) (mul_self_nonneg _)
    linarith
  obtain ⟨j₀, hj₀⟩ := some_pos
  set P := Finset.univ.filter fun j => 0 < μ j with hP
  have Pne : P.Nonempty := ⟨j₀, by simp [hP, hj₀]⟩
  set lam := P.inf' Pne μ with hlam
  have lam_pos : 0 < lam := by
    rw [hlam, Finset.lt_inf'_iff]
    intro j hj
    exact (Finset.mem_filter.1 hj).2
  have lam_le : ∀ j, 0 < μ j → lam ≤ μ j := fun j hj => Finset.inf'_le _ (by simp [hP, hj])
  set η : ℝ := lam / (2 * (n + 1)) with hη
  have η_pos : 0 < η := div_pos lam_pos (by positivity)
  have nη : n * η ^ 2 ≤ lam ^ 2 / 4 := by
    have e : (n : ℝ) * η ^ 2 = lam ^ 2 / 4 * (n / (n + 1) ^ 2) := by
      rw [hη]
      field_simp
      ring
    rw [e]
    refine mul_le_of_le_one_right (by positivity) ?_
    rw [div_le_one (by positivity)]
    nlinarith [(Nat.cast_nonneg n : (0 : ℝ) ≤ n)]
  have approx : ∃ r > 0, ∀ x ∈ ball p r, ∀ y ∈ ball p r, ‖V x - V y - A *ᵥ (x - y)‖ ≤ η * ‖x - y‖ := by
    have s := ContDiff.hasStrictFDerivAt (x := p) hV one_ne_zero
    have c : (0 : ℝ≥0) < ⟨η, η_pos.le⟩ := η_pos
    obtain ⟨t, ht, h⟩ := s.approximates_deriv_on_nhds (c := ⟨η, η_pos.le⟩) (Or.inr c)
    obtain ⟨r, hr, sub⟩ := Metric.mem_nhds_iff.1 ht
    refine ⟨r, hr, fun x hx y hy => ?_⟩
    rw [← hJ]
    exact h x (sub hx) y (sub hy)
  obtain ⟨r, hr, close⟩ := approx
  refine ⟨r, hr, ?_⟩
  set W := {x | ∃ γ, Traj V x γ ∧ ∀ t, 0 ≤ t → γ t ∈ ball p r} with hW
  set σ : Fin n → ℝ := fun j => if 0 < μ j then 1 else -1 with hσ
  set Q : (Fin n → ℝ) → ℝ := fun z => ∑ j, σ j * (u j ⬝ᵥ z) ^ 2 with hQ
  -- the cone estimate
  have cone : ∀ x ∈ W, ∀ y ∈ W, Q (x - y) ≤ 0 := by
    rintro x ⟨γ, hγ, bγ⟩ y ⟨δ, hδ, bδ⟩
    set d : ℝ → (Fin n → ℝ) := fun t => γ t - δ t with hd
    set d' : ℝ → (Fin n → ℝ) := fun t => V (γ t) - V (δ t) with hd'
    have dd : ∀ t, 0 ≤ t → HasDerivAt d (d' t) t := fun t ht => (hγ.2 t ht).sub (hδ.2 t ht)
    have dc : ∀ j t, 0 ≤ t → HasDerivAt (fun s => u j ⬝ᵥ d s) (u j ⬝ᵥ d' t) t := by
      intro j t ht
      unfold dotProduct
      exact HasDerivAt.fun_sum fun k _ => ((hasDerivAt_pi.1 (dd t ht)) k).const_mul (u j k)
    set dQ : ℝ → ℝ := fun t => ∑ j, σ j * (2 * (u j ⬝ᵥ d t) * (u j ⬝ᵥ d' t)) with hdQ
    have DQ : ∀ t, 0 ≤ t → HasDerivAt (fun s => Q (d s)) (dQ t) t := by
      intro t ht
      refine HasDerivAt.fun_sum fun j _ => ?_
      refine (((dc j t ht).pow 2).const_mul (σ j)).congr_deriv ?_
      norm_num
    have key : ∀ t, 0 ≤ t → lam * Q (d t) ≤ dQ t := by
      intro t ht
      set e := d' t - A *ᵥ d t with he
      have en : ‖e‖ ≤ η * ‖d t‖ := close _ (bγ t ht) _ (bδ t ht)
      have esum : ∑ j, (u j ⬝ᵥ e) ^ 2 ≤ lam ^ 2 / 4 * ∑ j, (u j ⬝ᵥ d t) ^ 2 := by
        rw [sq, sq]
        calc ∑ k, e k ^ 2 ≤ n * ‖e‖ ^ 2 := sum_sq_le_norm e
          _ ≤ n * (η * ‖d t‖) ^ 2 := by
              exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (norm_nonneg _) en 2) (Nat.cast_nonneg n)
          _ = (n * η ^ 2) * ‖d t‖ ^ 2 := by ring
          _ ≤ lam ^ 2 / 4 * ∑ k, d t k ^ 2 :=
              mul_le_mul nη (sq_norm_le_sum _) (sq_nonneg _) (by positivity)
      have split : ∀ j, u j ⬝ᵥ d' t = μ j * (u j ⬝ᵥ d t) + u j ⬝ᵥ e := by
        intro j
        rw [← diag, ← dotProduct_add, he, add_sub_cancel]
      have term : ∀ j, lam * (σ j * (u j ⬝ᵥ d t) ^ 2) + lam / 2 * (u j ⬝ᵥ d t) ^ 2
            - 2 / lam * (u j ⬝ᵥ e) ^ 2 ≤ σ j * (2 * (u j ⬝ᵥ d t) * (u j ⬝ᵥ d' t)) := by
        intro j
        rw [split]
        set a := u j ⬝ᵥ d t
        set b := u j ⬝ᵥ e
        have s2 : σ j ^ 2 = 1 := by
          simp only [hσ]
          split <;> norm_num
        have main : lam * a ^ 2 + lam * (σ j * a ^ 2) ≤ 2 * σ j * μ j * a ^ 2 := by
          simp only [hσ]
          split
          · rename_i h
            nlinarith [mul_le_mul_of_nonneg_right (lam_le j h) (sq_nonneg a)]
          · rename_i h
            nlinarith [mul_nonneg (neg_nonneg.2 (not_lt.1 h)) (sq_nonneg a)]
        have cross : -(lam / 2 * a ^ 2 + 2 / lam * b ^ 2) ≤ 2 * σ j * a * b := by
          have h : 0 ≤ (lam * a + 2 * σ j * b) ^ 2 / (2 * lam) := div_nonneg (sq_nonneg _) (by linarith)
          have e' : (lam * a + 2 * σ j * b) ^ 2 / (2 * lam)
              = lam / 2 * a ^ 2 + 2 * σ j * a * b + 2 / lam * (σ j ^ 2 * b ^ 2) := by
            field_simp
            ring
          rw [e', s2, one_mul] at h
          linarith
        nlinarith [main, cross]
      have total := Finset.sum_le_sum fun j (_ : j ∈ Finset.univ) => term j
      rw [Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum,
        ← Finset.mul_sum] at total
      have : 2 / lam * ∑ j, (u j ⬝ᵥ e) ^ 2 ≤ lam / 2 * ∑ j, (u j ⬝ᵥ d t) ^ 2 := by
        refine (mul_le_mul_of_nonneg_left esum (div_nonneg zero_le_two lam_pos.le)).trans (le_of_eq ?_)
        field_simp
        ring
      change lam * ∑ j, σ j * (u j ⬝ᵥ d t) ^ 2 ≤ ∑ j, σ j * (2 * (u j ⬝ᵥ d t) * (u j ⬝ᵥ d' t))
      linarith
    -- growth
    have grow : ∀ T, 0 ≤ T → Q (d 0) * Real.exp (lam * T) ≤ Q (d T) := by
      intro T hT
      have D : ∀ t, 0 ≤ t → HasDerivAt (fun s => Q (d s) * Real.exp (-(lam * s)))
          ((dQ t - lam * Q (d t)) * Real.exp (-(lam * t))) t := by
        intro t ht
        have ex : HasDerivAt (fun s : ℝ => Real.exp (-(lam * s))) (Real.exp (-(lam * t)) * -lam) t := by
          have : HasDerivAt (fun s : ℝ => -(lam * s)) (-lam) t :=
            (((hasDerivAt_id t).const_mul lam).neg).congr_deriv (by ring)
          exact this.exp
        exact ((DQ t ht).mul ex).congr_deriv (by ring)
      have mono : MonotoneOn (fun s => Q (d s) * Real.exp (-(lam * s))) (Ici 0) := by
        refine monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ici 0)
          (f' := fun t => (dQ t - lam * Q (d t)) * Real.exp (-(lam * t)))
          (fun t ht => (D t ht).continuousAt.continuousWithinAt)
          (fun t ht => (D t (interior_subset ht : t ∈ Ici (0 : ℝ))).hasDerivWithinAt) fun t ht => ?_
        exact mul_nonneg (sub_nonneg.2 (key t (interior_subset ht : t ∈ Ici (0 : ℝ)))) (Real.exp_pos _).le
      have := mono self_mem_Ici hT hT
      simp only [mul_zero, neg_zero, Real.exp_zero, mul_one] at this
      have := mul_le_mul_of_nonneg_right this (Real.exp_pos (lam * T)).le
      rwa [mul_assoc, ← Real.exp_add, neg_add_cancel, Real.exp_zero, mul_one] at this
    have bounded : ∀ T, 0 ≤ T → Q (d T) ≤ n * (2 * r) ^ 2 := by
      intro T hT
      have le1 : Q (d T) ≤ ∑ j, (u j ⬝ᵥ d T) ^ 2 := by
        refine Finset.sum_le_sum fun j _ => mul_le_of_le_one_left (sq_nonneg _) ?_
        simp only [hσ]
        split <;> norm_num
      refine le1.trans ?_
      rw [sq]
      refine (sum_sq_le_norm _).trans (mul_le_mul_of_nonneg_left ?_ (Nat.cast_nonneg n))
      refine pow_le_pow_left₀ (norm_nonneg _) ?_ 2
      rw [hd, ← dist_eq_norm]
      have a := mem_ball.1 (bγ T hT)
      have b := mem_ball'.1 (bδ T hT)
      linarith [dist_triangle (γ T) p (δ T)]
    have e0 : d 0 = x - y := by rw [hd]; simp only [hγ.1, hδ.1]
    rw [← e0]
    by_contra pos
    push Not at pos
    have big : Tendsto (fun T => Q (d 0) * Real.exp (lam * T)) atTop atTop :=
      (Real.tendsto_exp_atTop.comp (tendsto_id.const_mul_atTop lam_pos)).const_mul_atTop pos
    obtain ⟨T, h1, h2⟩ := ((big.eventually_gt_atTop (n * (2 * r) ^ 2)).and (eventually_ge_atTop 0)).exists
    exact absurd (lt_of_lt_of_le h1 ((grow T h2).trans (bounded T h2))) (lt_irrefl _)
  -- the graph over the non-positive directions
  set N := Finset.univ.filter fun j => ¬ 0 < μ j with hNdef
  set L : (Fin n → ℝ) → (Fin n → ℝ) := fun z => ∑ j ∈ N, (u j ⬝ᵥ z) • u j with hL
  have coord : ∀ i z, u i ⬝ᵥ L z = if i ∈ N then u i ⬝ᵥ z else 0 := by
    intro i z
    simp only [hL, dotProduct_sum, dotProduct_smul, orth, smul_eq_mul, mul_ite, mul_one, mul_zero]
    exact Finset.sum_ite_eq N i _
  have Lsub : ∀ x y, L (x - y) = L x - L y := by
    intro x y
    simp only [hL, dotProduct_sub, sub_smul, Finset.sum_sub_distrib]
  let H : Submodule ℝ (Fin n → ℝ) :=
    { carrier := {z | u j₀ ⬝ᵥ z = 0}
      add_mem' := fun {a b} (ha : _ = 0) (hb : _ = 0) => by
        change u j₀ ⬝ᵥ (a + b) = 0
        rw [dotProduct_add, ha, hb, add_zero]
      zero_mem' := dotProduct_zero _
      smul_mem' := fun c a (ha : _ = 0) => by
        change u j₀ ⬝ᵥ (c • a) = 0
        rw [dotProduct_smul, ha, smul_zero] }
  have Hproper : H ≠ ⊤ := by
    intro h
    have : u j₀ ∈ H := h ▸ Submodule.mem_top
    have z : u j₀ ⬝ᵥ u j₀ = 0 := this
    rw [orth, if_pos rfl] at z
    exact one_ne_zero z
  refine volume_zero_of_expansive (N := (H : Set (Fin n → ℝ))) L (fun x _ => ?_)
    (Measure.addHaar_submodule volume H Hproper) (2 * n) fun x hx y hy => ?_
  · change u j₀ ⬝ᵥ L x = 0
    rw [coord, if_neg]
    simp [hNdef, hj₀]
  · have c := cone x hx y hy
    set z := x - y with hz
    have total : ∑ j, (u j ⬝ᵥ z) ^ 2 ≤ 2 * ∑ j, (u j ⬝ᵥ L z) ^ 2 := by
      have e : ∀ j, (u j ⬝ᵥ z) ^ 2 = 2 * (u j ⬝ᵥ L z) ^ 2 + σ j * (u j ⬝ᵥ z) ^ 2 := by
        intro j
        rw [coord]
        by_cases h : 0 < μ j
        · have : j ∉ N := by simp [hNdef, h]
          rw [if_neg this]
          simp [hσ, h]
        · have : j ∈ N := by simpa [hNdef] using not_lt.1 h
          rw [if_pos this]
          simp only [hσ, if_neg h]
          ring
      rw [Finset.sum_congr rfl fun j _ => e j, Finset.sum_add_distrib, ← Finset.mul_sum]
      change _ + Q z ≤ _
      linarith
    rw [sq, sq] at total
    have a := (sq_norm_le_sum z).trans (total.trans (mul_le_mul_of_nonneg_left (sum_sq_le_norm (L z)) zero_le_two))
    have n1 : (1 : ℝ) ≤ n := by exact_mod_cast Nat.one_le_iff_ne_zero.2 fun h => by subst h; exact j₀.elim0
    have b : ‖z‖ ^ 2 ≤ (2 * n * ‖L z‖) ^ 2 := by
      refine a.trans ?_
      have : (2 : ℝ) * n ≤ (2 * n) ^ 2 := by nlinarith
      calc 2 * ((n : ℝ) * ‖L z‖ ^ 2) = (2 * n) * ‖L z‖ ^ 2 := by ring
        _ ≤ (2 * n) ^ 2 * ‖L z‖ ^ 2 := mul_le_mul_of_nonneg_right this (sq_nonneg _)
        _ = (2 * n * ‖L z‖) ^ 2 := by ring
    have := (pow_le_pow_iff_left₀ (norm_nonneg _) (by positivity) two_ne_zero).1 b
    rw [dist_eq_norm, dist_eq_norm, ← Lsub]
    simpa using this

/-- Points whose trajectory reaches a null set at time `T`, staying in a ball until then, form a null set. -/
theorem volume_pullback_zero {V : (Fin n → ℝ) → (Fin n → ℝ)} (hV : ContDiff ℝ 1 V) {N : Set (Fin n → ℝ)}
    (hN : volume N = 0) (T R : ℝ) (hT : 0 ≤ T) :
    volume {x | ∃ γ, Traj V x γ ∧ (∀ t ∈ Icc 0 T, γ t ∈ closedBall 0 R) ∧ γ T ∈ N} = 0 := by
  set S := {x | ∃ γ, Traj V x γ ∧ (∀ t ∈ Icc 0 T, γ t ∈ closedBall 0 R) ∧ γ T ∈ N} with hS
  have ex : ∀ x, ∃ γ : ℝ → (Fin n → ℝ), x ∈ S →
      Traj V x γ ∧ (∀ t ∈ Icc 0 T, γ t ∈ closedBall 0 R) ∧ γ T ∈ N := by
    intro x
    by_cases h : x ∈ S
    · obtain ⟨γ, hγ⟩ := h
      exact ⟨γ, fun _ => hγ⟩
    · exact ⟨fun _ => 0, fun c => absurd c h⟩
  choose g hg using ex
  obtain ⟨K, hK⟩ := exists_lipschitzOnWith_ball hV R
  refine volume_zero_of_expansive (fun x => g x T) (fun x hx => (hg x hx).2.2) hN
    ⟨Real.exp (K * T), (Real.exp_pos _).le⟩ fun x hx y hy => ?_
  have := dist_backward hT hK (fun t ht => (hg x hx).1.2 t ht.1) (fun t ht => (hg y hy).1.2 t ht.1)
    (hg x hx).2.1 (hg y hy).2.1
  rw [(hg x hx).1.1, (hg y hy).1.1, mul_comm] at this
  exact this

/-- `p` has a direction along which the flow pushes away: the derivative of `V` at `p` is a symmetric matrix
`A` with `v · A v > 0` for some `v`. -/
def HasUnstableDirection (V : (Fin n → ℝ) → (Fin n → ℝ)) (p : Fin n → ℝ) : Prop :=
  ∃ A : Matrix (Fin n) (Fin n) ℝ, A.IsSymm ∧ (∀ v, fderiv ℝ V p v = A *ᵥ v) ∧ ∃ v, 0 < v ⬝ᵥ A *ᵥ v

/-- **Stable sets are null**: for any set `Z` of points each with an unstable direction, countable or not,
the points whose trajectory tends to a point of `Z` form a set of measure zero. -/
theorem volume_stable_zero {V : (Fin n → ℝ) → (Fin n → ℝ)} (hV : ContDiff ℝ 1 V) (Z : Set (Fin n → ℝ))
    (hZ : ∀ p ∈ Z, HasUnstableDirection V p) : volume {x | ∃ p ∈ Z, x ∈ basin V p} = 0 := by
  have loc : ∀ p : Z, ∃ r > 0, volume {x | ∃ γ, Traj V x γ ∧ ∀ t, 0 ≤ t → γ t ∈ ball (p : Fin n → ℝ) r} = 0 := by
    intro p
    obtain ⟨A, hA, hJ, hv⟩ := hZ p p.2
    exact exists_null_trapped hV p A hA hJ hv
  choose r hr null using loc
  obtain ⟨C, hC, cover⟩ := TopologicalSpace.isOpen_iUnion_countable (fun p : Z => ball (p : Fin n → ℝ) (r p))
    fun _ => isOpen_ball
  have : Countable C := hC.to_subtype
  set W : Z → Set (Fin n → ℝ) := fun p => {x | ∃ γ, Traj V x γ ∧ ∀ t, 0 ≤ t → γ t ∈ ball (p : Fin n → ℝ) (r p)}
    with hW
  set S : C → ℕ → ℕ → Set (Fin n → ℝ) := fun p T R =>
    {x | ∃ γ, Traj V x γ ∧ (∀ t ∈ Icc 0 (T : ℝ), γ t ∈ closedBall 0 (R : ℝ)) ∧ γ T ∈ W p} with hS
  have sub : {x | ∃ p ∈ Z, x ∈ basin V p} ⊆ ⋃ p : C, ⋃ T : ℕ, ⋃ R : ℕ, S p T R := by
    rintro x ⟨q, hq, γ, hγ, hl⟩
    have : q ∈ ⋃ p ∈ C, ball (p : Fin n → ℝ) (r p) := by
      rw [cover]
      exact mem_iUnion.2 ⟨⟨q, hq⟩, mem_ball_self (hr _)⟩
    obtain ⟨p, hp, hqp⟩ := mem_iUnion₂.1 this
    obtain ⟨M, hM⟩ := eventually_atTop.1 (hl.eventually (isOpen_ball.mem_nhds hqp))
    obtain ⟨T, hT⟩ := exists_nat_ge (max M 0)
    have T0 : (0 : ℝ) ≤ T := Nat.cast_nonneg T
    obtain ⟨R, hR⟩ := hγ.exists_bound_of_tendsto hl
    refine mem_iUnion.2 ⟨⟨p, hp⟩, mem_iUnion.2 ⟨T, mem_iUnion.2 ⟨R, γ, hγ, fun t ht => hR t ht.1, ?_⟩⟩⟩
    refine ⟨fun t => γ (t + T), hγ.shift T0, fun t ht => hM _ ?_⟩
    exact ((le_max_left _ _).trans hT).trans (le_add_of_nonneg_left ht)
  refine measure_mono_null sub ?_
  refine measure_iUnion_null fun p => measure_iUnion_null fun T => measure_iUnion_null fun R => ?_
  exact volume_pullback_zero hV (null p) T R (Nat.cast_nonneg T)

/-- In particular the basin of a point with an unstable direction is null. -/
theorem volume_basin_zero {V : (Fin n → ℝ) → (Fin n → ℝ)} (hV : ContDiff ℝ 1 V) {p : Fin n → ℝ}
    (hp : HasUnstableDirection V p) : volume (basin V p) = 0 := by
  have := volume_stable_zero hV {p} fun q hq => by
    rw [mem_singleton_iff.1 hq]
    exact hp
  simpa using this

end AimProofs.Basins
