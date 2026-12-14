/- Copyright (C) 2026 Eric Brown -/
/-
Existence and uniqueness of a zero of a vector field in a box of `R^n` from bounds that an interval program can
supply (a Krawczyk test in radius form), a test that excludes zeros, completeness of a finite covering, and an
example showing that sampling the derivative at the points `-1, 0, 1` of each coordinate proves nothing.
-/
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Pi
import Mathlib.Analysis.Calculus.Deriv.Prod
import Mathlib.Analysis.Calculus.FDeriv.Pi
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.LinearAlgebra.Matrix.ToLinearEquiv
import Mathlib.LinearAlgebra.Matrix.NonsingularInverse
import Mathlib.Topology.MetricSpace.Contracting
import Mathlib.Topology.Algebra.Module.FiniteDimension
import Mathlib.Data.Matrix.Mul
import Mathlib.Data.Fin.VecNotation
import Mathlib.Data.Set.Card
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.FinCases

open Matrix Set

namespace AimProofs.Certify

variable {n : ℕ}

/-- The closed box with centre `c` and half widths `r`. -/
def box (c r : Fin n → ℝ) : Set (Fin n → ℝ) := {x | ∀ i, |x i - c i| ≤ r i}

/-- A real matrix as a continuous linear map of coordinate space. -/
noncomputable def jac (J : Matrix (Fin n) (Fin n) ℝ) : (Fin n → ℝ) →L[ℝ] (Fin n → ℝ) :=
  LinearMap.toContinuousLinearMap J.mulVecLin

@[simp] theorem jac_apply (J : Matrix (Fin n) (Fin n) ℝ) (v : Fin n → ℝ) : jac J v = J *ᵥ v := rfl

theorem centre_mem_box {c r x : Fin n → ℝ} (hx : x ∈ box c r) : c ∈ box c r := fun i => by
  simpa using (abs_nonneg _).trans (hx i)

theorem segment_mem_box {c r x z : Fin n → ℝ} (hx : x ∈ box c r) (hz : z ∈ box c r) {t : ℝ} (h0 : 0 ≤ t)
    (h1 : t ≤ 1) : z + t • (x - z) ∈ box c r := by
  intro i
  have e : (z + t • (x - z)) i - c i = (1 - t) * (z i - c i) + t * (x i - c i) := by
    simp only [Pi.add_apply, Pi.smul_apply, Pi.sub_apply, smul_eq_mul]
    ring
  rw [e]
  refine (abs_add_le _ _).trans ?_
  rw [abs_mul, abs_mul, abs_of_nonneg (sub_nonneg.2 h1), abs_of_nonneg h0]
  have a := mul_le_mul_of_nonneg_left (hz i) (sub_nonneg.2 h1)
  have b := mul_le_mul_of_nonneg_left (hx i) h0
  linarith

/-- Mean value bound on a box for `x ↦ A x + C F x`: if every entry of its derivative `A + C J` is bounded by `G`
on the box, each component changes by at most `Σ_j G i j |x j - z j|`. -/
theorem mean_value_box {F : (Fin n → ℝ) → (Fin n → ℝ)} {J : (Fin n → ℝ) → Matrix (Fin n) (Fin n) ℝ}
    {c r : Fin n → ℝ} (hJ : ∀ x ∈ box c r, HasFDerivAt F (jac (J x)) x) (A C G : Matrix (Fin n) (Fin n) ℝ)
    (hG : ∀ x ∈ box c r, ∀ i j, |(A + C * J x) i j| ≤ G i j) {x z : Fin n → ℝ} (hx : x ∈ box c r)
    (hz : z ∈ box c r) (i : Fin n) :
    |(A *ᵥ x + C *ᵥ F x) i - (A *ᵥ z + C *ᵥ F z) i| ≤ ∑ j, G i j * |x j - z j| := by
  set v := x - z with hv
  let g : ℝ → ℝ := fun t => (A *ᵥ (z + t • v) + C *ᵥ F (z + t • v)) i
  have hd : ∀ t ∈ Icc (0 : ℝ) 1, HasDerivAt g (((A + C * J (z + t • v)) *ᵥ v) i) t := by
    intro t ht
    have hm : z + t • v ∈ box c r := segment_mem_box hx hz ht.1 ht.2
    have hp : HasDerivAt (fun t : ℝ => z + t • v) v t := by
      simpa using ((hasDerivAt_id t).smul_const v).const_add z
    have hF := (hJ _ hm).comp_hasDerivAt t hp
    have hA := (jac A).hasFDerivAt.comp_hasDerivAt t hp
    have hC := (jac C).hasFDerivAt.comp_hasDerivAt t hF
    have h := hasDerivAt_pi.1 (hA.add hC) i
    have e : (jac A v + jac C (jac (J (z + t • v)) v)) i = ((A + C * J (z + t • v)) *ᵥ v) i := by
      simp only [jac_apply, Matrix.add_mulVec, Matrix.mulVec_mulVec]
    rw [e] at h
    exact h
  have hb : ∀ t ∈ Ico (0 : ℝ) 1, ‖((A + C * J (z + t • v)) *ᵥ v) i‖ ≤ ∑ j, G i j * |x j - z j| := by
    intro t ht
    have hm : z + t • v ∈ box c r := segment_mem_box hx hz ht.1 ht.2.le
    rw [Real.norm_eq_abs]
    simp only [Matrix.mulVec, dotProduct]
    refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun j _ => ?_)
    rw [abs_mul]
    exact mul_le_mul_of_nonneg_right (hG _ hm i j) (abs_nonneg _)
  have h := norm_image_sub_le_of_norm_deriv_le_segment_01' (fun t ht => (hd t ht).hasDerivWithinAt) hb
  have e1 : g 1 = (A *ᵥ x + C *ᵥ F x) i := by
    have : z + (1 : ℝ) • v = x := by rw [one_smul, hv, add_sub_cancel]
    simp only [g, this]
  have e0 : g 0 = (A *ᵥ z + C *ᵥ F z) i := by simp only [g, zero_smul, add_zero]
  rw [e1, e0, Real.norm_eq_abs] at h
  exact h

/-- A vector that a matrix `1 - E` annihilates vanishes if `E` shrinks the weighted maximum norm. -/
theorem eq_zero_of_weighted_contraction {M : Matrix (Fin n) (Fin n) ℝ} {r v : Fin n → ℝ} (hr : ∀ i, 0 < r i)
    (hM : ∀ i, ∑ j, M i j * r j < r i) (hM0 : ∀ i j, 0 ≤ M i j) (hv : ∀ i, |v i| ≤ ∑ j, M i j * |v j|) :
    v = 0 := by
  set u : Fin n → ℝ := fun j => v j / r j with hu
  set k : Fin n → ℝ := fun i => (∑ j, M i j * r j) / r i with hk
  have hk0 : ∀ i, 0 ≤ k i := fun i =>
    div_nonneg (Finset.sum_nonneg fun j _ => mul_nonneg (hM0 i j) (hr j).le) (hr i).le
  have hk1 : ‖k‖ < 1 := by
    refine (pi_norm_lt_iff one_pos).2 fun i => ?_
    rw [Real.norm_eq_abs, abs_of_nonneg (hk0 i)]
    exact (div_lt_one (hr i)).2 (hM i)
  have hvj : ∀ j, |v j| ≤ ‖u‖ * r j := by
    intro j
    have := norm_le_pi_norm u j
    rwa [Real.norm_eq_abs, abs_div, abs_of_pos (hr j), div_le_iff₀ (hr j)] at this
  have h : ‖u‖ ≤ ‖k‖ * ‖u‖ := by
    refine (pi_norm_le_iff_of_nonneg (by positivity)).2 fun i => ?_
    rw [Real.norm_eq_abs, abs_div, abs_of_pos (hr i), div_le_iff₀ (hr i)]
    calc |v i| ≤ ∑ j, M i j * |v j| := hv i
      _ ≤ ∑ j, M i j * (‖u‖ * r j) := Finset.sum_le_sum fun j _ => mul_le_mul_of_nonneg_left (hvj j) (hM0 i j)
      _ = k i * ‖u‖ * r i := by
          have : k i * ‖u‖ * r i = (∑ j, M i j * r j) * ‖u‖ := by
            have hri := (hr i).ne'
            simp only [hk]
            field_simp
          rw [this, Finset.sum_mul]
          exact Finset.sum_congr rfl fun j _ => by ring
      _ ≤ ‖k‖ * ‖u‖ * r i := by
          refine mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right ?_ (norm_nonneg _)) (hr i).le
          exact (le_abs_self _).trans (norm_le_pi_norm k i)
  have hu0 : ‖u‖ = 0 := by
    by_contra hne
    have hpos : 0 < ‖u‖ := lt_of_le_of_ne (norm_nonneg _) (Ne.symm hne)
    exact absurd h (not_le.2 (by simpa using mul_lt_mul_of_pos_right hk1 hpos))
  funext j
  have := hvj j
  rw [hu0, zero_mul] at this
  exact abs_nonpos_iff.1 this

/-- **Krawczyk test, radius form.** `F` has derivative `J` on the box with centre `c` and positive half widths `r`;
`C` is any real matrix; `y` bounds `|C F(c)|` and `M` bounds `|1 - C J|` entrywise over the box. If
`y i + Σ_j M i j r j < r i` for every `i`, then `F` has exactly one zero in the box, every zero in the box is in its
interior, `C` is invertible, and `J` is invertible everywhere in the box. -/
theorem krawczyk {F : (Fin n → ℝ) → (Fin n → ℝ)} {J : (Fin n → ℝ) → Matrix (Fin n) (Fin n) ℝ}
    {c r y : Fin n → ℝ} {C M : Matrix (Fin n) (Fin n) ℝ} (hr : ∀ i, 0 < r i)
    (hJ : ∀ x ∈ box c r, HasFDerivAt F (jac (J x)) x) (hy : ∀ i, |(C *ᵥ F c) i| ≤ y i)
    (hM : ∀ x ∈ box c r, ∀ i j, |(1 - C * J x) i j| ≤ M i j) (h : ∀ i, y i + ∑ j, M i j * r j < r i) :
    (∃! x, x ∈ box c r ∧ F x = 0) ∧ (∀ x ∈ box c r, F x = 0 → ∀ i, |x i - c i| < r i) ∧ C.det ≠ 0 ∧
      ∀ x ∈ box c r, (J x).det ≠ 0 := by
  have hc : c ∈ box c r := fun i => by simpa using (hr i).le
  have hM0 : ∀ i j, 0 ≤ M i j := fun i j => (abs_nonneg _).trans (hM c hc i j)
  have hy0 : ∀ i, 0 ≤ y i := fun i => (abs_nonneg _).trans (hy i)
  have hMr : ∀ i, ∑ j, M i j * r j < r i := fun i => lt_of_le_of_lt (le_add_of_nonneg_left (hy0 i)) (h i)
  -- `J` and `C` are invertible
  have hdet : ∀ x ∈ box c r, (C * J x).det ≠ 0 := by
    intro x hx h0
    obtain ⟨v, hv0, hv⟩ := Matrix.exists_mulVec_eq_zero_iff.2 h0
    refine hv0 (eq_zero_of_weighted_contraction hr hMr hM0 fun i => ?_)
    have e : v = (1 - C * J x) *ᵥ v := by rw [Matrix.sub_mulVec, Matrix.one_mulVec, hv, sub_zero]
    conv_lhs => rw [e]
    simp only [Matrix.mulVec, dotProduct]
    refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun j _ => ?_)
    rw [abs_mul]
    exact mul_le_mul_of_nonneg_right (hM x hx i j) (abs_nonneg _)
  have hC : C.det ≠ 0 := fun h0 => hdet c hc (by rw [Matrix.det_mul, h0, zero_mul])
  have hJd : ∀ x ∈ box c r, (J x).det ≠ 0 := fun x hx h0 => hdet x hx (by rw [Matrix.det_mul, h0, mul_zero])
  -- the map `g x = x - C F x`
  let g : (Fin n → ℝ) → (Fin n → ℝ) := fun x => x - C *ᵥ F x
  have eg : ∀ x, g x = (1 : Matrix (Fin n) (Fin n) ℝ) *ᵥ x + (-C) *ᵥ F x := fun x => by
    simp only [g, Matrix.one_mulVec, Matrix.neg_mulVec, sub_eq_add_neg]
  have hg : ∀ x ∈ box c r, ∀ z ∈ box c r, ∀ i, |g x i - g z i| ≤ ∑ j, M i j * |x j - z j| := by
    intro x hx z hz i
    rw [eg x, eg z]
    refine mean_value_box hJ 1 (-C) M (fun w hw a b => ?_) hx hz i
    rw [Matrix.neg_mul, ← sub_eq_add_neg]
    exact hM w hw a b
  have hmaps : ∀ x ∈ box c r, ∀ i, |g x i - c i| < r i := by
    intro x hx i
    have h1 := hg x hx c hc i
    have h2 : ∑ j, M i j * |x j - c j| ≤ ∑ j, M i j * r j :=
      Finset.sum_le_sum fun j _ => mul_le_mul_of_nonneg_left (hx j) (hM0 i j)
    have h3 : |g c i - c i| ≤ y i := by
      have : g c i - c i = -(C *ᵥ F c) i := by simp only [g, Pi.sub_apply]; ring
      rw [this, abs_neg]
      exact hy i
    have h4 := abs_sub_le (g x i) (g c i) (c i)
    linarith [h i]
  have hfix : ∀ x, g x = x ↔ F x = 0 := by
    intro x
    constructor
    · intro e
      have : C *ᵥ F x = 0 := sub_eq_self.1 e
      exact Matrix.eq_zero_of_mulVec_eq_zero hC this
    · intro e
      simp only [g, e, Matrix.mulVec_zero, sub_zero]
  have huniq : ∀ x ∈ box c r, ∀ z ∈ box c r, F x = 0 → F z = 0 → x = z := by
    intro x hx z hz ex ez
    refine sub_eq_zero.1 (eq_zero_of_weighted_contraction hr hMr hM0 fun i => ?_)
    have := hg x hx z hz i
    rw [(hfix x).2 ex, (hfix z).2 ez] at this
    exact this
  -- existence: Banach on the unit ball in the coordinates `u = (x - c) / r`
  let up : (Fin n → ℝ) → (Fin n → ℝ) := fun u j => c j + r j * u j
  let T : (Fin n → ℝ) → (Fin n → ℝ) := fun u i => (g (up u) i - c i) / r i
  set s : Set (Fin n → ℝ) := Metric.closedBall 0 1 with hs
  have hup : ∀ u ∈ s, up u ∈ box c r := by
    intro u hu j
    have hu1 : |u j| ≤ 1 := (norm_le_pi_norm u j).trans (mem_closedBall_zero_iff.1 hu)
    have : up u j - c j = r j * u j := by simp only [up]; ring
    rw [this, abs_mul, abs_of_pos (hr j)]
    simpa using mul_le_mul_of_nonneg_left hu1 (hr j).le
  have hT : MapsTo T s s := by
    intro u hu
    refine mem_closedBall_zero_iff.2 ((pi_norm_le_iff_of_nonneg zero_le_one).2 fun i => ?_)
    rw [Real.norm_eq_abs]
    simp only [T]
    rw [abs_div, abs_of_pos (hr i), div_le_one (hr i)]
    exact (hmaps _ (hup u hu) i).le
  set k : Fin n → ℝ := fun i => (∑ j, M i j * r j) / r i with hk
  have hk0 : ∀ i, 0 ≤ k i := fun i =>
    div_nonneg (Finset.sum_nonneg fun j _ => mul_nonneg (hM0 i j) (hr j).le) (hr i).le
  have hk1 : ‖k‖ < 1 := by
    refine (pi_norm_lt_iff one_pos).2 fun i => ?_
    rw [Real.norm_eq_abs, abs_of_nonneg (hk0 i)]
    exact (div_lt_one (hr i)).2 (hMr i)
  have hlip : ∀ u ∈ s, ∀ w ∈ s, dist (T u) (T w) ≤ ‖k‖ * dist u w := by
    intro u hu w hw
    refine (dist_pi_le_iff (by positivity)).2 fun i => ?_
    rw [Real.dist_eq]
    have e : T u i - T w i = (g (up u) i - g (up w) i) / r i := by simp only [T]; ring
    rw [e, abs_div, abs_of_pos (hr i), div_le_iff₀ (hr i)]
    refine (hg _ (hup u hu) _ (hup w hw) i).trans ?_
    have hj : ∀ j, |up u j - up w j| ≤ r j * dist u w := by
      intro j
      have : up u j - up w j = r j * (u j - w j) := by simp only [up]; ring
      rw [this, abs_mul, abs_of_pos (hr j)]
      refine mul_le_mul_of_nonneg_left ?_ (hr j).le
      rw [← Real.dist_eq]
      exact dist_le_pi_dist u w j
    calc ∑ j, M i j * |up u j - up w j| ≤ ∑ j, M i j * (r j * dist u w) :=
          Finset.sum_le_sum fun j _ => mul_le_mul_of_nonneg_left (hj j) (hM0 i j)
      _ = k i * dist u w * r i := by
          have : k i * dist u w * r i = (∑ j, M i j * r j) * dist u w := by
            have hri := (hr i).ne'
            simp only [hk]
            field_simp
          rw [this, Finset.sum_mul]
          exact Finset.sum_congr rfl fun j _ => by ring
      _ ≤ ‖k‖ * dist u w * r i := by
          refine mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right ?_ dist_nonneg) (hr i).le
          exact (le_abs_self _).trans (norm_le_pi_norm k i)
  have hcon : ContractingWith ⟨‖k‖, norm_nonneg _⟩ (hT.restrict T s s) := by
    refine ⟨by exact_mod_cast hk1, LipschitzWith.of_dist_le_mul fun u w => ?_⟩
    exact hlip u.1 u.2 w.1 w.2
  have h0s : (0 : Fin n → ℝ) ∈ s := Metric.mem_closedBall_self zero_le_one
  obtain ⟨u, hu, hfu, -⟩ :=
    hcon.exists_fixedPoint' Metric.isClosed_closedBall.isComplete hT h0s (edist_ne_top _ _)
  have hz : g (up u) = up u := by
    funext i
    have : (g (up u) i - c i) / r i = u i := congrFun hfu i
    rw [div_eq_iff (hr i).ne'] at this
    simp only [up] at this ⊢
    linarith
  have hex : up u ∈ box c r ∧ F (up u) = 0 := ⟨hup u hu, (hfix _).1 hz⟩
  refine ⟨⟨up u, hex, fun x hx => huniq x hx.1 _ hex.1 hx.2 hex.2⟩, fun x hx ex i => ?_, hC, hJd⟩
  have := hmaps x hx i
  rwa [(hfix x).2 ex] at this

/-- The bound `M` of the Krawczyk test from an enclosure of the Jacobian with midpoint `Jm` and radius `Jr`. -/
theorem krawczyk_bound_of_enclosure {J C Jm Jr : Matrix (Fin n) (Fin n) ℝ}
    (h : ∀ i j, |J i j - Jm i j| ≤ Jr i j) (i j : Fin n) :
    |(1 - C * J) i j| ≤ |(1 - C * Jm) i j| + ∑ k, |C i k| * Jr k j := by
  have e : (1 - C * J) i j = (1 - C * Jm) i j - ∑ k, C i k * (J k j - Jm k j) := by
    simp only [Matrix.sub_apply, Matrix.mul_apply, mul_sub, Finset.sum_sub_distrib]
    ring
  rw [e]
  refine (abs_sub _ _).trans (add_le_add le_rfl ?_)
  refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun k _ => ?_)
  rw [abs_mul]
  exact mul_le_mul_of_nonneg_left (h k j) (abs_nonneg _)

/-- **Exclusion test.** If some component of `C F` at the centre exceeds what the bound `G` on `|C J|` over the box
allows it to change, `F` has no zero in the box. -/
theorem no_zero_of_derivative_bound {F : (Fin n → ℝ) → (Fin n → ℝ)}
    {J : (Fin n → ℝ) → Matrix (Fin n) (Fin n) ℝ} {c r : Fin n → ℝ} {C G : Matrix (Fin n) (Fin n) ℝ}
    (hJ : ∀ x ∈ box c r, HasFDerivAt F (jac (J x)) x) (hG : ∀ x ∈ box c r, ∀ i j, |(C * J x) i j| ≤ G i j)
    (i : Fin n) (h : ∑ j, G i j * r j < |(C *ᵥ F c) i|) : ∀ x ∈ box c r, F x ≠ 0 := by
  intro x hx ex
  have hc := centre_mem_box hx
  have h1 := mean_value_box hJ 0 C G (fun w hw a b => by simpa using hG w hw a b) hx hc i
  simp only [Matrix.zero_mulVec, zero_add, ex, Matrix.mulVec_zero, Pi.zero_apply, zero_sub, abs_neg] at h1
  refine absurd (h1.trans ?_) (not_le.2 h)
  exact Finset.sum_le_sum fun j _ => mul_le_mul_of_nonneg_left (hx j) ((abs_nonneg _).trans (hG c hc i j))

/-- **Completeness of a finite covering.** If `D` is covered by boxes without zeros and by boxes `K k`, each holding
exactly one zero, the `K k` pairwise disjoint and inside `D`, then `F` has exactly as many zeros in `D` as there are
boxes `K k`. -/
theorem ncard_zeros_of_cover {X Y ι κ : Type*} [Zero Y] [Fintype κ] {F : X → Y} {D : Set X} {E : ι → Set X}
    {K : κ → Set X} (hcov : D ⊆ (⋃ i, E i) ∪ ⋃ k, K k) (hE : ∀ i, ∀ x ∈ E i, F x ≠ 0)
    (hK : ∀ k, ∃! x, x ∈ K k ∧ F x = 0) (hdis : Pairwise (Function.onFun Disjoint K)) (hsub : ∀ k, K k ⊆ D) :
    {x | x ∈ D ∧ F x = 0}.ncard = Fintype.card κ := by
  choose z hz huniq using fun k => (hK k).exists.imp fun x hx =>
    (⟨hx, fun w hw => (hK k).unique hw hx⟩ : (x ∈ K k ∧ F x = 0) ∧ ∀ w, w ∈ K k ∧ F w = 0 → w = x)
  have hinj : Function.Injective z := by
    intro a b hab
    by_contra hne
    exact Set.disjoint_left.1 (hdis hne) (hz a).1 (hab ▸ (hz b).1)
  have e : {x | x ∈ D ∧ F x = 0} = Set.range z := by
    ext x
    constructor
    · rintro ⟨hx, ex⟩
      rcases hcov hx with h | h
      · obtain ⟨i, hi⟩ := mem_iUnion.1 h
        exact absurd ex (hE i x hi)
      · obtain ⟨k, hk⟩ := mem_iUnion.1 h
        exact ⟨k, (huniq k x ⟨hk, ex⟩).symm⟩
    · rintro ⟨k, rfl⟩
      exact ⟨hsub k (hz k).1, (hz k).2⟩
  rw [e, ← Set.image_univ, Set.ncard_image_of_injective _ hinj, Set.ncard_univ, Nat.card_eq_fintype_card]

/-- A polynomial that has derivative 1 at `-1, 0, 1` and no zero in `[-1, 1]`. -/
noncomputable def dipPoly (t : ℝ) : ℝ := 1 / 2 + t - 2 * t ^ 3 + 6 / 5 * t ^ 5

/-- Its derivative. -/
def dipSlope (t : ℝ) : ℝ := 1 - 6 * t ^ 2 + 6 * t ^ 4

theorem hasDerivAt_dipPoly (t : ℝ) : HasDerivAt dipPoly (dipSlope t) t := by
  have h := ((((hasDerivAt_id t).const_add (1 / 2)).sub ((hasDerivAt_pow 3 t).const_mul 2)).add
    ((hasDerivAt_pow 5 t).const_mul (6 / 5)))
  refine h.congr_deriv ?_
  simp only [dipSlope]
  push_cast
  ring

theorem dipPoly_pos {t : ℝ} (h1 : -1 ≤ t) (h2 : t ≤ 1) : 0 < dipPoly t := by
  unfold dipPoly
  have key : ∀ s : ℝ, 0 ≤ s → s ≤ 1 → s - 2 * s ^ 3 + 6 / 5 * s ^ 5 < 1 / 2 := by
    intro s h0 h1
    nlinarith [mul_nonneg h0 (sq_nonneg (s ^ 2 - 1 / 2)), mul_nonneg (sub_nonneg.2 h1) (sq_nonneg (s - 1 / 2)),
      mul_nonneg h0 (sq_nonneg (s - 1 / 2)), mul_nonneg (mul_nonneg h0 (sub_nonneg.2 h1)) (sq_nonneg (s - 1 / 2)),
      sq_nonneg (s - 1 / 2), mul_nonneg (mul_nonneg h0 h0) (sub_nonneg.2 h1)]
  rcases le_total 0 t with h | h
  · have : 0 ≤ t * (1 - 2 * t ^ 2 + 6 / 5 * t ^ 4) :=
      mul_nonneg h (by nlinarith [sq_nonneg (t ^ 2 - 5 / 6)])
    nlinarith
  · have := key (-t) (by linarith) (by linarith)
    have e1 : (-t) ^ 3 = -t ^ 3 := by ring
    have e2 : (-t) ^ 5 = -t ^ 5 := by ring
    rw [e1, e2] at this
    linarith

/-- **Sampling is not enclosure.** There is a field on `R^3` whose Jacobian equals the identity at all 27 points with
coordinates `-1, 0, 1`, whose Newton correction `|F 0|` at the centre is componentwise at most `1/2 < 1`, and which
has no zero anywhere in the box `[-1, 1]^3`. -/
theorem sampled_jacobian_test_not_sufficient :
    ∃ (F : (Fin 3 → ℝ) → (Fin 3 → ℝ)) (J : (Fin 3 → ℝ) → Matrix (Fin 3) (Fin 3) ℝ),
      (∀ x, HasFDerivAt F (jac (J x)) x) ∧
      (∀ s : Fin 3 → ℝ, (∀ i, s i = -1 ∨ s i = 0 ∨ s i = 1) → J s = 1) ∧
      (∀ i, |F 0 i| ≤ 1 / 2) ∧ ∀ x ∈ box 0 (fun _ => 1), F x ≠ 0 := by
  refine ⟨fun x => ![dipPoly (x 0), x 1, x 2], fun x => Matrix.diagonal ![dipSlope (x 0), 1, 1], ?_, ?_, ?_, ?_⟩
  · intro x
    refine hasFDerivAt_pi'.2 fun i => ?_
    have proj : ∀ j : Fin 3, HasFDerivAt (fun y : Fin 3 → ℝ => y j) (ContinuousLinearMap.proj (R := ℝ) j) x :=
      fun j => hasFDerivAt_apply j x
    have row : ∀ j : Fin 3, (ContinuousLinearMap.proj (R := ℝ) j).comp (jac (Matrix.diagonal ![dipSlope (x 0), 1, 1])) =
        (![dipSlope (x 0), 1, 1] j) • ContinuousLinearMap.proj (R := ℝ) j := by
      intro j
      ext v
      simp [Matrix.mulVec_diagonal]
    rw [row i]
    fin_cases i
    · simpa [Function.comp_def] using (hasDerivAt_dipPoly (x 0)).comp_hasFDerivAt x (proj 0)
    · simpa using proj 1
    · simpa using proj 2
  · intro s hs
    have : dipSlope (s 0) = 1 := by
      rcases hs 0 with h | h | h <;> rw [h] <;> norm_num [dipSlope]
    show Matrix.diagonal ![dipSlope (s 0), 1, 1] = 1
    rw [this, ← Matrix.diagonal_one]
    congr 1
    funext i
    fin_cases i <;> rfl
  · intro i
    fin_cases i <;> norm_num [dipPoly]
  · intro x hx e
    have h0 := hx 0
    simp only [Pi.zero_apply, sub_zero] at h0
    have h := abs_le.1 h0
    have : dipPoly (x 0) = 0 := congrFun e 0
    exact (dipPoly_pos h.1 h.2).ne' this

end AimProofs.Certify
