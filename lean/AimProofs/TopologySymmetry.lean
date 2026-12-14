/- Copyright (C) 2026 Eric Brown -/
/-
Consequences of a symmetry of a function: critical points forced at fixed points, invariance of the type of a
critical point, and parity of the counts. Also what follows from the counting relation alone.
-/
import AimProofs.TopologyPoincareHopf
import Mathlib.GroupTheory.PGroup
import Mathlib.Analysis.Calculus.DerivativeTest

open MeasureTheory Set Filter Matrix
open scoped Topology

namespace AimProofs.Topo

variable {n : ℕ}

/-- A symmetry relates the derivative at a point to the derivative at the image point. -/
lemma fderiv_of_invariant {ρ : Pt n → ℝ} (A : Pt n →L[ℝ] Pt n) (t : Pt n) (h : ∀ x, ρ (A x + t) = ρ x)
    {x : Pt n} (hd : DifferentiableAt ℝ ρ (A x + t)) :
    fderiv ℝ ρ x = (fderiv ℝ ρ (A x + t)).comp A := by
  have h1 : HasFDerivAt (fun y => ρ (A y + t)) ((fderiv ℝ ρ (A x + t)).comp A) x :=
    hd.hasFDerivAt.comp x (A.hasFDerivAt.add_const t)
  simp only [h] at h1
  exact h1.fderiv

/-- **Symmetry-forced critical point.** Let `x` be fixed by a family of affine symmetries of `ρ`, and suppose no
nonzero linear functional is invariant under all their linear parts. Then the derivative of `ρ` vanishes at `x`. -/
theorem critical_of_symmetric {ρ : Pt n → ℝ} {ι : Type*} (A : ι → Pt n →L[ℝ] Pt n) (t : ι → Pt n)
    (h : ∀ g x, ρ (A g x + t g) = ρ x) {x : Pt n} (hfix : ∀ g, A g x + t g = x)
    (hd : DifferentiableAt ℝ ρ x)
    (hrep : ∀ L : Pt n →L[ℝ] ℝ, (∀ g, L.comp (A g) = L) → L = 0) :
    fderiv ℝ ρ x = 0 := by
  refine hrep _ fun g => ?_
  have := fderiv_of_invariant (A g) (t g) (h g) (x := x) (by rw [hfix]; exact hd)
  rw [hfix] at this
  exact this.symm

/-- An inversion centre of `ρ` is a critical point. -/
theorem critical_of_inversion {ρ : Pt n → ℝ} {c : Pt n} (h : ∀ x, ρ ((2 : ℝ) • c - x) = ρ x)
    (hd : DifferentiableAt ℝ ρ c) : grad ρ c = 0 := by
  have : fderiv ℝ ρ c = 0 := by
    refine critical_of_symmetric (ι := Unit) (fun _ => -ContinuousLinearMap.id ℝ (Pt n))
      (fun _ => (2 : ℝ) • c) (fun _ x => ?_) (fun _ => ?_) hd fun L hL => ?_
    · rw [show (-ContinuousLinearMap.id ℝ (Pt n)) x + (2 : ℝ) • c = (2 : ℝ) • c - x by
        simp [sub_eq_add_neg, add_comm]]
      exact h x
    · simp [two_smul]
    · ext1 v
      have := congrArg (fun M : Pt n →L[ℝ] ℝ => M v) (hL ())
      simp only [ContinuousLinearMap.comp_apply, FunLike.coe_neg, Pi.neg_apply,
        ContinuousLinearMap.id_apply, map_neg] at this
      simp only [_root_.zero_apply]
      linarith
  funext i
  simp [grad, this]

/-- The matrix of a linear map of space. -/
noncomputable def matOf (A : Pt n →L[ℝ] Pt n) : Matrix (Fin (n + 1)) (Fin (n + 1)) ℝ :=
  LinearMap.toMatrix' (A : Pt n →ₗ[ℝ] Pt n)

lemma apply_single_eq_sum (A : Pt n →L[ℝ] Pt n) (L : Pt n →L[ℝ] ℝ) (i : Fin (n + 1)) :
    L (A (Pi.single i 1)) = ∑ r, matOf A r i * L (Pi.single r 1) := by
  conv_lhs => rw [pi_eq_sum_univ' (A (Pi.single i 1))]
  rw [map_sum]
  refine Finset.sum_congr rfl fun r _ => ?_
  rw [map_smul, smul_eq_mul, matOf, LinearMap.toMatrix'_apply]
  simp only [ContinuousLinearMap.coe_coe]

/-- A symmetry acts on the Hessian by congruence with its linear part. -/
theorem hess_of_invariant {ρ : Pt n → ℝ} (hρ : ContDiff ℝ 3 ρ) (A : Pt n →L[ℝ] Pt n) (t : Pt n)
    (h : ∀ x, ρ (A x + t) = ρ x) (x : Pt n) :
    hess ρ x = (matOf A)ᵀ * hess ρ (A x + t) * matOf A := by
  have hg : grad ρ = fun y => fun i => ∑ r, matOf A r i * grad ρ (A y + t) r := by
    funext y i
    unfold grad
    rw [fderiv_of_invariant A t h ((hρ.differentiable (by norm_num)).differentiableAt),
      ContinuousLinearMap.comp_apply, apply_single_eq_sum]
  have hG : Differentiable ℝ (grad ρ) := (contDiff_grad hρ).differentiable (by norm_num)
  have hcomp : ∀ r, HasFDerivAt (fun y => grad ρ (A y + t) r)
      ((ContinuousLinearMap.proj r).comp ((fderiv ℝ (grad ρ) (A x + t)).comp A)) x := fun r =>
    hasFDerivAt_pi'.1 (hG.differentiableAt.hasFDerivAt.comp x (A.hasFDerivAt.add_const t)) r
  have hd : HasFDerivAt (fun y => fun i => ∑ r, matOf A r i * grad ρ (A y + t) r)
      (ContinuousLinearMap.pi fun i => ∑ r, matOf A r i •
        (ContinuousLinearMap.proj r).comp ((fderiv ℝ (grad ρ) (A x + t)).comp A)) x :=
    hasFDerivAt_pi.2 fun i => HasFDerivAt.fun_sum fun r _ => (hcomp r).const_mul _
  rw [← hg] at hd
  ext i c
  rw [hess, jac, Matrix.of_apply, hd.fderiv, Matrix.mul_assoc, Matrix.mul_apply]
  simp only [ContinuousLinearMap.pi_apply, FunLike.coe_sum, Finset.sum_apply, FunLike.coe_smul,
    Pi.smul_apply, ContinuousLinearMap.comp_apply, ContinuousLinearMap.proj_apply, smul_eq_mul,
    Matrix.transpose_apply]
  refine Finset.sum_congr rfl fun r _ => ?_
  congr 1
  have := apply_single_eq_sum A
    ((ContinuousLinearMap.proj r).comp (fderiv ℝ (grad ρ) (A x + t))) c
  simp only [ContinuousLinearMap.comp_apply, ContinuousLinearMap.proj_apply] at this
  rw [this, Matrix.mul_apply]
  exact Finset.sum_congr rfl fun s _ => by rw [mul_comm]; rfl

/-- **Equivalent points have the same type.** For an invertible affine symmetry of a `C^3` function, the Hessians
at `x` and at the image of `x` have the same numbers of positive and negative eigenvalues and the same rank. -/
theorem type_of_symmetric {ρ : Pt n → ℝ} (hρ : ContDiff ℝ 3 ρ) (A : Pt n →L[ℝ] Pt n) (t : Pt n)
    (hA : IsUnit (matOf A).det) (h : ∀ x, ρ (A x + t) = ρ x) (x : Pt n) :
    numPos (hess_isHermitian (f := ρ) (x := x) (hρ.of_le (by norm_num)).contDiffAt)
        = numPos (hess_isHermitian (f := ρ) (x := A x + t) (hρ.of_le (by norm_num)).contDiffAt)
      ∧ numNeg (hess_isHermitian (f := ρ) (x := x) (hρ.of_le (by norm_num)).contDiffAt)
        = numNeg (hess_isHermitian (f := ρ) (x := A x + t) (hρ.of_le (by norm_num)).contDiffAt)
      ∧ (hess ρ x).rank = (hess ρ (A x + t)).rank := by
  have h2 : ContDiff ℝ 2 ρ := hρ.of_le (by norm_num)
  have e := hess_of_invariant hρ A t h x
  have hx := hess_isHermitian (f := ρ) (x := x) h2.contDiffAt
  have := type_invariant_under_congruence
    (hess_isHermitian (f := ρ) (x := A x + t) h2.contDiffAt) hA (e ▸ hx)
  simpa only [← e] using this

/-- A finite set mapped into itself by a type-preserving involution has, in each type, as many points as it has
fixed points of that type, up to an even number. -/
theorem card_modEq_fixed_of_involutive {α : Type*} [DecidableEq α] (S : Finset α) (σ : α → α)
    (hσ : Function.Involutive σ) (hS : ∀ x ∈ S, σ x ∈ S) :
    (S.card : ZMod 2) = ((S.filter fun x => σ x = x).card : ZMod 2) := by
  have h0 : ∑ _x ∈ S.filter (fun x => σ x ≠ x), (1 : ZMod 2) = 0 := by
    refine Finset.sum_involution (fun x _ => σ x) (fun _ _ => by decide) (fun x hx _ => (Finset.mem_filter.1 hx).2)
      (fun x hx => ?_) fun x _ => hσ x
    obtain ⟨h1, h2⟩ := Finset.mem_filter.1 hx
    exact Finset.mem_filter.2 ⟨hS x h1, by rw [hσ x]; exact h2.symm⟩
  rw [← Finset.card_filter_add_card_filter_not (s := S) (fun x => σ x = x), Nat.cast_add]
  simpa using h0

/-- For a symmetry group of prime-power order acting on a finite set with an invariant type, the number of points
of a type is congruent modulo the prime to the number of fixed points of that type. -/
theorem count_modEq_fixed_of_pGroup {G α β : Type*} [Group G] [MulAction G α] [Finite α] {p : ℕ}
    [Fact p.Prime] (hG : IsPGroup p G) (type : α → β) (hinv : ∀ (g : G) a, type (g • a) = type a) (k : β) :
    Nat.card {a // type a = k} ≡ Nat.card {a // type a = k ∧ ∀ g : G, g • a = a} [MOD p] := by
  let inst : MulAction G {a // type a = k} :=
    { smul := fun g a => ⟨g • a.1, by rw [hinv]; exact a.2⟩
      one_smul := fun a => Subtype.ext (one_smul G a.1)
      mul_smul := fun g h a => Subtype.ext (mul_smul g h a.1) }
  have e : MulAction.fixedPoints G {a // type a = k} ≃ {a // type a = k ∧ ∀ g : G, g • a = a} :=
    { toFun := fun a => ⟨a.1.1, a.1.2, fun g => congrArg Subtype.val (a.2 g)⟩
      invFun := fun a => ⟨⟨a.1, a.2.1⟩, fun g => Subtype.ext (a.2.2 g)⟩
      left_inv := fun _ => rfl
      right_inv := fun _ => rfl }
  rw [← Nat.card_congr e]
  exact hG.card_modEq_card_fixedPoints {a // type a = k}

/-- **Inversion symmetry.** If `ρ` is even and `C^3`, and the finite set `S` of points is closed under inversion
and contains the centre, then the number of points of `S` of each type is odd for the type of the centre and even
for every other type. -/
theorem countType_parity_of_even {ρ : Pt n → ℝ} (hρ : ContDiff ℝ 3 ρ) (heven : ∀ x, ρ (-x) = ρ x)
    (S : Finset (Pt n)) (hS : ∀ x ∈ S, -x ∈ S) (h0 : (0 : Pt n) ∈ S) (k : ℕ) :
    (countType ρ S k : ZMod 2) = if negIndex ρ 0 = k then 1 else 0 := by
  classical
  have h2 : ContDiff ℝ 2 ρ := hρ.of_le (by norm_num)
  have htype : ∀ x, negIndex ρ (-x) = negIndex ρ x := by
    intro x
    have hdet : IsUnit (matOf (-ContinuousLinearMap.id ℝ (Pt n))).det := by
      have : matOf (-ContinuousLinearMap.id ℝ (Pt n)) = -1 := by
        ext r c
        simp [matOf, LinearMap.toMatrix'_apply, Pi.single_apply, Matrix.one_apply]
      rw [this, det_neg, det_one, mul_one]
      exact (isUnit_one.neg).pow _
    have := (type_of_symmetric hρ (-ContinuousLinearMap.id ℝ (Pt n)) 0 hdet
      (fun y => by simpa using heven y) x).2.1
    rw [negIndex_eq h2.contDiffAt, negIndex_eq h2.contDiffAt, this]
    congr 1
    simp
  unfold countType
  rw [card_modEq_fixed_of_involutive _ (fun x : Pt n => -x) neg_involutive]
  · have : ((S.filter fun x => negIndex ρ x = k).filter fun x => -x = x)
        = if negIndex ρ 0 = k then {0} else ∅ := by
      have hfix : ∀ x : Pt n, -x = x ↔ x = 0 := fun x => by
        refine ⟨fun h => funext fun i => ?_, fun h => by simp [h]⟩
        have := congrFun h i
        simp only [Pi.neg_apply] at this
        simp only [Pi.zero_apply]
        linarith
      ext x
      simp only [Finset.mem_filter, hfix]
      split_ifs with hk
      · rw [Finset.mem_singleton]
        exact ⟨fun h => h.2, fun h => by subst h; exact ⟨⟨h0, hk⟩, rfl⟩⟩
      · simp only [Finset.notMem_empty, iff_false]
        rintro ⟨⟨_, h⟩, rfl⟩
        exact hk h
    rw [this]
    split_ifs <;> simp
  · intro x hx
    obtain ⟨hxS, hk⟩ := Finset.mem_filter.1 hx
    exact Finset.mem_filter.2 ⟨hS x hxS, by rw [htype]; exact hk⟩

/-- A sum of signs of nonzero numbers has the parity of the number of terms. -/
lemma card_cast_eq_of_sum_sign {α : Type*} (S : Finset α) (d : α → ℝ) (hd : ∀ x ∈ S, d x ≠ 0) (m : ℤ)
    (h : ∑ x ∈ S, Real.sign (d x) = m) : (S.card : ZMod 2) = (m : ZMod 2) := by
  classical
  set e : α → ℤ := fun x => if d x < 0 then -1 else 1 with he
  have : ∑ x ∈ S, e x = m := by
    have : (∑ x ∈ S, (e x : ℝ)) = m := by
      rw [← h]
      refine Finset.sum_congr rfl fun x hx => ?_
      rcases lt_or_gt_of_ne (hd x hx) with h' | h'
      · simp [he, h', Real.sign_of_neg h']
      · simp [he, not_lt.2 h'.le, Real.sign_of_pos h']
    exact_mod_cast this
  rw [← this, Int.cast_sum, Finset.card_eq_sum_ones, Nat.cast_sum]
  refine Finset.sum_congr rfl fun x _ => ?_
  simp only [he]
  split_ifs <;> decide

/-- A field pointing inward at infinity with nondegenerate zeros has an odd number of them. -/
theorem odd_card_of_inward {F : Pt n → Pt n} (hF : ContDiff ℝ 2 F) (hin : InwardAtInfinity F)
    (S : Finset (Pt n)) (hS : ∀ x, F x = 0 ↔ x ∈ S) (hnd : ∀ z ∈ S, (jac F z).det ≠ 0) : Odd S.card := by
  have h := card_cast_eq_of_sum_sign S _ hnd ((-1) ^ (n + 1))
    (by rw [sum_sign_det_of_inward hF hin S hS hnd]; push_cast; ring)
  rw [← ZMod.natCast_eq_one_iff_odd, h]
  rcases neg_one_pow_eq_or ℤ (n + 1) with h | h <;> rw [h] <;> decide

/-- A periodic field with nondegenerate zeros has an even number of them in one cell. -/
theorem even_card_of_periodic {F : Pt n → Pt n} (hF : ContDiff ℝ 2 F) (hper : UnitPeriodic F)
    (T : Finset (Pt n)) (hT : ∀ t ∈ T, F t = 0) (hcover : ∀ x, F x = 0 → ∃ t ∈ T, ∃ k, x = shift t k)
    (hdistinct : ∀ s ∈ T, ∀ t ∈ T, ∀ k, s = shift t k → s = t) (hnd : ∀ t ∈ T, (jac F t).det ≠ 0) :
    Even T.card := by
  have h := card_cast_eq_of_sum_sign T _ hnd 0
    (by rw [sum_sign_det_of_periodic hF hper T hT hcover hdistinct hnd]; simp)
  rw [← ZMod.natCast_eq_zero_iff_even, h, Int.cast_zero]

/-! ### Existence of a maximum -/

/-- If the gradient points inward at infinity, the function attains a greatest value. -/
theorem exists_max_of_inward {ρ : Pt n → ℝ} (hρ : ContDiff ℝ 1 ρ) (hin : InwardAtInfinity (grad ρ)) :
    ∃ z, ∀ x, ρ x ≤ ρ z := by
  obtain ⟨R₀, hR₀⟩ := hin
  set R : ℝ := |R₀| + 1 with hRdef
  have hRpos : 0 < R := by positivity
  have hR : ∀ x : Pt n, R ^ 2 ≤ sq x → ∑ i, grad ρ x i * x i < 0 := by
    intro x hx
    refine hR₀ x (le_trans ?_ hx)
    rw [← sq_abs R₀]
    exact pow_le_pow_left₀ (abs_nonneg _) (by linarith) 2
  set K : Set (Pt n) := {x | sq x ≤ R ^ 2} with hK
  have hKc : IsCompact K := by
    refine (isCompact_Icc (a := fun _ : Fin (n + 1) => -(R + 1)) (b := fun _ => R + 1)).of_isClosed_subset
      (isClosed_le (contDiff_sq (m := 1)).continuous continuous_const) fun x hx => ?_
    refine mem_cube_of_sq_lt (by linarith) (lt_of_le_of_lt hx ?_)
    exact pow_lt_pow_left₀ (by linarith) hRpos.le two_ne_zero
  have h0 : (0 : Pt n) ∈ K := by simp [hK, sq, sq_nonneg]
  obtain ⟨z, _, hmax⟩ := hKc.exists_isMaxOn ⟨0, h0⟩ hρ.continuous.continuousOn
  refine ⟨z, fun x => ?_⟩
  by_cases hx : x ∈ K
  · exact hmax hx
  have hxR : R ^ 2 < sq x := not_le.1 hx
  have hxpos : 0 < sq x := lt_trans (pow_pos hRpos 2) hxR
  set τ : ℝ := R / Real.sqrt (sq x) with hτ
  have hsq : ∀ s : ℝ, sq (s • x) = s ^ 2 * sq x := fun s => by
    simp only [sq, Pi.smul_apply, smul_eq_mul, mul_pow, Finset.mul_sum]
  have hτpos : 0 < τ := div_pos hRpos (Real.sqrt_pos.2 hxpos)
  have hτsq : sq (τ • x) = R ^ 2 := by
    rw [hsq, hτ, div_pow, Real.sq_sqrt hxpos.le, div_mul_cancel₀ _ hxpos.ne']
  have hτ1 : τ ≤ 1 := by
    rw [hτ, div_le_one (Real.sqrt_pos.2 hxpos)]
    exact Real.le_sqrt_of_sq_le hxR.le
  have hder : ∀ s : ℝ, HasDerivAt (fun s : ℝ => ρ (s • x)) (fderiv ℝ ρ (s • x) x) s := by
    intro s
    have h1 : HasDerivAt (fun s : ℝ => s • x) x s := by
      simpa using (hasDerivAt_id s).smul_const x
    exact (hρ.differentiable one_ne_zero).differentiableAt.hasFDerivAt.comp_hasDerivAt s h1
  have hanti : AntitoneOn (fun s : ℝ => ρ (s • x)) (Icc τ 1) := by
    refine antitoneOn_of_deriv_nonpos (convex_Icc _ _)
      (fun s _ => (hder s).continuousAt.continuousWithinAt)
      (fun s _ => (hder s).differentiableAt.differentiableWithinAt) fun s hs => ?_
    rw [interior_Icc] at hs
    have hspos : 0 < s := lt_trans hτpos hs.1
    have hs2 : R ^ 2 ≤ sq (s • x) := by
      rw [← hτsq, hsq, hsq]
      exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ hτpos.le hs.1.le 2) hxpos.le
    have h1 := hR _ hs2
    have h2 : ∑ i, grad ρ (s • x) i * (s • x) i = s * fderiv ℝ ρ (s • x) x := by
      conv_rhs => arg 2; arg 2; rw [pi_eq_sum_univ' x]
      rw [map_sum, Finset.mul_sum]
      refine Finset.sum_congr rfl fun i _ => ?_
      have : (fun j => if i = j then (1 : ℝ) else 0) = Pi.single i 1 := by
        funext j
        simp [Pi.single_apply, eq_comm]
      rw [map_smul, smul_eq_mul, grad, Pi.smul_apply, smul_eq_mul]
      rw [show (Pi.single i 1 : Pt n) = Pi.single i 1 from rfl]
      ring
    rw [(hder s).deriv]
    rw [h2] at h1
    by_contra hc
    exact absurd h1 (not_lt.2 (mul_nonneg hspos.le (not_le.1 hc).le))
  have := hanti (left_mem_Icc.2 hτ1) (right_mem_Icc.2 hτ1) hτ1
  simp only [one_smul] at this
  exact this.trans (hmax (show τ • x ∈ K from hτsq.le))

/-- At a nondegenerate greatest value every eigenvalue of the Hessian is negative. -/
theorem negIndex_of_max {ρ : Pt n → ℝ} (hρ : ContDiff ℝ 2 ρ) {z : Pt n} (hmax : ∀ x, ρ x ≤ ρ z)
    (hnd : (hess ρ z).det ≠ 0) : negIndex ρ z = n + 1 := by
  have hH := hess_isHermitian (f := ρ) (x := z) hρ.contDiffAt
  have hlt : ∀ i, hH.eigenvalues i < 0 := by
    intro i
    have hne : hH.eigenvalues i ≠ 0 := fun h0 => hnd <| by
      rw [hH.det_eq_prod_eigenvalues]
      exact Finset.prod_eq_zero (Finset.mem_univ i) (by simp [h0])
    refine lt_of_le_of_ne (not_lt.1 fun hpos => ?_) hne
    set v : Pt n := ⇑(hH.eigenvectorBasis i) with hv
    have hv0 : v ≠ 0 := by
      intro h
      refine hH.eigenvectorBasis.orthonormal.ne_zero i ?_
      ext j
      exact congrFun h j
    have hline : ∀ s : ℝ, HasDerivAt (fun s : ℝ => z + s • v) v s := fun s => by
      simpa using ((hasDerivAt_id s).smul_const v).const_add z
    have hd1 : ∀ s : ℝ, HasDerivAt (fun s : ℝ => ρ (z + s • v)) (fderiv ℝ ρ (z + s • v) v) s := fun s =>
      (hρ.differentiable two_ne_zero).differentiableAt.hasFDerivAt.comp_hasDerivAt s (hline s)
    have hD : Differentiable ℝ (fderiv ℝ ρ) :=
      (hρ.fderiv_right (m := 1) (by norm_num)).differentiable one_ne_zero
    have hd2 : HasDerivAt (fun s : ℝ => fderiv ℝ ρ (z + s • v) v) (fderiv ℝ (fderiv ℝ ρ) z v v) 0 := by
      have h1 : HasDerivAt (fun s : ℝ => fderiv ℝ ρ (z + s • v)) (fderiv ℝ (fderiv ℝ ρ) z v) 0 := by
        have h2 := hD.differentiableAt.hasFDerivAt.comp_hasDerivAt (0 : ℝ) (hline 0)
        rw [show z + (0 : ℝ) • v = z by simp] at h2
        exact h2
      simpa using h1.clm_apply (hasDerivAt_const (0 : ℝ) v)
    have hquad : fderiv ℝ (fderiv ℝ ρ) z v v = hH.eigenvalues i * ∑ r, v r ^ 2 := by
      have hmv : hess ρ z *ᵥ v = hH.eigenvalues i • v := hH.mulVec_eigenvectorBasis i
      have hexp : v = ∑ r, v r • (Pi.single r 1 : Pt n) := by
        funext j
        simp [Finset.sum_apply, Pi.single_apply]
      have h1 : fderiv ℝ (fderiv ℝ ρ) z v v = ∑ r, v r * (hess ρ z *ᵥ v) r := by
        have : ∀ w : Pt n, fderiv ℝ (fderiv ℝ ρ) z w v
            = ∑ r, w r * fderiv ℝ (fderiv ℝ ρ) z (Pi.single r 1) v := by
          intro w
          conv_lhs => rw [show w = ∑ r, w r • (Pi.single r 1 : Pt n) by
            funext j; simp [Finset.sum_apply, Pi.single_apply]]
          simp [map_sum, map_smul]
        rw [this v]
        refine Finset.sum_congr rfl fun r _ => ?_
        congr 1
        conv_lhs => arg 2; rw [hexp]
        rw [map_sum]
        refine Finset.sum_congr rfl fun c _ => ?_
        rw [map_smul, smul_eq_mul, mul_comm]
        congr 1
        change _ = hess ρ z r c
        rw [hess_apply hρ.contDiffAt]
        exact (hρ.contDiffAt.isSymmSndFDerivAt (by simp)).eq _ _
      rw [h1, hmv, Finset.mul_sum]
      exact Finset.sum_congr rfl fun r _ => by simp [Pi.smul_apply]; ring
    have hsum : 0 < ∑ r, v r ^ 2 :=
      lt_of_le_of_ne (sq_nonneg' v) fun h => hv0 (sq_eq_zero.1 h.symm)
    have hderiv : deriv (fun s : ℝ => ρ (z + s • v)) = fun s => fderiv ℝ ρ (z + s • v) v :=
      funext fun s => (hd1 s).deriv
    have hlocmax : IsLocalMax (fun s : ℝ => ρ (z + s • v)) 0 :=
      Eventually.of_forall fun s => by simpa using hmax (z + s • v)
    have h2 : 0 < deriv (deriv fun s : ℝ => ρ (z + s • v)) 0 := by
      rw [hderiv, hd2.deriv, hquad]
      exact mul_pos hpos hsum
    have hlocmin := isLocalMin_of_deriv_deriv_pos h2 hlocmax.deriv_eq_zero (hd1 0).continuousAt
    have hconst : (fun s : ℝ => ρ (z + s • v)) =ᶠ[𝓝 0] fun _ => ρ z := by
      filter_upwards [hlocmin] with s hs
      exact le_antisymm (hmax _) (by simpa using hs)
    have h3 := hconst.deriv.deriv_eq
    simp only [deriv_const'] at h3
    exact h2.ne' h3
  rw [negIndex_eq hρ.contDiffAt, numNeg]
  have : {i | hH.eigenvalues i < 0} = univ := eq_univ_of_forall hlt
  rw [this, ncard_univ, Nat.card_eq_fintype_card, Fintype.card_fin]

/-- **At least one maximum.** Under the hypotheses of the inward counting relation, some critical point has all
eigenvalues of the Hessian negative. -/
theorem countType_max_pos {ρ : Pt n → ℝ} (hρ : ContDiff ℝ 2 ρ) (hin : InwardAtInfinity (grad ρ))
    (S : Finset (Pt n)) (hS : ∀ x, grad ρ x = 0 ↔ x ∈ S) (hnd : ∀ z ∈ S, (hess ρ z).det ≠ 0) :
    0 < countType ρ S (n + 1) := by
  obtain ⟨z, hz⟩ := exists_max_of_inward (hρ.of_le one_le_two) hin
  have hcrit : grad ρ z = 0 := by
    have : fderiv ℝ ρ z = 0 := IsLocalMax.fderiv_eq_zero (Eventually.of_forall hz)
    funext i
    simp [grad, this]
  have hzS := (hS z).1 hcrit
  exact Finset.card_pos.2 ⟨z, Finset.mem_filter.2 ⟨hzS, negIndex_of_max hρ hz (hnd z hzS)⟩⟩

end AimProofs.Topo
