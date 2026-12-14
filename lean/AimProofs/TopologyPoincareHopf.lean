/- Copyright (C) 2026 Eric Brown -/
/-
The Poincare-Hopf relation for nondegenerate zeros, in two settings: a field pointing inward at infinity, and a
field periodic in every coordinate. Specialised to the gradient of a smooth function it gives the counting relation
of critical points, `n - b + r - c = 1` in space and `0` on the three-torus.
-/
import AimProofs.Inertia
import AimProofs.TopologyDegree

open MeasureTheory Set Filter Matrix
open scoped Topology

namespace AimProofs.Topo

variable {n : ℕ}

/-- The field points inward outside some ball about the origin. -/
def InwardAtInfinity (F : Pt n → Pt n) : Prop := ∃ R : ℝ, ∀ x, R ^ 2 ≤ sq x → ∑ i, F x i * x i < 0

/-- The nondegenerate zeros of a field that points inward at infinity are finite in number. -/
theorem finite_zeros_of_inward {F : Pt n → Pt n} (hF : ContDiff ℝ 2 F) (hin : InwardAtInfinity F)
    (hnd : ∀ x, F x = 0 → (jac F x).det ≠ 0) : {x | F x = 0}.Finite := by
  obtain ⟨R, hR⟩ := hin
  have hsub : {x | F x = 0} ⊆ cube n |R| := by
    intro x hx
    refine mem_cube_of_sq_lt (abs_nonneg R) ?_
    rw [sq_abs]
    refine not_le.1 fun h => ?_
    have := hR x h
    simp [show F x = 0 from hx] at this
  have hc : IsCompact {x | F x = 0} :=
    isCompact_Icc.of_isClosed_subset (isClosed_eq hF.continuous continuous_const) hsub
  refine hc.finite (isDiscrete_iff_forall_mem_exists_isOpen.2 fun z hz => ?_)
  have hdz : (fderiv ℝ F z).det ≠ 0 := by rw [det_fderiv_eq]; exact hnd z hz
  set f' := (fderiv ℝ F z).toContinuousLinearEquivOfDetNeZero hdz with hf'
  have hstr : HasStrictFDerivAt F (f' : Pt n →L[ℝ] Pt n) z := by
    have : (f' : Pt n →L[ℝ] Pt n) = fderiv ℝ F z := by
      ext v; simp [hf']
    rw [this]
    exact hF.contDiffAt.hasStrictFDerivAt_fderiv (by norm_num)
  set e := hstr.toOpenPartialHomeomorph F with he
  have hec : (e : Pt n → Pt n) = F := hstr.toOpenPartialHomeomorph_coe
  refine ⟨e.source, e.open_source, ?_⟩
  ext x
  constructor
  · rintro ⟨hx, hx0⟩
    refine e.injOn hx hstr.mem_toOpenPartialHomeomorph_source ?_
    rw [hec, show F x = 0 from hx0, show F z = 0 from hz]
  · rintro rfl
    exact ⟨hstr.mem_toOpenPartialHomeomorph_source, hz⟩

lemma jac_neg_id (x : Pt n) : jac (fun y : Pt n => -y) x = -1 := by
  have h : fderiv ℝ (fun y : Pt n => -y) x = -ContinuousLinearMap.id ℝ (Pt n) :=
    (hasFDerivAt_id x).neg.fderiv
  ext r c
  simp [jac, h, Matrix.one_apply, Pi.single_apply]

/-- **Poincare-Hopf, inward case.** A `C^2` field on `(n+1)`-space that points inward at infinity and whose zeros
are the nondegenerate points of `S` has Jacobian signs summing to `(-1)^(n+1)`. -/
theorem sum_sign_det_of_inward {F : Pt n → Pt n} (hF : ContDiff ℝ 2 F) (hin : InwardAtInfinity F)
    (S : Finset (Pt n)) (hS : ∀ x, F x = 0 ↔ x ∈ S) (hnd : ∀ z ∈ S, (jac F z).det ≠ 0) :
    ∑ z ∈ S, Real.sign (jac F z).det = (-1) ^ (n + 1) := by
  obtain ⟨R₀, hR₀⟩ := hin
  set R : ℝ := |R₀| + 1 with hRdef
  have hRpos : 0 < R := by positivity
  have hR : ∀ x, R ^ 2 ≤ sq x → ∑ i, F x i * x i < 0 := by
    intro x hx
    refine hR₀ x (le_trans ?_ hx)
    rw [← sq_abs R₀]
    exact pow_le_pow_left₀ (abs_nonneg _) (by linarith) 2
  set φ : Pt n → ℝ := fun x => Real.smoothTransition ((sq x - R ^ 2) / R ^ 2) with hφ
  set G : Pt n → Pt n := fun x => (1 - φ x) • F x + φ x • (-x) with hG
  have hφs : ContDiff ℝ 2 φ :=
    Real.smoothTransition.contDiff.comp ((contDiff_sq.sub contDiff_const).div_const _)
  have hGs : ContDiff ℝ 2 G := ((contDiff_const.sub hφs).smul hF).add (hφs.smul contDiff_neg)
  have hin' : ∀ x, sq x < R ^ 2 → G =ᶠ[𝓝 x] F := by
    intro x hx
    have : ∀ᶠ y in 𝓝 x, sq y < R ^ 2 :=
      (isOpen_lt (contDiff_sq (m := 1)).continuous continuous_const).mem_nhds hx
    filter_upwards [this] with y hy
    have : φ y = 0 := Real.smoothTransition.zero_of_nonpos
      (div_nonpos_of_nonpos_of_nonneg (by linarith) (sq_nonneg R))
    simp [hG, this]
  have hout : ∀ x, 2 * R ^ 2 < sq x → G =ᶠ[𝓝 x] fun y => -y := by
    intro x hx
    have : ∀ᶠ y in 𝓝 x, 2 * R ^ 2 < sq y :=
      (isOpen_lt continuous_const (contDiff_sq (m := 1)).continuous).mem_nhds hx
    filter_upwards [this] with y hy
    have : φ y = 1 := Real.smoothTransition.one_of_one_le (by
      rw [le_div_iff₀ (pow_pos hRpos 2)]; linarith)
    simp [hG, this]
  have hSin : ∀ z ∈ S, sq z < R ^ 2 := by
    intro z hz
    refine not_le.1 fun h => ?_
    have := hR z h
    simp [(hS z).2 hz] at this
  have hGfar : ∀ x, R ^ 2 ≤ sq x → G x ≠ 0 := by
    intro x hx h0
    have h1 := hR x hx
    have hxpos : 0 < sq x := lt_of_lt_of_le (pow_pos hRpos 2) hx
    have hp0 : 0 ≤ φ x := Real.smoothTransition.nonneg _
    have hp1 : φ x ≤ 1 := Real.smoothTransition.le_one _
    have : ∑ i, G x i * x i = (1 - φ x) * ∑ i, F x i * x i - φ x * sq x := by
      rw [sq, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib]
      refine Finset.sum_congr rfl fun i _ => ?_
      simp only [hG, Pi.add_apply, Pi.smul_apply, Pi.neg_apply, smul_eq_mul]
      ring
    simp only [h0, Pi.zero_apply, zero_mul, Finset.sum_const_zero] at this
    rcases hp0.eq_or_lt with h | h
    · rw [← h] at this; linarith
    · have := mul_pos h hxpos
      have := mul_nonpos_of_nonneg_of_nonpos (sub_nonneg.2 hp1) h1.le
      linarith
  have hGS : ∀ x, G x = 0 ↔ x ∈ S := by
    intro x
    by_cases hx : sq x < R ^ 2
    · rw [(hin' x hx).eq_of_nhds]; exact hS x
    · exact iff_of_false (hGfar x (not_lt.1 hx)) fun h => hx (hSin x h)
  have hjac : ∀ z ∈ S, jac G z = jac F z := by
    intro z hz
    unfold jac
    rw [(hin' z (hSin z hz)).fderiv_eq]
  set L : ℝ := 2 * R with hL
  have hLpos : 0 < L := by positivity
  have hint : ∀ z ∈ S, ∀ i : Fin (n + 1), z i ∈ Ioo (-L) L := by
    intro z hz i
    have := abs_lt.1 (abs_apply_lt hRpos.le (hSin z hz) i)
    exact ⟨by linarith [this.1], by linarith [this.2]⟩
  obtain ⟨δ₀, hδ₀, hform⟩ := integral_eq_sum_sign hGs (a := fun _ => -L) (b := fun _ => L) S
    (fun x _ => hGS x) hint (fun z hz => by rw [hjac z hz]; exact hnd z hz)
  set δ : ℝ := min (δ₀ / 2) (min (R / 2) (1 / 2)) with hδdef
  have hδ : 0 < δ := lt_min (by linarith) (lt_min (by linarith) (by norm_num))
  have hδlt : δ < δ₀ := lt_of_le_of_lt (min_le_left _ _) (by linarith)
  have hδR : δ ≤ R / 2 := le_trans (min_le_right _ _) (min_le_left _ _)
  have hδ1 : δ < 1 := lt_of_le_of_lt (le_trans (min_le_right _ _) (min_le_right _ _)) (by norm_num)
  obtain ⟨p⟩ := nonempty_profile n hδ
  have hI := integral_dens_pos hδ hδ1 p
  have hab : (fun _ : Fin (n + 1) => -L) ≤ fun _ => L := fun _ => by linarith
  have hboundary : flux (n := n) (fun _ => -L) (fun _ => L) (auxField p.h G)
      = flux (n := n) (fun _ => -L) (fun _ => L) (auxField p.h (fun y : Pt n => -y)) := by
    have key : ∀ (i : Fin (n + 1)) (t : ℝ), t ^ 2 = L ^ 2 → ∀ y : Fin n → ℝ,
        auxField p.h G (i.insertNth t y) = auxField p.h (fun y => -y) (i.insertNth t y) := by
      intro i t ht y
      have : 2 * R ^ 2 < sq (i.insertNth t y : Pt n) := by
        have h1 : (i.insertNth t y : Pt n) i ^ 2 ≤ sq (i.insertNth t y : Pt n) :=
          Finset.single_le_sum (f := fun j => (i.insertNth t y : Pt n) j ^ 2) (fun _ _ => sq_nonneg _)
            (Finset.mem_univ i)
        rw [Fin.insertNth_apply_same, ht, hL] at h1
        nlinarith [pow_pos hRpos 2]
      have he := hout _ this
      have hv := he.eq_of_nhds
      have hj : jac G (i.insertNth t y) = jac (fun y : Pt n => -y) (i.insertNth t y) := by
        unfold jac
        rw [he.fderiv_eq]
      funext k
      simp only [auxField, cof, hj, hv]
    unfold flux
    refine Finset.sum_congr rfl fun i _ => ?_
    congr 1
    · refine integral_congr_ae (Eventually.of_forall fun y => ?_)
      exact congrFun (key i L rfl y) i
    · refine integral_congr_ae (Eventually.of_forall fun y => ?_)
      exact congrFun (key i (-L) (neg_sq L) y) i
  have hneg : ∫ x in cube n L, (jac (fun y : Pt n => -y) x).det * dens n p.h (sq (-x))
      = (-1) ^ (n + 1) * ∫ y : Pt n, dens n p.h (sq y) := by
    have hsq : ∀ x : Pt n, sq (-x) = sq x := fun x => by simp [sq]
    have hdet : ∀ x : Pt n, (jac (fun y : Pt n => -y) x).det = (-1) ^ (n + 1) := fun x => by
      rw [jac_neg_id, det_neg, det_one, mul_one, Fintype.card_fin]
    simp only [hsq, hdet]
    rw [integral_const_mul, setIntegral_cube_dens p hLpos.le
      (pow_le_pow_left₀ hδ.le (by linarith) 2)]
  have h1 := hform δ hδ hδlt p
  rw [gauss_auxField hGs p.smooth hab, hboundary,
    ← gauss_auxField (F := fun y : Pt n => -y) contDiff_neg p.smooth hab] at h1
  change ∫ x in cube n L, (jac (fun y : Pt n => -y) x).det * dens n p.h (sq (-x)) = _ at h1
  rw [hneg] at h1
  have := mul_right_cancel₀ hI.ne' h1
  rw [this]
  exact Finset.sum_congr rfl fun z hz => by rw [hjac z hz]

/-- The field has period one in every coordinate. -/
def UnitPeriodic (F : Pt n → Pt n) : Prop := ∀ (i : Fin (n + 1)) (x : Pt n), F (x + Pi.single i 1) = F x

/-- **Poincare-Hopf, periodic case**, on one cell. If the zeros in the closed unit cell at `a` are the
nondegenerate points of `S`, all inside the open cell, their Jacobian signs sum to zero. -/
theorem sum_sign_det_of_periodic_cell {F : Pt n → Pt n} (hF : ContDiff ℝ 2 F) (hper : UnitPeriodic F)
    (a : Pt n) (S : Finset (Pt n)) (hS : ∀ x ∈ Icc a (a + 1), F x = 0 ↔ x ∈ S)
    (hint : ∀ z ∈ S, ∀ i, z i ∈ Ioo (a i) (a i + 1)) (hnd : ∀ z ∈ S, (jac F z).det ≠ 0) :
    ∑ z ∈ S, Real.sign (jac F z).det = 0 := by
  obtain ⟨δ₀, hδ₀, hform⟩ := integral_eq_sum_sign hF (a := a) (b := a + 1) S hS
    (fun z hz i => by simpa using hint z hz i) hnd
  set δ : ℝ := min (δ₀ / 2) (1 / 2) with hδdef
  have hδ : 0 < δ := lt_min (by linarith) (by norm_num)
  have hδlt : δ < δ₀ := lt_of_le_of_lt (min_le_left _ _) (by linarith)
  have hδ1 : δ < 1 := lt_of_le_of_lt (min_le_right _ _) (by norm_num)
  obtain ⟨p⟩ := nonempty_profile n hδ
  have hI := integral_dens_pos hδ hδ1 p
  have hab : a ≤ a + 1 := fun i => by simp
  have hflux : flux a (a + 1) (auxField p.h F) = 0 := by
    unfold flux
    refine Finset.sum_eq_zero fun i _ => sub_eq_zero.2 (integral_congr_ae (Eventually.of_forall fun y => ?_))
    have hshift : (i.insertNth ((a + 1) i) y : Pt n) = i.insertNth (a i) y + Pi.single i 1 := by
      funext k
      rcases eq_or_ne k i with rfl | hk
      · simp
      · obtain ⟨j, rfl⟩ := Fin.exists_succAbove_eq hk
        simp
    have hv : ∀ x, auxField p.h F (x + Pi.single i 1) = auxField p.h F x := by
      intro x
      have hFs : (fun y => F (y + Pi.single i 1)) = F := funext (hper i)
      have hj : jac F (x + Pi.single i 1) = jac F x := by
        unfold jac
        rw [← fderiv_comp_add_right, hFs]
      funext k
      simp only [auxField, cof, hj, hper i x]
    change auxField p.h F (i.insertNth ((a + 1) i) y) i = auxField p.h F (i.insertNth (a i) y) i
    rw [hshift, hv]
  have h1 := hform δ hδ hδlt p
  rw [gauss_auxField hF p.smooth hab, hflux] at h1
  exact (mul_eq_zero.1 h1.symm).resolve_right hI.ne'

/-- The integer translate of `t` by the vector `k`. -/
def shift (t : Pt n) (k : Fin (n + 1) → ℤ) : Pt n := fun i => t i + k i

lemma periodic_shift {F : Pt n → Pt n} (hper : UnitPeriodic F) (t : Pt n) (k : Fin (n + 1) → ℤ) :
    F (shift t k) = F t := by
  have hstep : ∀ (i : Fin (n + 1)) (m : ℤ) (x : Pt n), F (x + Pi.single i (m : ℝ)) = F x := by
    intro i m x
    have hp : Function.Periodic (fun s : ℝ => F (x + Pi.single i s)) 1 := by
      intro s
      simp only [Pi.single_add, ← add_assoc]
      exact hper i _
    simpa using hp.int_mul m 0
  have hsum : ∀ (s : Finset (Fin (n + 1))) (x : Pt n), F (x + ∑ i ∈ s, Pi.single i (k i : ℝ)) = F x := by
    intro s
    induction s using Finset.induction with
    | empty => simp
    | insert i s hi ih =>
      intro x
      rw [Finset.sum_insert hi, ← add_assoc, ih, hstep]
  have : shift t k = t + ∑ i, Pi.single i (k i : ℝ) := by
    rw [Finset.univ_sum_single (fun i => (k i : ℝ))]
    rfl
  rw [this, hsum]

lemma jac_shift {F : Pt n → Pt n} (hper : UnitPeriodic F) (t : Pt n) (k : Fin (n + 1) → ℤ) :
    jac F (shift t k) = jac F t := by
  have : (fun y => F (y + fun i => (k i : ℝ))) = F := funext fun y => periodic_shift hper y k
  unfold jac
  have h : fderiv ℝ F (t + fun i => (k i : ℝ)) = fderiv ℝ F t := by
    rw [← fderiv_comp_add_right, this]
  change (Matrix.of fun r c => fderiv ℝ F (t + fun i => (k i : ℝ)) (Pi.single c 1) r) = _
  rw [h]

/-- **Poincare-Hopf on the torus.** Let `F` be `C^2` with period one in every coordinate. Let `T` list one
representative of every zero up to integer translations, without repetition, all nondegenerate. Then the Jacobian
signs over `T` sum to zero. -/
theorem sum_sign_det_of_periodic {F : Pt n → Pt n} (hF : ContDiff ℝ 2 F) (hper : UnitPeriodic F)
    (T : Finset (Pt n)) (hT : ∀ t ∈ T, F t = 0) (hcover : ∀ x, F x = 0 → ∃ t ∈ T, ∃ k, x = shift t k)
    (hdistinct : ∀ s ∈ T, ∀ t ∈ T, ∀ k, s = shift t k → s = t) (hnd : ∀ t ∈ T, (jac F t).det ≠ 0) :
    ∑ t ∈ T, Real.sign (jac F t).det = 0 := by
  classical
  have ha : ∀ i : Fin (n + 1), ∃ c : ℝ, c ∈ Ioo (0 : ℝ) 1 ∧ c ∉ T.image fun t => Int.fract (t i) := by
    intro i
    obtain ⟨c, hc⟩ := (Ioo_infinite (zero_lt_one' ℝ)).exists_notMem_finset
      (T.image fun t => Int.fract (t i))
    exact ⟨c, hc⟩
  choose a ha01 haT using ha
  set rep : Pt n → Pt n := fun t i => a i + Int.fract (t i - a i) with hrep
  have hshift : ∀ t, rep t = shift t fun i => -⌊t i - a i⌋ := by
    intro t
    funext i
    simp only [hrep, shift, Int.fract, Int.cast_neg]
    ring
  have hFrep : ∀ t, F (rep t) = F t := fun t => by rw [hshift, periodic_shift hper]
  have hjrep : ∀ t, jac F (rep t) = jac F t := fun t => by rw [hshift, jac_shift hper]
  have hne : ∀ t ∈ T, ∀ i, Int.fract (t i - a i) ≠ 0 := by
    intro t ht i h0
    refine haT i (Finset.mem_image.2 ⟨t, ht, ?_⟩)
    obtain ⟨m, hm⟩ := Int.fract_eq_zero_or_add_one_sub_ceil (t i - a i) |>.resolve_right (by
      intro h
      rw [h0] at h
      have h1 := Int.ceil_lt_add_one (t i - a i)
      linarith) |> fun _ => Int.fract_eq_iff.1 h0 |>.2.2
    have : t i = a i + m := by linarith
    rw [this, Int.fract_add_intCast, Int.fract_eq_self.2 ⟨(ha01 i).1.le, (ha01 i).2⟩]
  have hopen : ∀ t ∈ T, ∀ i, rep t i ∈ Ioo (a i) (a i + 1) := by
    intro t ht i
    have h1 : 0 < Int.fract (t i - a i) := lt_of_le_of_ne (Int.fract_nonneg _) (hne t ht i).symm
    have h2 := Int.fract_lt_one (t i - a i)
    exact ⟨by simp only [hrep]; linarith, by simp only [hrep]; linarith⟩
  have hinj : InjOn rep T := by
    intro s hs t ht h
    refine hdistinct s hs t ht (fun i => ⌊s i - a i⌋ - ⌊t i - a i⌋) (funext fun i => ?_)
    have := congrFun h i
    simp only [hrep, Int.fract] at this
    simp only [shift, Int.cast_sub]
    linarith
  have hcell : ∀ x ∈ Icc a (a + 1), F x = 0 ↔ x ∈ T.image rep := by
    intro x hx
    constructor
    · intro h0
      obtain ⟨t, ht, k, hk⟩ := hcover x h0
      refine Finset.mem_image.2 ⟨t, ht, funext fun i => ?_⟩
      have hr := hopen t ht i
      have hxi : x i = rep t i + ((k i + ⌊t i - a i⌋ : ℤ) : ℝ) := by
        rw [hk]
        simp only [shift, hrep, Int.fract, Int.cast_add]
        ring
      have h1 := hx.1 i
      have h2 := hx.2 i
      simp only [Pi.add_apply, Pi.one_apply] at h2
      have hlo : (-1 : ℝ) < ((k i + ⌊t i - a i⌋ : ℤ) : ℝ) := by linarith [hr.2]
      have hhi : ((k i + ⌊t i - a i⌋ : ℤ) : ℝ) < 1 := by linarith [hr.1]
      have : k i + ⌊t i - a i⌋ = 0 := by
        have h3 : (-1 : ℤ) < k i + ⌊t i - a i⌋ := by exact_mod_cast hlo
        have h4 : k i + ⌊t i - a i⌋ < (1 : ℤ) := by exact_mod_cast hhi
        omega
      rw [hxi, this, Int.cast_zero, add_zero]
    · intro h
      obtain ⟨t, ht, rfl⟩ := Finset.mem_image.1 h
      rw [hFrep]
      exact hT t ht
  have := sum_sign_det_of_periodic_cell hF hper a (T.image rep) hcell
    (fun z hz i => by
      obtain ⟨t, ht, rfl⟩ := Finset.mem_image.1 hz
      exact hopen t ht i)
    (fun z hz => by
      obtain ⟨t, ht, rfl⟩ := Finset.mem_image.1 hz
      rw [hjrep]
      exact hnd t ht)
  rw [Finset.sum_image hinj] at this
  simpa only [hjrep] using this

/-! ### Gradient fields: counting critical points by type -/

/-- The gradient of `f` as a field of components. -/
noncomputable def grad (f : Pt n → ℝ) (x : Pt n) : Pt n := fun i => fderiv ℝ f x (Pi.single i 1)

/-- The matrix of second partial derivatives. -/
noncomputable def hess (f : Pt n → ℝ) (x : Pt n) : Matrix (Fin (n + 1)) (Fin (n + 1)) ℝ := jac (grad f) x

lemma contDiff_grad {f : Pt n → ℝ} (hf : ContDiff ℝ 3 f) : ContDiff ℝ 2 (grad f) :=
  contDiff_pi.2 fun _ => (hf.fderiv_right (by norm_num)).clm_apply contDiff_const

lemma hess_apply {f : Pt n → ℝ} {x : Pt n} (hf : ContDiffAt ℝ 2 f x) (r c : Fin (n + 1)) :
    hess f x r c = fderiv ℝ (fderiv ℝ f) x (Pi.single c 1) (Pi.single r 1) := by
  have hD : DifferentiableAt ℝ (fderiv ℝ f) x :=
    (hf.fderiv_right (m := 1) (by norm_num)).differentiableAt (by norm_num)
  have h : ∀ i, HasFDerivAt (fun y => grad f y i) ((fderiv ℝ (fderiv ℝ f) x).flip (Pi.single i 1)) x := by
    intro i
    simpa [grad] using hD.hasFDerivAt.clm_apply (hasFDerivAt_const (Pi.single i (1 : ℝ) : Pt n) x)
  have hg : HasFDerivAt (grad f)
      (ContinuousLinearMap.pi fun i => (fderiv ℝ (fderiv ℝ f) x).flip (Pi.single i 1)) x :=
    hasFDerivAt_pi.2 h
  simp only [hess, jac, Matrix.of_apply, hg.fderiv]
  rfl

lemma hess_isHermitian {f : Pt n → ℝ} {x : Pt n} (hf : ContDiffAt ℝ 2 f x) : (hess f x).IsHermitian := by
  refine Matrix.IsHermitian.ext fun r c => ?_
  rw [star_trivial, hess_apply hf, hess_apply hf]
  exact (hf.isSymmSndFDerivAt (by simp)).eq _ _

/-- The sign of the determinant of a nonsingular real symmetric matrix is the parity of its number of negative
eigenvalues. -/
theorem sign_det_eq_neg_one_pow {m : Type*} [Fintype m] [DecidableEq m] {H : Matrix m m ℝ}
    (hH : H.IsHermitian) (hd : H.det ≠ 0) : Real.sign H.det = (-1) ^ numNeg hH := by
  classical
  have hprod : H.det = ∏ i, hH.eigenvalues i := by simpa using hH.det_eq_prod_eigenvalues
  have hne : ∀ i, hH.eigenvalues i ≠ 0 := fun i h0 =>
    hd (hprod ▸ Finset.prod_eq_zero (Finset.mem_univ i) h0)
  have hsplit : H.det = (-1) ^ numNeg hH * ∏ i, |hH.eigenvalues i| := by
    have hn : numNeg hH = (Finset.univ.filter fun i => hH.eigenvalues i < 0).card := by
      rw [numNeg, ← Set.ncard_coe_finset]
      simp
    have : ∀ i, hH.eigenvalues i = (if hH.eigenvalues i < 0 then -1 else 1) * |hH.eigenvalues i| := by
      intro i
      split_ifs with h
      · rw [abs_of_neg h]; ring
      · rw [abs_of_nonneg (not_lt.1 h), one_mul]
    rw [hprod, hn]
    conv_lhs => rw [Finset.prod_congr rfl fun i _ => this i]
    rw [Finset.prod_mul_distrib, Finset.prod_ite, Finset.prod_const, Finset.prod_const_one, mul_one]
  have hpos : 0 < ∏ i, |hH.eigenvalues i| := Finset.prod_pos fun i _ => abs_pos.2 (hne i)
  rcases neg_one_pow_eq_or ℝ (numNeg hH) with h | h
  · rw [h, Real.sign_of_pos]
    rw [hsplit, h, one_mul]; exact hpos
  · rw [h, Real.sign_of_neg]
    rw [hsplit, h]; linarith

open Classical in
/-- The number of negative eigenvalues of the Hessian (zero if the matrix is not symmetric). -/
noncomputable def negIndex (f : Pt n → ℝ) (x : Pt n) : ℕ :=
  if h : (hess f x).IsHermitian then numNeg h else 0

/-- The number of points of `S` at which the Hessian of `f` has exactly `k` negative eigenvalues. -/
noncomputable def countType (f : Pt n → ℝ) (S : Finset (Pt n)) (k : ℕ) : ℕ :=
  (S.filter fun x => negIndex f x = k).card

lemma negIndex_eq {f : Pt n → ℝ} {x : Pt n} (hf : ContDiffAt ℝ 2 f x) :
    negIndex f x = numNeg (hess_isHermitian hf) :=
  dite_eq_left (hess_isHermitian hf)

/-- The sum of Hessian determinant signs, grouped by the number of negative eigenvalues. -/
lemma sum_sign_hess {f : Pt n → ℝ} (hf : ContDiff ℝ 2 f) (S : Finset (Pt n))
    (hnd : ∀ z ∈ S, (hess f z).det ≠ 0) :
    ∑ z ∈ S, Real.sign (hess f z).det = ∑ k ∈ Finset.range (n + 2), (-1) ^ k * (countType f S k : ℝ) := by
  have hmaps : ∀ z ∈ S, negIndex f z ∈ Finset.range (n + 2) := by
    intro z _
    refine Finset.mem_range.2 (Nat.lt_succ_of_le ?_)
    rw [negIndex_eq hf.contDiffAt]
    have := Set.ncard_le_card {i | (hess_isHermitian (hf.contDiffAt (x := z))).eigenvalues i < 0}
    simpa [numNeg] using this
  rw [← Finset.sum_fiberwise_of_maps_to hmaps]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [countType, Finset.sum_congr rfl (g := fun _ => (-1 : ℝ) ^ k)]
  · rw [Finset.sum_const, nsmul_eq_mul, mul_comm]
  · intro z hz
    obtain ⟨hzS, hk⟩ := Finset.mem_filter.1 hz
    rw [sign_det_eq_neg_one_pow (hess_isHermitian hf.contDiffAt) (hnd z hzS), ← negIndex_eq hf.contDiffAt, hk]

/-- **Counting relation, inward case, any dimension.** -/
theorem alternating_count_of_inward {f : Pt n → ℝ} (hf : ContDiff ℝ 3 f) (hin : InwardAtInfinity (grad f))
    (S : Finset (Pt n)) (hS : ∀ x, grad f x = 0 ↔ x ∈ S) (hnd : ∀ z ∈ S, (hess f z).det ≠ 0) :
    ∑ k ∈ Finset.range (n + 2), (-1 : ℝ) ^ k * (countType f S k : ℝ) = (-1) ^ (n + 1) := by
  rw [← sum_sign_hess (hf.of_le (by norm_num)) S hnd]
  exact sum_sign_det_of_inward (contDiff_grad hf) hin S hS hnd

/-- **`n - b + r - c = 1`.** For a `C^3` function on three-space whose gradient points inward at infinity and
whose critical points are the nondegenerate points of `S`: maxima (three negative eigenvalues) minus bond points
(two) plus ring points (one) minus cage points (none) equals one. -/
theorem poincare_hopf_molecule {ρ : Pt 2 → ℝ} (hρ : ContDiff ℝ 3 ρ) (hin : InwardAtInfinity (grad ρ))
    (S : Finset (Pt 2)) (hS : ∀ x, grad ρ x = 0 ↔ x ∈ S) (hnd : ∀ z ∈ S, (hess ρ z).det ≠ 0) :
    (countType ρ S 3 : ℤ) - countType ρ S 2 + countType ρ S 1 - countType ρ S 0 = 1 := by
  have h := alternating_count_of_inward hρ hin S hS hnd
  simp only [Finset.sum_range_succ, Finset.sum_range_zero] at h
  norm_num at h
  have : (countType ρ S 3 : ℝ) - countType ρ S 2 + countType ρ S 1 - countType ρ S 0 = 1 := by linarith
  exact_mod_cast this

/-- The same relation in the plane: maxima minus saddles plus minima equals one. -/
theorem poincare_hopf_plane {ρ : Pt 1 → ℝ} (hρ : ContDiff ℝ 3 ρ) (hin : InwardAtInfinity (grad ρ))
    (S : Finset (Pt 1)) (hS : ∀ x, grad ρ x = 0 ↔ x ∈ S) (hnd : ∀ z ∈ S, (hess ρ z).det ≠ 0) :
    (countType ρ S 2 : ℤ) - countType ρ S 1 + countType ρ S 0 = 1 := by
  have h := alternating_count_of_inward hρ hin S hS hnd
  simp only [Finset.sum_range_succ, Finset.sum_range_zero] at h
  norm_num at h
  have : (countType ρ S 2 : ℝ) - countType ρ S 1 + countType ρ S 0 = 1 := by linarith
  exact_mod_cast this

/-- The same relation on the line: maxima minus minima equals one. -/
theorem poincare_hopf_line {ρ : Pt 0 → ℝ} (hρ : ContDiff ℝ 3 ρ) (hin : InwardAtInfinity (grad ρ))
    (S : Finset (Pt 0)) (hS : ∀ x, grad ρ x = 0 ↔ x ∈ S) (hnd : ∀ z ∈ S, (hess ρ z).det ≠ 0) :
    (countType ρ S 1 : ℤ) - countType ρ S 0 = 1 := by
  have h := alternating_count_of_inward hρ hin S hS hnd
  simp only [Finset.sum_range_succ, Finset.sum_range_zero] at h
  norm_num at h
  have : (countType ρ S 1 : ℝ) - countType ρ S 0 = 1 := by linarith
  exact_mod_cast this

/-- **`n - b + r - c = 0` on the three-torus.** `T` lists the critical points of a periodic `C^3` function, one
for each class up to integer translations. -/
theorem poincare_hopf_crystal {ρ : Pt 2 → ℝ} (hρ : ContDiff ℝ 3 ρ) (hper : UnitPeriodic (grad ρ))
    (T : Finset (Pt 2)) (hT : ∀ t ∈ T, grad ρ t = 0)
    (hcover : ∀ x, grad ρ x = 0 → ∃ t ∈ T, ∃ k, x = shift t k)
    (hdistinct : ∀ s ∈ T, ∀ t ∈ T, ∀ k, s = shift t k → s = t) (hnd : ∀ t ∈ T, (hess ρ t).det ≠ 0) :
    (countType ρ T 3 : ℤ) - countType ρ T 2 + countType ρ T 1 - countType ρ T 0 = 0 := by
  have h := sum_sign_det_of_periodic (contDiff_grad hρ) hper T hT hcover hdistinct hnd
  change ∑ t ∈ T, Real.sign (hess ρ t).det = 0 at h
  rw [sum_sign_hess (hρ.of_le (by norm_num)) T hnd] at h
  simp only [Finset.sum_range_succ, Finset.sum_range_zero] at h
  norm_num at h
  have : (countType ρ T 3 : ℝ) - countType ρ T 2 + countType ρ T 1 - countType ρ T 0 = 0 := by linarith
  exact_mod_cast this

end AimProofs.Topo
