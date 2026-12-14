/- Copyright (C) 2026 Eric Brown -/
/-
The sum of the Jacobian signs of the zeros of a vector field, by an integral formula: the field
`cramer (DF) F * h(|F|^2)` has divergence `det DF * g(|F|^2)`, with `g` supported near `0`. The box divergence
theorem and the change of variables near each zero then count the zeros with sign. No homology is used.
-/
import Mathlib.MeasureTheory.Integral.DivergenceTheorem
import Mathlib.MeasureTheory.Function.Jacobian
import Mathlib.MeasureTheory.Measure.OpenPos
import Mathlib.Analysis.Calculus.InverseFunctionTheorem.ContDiff
import Mathlib.Analysis.Calculus.ContDiff.Operations
import Mathlib.Analysis.Calculus.FDeriv.Symmetric
import Mathlib.Analysis.Calculus.FDeriv.Pi
import Mathlib.Analysis.Calculus.FDeriv.Mul
import Mathlib.Analysis.SpecialFunctions.SmoothTransition
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.LinearAlgebra.Matrix.Adjugate
import Mathlib.Basic.Real.Sign

open MeasureTheory Set Filter Matrix
open scoped Topology

namespace AimProofs.Topo

variable {n : ℕ}

/-- Points of `(n+1)`-dimensional space. -/
abbrev Pt (n : ℕ) := Fin (n + 1) → ℝ

/-- The sum of the squares of the coordinates. -/
def sq (y : Pt n) : ℝ := ∑ i, y i ^ 2

/-- The matrix of first partial derivatives. -/
noncomputable def jac (F : Pt n → Pt n) (x : Pt n) : Matrix (Fin (n + 1)) (Fin (n + 1)) ℝ :=
  Matrix.of fun r c => fderiv ℝ F x (Pi.single c 1) r

/-- The Jacobian matrix with column `i` replaced by the field, as a determinant. -/
noncomputable def cof (F : Pt n → Pt n) (x : Pt n) (i : Fin (n + 1)) : ℝ :=
  ((jac F x).updateCol i (F x)).det

/-- The auxiliary field whose divergence concentrates at the zeros. -/
noncomputable def auxField (h : ℝ → ℝ) (F : Pt n → Pt n) (x : Pt n) : Pt n :=
  fun i => cof F x i * h (sq (F x))

/-- The radial factor of the divergence. -/
noncomputable def dens (n : ℕ) (h : ℝ → ℝ) (s : ℝ) : ℝ := ((n : ℝ) + 1) * h s + 2 * s * deriv h s

lemma sq_nonneg' (y : Pt n) : 0 ≤ sq y := Finset.sum_nonneg fun _ _ => sq_nonneg _

lemma sq_eq_zero {y : Pt n} : sq y = 0 ↔ y = 0 := by
  rw [sq, Finset.sum_eq_zero_iff_of_nonneg fun _ _ => sq_nonneg _]
  simp [funext_iff]

lemma abs_apply_lt {y : Pt n} {r : ℝ} (hr : 0 ≤ r) (h : sq y < r ^ 2) (i : Fin (n + 1)) : |y i| < r := by
  have : y i ^ 2 ≤ sq y := Finset.single_le_sum (fun _ _ => sq_nonneg _) (Finset.mem_univ i)
  exact abs_lt_of_sq_lt_sq (lt_of_le_of_lt this h) hr

lemma contDiff_sq {m : WithTop ℕ∞} : ContDiff ℝ m (sq : Pt n → ℝ) := by
  unfold sq
  exact ContDiff.sum fun i _ => (contDiff_pi.1 contDiff_id i).pow 2

lemma contDiff_det {m : WithTop ℕ∞} {M : Pt n → Matrix (Fin (n + 1)) (Fin (n + 1)) ℝ}
    (hM : ∀ r c, ContDiff ℝ m fun x => M x r c) : ContDiff ℝ m fun x => (M x).det := by
  simp only [Matrix.det_apply']
  exact ContDiff.sum fun σ _ => contDiff_const.mul (contDiff_prod fun c _ => hM (σ c) c)

lemma contDiff_jac {F : Pt n → Pt n} (hF : ContDiff ℝ 2 F) (r c : Fin (n + 1)) :
    ContDiff ℝ 1 fun x => jac F x r c := by
  have : ContDiff ℝ 1 fun x => fderiv ℝ F x (Pi.single c 1) :=
    (hF.fderiv_right (by norm_num)).clm_apply contDiff_const
  exact contDiff_pi.1 this r

lemma contDiff_cof {F : Pt n → Pt n} (hF : ContDiff ℝ 2 F) (i : Fin (n + 1)) :
    ContDiff ℝ 1 fun x => cof F x i := by
  refine contDiff_det fun r c => ?_
  by_cases h : c = i
  · subst h
    simp only [Matrix.updateCol_self]
    exact contDiff_pi.1 (hF.of_le (by norm_num)) r
  · simp only [Matrix.updateCol_ne h]
    exact contDiff_jac hF r c

lemma contDiff_auxField {F : Pt n → Pt n} {h : ℝ → ℝ} (hF : ContDiff ℝ 2 F) (hh : ContDiff ℝ 1 h) :
    ContDiff ℝ 1 (auxField h F) :=
  contDiff_pi.2 fun i => (contDiff_cof hF i).mul (hh.comp (contDiff_sq.comp (hF.of_le (by norm_num))))

/-- Derivative of a determinant: one column at a time. -/
lemma fderiv_det {M : Pt n → Matrix (Fin (n + 1)) (Fin (n + 1)) ℝ} {x : Pt n}
    (hM : ∀ r c, DifferentiableAt ℝ (fun y => M y r c) x) (v : Pt n) :
    fderiv ℝ (fun y => (M y).det) x v
      = ∑ k, ((M x).updateCol k fun r => fderiv ℝ (fun y => M y r k) x v).det := by
  have h : HasFDerivAt (fun y => (M y).det)
      (∑ σ : Equiv.Perm (Fin (n + 1)), ((Equiv.Perm.sign σ : ℤ) : ℝ) •
        ∑ k, (∏ c ∈ Finset.univ.erase k, M x (σ c) c) • fderiv ℝ (fun y => M y (σ k) k) x) x := by
    simp only [Matrix.det_apply']
    exact HasFDerivAt.fun_sum fun σ _ =>
      (HasFDerivAt.finsetProd fun c _ => (hM (σ c) c).hasFDerivAt).const_mul _
  rw [h.fderiv]
  simp only [Matrix.det_apply', FunLike.coe_sum, Finset.sum_apply,
    FunLike.coe_smul, Pi.smul_apply, smul_eq_mul, Finset.mul_sum]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun σ _ => ?_
  rw [← Finset.mul_prod_erase Finset.univ _ (Finset.mem_univ k), Matrix.updateCol_self,
    mul_comm (∏ c ∈ Finset.univ.erase k, M x (σ c) c)]
  congr 2
  exact Finset.prod_congr rfl fun c hc => by rw [Matrix.updateCol_ne (Finset.ne_of_mem_erase hc)]

/-- The columns of `cof` have divergence `(n+1) det DF`: second derivatives cancel in pairs. -/
lemma sum_fderiv_cof {F : Pt n → Pt n} (hF : ContDiff ℝ 2 F) (x : Pt n) :
    ∑ i, fderiv ℝ (fun y => cof F y i) x (Pi.single i 1) = ((n : ℝ) + 1) * (jac F x).det := by
  set H : Fin (n + 1) → Fin (n + 1) → Pt n :=
    fun a b => fderiv ℝ (fderiv ℝ F) x (Pi.single a 1) (Pi.single b 1) with hH
  have hsym : ∀ a b, H a b = H b a := fun a b =>
    (hF.contDiffAt.isSymmSndFDerivAt (by simp)).eq _ _
  have hD : DifferentiableAt ℝ (fderiv ℝ F) x :=
    ((hF.fderiv_right (m := 1) (by norm_num)).differentiable (by norm_num)).differentiableAt
  have hjd : ∀ r k i, fderiv ℝ (fun y => jac F y r k) x (Pi.single i 1) = H i k r := by
    intro r k i
    have h1 : HasFDerivAt (fun y => fderiv ℝ F y (Pi.single k 1))
        ((fderiv ℝ (fderiv ℝ F) x).flip (Pi.single k 1)) x := by
      simpa using hD.hasFDerivAt.clm_apply (hasFDerivAt_const (Pi.single k (1 : ℝ) : Pt n) x)
    have h2 := (hasFDerivAt_pi'.1 h1 r).fderiv
    simp only [jac, Matrix.of_apply]
    rw [h2]
    rfl
  set T : Fin (n + 1) → Fin (n + 1) → ℝ :=
    fun i k => if k = i then 0 else (((jac F x).updateCol i (F x)).updateCol k (H i k)).det with hT
  have hterm : ∀ i, fderiv ℝ (fun y => cof F y i) x (Pi.single i 1) = (jac F x).det + ∑ k, T i k := by
    intro i
    have hM : ∀ r c, DifferentiableAt ℝ (fun y => (jac F y).updateCol i (F y) r c) x := by
      intro r c
      by_cases h : c = i
      · subst h
        simp only [Matrix.updateCol_self]
        exact differentiableAt_pi.1 ((hF.differentiable (by norm_num)).differentiableAt) r
      · simp only [Matrix.updateCol_ne h]
        exact (contDiff_jac hF r c).differentiable (by norm_num) x
    unfold cof
    rw [fderiv_det hM, ← Finset.add_sum_erase _ _ (Finset.mem_univ i),
      ← Finset.add_sum_erase _ (T i) (Finset.mem_univ i)]
    have hTii : T i i = 0 := by simp [hT]
    rw [hTii, zero_add]
    congr 1
    · congr 1
      ext r c
      by_cases h : c = i
      · subst h
        simp only [Matrix.updateCol_self]
        rw [fderiv_apply ((hF.differentiable (by norm_num)).differentiableAt)]
        rfl
      · simp [Matrix.updateCol_ne h]
    · refine Finset.sum_congr rfl fun k hk => ?_
      have hki : k ≠ i := Finset.ne_of_mem_erase hk
      simp only [hT, ite_eq_right hki, Matrix.updateCol_ne hki]
      congr 2
      funext r
      exact hjd r k i
  have hanti : ∀ i k, T i k = -T k i := by
    intro i k
    by_cases h : k = i
    · subst h
      simp [hT]
    · simp only [hT, ite_eq_right h, ite_eq_right (Ne.symm h)]
      have : ((jac F x).updateCol i (F x)).updateCol k (H i k)
          = (((jac F x).updateCol k (F x)).updateCol i (H k i)).submatrix id (Equiv.swap i k) := by
        ext r c
        rw [Matrix.submatrix_apply, id]
        by_cases hck : c = k
        · subst hck
          rw [Equiv.swap_apply_right, Matrix.updateCol_self, Matrix.updateCol_self, hsym]
        · by_cases hci : c = i
          · subst hci
            rw [Equiv.swap_apply_left, Matrix.updateCol_ne hck, Matrix.updateCol_self,
              Matrix.updateCol_ne h, Matrix.updateCol_self]
          · rw [Equiv.swap_apply_of_ne_of_ne hci hck, Matrix.updateCol_ne hck, Matrix.updateCol_ne hci,
              Matrix.updateCol_ne hci, Matrix.updateCol_ne hck]
      rw [this, Matrix.det_permute', Equiv.Perm.sign_swap (Ne.symm h)]
      simp
  have hzero : ∑ i, ∑ k, T i k = 0 := by
    have : ∑ i, ∑ k, T i k = -∑ i, ∑ k, T i k := by
      conv_lhs => rw [Finset.sum_comm]
      rw [← Finset.sum_neg_distrib]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [← Finset.sum_neg_distrib]
      exact Finset.sum_congr rfl fun k _ => hanti k i
    linarith
  simp only [hterm, Finset.sum_add_distrib, hzero, add_zero]
  simp

/-- The divergence of the auxiliary field is `det DF` times a function of `|F|^2`. -/
theorem div_auxField {F : Pt n → Pt n} {h : ℝ → ℝ} (hF : ContDiff ℝ 2 F) (hh : ContDiff ℝ 1 h) (x : Pt n) :
    ∑ i, fderiv ℝ (auxField h F) x (Pi.single i 1) i = (jac F x).det * dens n h (sq (F x)) := by
  have hFd : DifferentiableAt ℝ F x := (hF.differentiable (by norm_num)).differentiableAt
  have hcof : ∀ i, DifferentiableAt ℝ (fun y => cof F y i) x := fun i =>
    ((contDiff_cof hF i).differentiable (by norm_num)).differentiableAt
  have hs : HasFDerivAt (fun y => sq (F y))
      (∑ r, (2 * F x r) • (ContinuousLinearMap.proj r).comp (fderiv ℝ F x)) x := by
    unfold sq
    refine HasFDerivAt.fun_sum fun r _ => ?_
    have := (hasFDerivAt_pi'.1 hFd.hasFDerivAt r).pow 2
    simpa using this
  have hhs : HasFDerivAt (fun y => h (sq (F y)))
      (deriv h (sq (F x)) • ∑ r, (2 * F x r) • (ContinuousLinearMap.proj r).comp (fderiv ℝ F x)) x :=
    ((hh.differentiable (by norm_num)).differentiableAt.hasDerivAt).comp_hasFDerivAt x hs
  have key : ∀ i, fderiv ℝ (auxField h F) x (Pi.single i 1) i
      = h (sq (F x)) * fderiv ℝ (fun y => cof F y i) x (Pi.single i 1)
        + deriv h (sq (F x)) * (2 * ∑ r, F x r * (jac F x r i * cof F x i)) := by
    intro i
    have hA : DifferentiableAt ℝ (auxField h F) x :=
      ((contDiff_auxField hF hh).differentiable (by norm_num)).differentiableAt
    have h1 := (hasFDerivAt_pi'.1 hA.hasFDerivAt i).fderiv
    have h2 : HasFDerivAt (fun y => auxField h F y i) _ x := (hcof i).hasFDerivAt.mul hhs
    have h3 := congrArg (fun L : Pt n →L[ℝ] ℝ => L (Pi.single i 1)) (h1.symm.trans h2.fderiv)
    simp only [ContinuousLinearMap.comp_apply, ContinuousLinearMap.proj_apply] at h3
    rw [h3]
    simp only [FunLike.coe_add, Pi.add_apply, FunLike.coe_smul, Pi.smul_apply,
      FunLike.coe_sum, Finset.sum_apply, ContinuousLinearMap.comp_apply,
      ContinuousLinearMap.proj_apply, smul_eq_mul, jac, Matrix.of_apply]
    rw [add_comm]
    congr 1
    rw [mul_left_comm]
    congr 1
    rw [Finset.mul_sum, Finset.mul_sum]
    exact Finset.sum_congr rfl fun r _ => by ring
  have hcr : ∀ r, ∑ i, jac F x r i * cof F x i = (jac F x).det * F x r := by
    intro r
    have := congrFun (Matrix.mulVec_cramer (jac F x) (F x)) r
    simpa [Matrix.mulVec, dotProduct, Matrix.cramer_apply, cof] using this
  have hsum : ∑ i, ∑ r, F x r * (jac F x r i * cof F x i) = (jac F x).det * sq (F x) := by
    rw [Finset.sum_comm, sq, Finset.mul_sum]
    refine Finset.sum_congr rfl fun r _ => ?_
    rw [← Finset.mul_sum, hcr]
    ring
  simp only [key, Finset.sum_add_distrib, ← Finset.mul_sum, sum_fderiv_cof hF, hsum]
  unfold dens
  ring

/-- Outward flux through the faces of the box `[a, b]`. -/
noncomputable def flux (a b : Pt n) (V : Pt n → Pt n) : ℝ :=
  ∑ i : Fin (n + 1),
    ((∫ y in Icc (a ∘ i.succAbove) (b ∘ i.succAbove), V (i.insertNth (b i) y) i) -
      ∫ y in Icc (a ∘ i.succAbove) (b ∘ i.succAbove), V (i.insertNth (a i) y) i)

lemma gauss_auxField {F : Pt n → Pt n} {h : ℝ → ℝ} (hF : ContDiff ℝ 2 F) (hh : ContDiff ℝ 1 h)
    {a b : Pt n} (hab : a ≤ b) :
    ∫ x in Icc a b, (jac F x).det * dens n h (sq (F x)) = flux a b (auxField h F) := by
  have hA := contDiff_auxField hF hh
  have hi : Continuous fun x => ∑ i, fderiv ℝ (auxField h F) x (Pi.single i 1) i :=
    continuous_finsetSum _ fun i _ =>
      (continuous_apply i).comp ((hA.continuous_fderiv (by norm_num)).clm_apply continuous_const)
  have := integral_divergence_of_hasFDerivAt_off_countable a b hab (auxField h F)
    (fderiv ℝ (auxField h F)) ∅ countable_empty hA.continuous.continuousOn
    (fun x _ => (hA.differentiable (by norm_num)).differentiableAt.hasFDerivAt)
    hi.continuousOn.integrableOn_Icc
  simp only [div_auxField hF hh] at this
  exact this

/-- The exponent that makes the radial factor vanish. -/
noncomputable def expo (n : ℕ) : ℝ := -(((n : ℝ) + 1) / 2)

/-- A radial profile: smooth, and equal to `s ^ expo n` for `s ≥ δ^2`. -/
structure Profile (n : ℕ) (δ : ℝ) where
  h : ℝ → ℝ
  smooth : ContDiff ℝ 1 h
  outer : ∀ s, δ ^ 2 ≤ s → h s = s ^ expo n
  vanish : ∀ s, δ ^ 2 ≤ s → dens n h s = 0

lemma nonempty_profile (n : ℕ) {δ : ℝ} (hδ : 0 < δ) : Nonempty (Profile n δ) := by
  have hd : 0 < δ ^ 2 := pow_pos hδ 2
  set h : ℝ → ℝ := fun s => Real.smoothTransition ((s - δ ^ 2 / 4) / (δ ^ 2 / 2)) * s ^ expo n with hh
  have hout : ∀ s, 3 / 4 * δ ^ 2 ≤ s → h s = s ^ expo n := by
    intro s hs
    have : (1 : ℝ) ≤ (s - δ ^ 2 / 4) / (δ ^ 2 / 2) := by
      rw [le_div_iff₀ (by positivity)]; linarith
    simp only [hh, Real.smoothTransition.one_of_one_le this, one_mul]
  have hsm : ContDiff ℝ 1 h := by
    rw [contDiff_iff_contDiffAt]
    intro s
    by_cases hs : δ ^ 2 / 8 < s
    · have hs0 : s ≠ 0 := by
        have : (0 : ℝ) < s := lt_trans (by positivity) hs
        exact this.ne'
      refine ContDiffAt.mul ?_ (Real.contDiffAt_rpow_const_of_ne hs0)
      exact Real.smoothTransition.contDiffAt.comp s
        (((contDiff_id.sub contDiff_const).div_const _).contDiffAt)
    · have : h =ᶠ[𝓝 s] fun _ => 0 := by
        have : s < δ ^ 2 / 4 := by
          have := not_lt.1 hs
          linarith
        filter_upwards [Iio_mem_nhds this] with t ht
        have : (t - δ ^ 2 / 4) / (δ ^ 2 / 2) ≤ 0 :=
          div_nonpos_of_nonpos_of_nonneg (by have := mem_Iio.1 ht; linarith) (by positivity)
        simp only [hh, Real.smoothTransition.zero_of_nonpos this, zero_mul]
      exact contDiffAt_const.congr_of_eventuallyEq this
  refine ⟨⟨h, hsm, fun s hs => hout s (by linarith), fun s hs => ?_⟩⟩
  have hs0 : 0 < s := lt_of_lt_of_le hd hs
  have hev : h =ᶠ[𝓝 s] fun t => t ^ expo n := by
    filter_upwards [Ioi_mem_nhds (show 3 / 4 * δ ^ 2 < s by linarith)] with t ht
    exact hout t (le_of_lt ht)
  have hder : deriv h s = expo n * s ^ (expo n - 1) := by
    rw [hev.deriv_eq]
    exact (Real.hasDerivAt_rpow_const (Or.inl hs0.ne')).deriv
  have hpow : s * s ^ (expo n - 1) = s ^ expo n := by
    rw [Real.rpow_sub_one hs0.ne']
    field_simp
  unfold dens
  rw [hder, hout s (by linarith)]
  have : 2 * s * (expo n * s ^ (expo n - 1)) = 2 * expo n * s ^ expo n := by
    rw [← hpow]; ring
  rw [this, expo]
  ring

lemma continuous_dens {h : ℝ → ℝ} (hh : ContDiff ℝ 1 h) : Continuous (dens n h) := by
  unfold dens
  exact (continuous_const.mul hh.continuous).add
    ((continuous_const.mul continuous_id).mul (hh.continuous_deriv (by norm_num)))

/-- The cube `[-L, L]^(n+1)`. -/
def cube (n : ℕ) (L : ℝ) : Set (Pt n) := Icc (fun _ => -L) (fun _ => L)

lemma mem_cube_of_sq_lt {L : ℝ} (hL : 0 ≤ L) {y : Pt n} (h : sq y < L ^ 2) : y ∈ cube n L :=
  ⟨fun i => (abs_lt.1 (abs_apply_lt hL h i)).1.le, fun i => (abs_lt.1 (abs_apply_lt hL h i)).2.le⟩

lemma setIntegral_cube_dens {δ L : ℝ} (p : Profile n δ) (hL : 0 ≤ L) (hδ : δ ^ 2 ≤ L ^ 2) :
    ∫ y in cube n L, dens n p.h (sq y) = ∫ y : Pt n, dens n p.h (sq y) := by
  refine setIntegral_eq_integral_of_forall_compl_eq_zero fun y hy => ?_
  refine p.vanish _ (le_trans hδ (not_lt.1 fun h => hy (mem_cube_of_sq_lt hL h)))

lemma jac_id (x : Pt n) : jac (fun y : Pt n => y) x = 1 := by
  ext r c
  simp [jac, Matrix.one_apply, Pi.single_apply]

lemma cof_id (x : Pt n) (i : Fin (n + 1)) : cof (fun y : Pt n => y) x i = x i := by
  rw [cof, jac_id, ← Matrix.cramer_apply, Matrix.cramer_one]
  rfl

/-- The total radial integral is positive: it equals the flux of `x / |x|^(n+1)` through the cube. -/
lemma integral_dens_pos {δ : ℝ} (hδ : 0 < δ) (hδ1 : δ < 1) (p : Profile n δ) :
    0 < ∫ y : Pt n, dens n p.h (sq y) := by
  have hd1 : δ ^ 2 ≤ 1 ^ 2 := pow_le_pow_left₀ hδ.le hδ1.le 2
  rw [← setIntegral_cube_dens p zero_le_one hd1]
  have hg := gauss_auxField (F := fun y : Pt n => y) contDiff_id p.smooth
    (a := fun _ => -1) (b := fun _ => 1) (fun _ => by norm_num)
  simp only [jac_id, Matrix.det_one, one_mul] at hg
  rw [cube, hg, flux]
  refine Finset.sum_pos (fun i _ => ?_) Finset.univ_nonempty
  have hface : ∀ t : ℝ, t ^ 2 = 1 → ∀ y : Fin n → ℝ,
      auxField p.h (fun z : Pt n => z) (i.insertNth t y) i = t * (sq (i.insertNth t y : Pt n)) ^ expo n
      ∧ 0 < sq (i.insertNth t y : Pt n) := by
    intro t ht y
    have h1 : (1 : ℝ) ≤ sq (i.insertNth t y : Pt n) := by
      have : (i.insertNth t y : Pt n) i ^ 2 ≤ sq (i.insertNth t y : Pt n) :=
        Finset.single_le_sum (f := fun j => (i.insertNth t y : Pt n) j ^ 2) (fun _ _ => sq_nonneg _)
          (Finset.mem_univ i)
      simpa [ht] using this
    refine ⟨?_, lt_of_lt_of_le one_pos h1⟩
    simp only [auxField, cof_id, Fin.insertNth_apply_same]
    rw [p.outer _ (le_trans (by simpa using hd1) h1)]
  have hcont : ∀ t : ℝ, t ^ 2 = 1 →
      Continuous fun y : Fin n → ℝ => (sq (i.insertNth t y : Pt n)) ^ expo n := by
    intro t ht
    refine Continuous.rpow_const ?_ fun y => Or.inl (hface t ht y).2.ne'
    exact (contDiff_sq (m := 1)).continuous.comp (Continuous.finInsertNth i continuous_const continuous_id)
  have hpos : ∀ t : ℝ, t ^ 2 = 1 →
      0 < ∫ y in Icc ((fun _ => (-1 : ℝ)) ∘ i.succAbove) ((fun _ => (1 : ℝ)) ∘ i.succAbove),
        (sq (i.insertNth t y : Pt n)) ^ expo n := by
    intro t ht
    rw [setIntegral_pos_iff_support_of_nonneg_ae
      (Eventually.of_forall fun y => Real.rpow_nonneg (sq_nonneg' _) _)
      (hcont t ht).continuousOn.integrableOn_Icc]
    have : Function.support (fun y : Fin n → ℝ => (sq (i.insertNth t y : Pt n)) ^ expo n) = univ := by
      ext y
      simp [(Real.rpow_pos_of_pos (hface t ht y).2 _).ne']
    rw [this, univ_inter, Real.volume_Icc_pi]
    refine pos_iff_ne_zero.2 (Finset.prod_ne_zero_iff.2 fun j _ => ?_)
    norm_num
  have h1 : (1 : ℝ) ^ 2 = 1 := one_pow 2
  have h2 : (-1 : ℝ) ^ 2 = 1 := neg_one_sq
  simp only [(hface 1 h1 _).1, (hface (-1) h2 _).1, one_mul, neg_one_mul, integral_neg, sub_neg_eq_add]
  exact add_pos (hpos 1 h1) (hpos (-1) h2)

lemma det_fderiv_eq (F : Pt n → Pt n) (x : Pt n) : (fderiv ℝ F x).det = (jac F x).det := by
  rw [ContinuousLinearMap.det, ← LinearMap.det_toMatrix']
  congr 1

/-- The integral formula. For a `C^2` field whose zeros in a box are the finitely many, interior and
nondegenerate points of `S`, the integral of `det DF * dens(|F|^2)` over the box is the sum of the signs of
`det DF` over `S`, times the total radial integral, for every narrow enough profile. -/
theorem integral_eq_sum_sign {F : Pt n → Pt n} (hF : ContDiff ℝ 2 F) {a b : Pt n} (S : Finset (Pt n))
    (hzero : ∀ x ∈ Icc a b, (F x = 0 ↔ x ∈ S))
    (hint : ∀ z ∈ S, ∀ i, z i ∈ Ioo (a i) (b i))
    (hnd : ∀ z ∈ S, (jac F z).det ≠ 0) :
    ∃ δ₀ > 0, ∀ δ, 0 < δ → δ < δ₀ → ∀ p : Profile n δ,
      ∫ x in Icc a b, (jac F x).det * dens n p.h (sq (F x))
        = (∑ z ∈ S, Real.sign (jac F z).det) * ∫ y : Pt n, dens n p.h (sq y) := by
  have hFc : Continuous F := hF.continuous
  have hdetc : Continuous fun x => (jac F x).det :=
    (contDiff_det fun r c => contDiff_jac hF r c).continuous
  have hz0 : ∀ z ∈ S, F z = 0 := fun z hz =>
    (hzero z ⟨fun i => (hint z hz i).1.le, fun i => (hint z hz i).2.le⟩).2 hz
  obtain ⟨r, hr, hsep⟩ : ∃ r > 0, ∀ z ∈ S, ∀ w ∈ S, z ≠ w → 2 * r ≤ dist z w := by
    have : ∀ᶠ r in 𝓝[>] (0 : ℝ), ∀ q ∈ S.offDiag, 2 * r ≤ dist q.1 q.2 := by
      rw [eventually_all_finset]
      intro q hq
      have hne := (Finset.mem_offDiag.1 hq).2.2
      have : (0 : ℝ) < dist q.1 q.2 / 2 := half_pos (dist_pos.2 hne)
      filter_upwards [Ioo_mem_nhdsGT this] with r hr
      linarith [hr.2]
    obtain ⟨r, h1, h2⟩ := (this.and self_mem_nhdsWithin).exists
    exact ⟨r, h2, fun z hz w hw hne => h1 (z, w) (Finset.mem_offDiag.2 ⟨hz, hw, hne⟩)⟩
  have hloc : ∀ z ∈ S, ∃ W : Set (Pt n), IsOpen W ∧ z ∈ W ∧ W ⊆ Metric.ball z r ∧ W ⊆ Icc a b ∧
      (∀ x ∈ W, 0 < Real.sign (jac F z).det * (jac F x).det) ∧ InjOn F W ∧
      ∃ ε > 0, ∀ y : Pt n, sq y < ε ^ 2 → y ∈ F '' W := by
    intro z hz
    have hdz : (fderiv ℝ F z).det ≠ 0 := by rw [det_fderiv_eq]; exact hnd z hz
    set f' := (fderiv ℝ F z).toContinuousLinearEquivOfDetNeZero hdz with hf'
    have hstr : HasStrictFDerivAt F (f' : Pt n →L[ℝ] Pt n) z := by
      have : (f' : Pt n →L[ℝ] Pt n) = fderiv ℝ F z := by
        ext v; simp [hf']
      rw [this]
      exact hF.contDiffAt.hasStrictFDerivAt_fderiv (by norm_num)
    set e := hstr.toOpenPartialHomeomorph F with he
    have hec : (e : Pt n → Pt n) = F := hstr.toOpenPartialHomeomorph_coe
    set box : Set (Pt n) := Set.pi univ fun i => Ioo (a i) (b i) with hbox
    have hbo : IsOpen box := isOpen_set_pi finite_univ fun _ _ => isOpen_Ioo
    set P : Set (Pt n) := {x | 0 < Real.sign (jac F z).det * (jac F x).det} with hP
    have hPo : IsOpen P := isOpen_lt continuous_const (continuous_const.mul hdetc)
    have hzP : z ∈ P := by
      rcases lt_or_gt_of_ne (hnd z hz) with h | h
      · simp only [hP, mem_ofPred_eq, Real.sign_of_neg h]; linarith
      · simp only [hP, mem_ofPred_eq, Real.sign_of_pos h]; linarith
    set W := e.source ∩ (Metric.ball z r ∩ (box ∩ P)) with hW
    have hWo : IsOpen W := e.open_source.inter (Metric.isOpen_ball.inter (hbo.inter hPo))
    have hzW : z ∈ W := ⟨hstr.mem_toOpenPartialHomeomorph_source, Metric.mem_ball_self hr,
      fun i _ => hint z hz i, hzP⟩
    have hWs : W ⊆ e.source := inter_subset_left
    have himg : IsOpen (F '' W) := by
      rw [← hec]; exact e.isOpen_image_of_subset_source hWo hWs
    have h0 : (0 : Pt n) ∈ F '' W := ⟨z, hzW, hz0 z hz⟩
    obtain ⟨ε, hε, hball⟩ := Metric.isOpen_iff.1 himg 0 h0
    refine ⟨W, hWo, hzW, fun x hx => hx.2.1, fun x hx => ?_, fun x hx => hx.2.2.2, ?_, ε, hε, ?_⟩
    · exact ⟨fun i => (hx.2.2.1 i trivial).1.le, fun i => (hx.2.2.1 i trivial).2.le⟩
    · rw [← hec]; exact e.injOn.mono hWs
    · intro y hy
      apply hball
      rw [mem_ball_zero_iff, pi_norm_lt_iff hε]
      intro i
      rw [Real.norm_eq_abs]
      exact abs_apply_lt hε.le hy i
  choose! W hWo hzW hWball hWbox hWsign hWinj ε hε himg using hloc
  have hdisj : (S : Set (Pt n)).PairwiseDisjoint W := by
    intro z hz w hw hne
    refine Set.disjoint_left.2 fun x hx hx' => ?_
    have h1 := Metric.mem_ball.1 (hWball z hz hx)
    have h2 := Metric.mem_ball.1 (hWball w hw hx')
    have := dist_triangle_left z w x
    linarith [hsep z hz w hw hne]
  set K := Icc a b \ ⋃ z ∈ S, W z with hK
  have hKc : IsCompact K := isCompact_Icc.diff (isOpen_biUnion fun z hz => hWo z hz)
  obtain ⟨m, hm, hmK⟩ : ∃ m > 0, ∀ x ∈ K, m ^ 2 ≤ sq (F x) := by
    rcases K.eq_empty_or_nonempty with h | h
    · exact ⟨1, one_pos, by simp [h]⟩
    obtain ⟨x, hx, hmin⟩ := hKc.exists_isMinOn h
      ((contDiff_sq (m := 1)).continuous.comp hFc).continuousOn
    have hpos : 0 < sq (F x) := by
      refine lt_of_le_of_ne (sq_nonneg' _) fun h0 => ?_
      have : x ∈ S := (hzero x hx.1).1 (sq_eq_zero.1 h0.symm)
      exact hx.2 (mem_biUnion this (hzW x this))
    refine ⟨Real.sqrt (sq (F x)), Real.sqrt_pos.2 hpos, fun y hy => ?_⟩
    rw [Real.sq_sqrt hpos.le]
    exact hmin hy
  obtain ⟨δ₀, hδ₀, hδm, hδε⟩ : ∃ δ₀ > 0, δ₀ ≤ m ∧ ∀ z ∈ S, δ₀ ≤ ε z := by
    have : ∀ᶠ d in 𝓝[>] (0 : ℝ), d ≤ m ∧ ∀ z ∈ S, d ≤ ε z := by
      refine Eventually.and ?_ ((eventually_all_finset S).2 fun z hz => ?_)
      · filter_upwards [Ioo_mem_nhdsGT hm] with d hd using hd.2.le
      · filter_upwards [Ioo_mem_nhdsGT (hε z hz)] with d hd using hd.2.le
    obtain ⟨d, h1, h2⟩ := (this.and self_mem_nhdsWithin).exists
    exact ⟨d, h2, h1⟩
  refine ⟨δ₀, hδ₀, fun δ hδ hlt p => ?_⟩
  set f : Pt n → ℝ := fun x => (jac F x).det * dens n p.h (sq (F x)) with hf
  have hfc : Continuous f := hdetc.mul ((continuous_dens p.smooth).comp
    ((contDiff_sq (m := 1)).continuous.comp hFc))
  set V : Pt n → Set (Pt n) := fun z => W z ∩ {x | sq (F x) < δ ^ 2} with hV
  have hVo : ∀ z ∈ S, IsOpen (V z) := fun z hz =>
    (hWo z hz).inter (isOpen_lt ((contDiff_sq (m := 1)).continuous.comp hFc) continuous_const)
  have hsub : (⋃ z ∈ S, V z) ⊆ Icc a b :=
    iUnion₂_subset fun z hz => inter_subset_left.trans (hWbox z hz)
  have h1 : ∫ x in Icc a b, f x = ∫ x in ⋃ z ∈ S, V z, f x := by
    refine setIntegral_eq_of_subset_of_forall_sdiff_eq_zero measurableSet_Icc hsub fun x hx => ?_
    have hbig : δ ^ 2 ≤ sq (F x) := by
      by_contra hc
      have hc' := not_le.1 hc
      by_cases hxK : x ∈ K
      · have : δ ^ 2 ≤ m ^ 2 := pow_le_pow_left₀ hδ.le (hlt.le.trans hδm) 2
        linarith [hmK x hxK]
      · have : x ∈ ⋃ z ∈ S, W z := by
          by_contra h
          exact hxK ⟨hx.1, h⟩
        obtain ⟨z, hz, hxW⟩ := mem_iUnion₂.1 this
        exact hx.2 (mem_biUnion hz ⟨hxW, hc'⟩)
    simp only [hf, p.vanish _ hbig, mul_zero]
  have h2 : ∫ x in ⋃ z ∈ S, V z, f x = ∑ z ∈ S, ∫ x in V z, f x := by
    refine integral_biUnion_finset S (fun z hz => (hVo z hz).measurableSet) ?_ fun z hz => ?_
    · exact hdisj.mono_on fun z _ => inter_subset_left
    · exact hfc.continuousOn.integrableOn_Icc.mono_set (inter_subset_left.trans (hWbox z hz))
  have h3 : ∀ z ∈ S, ∫ x in V z, f x = Real.sign (jac F z).det * ∫ y : Pt n, dens n p.h (sq y) := by
    intro z hz
    have hVW : V z ⊆ W z := inter_subset_left
    have hcv := integral_image_eq_integral_abs_det_fderiv_smul volume (hVo z hz).measurableSet
      (fun x _ => ((hF.differentiable (by norm_num)).differentiableAt (x := x)).hasFDerivAt.hasFDerivWithinAt)
      ((hWinj z hz).mono hVW) (fun y => dens n p.h (sq y))
    have himage : F '' V z = {y | sq y < δ ^ 2} := by
      apply Subset.antisymm
      · rintro _ ⟨x, hx, rfl⟩
        exact hx.2
      · intro y hy
        have : δ ^ 2 ≤ ε z ^ 2 := pow_le_pow_left₀ hδ.le (hlt.le.trans (hδε z hz)) 2
        obtain ⟨x, hx, rfl⟩ := himg z hz y (lt_of_lt_of_le hy this)
        exact ⟨x, ⟨hx, hy⟩, rfl⟩
    have hfull : ∫ y in {y : Pt n | sq y < δ ^ 2}, dens n p.h (sq y) = ∫ y : Pt n, dens n p.h (sq y) :=
      setIntegral_eq_integral_of_forall_compl_eq_zero fun y hy => p.vanish _ (not_lt.1 hy)
    rw [← hfull, ← himage, hcv, ← integral_const_mul]
    refine setIntegral_congr_fun (hVo z hz).measurableSet fun x hx => ?_
    have hs := hWsign z hz x (hVW hx)
    simp only [hf, smul_eq_mul, det_fderiv_eq]
    rcases lt_or_gt_of_ne (hnd z hz) with h | h
    · rw [Real.sign_of_neg h] at hs ⊢
      rw [abs_of_neg (by linarith)]; ring
    · rw [Real.sign_of_pos h] at hs ⊢
      rw [abs_of_pos (by linarith)]; ring
  rw [h1, h2, Finset.sum_mul]
  exact Finset.sum_congr rfl h3

end AimProofs.Topo
