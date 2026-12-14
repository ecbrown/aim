/- Copyright (C) 2026 Eric Brown -/
/-
Several regions at once: the logarithm of `det (1 + sum_a (e^(t_a) - 1) S^a)` as joint cumulant generating
function of the region counts of a determinant, its partition identity, and the two- and three-centre cumulants.
-/
import Mathlib.Analysis.Matrix.Normed
import Mathlib.Analysis.Calculus.FDeriv.Mul
import Mathlib.Analysis.Calculus.ContDiff.Operations
import Mathlib.Analysis.Calculus.ContDiff.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.Calculus.Deriv.Polynomial
import Mathlib.LinearAlgebra.Matrix.Charpoly.Coeff
import AimProofs.IndicesDeterminant

open Matrix Complex Finset MeasureTheory
open scoped ComplexOrder ComplexConjugate Topology Matrix.Norms.Operator

namespace AimProofs.Indices

variable {ι κ : Type*} [Fintype ι] [DecidableEq ι] [Fintype κ]

/-- The joint cumulant generating function of region counts, in overlap matrices. -/
noncomputable def jointCgf (S : κ → Matrix ι ι ℂ) (t : κ → ℝ) : ℝ :=
  Real.log (1 + ∑ a, ((Real.exp (t a) : ℂ) - 1) • S a).det.re

/-- It is the logarithm of the moment generating function of the region counts of a determinant. -/
theorem jointCgf_detLaw {α : Type*} [MeasurableSpace α] {μ : Measure α} [SigmaFinite μ] {N : ℕ}
    {φ : Fin N → α → ℂ} (hφ : ∀ i, MemLp (φ i) 2 μ) (ho : Orthonormal' μ φ) (A : κ → Set α)
    (hA : ∀ a, MeasurableSet (A a)) (t : κ → ℝ) :
    jointCgf (fun a => aom μ φ (A a)) t
      = Real.log (∫ x, ∏ j, (1 + ∑ a, ((Real.exp (t a) : ℂ) - 1) * (A a).indicator (fun _ => (1 : ℂ)) (x j))
          ∂detLaw μ φ).re := by
  rw [generating_function_regions hφ ho A hA]
  rfl

variable {S : κ → Matrix ι ι ℂ}

theorem arg_eq (hS : ∑ a, S a = 1) (t : κ → ℝ) :
    1 + ∑ a, ((Real.exp (t a) : ℂ) - 1) • S a = ∑ a, (Real.exp (t a) : ℂ) • S a := by
  simp_rw [sub_smul, one_smul]
  rw [sum_sub_distrib, hS]
  abel

theorem arg_posDef (hS : ∑ a, S a = 1) (hp : ∀ a, (S a).PosSemidef) (t : κ → ℝ) :
    (1 + ∑ a, ((Real.exp (t a) : ℂ) - 1) • S a).PosDef := by
  set m : ℝ := Real.exp (-∑ a, |t a|) with hm
  have le : ∀ a, m ≤ Real.exp (t a) := fun a => by
    refine Real.exp_le_exp.2 ?_
    have : |t a| ≤ ∑ b, |t b| := single_le_sum (fun b _ => abs_nonneg (t b)) (mem_univ a)
    linarith [neg_abs_le (t a)]
  have e : 1 + ∑ a, ((Real.exp (t a) : ℂ) - 1) • S a
      = (m : ℂ) • (1 : Matrix ι ι ℂ) + ∑ a, ((Real.exp (t a) - m : ℝ) : ℂ) • S a := by
    rw [arg_eq hS, ← hS, smul_sum, ← sum_add_distrib]
    refine sum_congr rfl fun a _ => ?_
    rw [← add_smul]
    push_cast
    ring_nf
  rw [e]
  refine PosDef.add_posSemidef (PosDef.one.smul ?_) (posSemidef_sum _ fun a _ => (hp a).smul ?_)
  · exact_mod_cast Real.exp_pos _
  · exact_mod_cast sub_nonneg.2 (le a)

theorem arg_det_pos (hS : ∑ a, S a = 1) (hp : ∀ a, (S a).PosSemidef) (t : κ → ℝ) :
    0 < (1 + ∑ a, ((Real.exp (t a) : ℂ) - 1) • S a).det.re :=
  (Complex.pos_iff.1 (arg_posDef hS hp t).det_pos).1

/-- **Shift identity of a full partition**: adding the same `s` to every variable adds `s` times the number of
orbitals. -/
theorem jointCgf_shift (hS : ∑ a, S a = 1) (hp : ∀ a, (S a).PosSemidef) (t : κ → ℝ) (s : ℝ) :
    jointCgf S (fun a => t a + s) = jointCgf S t + Fintype.card ι * s := by
  have e : 1 + ∑ a, ((Real.exp (t a + s) : ℂ) - 1) • S a
      = (Real.exp s : ℂ) • (1 + ∑ a, ((Real.exp (t a) : ℂ) - 1) • S a) := by
    rw [arg_eq hS, arg_eq hS, smul_sum]
    refine sum_congr rfl fun a _ => ?_
    rw [smul_smul, Real.exp_add]
    push_cast
    ring_nf
  have pos := arg_det_pos hS hp t
  unfold jointCgf
  rw [e, det_smul, ← ofReal_pow, re_ofReal_mul, Real.log_mul (pow_ne_zero _ (Real.exp_pos s).ne') pos.ne',
    Real.log_pow, Real.log_exp, add_comm]

theorem contDiff_jointCgf (hS : ∑ a, S a = 1) (hp : ∀ a, (S a).PosSemidef) {n : WithTop ℕ∞} :
    ContDiff ℝ n (jointCgf S) := by
  refine ContDiff.log ?_ fun t => (arg_det_pos hS hp t).ne'
  have entry : ∀ i j, ContDiff ℝ n fun t : κ → ℝ => (1 + ∑ a, ((Real.exp (t a) : ℂ) - 1) • S a) i j := by
    intro i j
    simp only [Matrix.add_apply, Matrix.sum_apply, Matrix.smul_apply, smul_eq_mul]
    refine contDiff_const.add (ContDiff.sum fun a _ => ContDiff.mul (ContDiff.sub ?_ contDiff_const) contDiff_const)
    have e : ContDiff ℝ n fun t : κ → ℝ => Real.exp (t a) := by fun_prop
    exact ofRealCLM.contDiff.comp e
  refine reCLM.contDiff.comp ?_
  simp only [det_apply']
  exact ContDiff.sum fun σ _ => contDiff_const.mul (contDiff_prod fun i _ => entry (σ i) i)

/-- The sum of the first partial derivatives of the joint generating function of a full partition is the number of
orbitals, at every point. -/
theorem sum_partial_jointCgf [DecidableEq κ] (hS : ∑ a, S a = 1) (hp : ∀ a, (S a).PosSemidef) (t : κ → ℝ) :
    ∑ a, fderiv ℝ (jointCgf S) t (Pi.single a 1) = Fintype.card ι := by
  rw [← map_sum, univ_sum_single (fun _ : κ => (1 : ℝ))]
  have d : DifferentiableAt ℝ (jointCgf S) t :=
    (contDiff_jointCgf hS hp (n := 1)).differentiable one_ne_zero t
  have line : HasDerivAt (fun s : ℝ => t + s • fun _ : κ => (1 : ℝ)) (fun _ => 1) 0 := by
    simpa using ((hasDerivAt_id (0 : ℝ)).smul_const (fun _ : κ => (1 : ℝ))).const_add t
  have h1 : HasDerivAt (fun s : ℝ => jointCgf S (t + s • fun _ : κ => (1 : ℝ)))
      (fderiv ℝ (jointCgf S) t fun _ => 1) 0 := by
    have d' : HasFDerivAt (jointCgf S) (fderiv ℝ (jointCgf S) t) (t + (0 : ℝ) • fun _ : κ => (1 : ℝ)) := by
      simpa using d.hasFDerivAt
    exact d'.comp_hasDerivAt (0 : ℝ) line
  have h2 : HasDerivAt (fun s : ℝ => jointCgf S (t + s • fun _ : κ => (1 : ℝ))) (Fintype.card ι) 0 := by
    have : (fun s : ℝ => jointCgf S (t + s • fun _ : κ => (1 : ℝ)))
        = fun s => jointCgf S t + Fintype.card ι * s := by
      funext s
      rw [← jointCgf_shift hS hp]
      congr 1
      funext a
      simp
    rw [this]
    simpa using ((hasDerivAt_id (0 : ℝ)).const_mul (Fintype.card ι : ℝ)).const_add (jointCgf S t)
  exact h1.unique h2

/-- **Cumulants summed over a full partition in one index vanish** from order two on: every derivative of order at
least one of the summed first partial derivative is zero. -/
theorem sum_cumulants_vanish [DecidableEq κ] (hS : ∑ a, S a = 1) (hp : ∀ a, (S a).PosSemidef) {n : ℕ}
    (hn : n ≠ 0) :
    iteratedFDeriv ℝ n (fun t => ∑ a, fderiv ℝ (jointCgf S) t (Pi.single a 1)) = 0 := by
  rw [funext (sum_partial_jointCgf hS hp)]
  exact iteratedFDeriv_const_of_ne hn _

section Centres

variable {M A B C : Matrix ι ι ℂ}

/-- Derivative of `det (M + f(v) C)` where `f` vanishes and `det M` does not. -/
theorem hasDerivAt_det_add (hM : M.det ≠ 0) {f : ℝ → ℝ} {f' : ℝ} (hf : HasDerivAt f f' 0) (h0 : f 0 = 0) :
    HasDerivAt (fun v => (M + (f v : ℂ) • C).det) (M.det * (M⁻¹ * C).trace * f') 0 := by
  set P : Polynomial ℂ := (1 + (Polynomial.X : Polynomial ℂ) • (M⁻¹ * C).map Polynomial.C).det with hP
  have key : ∀ (w : ℂ) (K : Matrix ι ι ℂ),
      (1 + w • K).det = Polynomial.evalRingHom w (1 + (Polynomial.X : Polynomial ℂ) • K.map Polynomial.C).det := by
    intro w K
    rw [RingHom.map_det]
    congr 1
    ext i j
    by_cases h : i = j <;> simp [h] <;> ring
  have ev : ∀ w : ℂ, (M + w • C).det = M.det * Polynomial.evalRingHom w P := by
    intro w
    have : M + w • C = M * (1 + w • (M⁻¹ * C)) := by
      rw [Matrix.mul_add, Matrix.mul_one, Matrix.mul_smul, ← Matrix.mul_assoc,
        mul_nonsing_inv _ (isUnit_iff_ne_zero.2 hM), Matrix.one_mul]
    rw [this, det_mul, key, hP]
  have d : Polynomial.evalRingHom 0 P.derivative = (M⁻¹ * C).trace := derivative_det_one_add_X_smul _
  simp_rw [ev]
  have q : HasDerivAt (fun w : ℝ => Polynomial.evalRingHom (w : ℂ) P) (M⁻¹ * C).trace (f 0) := by
    have : HasDerivAt (fun w => Polynomial.evalRingHom w P) (M⁻¹ * C).trace ((f 0 : ℝ) : ℂ) := by
      rw [h0, ofReal_zero, ← d]
      exact P.hasDerivAt 0
    exact this.comp_ofReal
  refine ((q.scomp (0 : ℝ) hf).const_mul M.det).congr_deriv ?_
  rw [Complex.real_smul]
  ring

/-- Derivative of the logarithm of a real determinant. -/
theorem hasDerivAt_logdet (hM : M.IsHermitian) (hpos : 0 < M.det.re) {f : ℝ → ℝ} {f' : ℝ}
    (hf : HasDerivAt f f' 0) (h0 : f 0 = 0) :
    HasDerivAt (fun v => Real.log (M + (f v : ℂ) • C).det.re) ((M⁻¹ * C).trace.re * f') 0 := by
  have real : M.det.im = 0 := by
    have : conj M.det = M.det := by
      rw [← Complex.star_def, ← det_conjTranspose, hM.eq]
    exact conj_eq_iff_im.1 this
  have ne : M.det ≠ 0 := fun h => by
    rw [h] at hpos
    exact lt_irrefl _ hpos
  have h := reCLM.hasFDerivAt.comp_hasDerivAt (0 : ℝ) (hasDerivAt_det_add (C := C) ne hf h0)
  have at0 : (M + (f 0 : ℂ) • C).det.re = M.det.re := by simp [h0]
  refine (h.log (by simpa only [Function.comp_apply, reCLM_apply, at0] using hpos.ne')).congr_deriv ?_
  simp only [Function.comp_apply, reCLM_apply, at0]
  rw [mul_assoc, mul_re, real, zero_mul, sub_zero, mul_div_cancel_left₀ _ hpos.ne', re_mul_ofReal]

/-- Derivative of the inverse along a line. -/
theorem hasDerivAt_inv_add (hM : IsUnit M.det) {f : ℝ → ℝ} {f' : ℝ} (hf : HasDerivAt f f' 0) (h0 : f 0 = 0) :
    HasDerivAt (fun v => (M + f v • C)⁻¹) (-(f' • (M⁻¹ * C * M⁻¹))) 0 := by
  obtain ⟨u, hu⟩ := (isUnit_iff_isUnit_det M).2 hM
  have line : HasDerivAt (fun v => M + f v • C) (f' • C) 0 := (hf.smul_const C).const_add M
  have at0 : M + f 0 • C = (u : Matrix ι ι ℂ) := by simp [h0, hu]
  have inv := hasFDerivAt_ringInverse (𝕜 := ℝ) u
  rw [← at0] at inv
  have h := inv.comp_hasDerivAt (0 : ℝ) line
  have e : (fun v => (M + f v • C)⁻¹) = Ring.inverse ∘ fun v => M + f v • C :=
    funext fun v => nonsing_inv_eq_ringInverse _
  rw [e]
  refine h.congr_deriv ?_
  have : ((u⁻¹ : (Matrix ι ι ℂ)ˣ) : Matrix ι ι ℂ) = M⁻¹ := by
    rw [coe_units_inv, hu]
  simp [this, Matrix.mul_assoc]

/-- The trace followed by the real part, as a continuous real-linear map applied along a derivative. -/
theorem hasDerivAt_re_trace {F : ℝ → Matrix ι ι ℂ} {F' : Matrix ι ι ℂ} (h : HasDerivAt F F' 0) :
    HasDerivAt (fun v => (F v).trace.re) F'.trace.re 0 := by
  let L : Matrix ι ι ℂ →ₗ[ℝ] ℝ := reCLM.toLinearMap.comp (traceLinearMap ι ℝ ℂ)
  exact (L.toContinuousLinearMap.hasFDerivAt.comp_hasDerivAt (0 : ℝ) h :)

theorem hasDerivAt_expm1 : HasDerivAt (fun v : ℝ => Real.exp v - 1) 1 0 := by
  simpa using (Real.hasDerivAt_exp 0).sub_const 1

/-- Near zero the matrix `1 + x A + y B` has a determinant with positive real part. -/
theorem eventually_det_pos (A B : Matrix ι ι ℂ) :
    ∀ᶠ p : ℝ × ℝ in 𝓝 (0, 0), 0 < (1 + p.1 • A + p.2 • B).det.re := by
  have c : Continuous fun p : ℝ × ℝ => (1 + p.1 • A + p.2 • B).det.re :=
    continuous_re.comp (Continuous.matrix_det (by fun_prop))
  exact c.continuousAt.eventually (lt_mem_nhds (by simp))

theorem herm (hA : A.IsHermitian) (hB : B.IsHermitian) (x y : ℝ) : (1 + x • A + y • B).IsHermitian :=
  (isHermitian_one.add (hA.smul (IsSelfAdjoint.all x))).add (hB.smul (IsSelfAdjoint.all y))

/-- The logarithm of `det (1 + (e^s - 1) A + (e^u - 1) B + (e^v - 1) C)`. -/
noncomputable def cgf3 (A B C : Matrix ι ι ℂ) (s u v : ℝ) : ℝ :=
  Real.log (1 + (Real.exp s - 1) • A + (Real.exp u - 1) • B + (Real.exp v - 1) • C).det.re

theorem tendsto_expm1_pair :
    Filter.Tendsto (fun p : ℝ × ℝ => (Real.exp p.1 - 1, Real.exp p.2 - 1)) (𝓝 (0, 0)) (𝓝 (0, 0)) := by
  have c : Continuous fun p : ℝ × ℝ => (Real.exp p.1 - 1, Real.exp p.2 - 1) := by fun_prop
  simpa using c.tendsto (0, 0)

theorem eventually_deriv_v (hA : A.IsHermitian) (hB : B.IsHermitian) :
    ∀ᶠ s in 𝓝 (0 : ℝ), ∀ᶠ u in 𝓝 (0 : ℝ),
      deriv (fun v => cgf3 A B C s u v) 0
        = ((1 + (Real.exp s - 1) • A + (Real.exp u - 1) • B)⁻¹ * C).trace.re := by
  have h := tendsto_expm1_pair.eventually (eventually_det_pos A B)
  rw [nhds_prod_eq] at h
  refine h.curry.mono fun s hs => hs.mono fun u pos => ?_
  have d := hasDerivAt_logdet (C := C) (herm hA hB _ _) pos hasDerivAt_expm1 (by simp)
  rw [mul_one] at d
  exact d.deriv

theorem det_one_add_pos (A : Matrix ι ι ℂ) : ∀ᶠ s in 𝓝 (0 : ℝ), 0 < (1 + (Real.exp s - 1) • A).det.re := by
  have c : Continuous fun s : ℝ => (1 + (Real.exp s - 1) • A).det.re :=
    continuous_re.comp (Continuous.matrix_det (by fun_prop))
  exact c.continuousAt.eventually (lt_mem_nhds (by simp))

theorem isUnit_of_re_pos (h : 0 < M.det.re) : IsUnit M.det :=
  isUnit_iff_ne_zero.2 fun e => by
    rw [e] at h
    exact lt_irrefl _ h

/-- **Two-centre cumulant**: the mixed second derivative at zero is `- Re tr (A B)`. -/
theorem cumulant_two (hA : A.IsHermitian) :
    deriv (fun s => deriv (fun u => cgf3 A B 0 s u 0) 0) 0 = -(A * B).trace.re := by
  have inner : ∀ᶠ s in 𝓝 (0 : ℝ), deriv (fun u => cgf3 A B 0 s u 0) 0
      = ((1 + (Real.exp s - 1) • A)⁻¹ * B).trace.re := by
    refine (det_one_add_pos A).mono fun s pos => ?_
    have hm : (1 + (Real.exp s - 1) • A).IsHermitian :=
      isHermitian_one.add (hA.smul (IsSelfAdjoint.all _))
    have d := hasDerivAt_logdet (C := B) hm pos hasDerivAt_expm1 (by simp)
    rw [mul_one] at d
    refine Eq.trans ?_ d.deriv
    congr 1
    funext u
    simp only [cgf3, smul_zero, add_zero, Complex.coe_smul]
  rw [Filter.EventuallyEq.deriv_eq inner]
  have g := hasDerivAt_inv_add (M := 1) (C := A) (by simp) hasDerivAt_expm1 (by simp)
  have h := hasDerivAt_re_trace (g.mul_const B)
  rw [h.deriv]
  simp

/-- **Three-centre cumulant**: the mixed third derivative at zero is `Re (tr (A B C) + tr (B A C))`. -/
theorem cumulant_three (hA : A.IsHermitian) (hB : B.IsHermitian) :
    deriv (fun s => deriv (fun u => deriv (fun v => cgf3 A B C s u v) 0) 0) 0
      = ((A * B * C).trace + (B * A * C).trace).re := by
  have mid : ∀ᶠ s in 𝓝 (0 : ℝ), deriv (fun u => deriv (fun v => cgf3 A B C s u v) 0) 0
      = -((1 + (Real.exp s - 1) • A)⁻¹ * B * (1 + (Real.exp s - 1) • A)⁻¹ * C).trace.re := by
    refine ((det_one_add_pos A).and (eventually_deriv_v (C := C) hA hB)).mono fun s ⟨pos, ev⟩ => ?_
    rw [Filter.EventuallyEq.deriv_eq ev]
    have g := hasDerivAt_inv_add (C := B) (isUnit_of_re_pos pos) hasDerivAt_expm1 (by simp)
    have h := hasDerivAt_re_trace (g.mul_const C)
    rw [h.deriv, one_smul, Matrix.neg_mul, trace_neg, neg_re]
  rw [Filter.EventuallyEq.deriv_eq mid]
  have g := hasDerivAt_inv_add (M := 1) (C := A) (by simp) hasDerivAt_expm1 (by simp)
  have h := (hasDerivAt_re_trace (((g.mul_const B).mul g).mul_const C)).fun_neg
  refine h.deriv.trans ?_
  simp only [zero_smul, Real.exp_zero, sub_self, add_zero, inv_one, Matrix.mul_one, Matrix.one_mul, one_smul,
    Matrix.neg_mul, Matrix.mul_neg, Matrix.add_mul, trace_add, trace_neg, add_re, neg_re]
  ring

/-- For Hermitian matrices the three-centre cumulant is `2 Re tr (A B C)`. -/
theorem three_centre_re (hA : A.IsHermitian) (hB : B.IsHermitian) (hC : C.IsHermitian) :
    ((A * B * C).trace + (B * A * C).trace).re = 2 * (A * B * C).trace.re := by
  have : (B * A * C).trace = conj (A * B * C).trace := by
    rw [← Complex.star_def, ← trace_conjTranspose, conjTranspose_mul, conjTranspose_mul, hA.eq, hB.eq, hC.eq,
      ← Matrix.mul_assoc, trace_mul_cycle]
  rw [this, add_re, conj_re, two_mul]

/-- **The model value 4/27**: two orbitals (one per spin), each spread equally over three regions, give the
three-centre cumulant 4/27. -/
theorem three_centre_equal_thirds :
    let T : Matrix (Fin 2) (Fin 2) ℂ := (1 / 3 : ℂ) • 1
    deriv (fun s => deriv (fun u => deriv (fun v => cgf3 T T T s u v) 0) 0) 0 = 4 / 27 := by
  intro T
  have h : T.IsHermitian := isHermitian_one.smul (by simp [IsSelfAdjoint, div_eq_mul_inv])
  rw [cumulant_three h h, three_centre_re h h h]
  simp only [T, Matrix.smul_mul, Matrix.mul_smul, Matrix.one_mul, trace_smul, trace_one, smul_smul]
  norm_num

end Centres

end AimProofs.Indices
