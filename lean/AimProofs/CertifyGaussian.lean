/- Copyright (C) 2026 Eric Brown -/
/-
A finite sum of spherical Gaussians on `R^n`: gradient, Hessian, and the far-field exclusion for positive weights,
which confines every critical point to the convex hull of the centres.
-/
import AimProofs.CertifyKrawczyk
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.Convex.Combination
import Mathlib.LinearAlgebra.Matrix.Hermitian

open Matrix Set

namespace AimProofs.Certify

variable {m n : ℕ}

/-- The Gaussian of centre `A a` and exponent `α a` at the point `x`. -/
noncomputable def gfac (α : Fin m → ℝ) (A : Fin m → Fin n → ℝ) (x : Fin n → ℝ) (a : Fin m) : ℝ :=
  Real.exp (-(α a * ∑ i, (x i - A a i) ^ 2))

/-- The sum of Gaussians with weights `w`. -/
noncomputable def gsum (w α : Fin m → ℝ) (A : Fin m → Fin n → ℝ) (x : Fin n → ℝ) : ℝ :=
  ∑ a, w a * gfac α A x a

/-- Its gradient, in closed form. -/
noncomputable def ggrad (w α : Fin m → ℝ) (A : Fin m → Fin n → ℝ) (x : Fin n → ℝ) (i : Fin n) : ℝ :=
  ∑ a, -(2 * w a * α a) * ((x i - A a i) * gfac α A x a)

/-- Its Hessian, in closed form. -/
noncomputable def ghess (w α : Fin m → ℝ) (A : Fin m → Fin n → ℝ) (x : Fin n → ℝ) : Matrix (Fin n) (Fin n) ℝ :=
  Matrix.of fun i j => ∑ a, w a * gfac α A x a *
    (4 * α a ^ 2 * ((x i - A a i) * (x j - A a j)) + if i = j then -(2 * α a) else 0)

/-- The linear form `v ↦ Σ g i v i`. -/
noncomputable def dotL (g : Fin n → ℝ) : (Fin n → ℝ) →L[ℝ] ℝ := ∑ i, g i • ContinuousLinearMap.proj (R := ℝ) i

theorem dotL_apply (g v : Fin n → ℝ) : dotL g v = ∑ i, g i * v i := by
  simp [dotL]

theorem dotL_eq_zero {g : Fin n → ℝ} : dotL g = 0 ↔ g = 0 := by
  constructor
  · intro h
    funext i
    have := DFunLike.congr_fun h (Pi.single i 1)
    rw [dotL_apply] at this
    simpa [Pi.single_apply] using this
  · rintro rfl
    simp [dotL]

theorem hasFDerivAt_gfac (α : Fin m → ℝ) (A : Fin m → Fin n → ℝ) (x : Fin n → ℝ) (a : Fin m) :
    HasFDerivAt (fun y => gfac α A y a) (dotL fun j => -(2 * α a) * (x j - A a j) * gfac α A x a) x := by
  have h1 : ∀ i : Fin n, HasFDerivAt (fun y : Fin n → ℝ => (y i - A a i) ^ 2)
      ((2 * (x i - A a i)) • ContinuousLinearMap.proj (R := ℝ) i) x := by
    intro i
    have h := ((hasFDerivAt_apply (𝕜 := ℝ) i x).sub_const (A a i)).pow 2
    simpa using h
  have h2 := ((HasFDerivAt.fun_sum (u := Finset.univ) fun i _ => h1 i).const_mul (α a)).fun_neg.exp
  refine h2.congr_fderiv ?_
  ext v
  simp only [dotL_apply, gfac, ContinuousLinearMap.smul_apply, ContinuousLinearMap.neg_apply,
    ContinuousLinearMap.sum_apply, ContinuousLinearMap.proj_apply, smul_eq_mul, Finset.mul_sum,
    ← Finset.sum_neg_distrib]
  exact Finset.sum_congr rfl fun i _ => by ring

/-- The derivative of the sum of Gaussians is given by `ggrad`. -/
theorem hasFDerivAt_gsum (w α : Fin m → ℝ) (A : Fin m → Fin n → ℝ) (x : Fin n → ℝ) :
    HasFDerivAt (gsum w α A) (dotL (ggrad w α A x)) x := by
  have h := HasFDerivAt.fun_sum (u := Finset.univ) fun a _ => (hasFDerivAt_gfac α A x a).const_mul (w a)
  refine h.congr_fderiv ?_
  ext v
  simp only [ContinuousLinearMap.sum_apply, ContinuousLinearMap.smul_apply, dotL_apply, smul_eq_mul, ggrad,
    Finset.mul_sum, Finset.sum_mul]
  rw [Finset.sum_comm]
  exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun a _ => by ring

/-- A critical point in the sense of the derivative is a zero of `ggrad`. -/
theorem fderiv_gsum_eq_zero_iff (w α : Fin m → ℝ) (A : Fin m → Fin n → ℝ) (x : Fin n → ℝ) :
    fderiv ℝ (gsum w α A) x = 0 ↔ ggrad w α A x = 0 := by
  rw [(hasFDerivAt_gsum w α A x).fderiv, dotL_eq_zero]

/-- The derivative of `ggrad` is given by `ghess`. -/
theorem hasFDerivAt_ggrad (w α : Fin m → ℝ) (A : Fin m → Fin n → ℝ) (x : Fin n → ℝ) :
    HasFDerivAt (ggrad w α A) (jac (ghess w α A x)) x := by
  refine hasFDerivAt_pi'.2 fun i => ?_
  have h1 : ∀ a : Fin m, HasFDerivAt (fun y : Fin n → ℝ => -(2 * w a * α a) * ((y i - A a i) * gfac α A y a))
      (-(2 * w a * α a) • ((x i - A a i) • (dotL fun j => -(2 * α a) * (x j - A a j) * gfac α A x a) +
        gfac α A x a • ContinuousLinearMap.proj (R := ℝ) i)) x := by
    intro a
    exact (((hasFDerivAt_apply (𝕜 := ℝ) i x).sub_const (A a i)).mul (hasFDerivAt_gfac α A x a)).const_mul _
  have h := HasFDerivAt.fun_sum (u := Finset.univ) fun a _ => h1 a
  refine h.congr_fderiv ?_
  ext v
  have e : ((ContinuousLinearMap.proj (R := ℝ) i).comp (jac (ghess w α A x))) v = ∑ j, ghess w α A x i j * v j := rfl
  rw [e]
  simp only [ContinuousLinearMap.sum_apply, ContinuousLinearMap.smul_apply, ContinuousLinearMap.add_apply,
    ContinuousLinearMap.proj_apply, dotL_apply, smul_eq_mul, ghess, Matrix.of_apply, Finset.sum_mul]
  rw [Finset.sum_comm]
  refine Finset.sum_congr rfl fun a _ => ?_
  have d : v i = ∑ j, (if i = j then v j else 0) := by simp
  conv_lhs => arg 2; arg 2; arg 2; rw [d]
  simp only [Finset.mul_sum, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun j _ => ?_
  split_ifs <;> ring

theorem ghess_isHermitian (w α : Fin m → ℝ) (A : Fin m → Fin n → ℝ) (x : Fin n → ℝ) :
    (ghess w α A x).IsHermitian := by
  refine Matrix.IsHermitian.ext fun i j => ?_
  simp only [ghess, Matrix.of_apply, star_trivial]
  refine Finset.sum_congr rfl fun a _ => ?_
  by_cases h : i = j
  · subst h; rfl
  · rw [if_neg h, if_neg (Ne.symm h)]
    ring

/-- **Far field.** With positive weights and exponents, a zero of the gradient is a convex combination of the
centres: the weights are proportional to `w a * α a * gfac a`. -/
theorem mem_convexHull_of_ggrad_eq_zero [NeZero m] {w α : Fin m → ℝ} {A : Fin m → Fin n → ℝ}
    (hw : ∀ a, 0 < w a) (hα : ∀ a, 0 < α a) {x : Fin n → ℝ} (hx : ggrad w α A x = 0) :
    x ∈ convexHull ℝ (range A) := by
  set t : Fin m → ℝ := fun a => w a * α a * gfac α A x a with ht
  have ht0 : ∀ a, 0 < t a := fun a => mul_pos (mul_pos (hw a) (hα a)) (Real.exp_pos _)
  have hT : 0 < ∑ a, t a := Finset.sum_pos (fun a _ => ht0 a) Finset.univ_nonempty
  have e : Finset.univ.centerMass t A = x := by
    have : ∑ a, t a • A a = (∑ a, t a) • x := by
      funext i
      have h : ggrad w α A x i = 0 := congrFun hx i
      have h2 : ggrad w α A x i = -2 * ∑ a, t a * (x i - A a i) := by
        simp only [ggrad, ht, Finset.mul_sum]
        exact Finset.sum_congr rfl fun a _ => by ring
      rw [h2] at h
      have h3 : ∑ a, t a * (x i - A a i) = 0 := by linarith
      simp only [mul_sub, Finset.sum_sub_distrib, ← Finset.sum_mul] at h3
      simp only [Finset.sum_apply, Pi.smul_apply, smul_eq_mul]
      linarith
    rw [Finset.centerMass, this, inv_smul_smul₀ hT.ne']
  rw [← e]
  exact Finset.centerMass_mem_convexHull _ (fun a _ => (ht0 a).le) hT fun a _ => mem_range_self a

/-- With positive weights and exponents, a critical point lies in every coordinate box that contains the centres. -/
theorem mem_Icc_of_ggrad_eq_zero [NeZero m] {w α : Fin m → ℝ} {A : Fin m → Fin n → ℝ}
    (hw : ∀ a, 0 < w a) (hα : ∀ a, 0 < α a) {lo hi : Fin n → ℝ} (hA : ∀ a, A a ∈ Icc lo hi) {x : Fin n → ℝ}
    (hx : ggrad w α A x = 0) : x ∈ Icc lo hi := by
  refine convexHull_min ?_ (convex_Icc lo hi) (mem_convexHull_of_ggrad_eq_zero hw hα hx)
  rintro _ ⟨a, rfl⟩
  exact hA a

/-- Beyond all the centres in one coordinate, the derivative along that coordinate is strictly negative. -/
theorem ggrad_neg_of_beyond [NeZero m] {w α : Fin m → ℝ} {A : Fin m → Fin n → ℝ} (hw : ∀ a, 0 < w a)
    (hα : ∀ a, 0 < α a) {x : Fin n → ℝ} {i : Fin n} (h : ∀ a, A a i < x i) : ggrad w α A x i < 0 := by
  refine Finset.sum_neg (fun a _ => ?_) Finset.univ_nonempty
  have h1 : 0 < 2 * w a * α a := mul_pos (mul_pos two_pos (hw a)) (hα a)
  have h2 : 0 < (x i - A a i) * gfac α A x a := mul_pos (sub_pos.2 (h a)) (Real.exp_pos _)
  rw [neg_mul]
  exact neg_neg_of_pos (mul_pos h1 h2)

end AimProofs.Certify
